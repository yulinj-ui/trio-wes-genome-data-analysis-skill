"""Batch exact-allele dbNSFP annotation with lossless on-disk evidence.

Prediction arrays are retained verbatim. No transcript, score maximum or ACMG
criterion is selected here. BED requests use 0-based half-open coordinates.
"""
import collections
import json
import math
from pathlib import Path
import sqlite3
import subprocess
import tempfile
import zlib
from .common import text_open, write_json
from .resources import tbi_check

PREFIX = 'GF_DBNSFP_'
REQUIRED = ['#chr', 'pos(1-based)', 'ref', 'alt', 'aaref', 'aaalt', 'genename',
            'Ensembl_transcriptid', 'gnomAD4.1_joint_AC', 'gnomAD4.1_joint_AN',
            'gnomAD4.1_joint_AF', 'gnomAD4.1_joint_flag']
EVIDENCE_FIELDS = REQUIRED + ['Ensembl_geneid', 'Ensembl_proteinid', 'MANE',
    'Ensembl_canonical', 'HGVSc_snpEff', 'HGVSp_snpEff', 'HGVSc_VEP', 'HGVSp_VEP',
    'REVEL_score', 'CADD_phred', 'AlphaMissense_score', 'SIFT_score',
    'Polyphen2_HDIV_score', 'Polyphen2_HVAR_score', 'BayesDel_addAF_score',
    'BayesDel_noAF_score', 'MetaRNN_score', 'gnomAD4.1_joint_POPMAX_AF',
    'gnomAD4.1_joint_POPMAX_AC', 'gnomAD4.1_joint_POPMAX_AN', 'dbNSFP_POPMAX_AF']


def chrom_name(chrom):
    name = chrom.removeprefix('chr')
    return 'M' if name == 'MT' else name


def key_for(chrom, pos, ref, alt):
    return f'{chrom_name(chrom)}:{int(pos)}:{ref}:{alt}'


def joint_frequency(rows):
    result = {'status': 'unavailable', 'af': None, 'ac': None, 'an': None,
              'database': 'gnomAD joint', 'version': '4.1 via dbNSFP 5.4a'}
    if not rows:
        return dict(result, reason='no_dbnsfp_record; does not establish absence from gnomAD')
    fields = ['gnomAD4.1_joint_' + x for x in ('AC', 'AN', 'AF', 'flag')]
    values = {tuple(row[f] for f in fields) for row in rows}
    if len(values) != 1:
        return dict(result, reason='conflicting_frequency_rows')
    ac, an, af, flag = next(iter(values))
    result['raw'] = dict(zip(fields, (ac, an, af, flag)))
    try:
        ac, an, af = int(ac), int(an), float(af)
        if not (an > 0 and 0 <= ac <= an and math.isfinite(af) and 0 <= af <= 1):
            raise ValueError()
        if not math.isclose(ac / an, af, rel_tol=1e-5, abs_tol=1e-12):
            return dict(result, reason='inconsistent_AC_AN_AF')
    except ValueError:
        return dict(result, reason='missing_or_invalid_AC_AN_AF')
    if flag != '.':
        return dict(result, reason='gnomAD_region_flag_requires_review')
    return dict(result, status='observed', af=af, ac=ac, an=an,
                flag=flag, flag_note='dot is not independent proof of PASS; no automatic PM2')


class Evidence:
    def __init__(self, path):
        self.db = sqlite3.connect(Path(path).resolve().as_uri() + '?mode=ro', uri=True)
        self.metadata = json.loads(self.db.execute("SELECT value FROM metadata WHERE name='source'").fetchone()[0])
        self.header = self.metadata['columns']

    def get(self, chrom, pos, ref, alt, full=False):
        key = key_for(chrom, pos, ref, alt)
        record = self.db.execute('SELECT status,frequency,rows FROM alleles WHERE key=?', (key,)).fetchone()
        if record is None:
            raise ValueError('dbNSFP evidence does not cover input allele: ' + key)
        rows = [dict(zip(self.header, line.split('\t'))) for line in json.loads(zlib.decompress(record[2]))]
        if not full:
            rows = [{k: r[k] for k in EVIDENCE_FIELDS if k in r} for r in rows]
        return {'status': record[0], 'database_version': self.metadata['version'],
                'frequency': json.loads(record[1]), 'row_count': len(rows), 'rows': rows,
                'prediction_policy': 'raw row values and transcript arrays retained; no automatic score selection'}

    def close(self):
        self.db.close()


def checked_query(argv, stdout=None):
    proc = subprocess.run(argv, stdout=stdout or subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    # htslib can exit zero while warning about a truncated BGZF. Never call that absence.
    if proc.returncode or proc.stderr.strip():
        raise ValueError('dbNSFP query failed: ' + proc.stderr.strip()[:2000])
    return proc.stdout


def annotate(input_vcf, database, out, tabix='tabix', build='GRCh38', version='5.4a', batch_size=500):
    if build != 'GRCh38' or version != '5.4a':
        raise ValueError('This adapter is validated for GRCh38 dbNSFP 5.4a only')
    if not 1 <= batch_size <= 10000:
        raise ValueError('batch_size must be 1..10000')
    database = str(Path(database).resolve())
    check = tbi_check(database, database + '.tbi')
    if not check['valid']:
        raise ValueError('dbNSFP index points beyond EOF')
    header_lines = checked_query([tabix, '-H', database]).splitlines()
    headers = [line.split('\t') for line in header_lines if line.startswith('#chr\t')]
    if len(headers) != 1 or len(headers[0]) != 508 or not set(REQUIRED) <= set(headers[0]):
        raise ValueError('dbNSFP 5.4a header mismatch')
    header = headers[0]
    contigs = set(checked_query([tabix, '-l', database]).splitlines())
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    outputs = [out / n for n in ('annotated.vcf', 'dbnsfp.sqlite', 'summary.json')]
    if any(p.exists() for p in outputs):
        raise ValueError('dbNSFP outputs already exist; use a new output directory')
    counts = collections.Counter()
    con = sqlite3.connect(outputs[1])
    con.execute('CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL)')
    con.execute('CREATE TABLE alleles (key TEXT PRIMARY KEY,status TEXT,frequency TEXT,rows BLOB)')
    metadata = {'version': version, 'build': build, 'database': database, 'columns': header,
                'matching': 'CHROM/POS/REF/ALT exact; chr prefix and MT aliases only',
                'scope': 'nonsynonymous/splice-site SNVs; no-match is not population absence'}
    con.execute('INSERT INTO metadata VALUES (?,?)', ('source', json.dumps(metadata)))
    try:
        with tempfile.TemporaryDirectory(prefix='dbnsfp-query-', dir=out) as temp, text_open(input_vcf) as src, outputs[0].open('w') as dst:
            temp = Path(temp)
            def process(records):
                if not records:
                    return
                targets = set()
                for fields in records:
                    ref, chrom, pos = fields[3], chrom_name(fields[0]), int(fields[1])
                    if pos < 1:
                        raise ValueError('Invalid VCF coordinate')
                    for alt in fields[4].split(','):
                        if chrom in contigs and ref in 'ACGT' and len(ref) == 1 and alt in 'ACGT' and len(alt) == 1 and alt != ref:
                            targets.add((chrom, pos))
                matches = collections.defaultdict(list)
                if targets:
                    bed = temp / 'regions.bed'
                    bed.write_text(''.join(f'{c}\t{p-1}\t{p}\n' for c, p in sorted(targets)))
                    with (temp / 'matches.tsv').open('w') as result:
                        checked_query([tabix, '-R', str(bed), database], stdout=result)
                    with (temp / 'matches.tsv').open() as result:
                        for line in result:
                            fields_db = line.rstrip('\n').split('\t')
                            if len(fields_db) != len(header):
                                raise ValueError('Malformed dbNSFP query row')
                            if (fields_db[0], int(fields_db[1])) not in targets:
                                raise ValueError('Out-of-region dbNSFP response')
                            matches[key_for(*fields_db[:4])].append(line.rstrip('\n'))
                for fields in records:
                    keys = [key_for(fields[0], fields[1], fields[3], alt) for alt in fields[4].split(',')]
                    statuses, afs, sizes = [], [], []
                    for alt, key in zip(fields[4].split(','), keys):
                        eligible = (len(fields[3]) == 1 and fields[3] in 'ACGT' and (chrom_name(fields[0]), int(fields[1])) in targets and len(alt) == 1 and alt in 'ACGT' and alt != fields[3])
                        rows = matches.get(key, []) if eligible else []
                        state = 'matched' if rows else ('absent_from_dbnsfp' if eligible else 'not_supported')
                        freq = joint_frequency([dict(zip(header, r.split('\t'))) for r in rows])
                        if not eligible:
                            freq['reason'] = 'variant_or_contig_outside_dbnsfp_scope'
                        payload = zlib.compress(json.dumps(rows, ensure_ascii=False).encode())
                        try:
                            con.execute('INSERT INTO alleles VALUES (?,?,?,?)', (key, state, json.dumps(freq), payload))
                        except sqlite3.IntegrityError:
                            raise ValueError('Duplicate normalized input allele: ' + key) from None
                        statuses.append(state); afs.append(str(freq['af']) if freq['af'] is not None else '.'); sizes.append(str(len(rows)))
                        counts[state] += 1; counts['matched_rows'] += len(rows); counts['frequency_' + freq['status']] += 1
                    info = [] if fields[7] == '.' else fields[7].split(';')
                    if any(item.startswith(PREFIX) for item in info):
                        raise ValueError('Input already contains GF_DBNSFP annotations')
                    info += [PREFIX + 'STATUS=' + ','.join(statuses), PREFIX + 'AF=' + ','.join(afs), PREFIX + 'ROWS=' + ','.join(sizes)]
                    fields[7] = ';'.join(info)
                    dst.write('\t'.join(fields) + '\n'); counts['input_records'] += 1
                con.commit()
            saw_header = False; batch = []
            for line in src:
                if line.startswith('##'):
                    if line.startswith('##INFO=<ID=' + PREFIX) or line.startswith('##genomeflow_dbnsfp='):
                        raise ValueError('Input already has dbNSFP adapter metadata')
                    dst.write(line); continue
                if line.startswith('#CHROM'):
                    if saw_header:
                        raise ValueError('Duplicate VCF header')
                    saw_header = True
                    dst.write(f'##genomeflow_dbnsfp=<Version={version},Build={build},Evidence=dbnsfp.sqlite>\n')
                    for name, kind, desc in [('STATUS', 'String', 'Exact allele match state; absence is only from dbNSFP'), ('AF', 'Float', 'gnomAD4.1 joint AF with consistent AC/AN; missing or conflicting values remain missing'), ('ROWS', 'Integer', 'Number of exact matching dbNSFP consequence rows retained in evidence')]:
                        dst.write(f'##INFO=<ID={PREFIX}{name},Number=A,Type={kind},Description="{desc}">\n')
                    dst.write(line); ncols = len(line.rstrip('\n').split('\t')); continue
                if not line.strip():
                    continue
                if not saw_header:
                    raise ValueError('VCF header missing')
                fields = line.rstrip('\n').split('\t')
                if len(fields) != ncols or ncols < 8:
                    raise ValueError('Malformed VCF record')
                batch.append(fields)
                if len(batch) >= batch_size:
                    process(batch); batch = []
            if not saw_header:
                raise ValueError('VCF header missing')
            process(batch)
        con.commit()
        write_json(outputs[2], dict(metadata, columns_count=len(header), counts=dict(counts), status='completed'))
    except BaseException:
        con.close()
        for p in outputs:
            p.unlink(missing_ok=True)
        raise
    finally:
        con.close()
    return dict(counts)
