"""Allele-aware candidate extraction. This module does not assign ACMG codes."""
import collections
from contextlib import closing, nullcontext
import csv
import json
import math
import re
from pathlib import Path
from .common import text_open, write_json
from .dbnsfp import Evidence

PAR = [(10001, 2781479), (155701383, 156030895)]


def number(v):
    try:
        value = float(v)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def frequency(value, state='observed'):
    if state in ('unavailable', 'query_failed'):
        return {'status': state, 'af': None}
    n = number(value)
    if n == -1:
        return {'status': 'absent_from_dataset', 'af': None}
    if n is None or n < 0 or n > 1:
        return {'status': 'unavailable', 'af': None}
    return {'status': 'observed', 'af': n}


def read_vcf(path):
    samples = None
    with text_open(path) as f:
        for line in f:
            if line.startswith('##'): continue
            if line.startswith('#CHROM'):
                samples = line.rstrip().split('\t')[9:]
                if len(samples) != len(set(samples)): raise ValueError('Duplicate VCF samples')
                continue
            if line.startswith('#') or not line.strip(): continue
            if samples is None: raise ValueError('VCF header missing')
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 8 or (samples and len(fields) != len(samples)+9):
                raise ValueError('Malformed VCF record')
            info = dict((item.split('=', 1) if '=' in item else (item, True)) for item in fields[7].split(';') if item != '.')
            fmt = fields[8].split(':') if len(fields) > 8 else []
            calls = {s: dict(zip(fmt, v.split(':'))) for s, v in zip(samples, fields[9:])}
            yield {'chrom': fields[0], 'pos': int(fields[1]), 'ref': fields[3], 'alts': fields[4].split(','), 'filter': fields[6], 'info': info, 'calls': calls}
        if samples is None: raise ValueError('VCF header missing')


def genotype(call):
    try:
        return [int(a) if a != '.' else None for a in re.split(r'[/|]', call.get('GT', '.'))]
    except ValueError:
        raise ValueError('Invalid GT')


def quality(call, idx, settings, carrier=True):
    reasons = []
    dp, gq = number(call.get('DP')), number(call.get('GQ'))
    if dp is None or dp < settings['min_dp']: reasons.append('low_or_missing_DP')
    if gq is None or gq < settings['min_gq']: reasons.append('low_or_missing_GQ')
    gt = genotype(call)
    if None in gt: reasons.append('missing_GT')
    if call.get('FT', '.') not in ('.', 'PASS'): reasons.append('genotype_filter')
    ad = [number(v) for v in call.get('AD', '').split(',')]
    if not ad or any(v is None or v < 0 for v in ad) or len(ad) <= idx:
        reasons.append('missing_AD')
        ab = None
    else:
        total = sum(ad)
        ab = ad[idx]/total if total else None
        if carrier and len(set(gt)) > 1 and (ab is None or not settings['het_ab_min'] <= ab <= settings['het_ab_max']):
            reasons.append('allele_balance_review')
        if not carrier and ad[idx] > settings['parent_max_alt_reads']:
            reasons.append('parent_alt_reads_review')
    return reasons, ab


def ann_records(value, alt):
    result = []
    for entry in str(value or '').split(','):
        f = entry.split('|')
        if len(f) >= 11 and f[0] == alt:
            result.append(dict(allele=f[0], effect=f[1], impact=f[2], gene=f[3], gene_id=f[4], transcript=f[6], biotype=f[7], hgvs_c=f[9], hgvs_p=f[10]))
    return result


def extract(case, path, out, dbnsfp_evidence=None):
    with closing(Evidence(dbnsfp_evidence)) if dbnsfp_evidence else nullcontext(None) as evidence:
        return _extract(case, path, out, evidence)


def _extract(case, path, out, evidence):
    settings = {'min_dp': 10, 'min_gq': 20, 'het_ab_min': .2, 'het_ab_max': .8, 'parent_max_alt_reads': 2, 'max_af': .01}
    settings.update(case.get('filtering', {}))
    samples = {s['id']: s for s in case['samples']}
    fconf = case.get('frequency', {})
    field = fconf.get('field', 'gnomad_popmax_af')
    source_state = fconf.get('status', 'unavailable')
    cardinality = fconf.get('number', '1')
    if not case.get('vcf') and field=='AF':
        source_state='unavailable'  # GATK cohort AF is never population-frequency evidence
    # Check header even for zero-record VCFs.
    with text_open(path) as header_stream:
        header_samples=None
        for line in header_stream:
            if line.startswith('#CHROM'):
                header_samples=line.rstrip().split('\t')[9:];break
        if header_samples is None or set(header_samples)!=set(samples) or len(header_samples)!=len(set(header_samples)):
            raise ValueError('VCF header samples differ from case manifest')
    use_db_frequency = bool(evidence) and (fconf.get('source') == 'dbnsfp' or not fconf.get('field'))
    if fconf.get('source') == 'dbnsfp' and not evidence:
        raise ValueError('dbNSFP frequency requested without completed evidence')
    all_rows = []
    counts = collections.Counter()
    seen = set()
    for r in read_vcf(path):
        if set(r['calls']) != set(samples):
            raise ValueError('VCF sample IDs differ from case manifest')
        counts['input_records'] += 1
        for idx, alt in enumerate(r['alts'], 1):
            if alt in ('*', '<NON_REF>', '.'): continue
            if alt.startswith('<') or '[' in alt or ']' in alt:
                counts['structural_records_routed_separately'] += 1
                continue
            identity = f"{case['build']}:{r['chrom']}:{r['pos']}:{r['ref']}:{alt}"
            if identity in seen: raise ValueError('Duplicate normalized allele: '+identity)
            seen.add(identity)
            fv = r['info'].get(field)
            if cardinality == 'A' and fv is not None:
                parts = str(fv).split(',')
                if len(parts) != len(r['alts']): raise ValueError('Frequency Number=A length mismatch')
                fv = parts[idx-1]
            elif len(r['alts']) > 1 and fv is not None:
                fv = None  # a scalar on a multiallelic record cannot be assigned to an allele
            freq = frequency(fv, source_state)
            freq.update(database=fconf.get('database'), version=fconf.get('version'))
            db_entry = evidence.get(r['chrom'], r['pos'], r['ref'], alt) if evidence else None
            if use_db_frequency:
                freq = dict(db_entry['frequency'])
            db_genes = {g for row in (db_entry or {}).get('rows', []) for g in row.get('genename', '').split(';') if g not in ('', '.')}
            annotations = ann_records(r['info'].get('ANN'), alt)
            if freq['af'] is not None and freq['af'] > settings['max_af']:
                counts['frequency_filtered_alleles'] += 1
                continue
            phenotype_genes=set(case.get('phenotype_genes',[]))
            splice_scores=[]
            for entry in str(r['info'].get('SpliceAI','')).split(','):
                parts=entry.split('|')
                if len(parts)>=6 and parts[0]==alt:splice_scores += [number(v) for v in parts[2:6]]
            splice_high=any(v is not None and v>=.2 for v in splice_scores)
            clnsig=str(r['info'].get('CLNSIG','')).lower()
            known_candidate='pathogenic' in clnsig  # includes conflicts for review, never for direct classification
            relevant=any(a['impact'] in ('HIGH','MODERATE') or a['gene'] in phenotype_genes for a in annotations) or splice_high or known_candidate or bool(db_entry and db_entry['status']=='matched')
            if not annotations:
                counts['unannotated_alleles'] += 1
                if not case.get('allow_unannotated_review',False) and not (db_entry and db_entry['status']=='matched'):continue
            elif not relevant:
                counts['consequence_filtered_alleles'] += 1
                continue
            for proband in case['probands']:
                call = r['calls'][proband]
                gt = genotype(call)
                if idx not in gt: continue
                warnings, ab = quality(call, idx, settings)
                allele_filters=str(r['info'].get('GF_FILTER','')).split(',')
                applied_filter=allele_filters[idx-1] if len(allele_filters)==len(r['alts']) else None
                if r['filter'] not in ('PASS','.') or (r['filter']=='.' and applied_filter is None): warnings.append('site_filter_' + r['filter'])
                if applied_filter and applied_filter!='PASS': warnings.append('allele_filter_'+applied_filter)
                if not annotations: warnings.append('annotation_unavailable')
                elif db_entry and db_entry['status']=='matched' and not any(a['impact'] in ('HIGH','MODERATE') for a in annotations):warnings.append('dbnsfp_consequence_requires_transcript_review')
                if freq['status'] != 'observed': warnings.append('frequency_' + freq['status'])
                if freq['af'] is not None and freq['af'] > settings['max_af']:
                    disposition = 'frequency_filtered'
                else:
                    disposition = 'review' if warnings else 'candidate'
                sex = samples[proband]['sex']; chrom = r['chrom'].removeprefix('chr')
                is_par = chrom == 'X' and any(a <= r['pos'] <= b for a,b in PAR)
                models = []
                if chrom == 'X' and not is_par and sex == 'XY':
                    if len(gt) == 1: models.append('XL_hemizygous_candidate')
                    else: warnings.append('sex_ploidy_review'); disposition = 'review'
                elif chrom in ('X', 'Y') and sex == 'unknown':
                    warnings.append('sex_unknown'); disposition = 'review'
                elif chrom == 'Y':
                    warnings.append('Y_specialist_review'); disposition = 'review'
                elif len(gt) == 2:
                    models.append('homozygous_candidate' if gt[0] == gt[1] else 'heterozygous_candidate')
                else:
                    warnings.append('unexpected_ploidy'); disposition = 'review'
                origins = []; parent_status = {}
                for role in ('father', 'mother'):
                    pid = samples[proband].get(role)
                    if not pid: continue
                    pg = genotype(r['calls'][pid]); carrier = idx in pg
                    pq, _ = quality(r['calls'][pid], idx, settings, carrier)
                    parent_status[role] = {'sample_id':pid,'GT':r['calls'][pid].get('GT'), 'quality_flags':pq,'carrier':carrier}
                    if carrier and not pq: origins.append(role)
                if len(parent_status)==2 and not any(v['quality_flags'] for v in parent_status.values()):
                    if not origins:
                        models.append('putative_de_novo' if case.get('qc',{}).get('parentage_verified') is True else 'Mendelian_inconsistency_parentage_unverified')
                row = {'variant_id':identity,'proband':proband,'chrom':r['chrom'],'pos':r['pos'],'ref':r['ref'],'alt':alt,
                       'GT':call.get('GT'),'PS':call.get('PS'),'allele_index':idx,'DP':call.get('DP'),'GQ':call.get('GQ'),'AD':call.get('AD'),'AB':ab,
                       'frequency':freq,'annotations':annotations,'genes':sorted({a['gene'] for a in annotations if a['gene']} | db_genes),
                       'dbnsfp':db_entry,
                       'parent_calls':parent_status,'origins':origins,'models':models,'quality_flags':sorted(set(warnings)),
                       'disposition':disposition,'classification':None,'evidence_status':'pending_review'}
                all_rows.append(row)
    # Same-gene pairs: no automatic ACMG codes; require interpretable per-allele genotypes.
    grouped = collections.defaultdict(list)
    for row in all_rows:
        if len(set(genotype({'GT':row['GT']}))) == 2 and row['disposition'] != 'frequency_filtered':
            for gene in row['genes']: grouped[(row['proband'],gene)].append(row)
    pairs=[]
    for (proband,gene), rows in grouped.items():
        for i,a in enumerate(rows):
            for b in rows[i+1:]:
                if a['variant_id'] == b['variant_id']: continue
                phase='unknown'
                phase_quality=all(not any(q not in ('frequency_unavailable','frequency_absent_from_dataset','annotation_unavailable') for q in r['quality_flags']) for r in (a,b))
                if phase_quality and a['chrom']==b['chrom'] and a['pos']==b['pos'] and a['GT']==b['GT']:
                    phase='trans_multiallelic_genotype'
                elif (phase_quality and case.get('qc',{}).get('parentage_verified') is True and len(a['parent_calls'])==len(b['parent_calls'])==2
                      and all(not p['quality_flags'] for r in (a,b) for p in r['parent_calls'].values())
                      and len(a['origins'])==len(b['origins'])==1):
                    phase='trans_by_parental_origin' if a['origins']!=b['origins'] else 'cis_by_parental_origin'
                elif phase_quality and a['PS'] and a['PS']==b['PS'] and a['chrom']==b['chrom'] and '|' in a['GT'] and '|' in b['GT']:
                    phase='cis_read_phase' if genotype({'GT':a['GT']}).index(a['allele_index'])==genotype({'GT':b['GT']}).index(b['allele_index']) else 'trans_read_phase'
                pairs.append({'proband':proband,'gene':gene,'variants':[a['variant_id'],b['variant_id']],'phase':phase,'assessment':'candidate_pair_only'})
    # Flag nearby variants sharing a phase set; genotype phase string alone is insufficient.
    for rows in grouped.values():
        ordered=sorted(rows,key=lambda x:(x['chrom'],x['pos']))
        for a,b in zip(ordered,ordered[1:]):
            if a['chrom']==b['chrom'] and 0 < b['pos']-a['pos'] <= 2:
                a['quality_flags'].append('nearby_variant_haplotype_review'); b['quality_flags'].append('nearby_variant_haplotype_review')
    summary={'counts':dict(counts),'variants':all_rows,'compound_pairs':pairs,'classification_status':'not_assessed',
             'filtering_policy':settings,'limitations':['Technical candidate extraction does not assign pathogenicity.','MNV effects require joint haplotype annotation.','Unknown frequency is not AF=0 or PM2.']}
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    write_json(out/'candidates.json',summary)
    with open(out/'candidates.tsv','w') as f:
        cols=['variant_id','proband','genes','GT','DP','GQ','AD','disposition','models','quality_flags','classification']
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t');w.writeheader()
        for row in all_rows:
            w.writerow({k:json.dumps(row[k],ensure_ascii=False) if isinstance(row[k],(dict,list)) else row[k] for k in cols})
    return summary
