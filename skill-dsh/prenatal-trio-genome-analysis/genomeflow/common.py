import gzip
import hashlib
import json
import os
from pathlib import Path


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.partial')
    temp.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n')
    os.replace(temp, path)


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def text_open(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def safe_id(value):
    import re
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value):
        raise ValueError(f'Invalid identifier: {value!r}')
    return value


def load_case(path):
    c = read_json(path)
    base = Path(path).resolve().parent
    if c.get('schema_version') != 1:
        raise ValueError('schema_version must be 1')
    safe_id(c['case_id'])
    if c.get('build') != 'GRCh38':
        raise ValueError('Only GRCh38 is supported; liftover is not automatic')
    if c.get('assay') not in ('WES', 'WGS'):
        raise ValueError('assay must be WES or WGS')
    samples = c['samples']
    ids = [safe_id(s['id']) for s in samples]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError('Sample IDs must be nonempty and unique')
    if not c.get('probands') or not set(c['probands']) <= set(ids):
        raise ValueError('probands must refer to samples')
    mode = c.get('family_mode')
    expected = {'singleton': 1, 'duo': 2, 'trio': 3, 'quad': 4}
    if mode not in (*expected, 'pedigree') or (mode in expected and len(ids) != expected[mode]):
        raise ValueError('family_mode and sample count disagree')
    for s in samples:
        if s.get('sex') not in ('XX', 'XY', 'unknown'):
            raise ValueError('sex must be XX, XY or unknown')
        parents = [s.get(k) for k in ('father', 'mother') if s.get(k)]
        if s['id'] in parents or len(parents) != len(set(parents)):
            raise ValueError('Invalid parent IDs')
        if not set(parents) <= set(ids):
            raise ValueError('Unsequenced parents must be null; external evidence is separate')
    graph = {s['id']: [s[k] for k in ('father', 'mother') if s.get(k)] for s in samples}
    def visit(sid, stack):
        if sid in stack:
            raise ValueError('Pedigree cycle')
        for parent in graph[sid]:
            visit(parent, stack | {sid})
    for sid in ids:
        visit(sid, set())
    def path_value(v):
        return str((base / v).resolve()) if v else v
    for key in ('vcf', 'reference', 'capture_bed', 'gene_bed', 'resources', 'output'):
        if c.get(key): c[key] = path_value(c[key])
    for s in samples:
        for key in ('bam', 'r1', 'r2', 'diploid_bed', 'haploid_bed'):
            if s.get(key): s[key] = path_value(s[key])
    for key in ('known_sites',):
        c[key] = [path_value(x) for x in c.get(key, [])]
    for module in ('roh', 'wes_cnv', 'wgs_sv'):
        for key, value in list(c.get(module, {}).items()):
            if key in ('af_file', 'genetic_map', 'intervals', 'ploidy_model', 'cnv_model', 'model_manifest', 'exclude') and value:
                c[module][key] = path_value(value)
    c['_config_path'] = str(Path(path).resolve())
    return c
