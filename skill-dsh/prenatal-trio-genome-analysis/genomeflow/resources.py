"""Fail closed on malformed indexes; full SHA256 is an explicit separate check."""
import gzip
import struct
from pathlib import Path
from .common import digest, read_json


def tbi_check(data_path, index_path):
    size = Path(data_path).stat().st_size
    raw = gzip.open(index_path, 'rb').read()
    if raw[:4] != b'TBI\x01':
        raise ValueError('Not a TBI index')
    offset = 4
    def take(fmt):
        nonlocal offset
        result = struct.unpack_from(fmt, raw, offset)
        offset += struct.calcsize(fmt)
        return result
    nref, _, _, _, _, _, _, nbytes = take('<8i')
    names = raw[offset:offset+nbytes].rstrip(b'\0').decode().split('\0')
    offset += nbytes
    if len(names) != nref:
        raise ValueError('TBI reference name count mismatch')
    maximum = 0
    for _ in range(nref):
        nbins, = take('<i')
        if nbins < 0: raise ValueError('Negative TBI bins')
        for _ in range(nbins):
            bin_id, nchunks = take('<Ii')
            if nchunks < 0: raise ValueError('Negative TBI chunks')
            for _ in range(nchunks):
                start, end = take('<QQ')
                if bin_id != 37450:  # pseudo-bin contains read counts, not offsets
                    maximum = max(maximum, start >> 16, end >> 16)
        nint, = take('<i')
        if nint < 0: raise ValueError('Negative TBI intervals')
        for _ in range(nint):
            value, = take('<Q')
            maximum = max(maximum, value >> 16)
    return {'data_bytes': size, 'maximum_offset': maximum, 'valid': maximum <= size, 'contigs': names}


def audit(manifest, full=False):
    root = Path(manifest).resolve().parent
    result = []
    for resource in read_json(manifest)['resources']:
        row = dict(resource)
        path = (root / resource['path']).resolve()
        row['path'] = str(path)
        issues = []
        if resource.get('enabled') is False:
            issues.append('disabled: ' + resource.get('reason', 'policy'))
        if not path.is_file():
            issues.append('missing file')
        else:
            stat = path.stat()
            row.update(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
            if resource.get('expected_bytes') is not None and stat.st_size != resource['expected_bytes']:
                issues.append('size changed')
            index = resource.get('index')
            if index:
                index = (root / index).resolve()
                row['index'] = str(index)
                if not index.is_file():
                    issues.append('missing index')
                elif str(index).endswith('.tbi'):
                    try:
                        row['index_check'] = tbi_check(path, index)
                        if not row['index_check']['valid']: issues.append('index beyond EOF')
                    except Exception as exc:
                        issues.append('invalid index: ' + str(exc))
            if full:
                row['observed_sha256'] = digest(path)
                if resource.get('sha256') and row['observed_sha256'] != resource['sha256']:
                    issues.append('checksum mismatch')
                # Decode every gzip block, including CRC checks.
                if str(path).endswith('.gz'):
                    try:
                        with gzip.open(path, 'rb') as handle:
                            while handle.read(4 * 1024 * 1024): pass
                    except Exception as exc:
                        issues.append('gzip integrity: ' + str(exc))
        row['issues'] = issues
        row['status'] = 'unavailable' if issues else ('checksum_verified' if full and resource.get('sha256') else 'structural_check_passed')
        result.append(row)
    return result
