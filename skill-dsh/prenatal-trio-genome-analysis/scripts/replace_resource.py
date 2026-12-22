#!/usr/bin/env python3
"""Resumable download to a NEW path; publish only after digest and format checks."""
import argparse
import gzip
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.request
import fcntl

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genomeflow.common import write_json
from genomeflow.resources import tbi_check


def download(url, path, expected, algorithm, attempts=5, delay=5):
    """Keep partial bytes across interruptions, binding them to the expected digest.

    A renewed signed URL is allowed for the same digest. Servers ignoring Range
    cause a clean restart. Final digest validation is mandatory, including 416.
    URLs are never persisted in metadata or printed in errors.
    """
    path = Path(path)
    state = path.with_name(path.name + '.state.json')
    identity = {'algorithm': algorithm, 'checksum': expected.lower()}
    if state.exists():
        if json.loads(state.read_text()) != identity:
            raise ValueError('Partial file belongs to another checksum; use a new destination')
    elif path.exists():
        raise ValueError('Untracked partial file; use a new destination')
    else:
        write_json(state, identity)
    for attempt in range(attempts):
        offset = path.stat().st_size if path.exists() else 0
        headers = {'Accept-Encoding': 'identity'}
        if offset:
            headers['Range'] = f'bytes={offset}-'
        try:
            try:
                src = urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60)
            except urllib.error.HTTPError as exc:
                if exc.code == 416:
                    match = re.fullmatch(r'bytes \*/(\d+)', exc.headers.get('Content-Range', ''))
                    if match and int(match[1]) == offset:
                        break
                if exc.code not in (408, 429, 500, 502, 503, 504):
                    raise ValueError(f'Download rejected (HTTP {exc.code}); obtain a valid link') from None
                raise OSError(f'HTTP {exc.code}') from None
            with src:
                if url.startswith('https://') and not src.geturl().startswith('https://'):
                    raise ValueError('HTTPS redirect downgraded to an insecure connection')
                status = src.status
                expected_length = src.headers.get('Content-Length')
                if status == 206:
                    match = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', src.headers.get('Content-Range', ''))
                    if not match or int(match[1]) != offset or int(match[2]) != int(match[3]) - 1:
                        raise ValueError('Invalid partial response; partial file preserved')
                    expected_length = str(int(match[2]) - offset + 1)
                    mode = 'ab'
                elif status == 200:
                    mode = 'wb'  # Never append a full response to a partial file.
                else:
                    raise ValueError(f'Unexpected response (HTTP {status})')
                received = 0
                last_progress = time.monotonic()
                with path.open(mode) as dst:
                    while chunk := src.read(4 * 1024 * 1024):
                        dst.write(chunk)
                        received += len(chunk)
                        if time.monotonic() - last_progress >= 30:
                            dst.flush()
                            print(f'{path.name}: {dst.tell():,} bytes stored', flush=True)
                            last_progress = time.monotonic()
                if expected_length is not None and received != int(expected_length):
                    raise OSError('Response ended before Content-Length')
            break
        except (OSError, http.client.HTTPException):
            if attempt + 1 == attempts:
                raise ValueError('Transfer interrupted; partial file preserved for retry') from None
            print(f'Transfer interrupted; retry {attempt + 1}/{attempts - 1}', flush=True)
            time.sleep(min(delay * (2 ** attempt), 30))
    h = hashlib.new(algorithm)
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            h.update(chunk)
    if h.hexdigest().lower() != expected.lower():
        raise ValueError('Checksum mismatch; file preserved but NOT published. Use a new destination to restart')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--url')
    source.add_argument('--url-env', help='Environment variable holding a private download URL')
    index_source = p.add_mutually_exclusive_group(required=True)
    index_source.add_argument('--index-url')
    index_source.add_argument('--index-url-env')
    p.add_argument('--checksum', required=True)
    p.add_argument('--algorithm', choices=['sha256', 'md5'], default='sha256')
    p.add_argument('--index-checksum', required=True)
    p.add_argument('--destination', required=True)
    a = p.parse_args()
    url = a.url or os.environ.get(a.url_env, '')
    index_url = a.index_url or os.environ.get(a.index_url_env, '')
    if not url.startswith('https://') or not index_url.startswith('https://'):
        raise ValueError('HTTPS source URLs required')
    length = hashlib.new(a.algorithm).digest_size * 2
    for checksum in (a.checksum, a.index_checksum):
        if not re.fullmatch('[0-9a-fA-F]{' + str(length) + '}', checksum):
            raise ValueError('Invalid checksum format')
    dest = Path(a.destination).resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Persistent lock file: removing it would allow concurrent locks on different inodes.
    with Path(str(dest) + '.download.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('Another download is active for this destination') from None
        index_dest = Path(str(dest) + '.tbi')
        if dest.exists() or index_dest.exists():
            raise ValueError('Refusing to replace existing files; use a new version directory')
        data = Path(str(dest) + '.part')
        index = Path(str(dest) + '.tbi.part')
        for source_url, path, expected in ((url, data, a.checksum), (index_url, index, a.index_checksum)):
            download(source_url, path, expected, a.algorithm)
        check = tbi_check(data, index)
        if not check['valid']:
            raise ValueError('Index exceeds data; resource not published')
        print('Verifying every gzip block; this may take time', flush=True)
        with gzip.open(data, 'rb') as src:
            while src.read(4 * 1024 * 1024):
                pass
        os.replace(index, index_dest)
        os.replace(data, dest)
        write_json(str(dest) + '.verified.json', {
            'algorithm': a.algorithm, 'checksum': a.checksum.lower(),
            'index_checksum': a.index_checksum.lower(), 'index_check': check,
            'status': 'verified_download',
            'manifest_enablement': 'requires explicit path/version update and query validation',
        })
        print('Download verified; manifest remains unchanged', flush=True)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, EOFError) as exc:
        # Do not print exception strings from network libraries (may include signed URLs).
        message = str(exc) if isinstance(exc, ValueError) else type(exc).__name__
        sys.exit('Download not published/activated: ' + message)
