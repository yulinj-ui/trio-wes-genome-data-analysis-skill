import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import urllib.error

spec = importlib.util.spec_from_file_location('replace_resource', Path(__file__).resolve().parents[1] / 'scripts/replace_resource.py')
downloader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(downloader)


class Response(io.BytesIO):
    def __init__(self, content, status=200, **headers):
        super().__init__(content)
        self.status = status
        self.headers = headers

    def geturl(self):
        return 'https://example.org/file'


class DownloadTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name) / 'db.gz.part'
        self.content = b'complete database'
        self.checksum = hashlib.sha256(self.content).hexdigest()

    def seed(self):
        self.path.write_bytes(self.content[:4])
        Path(str(self.path) + '.state.json').write_text(json.dumps({'algorithm': 'sha256', 'checksum': self.checksum}))

    def run_download(self):
        downloader.download('https://example.org/private?token=secret', self.path, self.checksum, 'sha256', attempts=2, delay=0)

    def test_range_resume(self):
        self.seed()
        response = Response(self.content[4:], 206, **{'Content-Range': f'bytes 4-{len(self.content)-1}/{len(self.content)}'})
        with patch.object(downloader.urllib.request, 'urlopen', return_value=response) as opening:
            self.run_download()
        self.assertEqual(opening.call_args.args[0].get_header('Range'), 'bytes=4-')
        self.assertEqual(self.path.read_bytes(), self.content)
        self.assertNotIn('secret', Path(str(self.path) + '.state.json').read_text())

    def test_ignored_range_restarts(self):
        self.seed()
        with patch.object(downloader.urllib.request, 'urlopen', return_value=Response(self.content)):
            self.run_download()
        self.assertEqual(self.path.read_bytes(), self.content)

    def test_wrong_range_does_not_append(self):
        self.seed()
        with patch.object(downloader.urllib.request, 'urlopen', return_value=Response(self.content, 206, **{'Content-Range': 'bytes 0-16/17'})):
            with self.assertRaisesRegex(ValueError, 'Invalid partial'):
                self.run_download()
        self.assertEqual(self.path.read_bytes(), self.content[:4])

    def test_short_body_retries_from_saved_bytes(self):
        responses = [Response(self.content[:4], **{'Content-Length': str(len(self.content))}),
                     Response(self.content[4:], 206, **{'Content-Range': f'bytes 4-{len(self.content)-1}/{len(self.content)}'})]
        with patch.object(downloader.urllib.request, 'urlopen', side_effect=responses):
            self.run_download()
        self.assertEqual(self.path.read_bytes(), self.content)

    def test_digest_mismatch_is_not_success(self):
        with patch.object(downloader.urllib.request, 'urlopen', return_value=Response(b'corrupt')):
            with self.assertRaisesRegex(ValueError, 'Checksum mismatch'):
                self.run_download()
        self.assertTrue(self.path.exists())

    def test_different_digest_cannot_reuse_partial(self):
        self.seed()
        with self.assertRaisesRegex(ValueError, 'another checksum'):
            downloader.download('https://example.org/file', self.path, '0' * 64, 'sha256')

    def test_complete_partial_416_still_verifies_digest(self):
        self.seed()
        self.path.write_bytes(self.content)
        error = urllib.error.HTTPError('private', 416, 'range', {'Content-Range': f'bytes */{len(self.content)}'}, None)
        with patch.object(downloader.urllib.request, 'urlopen', side_effect=error):
            self.run_download()

    def test_expired_link_preserves_partial(self):
        self.seed()
        error = urllib.error.HTTPError('private?token=secret', 403, 'expired', {}, None)
        with patch.object(downloader.urllib.request, 'urlopen', side_effect=error):
            with self.assertRaisesRegex(ValueError, 'HTTP 403') as caught:
                self.run_download()
        self.assertNotIn('secret', str(caught.exception))
        self.assertEqual(self.path.read_bytes(), self.content[:4])
