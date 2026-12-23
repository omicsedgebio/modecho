import hashlib
import io
import re
import tarfile
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import numpy as np
import pytest

from experiment.download import ResumingReader
from experiment.extract import stream_bams


def serve(data, drop_after=None, versions=("v1",), dead_after=None):
    """Local server that hangs up after `drop_after` bytes per request while announcing the full length."""
    seen = []

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            start = int(re.search(r"bytes=(\d+)-", self.headers["Range"])[1])
            seen.append(start)
            if dead_after is not None and len(seen) > dead_after:
                self.send_error(503)
                return
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{len(data) - 1}/{len(data)}")
            self.send_header("Content-Length", str(len(data) - start))
            self.send_header("ETag", versions[min(len(seen), len(versions)) - 1])
            self.end_headers()
            self.wfile.write(data[start : start + drop_after] if drop_after else data[start:])

        def log_message(self, *args):
            pass

    server = HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, f"http://127.0.0.1:{server.server_port}/x", seen


@pytest.fixture
def bam_archive():
    payload = np.random.default_rng(1).bytes(300_000)  # random bytes do not compress, so drops land inside the file
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        info = tarfile.TarInfo("p/bam/pod5---bc_1_s.bam")
        info.size = len(payload)
        t.addfile(info, io.BytesIO(payload))
    return buf.getvalue(), payload


def test_dropped_connections_are_resumed_without_losing_bytes(bam_archive, tmp_path):
    data, payload = bam_archive
    server, url, seen = serve(data, drop_after=70_000)
    reader = ResumingReader(url, wait=0)
    [(barcode, path)] = list(stream_bams(reader, tmp_path, {1}))
    server.shutdown()
    assert barcode == 1
    assert hashlib.sha256(path.read_bytes()).digest() == hashlib.sha256(payload).digest()
    assert len(seen) >= 4 and seen == sorted(seen)


def test_gives_up_with_an_error_instead_of_returning_a_short_file(bam_archive, tmp_path):
    server, url, _ = serve(bam_archive[0], drop_after=70_000, dead_after=2)
    with pytest.raises((OSError, tarfile.ReadError)):
        list(stream_bams(ResumingReader(url, attempts=3, wait=0), tmp_path, {1}))
    server.shutdown()


def test_refuses_to_join_two_versions_of_the_file(bam_archive):
    server, url, _ = serve(bam_archive[0], drop_after=70_000, versions=("v1", "v2"))
    reader = ResumingReader(url, wait=0)
    with pytest.raises(RuntimeError, match="changed"):
        while reader.read(1 << 16):
            pass
    server.shutdown()
