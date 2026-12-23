"""Read a large remote file as one stream, picking up where it left off when the server drops the connection."""

import re
import time
import urllib.request


class ResumingReader:
    """File-like object for tarfile's stream mode.

    A dropped connection looks like a normal end of file to urllib, so the only safe end is the size the server
    announced. Every reconnect checks that size, the start offset and the file's version tag, so parts of two
    different files can never be joined.
    """

    def __init__(self, url, attempts=8, wait=5.0, timeout=60):
        self.url, self.attempts, self.wait, self.timeout = url, attempts, wait, timeout
        self.offset, self.size, self.version, self.reconnects = 0, None, None, 0
        self._response = None

    def _connect(self):
        request = urllib.request.Request(self.url, headers={"Range": f"bytes={self.offset}-"})
        response = urllib.request.urlopen(request, timeout=self.timeout)
        found = re.fullmatch(r"bytes (\d+)-\d+/(\d+)", response.headers.get("Content-Range", ""))
        if response.status != 206 or not found or int(found[1]) != self.offset:
            response.close()
            raise RuntimeError("server did not resume at the requested position")
        size, version = int(found[2]), response.headers.get("ETag") or response.headers.get("Last-Modified")
        if self.size is None:
            self.size, self.version = size, version
        elif (size, version) != (self.size, self.version):
            response.close()
            raise RuntimeError("the remote file changed during the download")
        self._response = response

    def read(self, n):
        failures = 0
        while self.size is None or self.offset < self.size:
            try:
                if self._response is None:
                    self._connect()
                block = self._response.read(n)
            except OSError:  # includes URLError, timeouts and connection resets
                block = b""
            if block:
                self.offset += len(block)
                return block
            self.close()
            failures += 1
            self.reconnects += 1
            if failures >= self.attempts:
                raise OSError(f"gave up after {failures} failed attempts at byte {self.offset}")
            time.sleep(self.wait * failures)
        return b""

    def close(self):
        if self._response is not None:
            self._response.close()
            self._response = None
