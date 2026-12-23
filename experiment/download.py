"""Read a large remote file as one stream, using several connections and resuming any that drop.

The archive server is slow per connection (about 1 MB/s), so the next few chunks are fetched side by side and handed
over in order. A dropped connection looks like a normal end of file to urllib, so a chunk only counts as finished when
every byte of it has arrived. Every request checks the file's size and version tag, so parts of two different files can
never be joined.
"""

import re
import threading
import urllib.request
from collections import deque
from concurrent.futures import ThreadPoolExecutor


class ResumingReader:
    """File-like object for tarfile's stream mode."""

    def __init__(self, url, attempts=8, wait=5.0, timeout=60, connections=8, chunk=32 << 20):
        self.url, self.attempts, self.wait, self.timeout = url, attempts, wait, timeout
        self.connections, self.chunk = connections, chunk
        self.offset, self.reconnects = 0, 0  # offset: bytes handed to the caller so far
        self.size = self.version = None
        self._lock, self._stop = threading.Lock(), threading.Event()
        self._pool = ThreadPoolExecutor(connections)
        self._ahead, self._next_start, self._current = deque(), 0, memoryview(b"")

    def _open(self, start, end):
        request = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{end - 1}"})
        response = urllib.request.urlopen(request, timeout=self.timeout)
        found = re.fullmatch(r"bytes (\d+)-\d+/(\d+)", response.headers.get("Content-Range", ""))
        if response.status != 206 or not found or int(found[1]) != start:
            response.close()
            raise RuntimeError("server did not resume at the requested position")
        size, version = int(found[2]), response.headers.get("ETag") or response.headers.get("Last-Modified")
        with self._lock:
            if self.size is None:
                self.size, self.version = size, version
            same = (size, version) == (self.size, self.version)
        if not same:
            response.close()
            raise RuntimeError("the remote file changed during the download")
        return response

    def _fetch(self, start, end):
        """All bytes from start to end, however many connections that takes. Fails after `attempts` with no progress."""
        data, failures = bytearray(), 0
        while len(data) < end - start:
            before = len(data)
            try:
                with self._open(start + len(data), end) as response:
                    while not self._stop.is_set() and (block := response.read(1 << 18)):
                        data += block
            except OSError:  # includes URLError, timeouts and connection resets
                pass
            if self._stop.is_set():
                raise OSError("download closed")
            if len(data) < end - start:
                with self._lock:
                    self.reconnects += 1
                failures = 1 if len(data) > before else failures + 1
                if failures >= self.attempts:
                    raise OSError(f"gave up after {failures} failed attempts at byte {start + len(data)}")
                self._stop.wait(self.wait * failures)
        if len(data) != end - start:
            raise OSError(f"server sent more than was asked for at byte {start}")
        return bytes(data)

    def read(self, n):
        if self.size is None:
            self._fetch(0, 1)  # learns the size and version before any chunk is planned
        if not self._current:
            while self._next_start < self.size and len(self._ahead) < self.connections:
                end = min(self._next_start + self.chunk, self.size)
                self._ahead.append(self._pool.submit(self._fetch, self._next_start, end))
                self._next_start = end
            if not self._ahead:
                return b""
            self._current = memoryview(self._ahead.popleft().result())
        block, self._current = bytes(self._current[:n]), self._current[n:]
        self.offset += len(block)
        return block

    def close(self):
        self._stop.set()
        self._pool.shutdown(wait=True, cancel_futures=True)
