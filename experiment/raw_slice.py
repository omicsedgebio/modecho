"""Take the first reads of a raw file in the middle of the archive, without downloading all 22 GB of it.

    python -m experiment.raw_slice OUT.pod5 [--gigabytes 1.0] [--read-ids IDS.txt]

Raw signal hardly compresses, so gzip stores it almost as it is and decoding can start at any stored block. A POD5 file
keeps its signal first and its list of reads last. We fetch the front of the signal and the end of the file, leave the
middle empty, and copy the reads whose signal lies entirely in the front into a normal, small POD5 file.
"""

import argparse
import os
import tarfile
import tempfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from experiment.download import ResumingReader
from experiment.samples import URL

HEADER_AT = 17_228_376_284  # where the entry of the first raw file starts in the archive
NAME = "curlcake_mod_pool1/pod5/PAW60109_cfd439ee_21ec890c_8.pod5"
TAIL = 90_000_000  # generous: the read list takes about 57 MB
DRIFT = 8_000_000  # gzip adds or saves a little, so the end is not exactly where the sizes say
MARGIN = 400_000


def fetch(start, length, connections=8):
    """Bytes start to start + length of the archive."""
    source = ResumingReader(URL, connections=connections, chunk=8 << 20, start=start)
    out = bytearray()
    try:
        while len(out) < length:
            out += source.read(min(1 << 22, length - len(out)))
    finally:
        source.close()
    return bytes(out)


def inflate_from_middle(data, limit=1_000_000):
    """Decode gzip data that was cut from the middle of a stream, starting at the first usable stored block."""
    for p in range(min(limit, len(data) - 5)):
        stored = data[p] == 0 and data[p + 1] ^ data[p + 3] == 255 and data[p + 2] ^ data[p + 4] == 255
        if not stored or (data[p + 1] | data[p + 2] << 8) < 1000:
            continue
        try:
            zlib.decompressobj(-15).decompress(data[p : p + 3_000_000])  # a quick trial before the whole
            return zlib.decompressobj(-15).decompress(data[p:])
        except zlib.error:
            continue
    raise ValueError("no place to start decoding")


def tar_entry(raw, name):
    at = raw.find(name.encode() + b"\0")
    if at < 0:
        raise ValueError(f"{name} not found where expected")
    return at, tarfile.TarInfo.frombuf(raw[at : at + 512], "utf-8", "surrogateescape")


def find_end(raw):
    """Position in raw just after the POD5 end mark that is followed by the next entry of the archive."""
    mark = b"\x8bPOD\r\n\x1a\n"
    at = raw.find(mark)
    while at >= 0:
        end = at + len(mark)
        following = raw[end : end + 1100].lstrip(b"\0")
        if following.startswith(b"curlcake_mod_pool1/"):
            return end
        at = raw.find(mark, at + 1)
    raise ValueError("end of the raw file not found")


def build(front_bytes, workdir):
    """A file of the right size, empty except for the front of the signal and the read list, and that front's length."""
    with ThreadPoolExecutor(2) as pool:
        front_job = pool.submit(fetch, HEADER_AT - MARGIN, front_bytes + 2 * MARGIN, 6)
        first = inflate_from_middle(fetch(HEADER_AT - MARGIN, 2 * MARGIN, 1))
        _, entry = tar_entry(first, NAME)
        tail = inflate_from_middle(fetch(HEADER_AT + entry.size + DRIFT - TAIL, TAIL, 4))
        front = inflate_from_middle(front_job.result())
    front = front[tar_entry(front, NAME)[0] + 512 :]
    tail = tail[: find_end(tail)]
    path = Path(workdir) / "partial.pod5"
    with open(path, "wb") as fh:
        os.truncate(fh.fileno(), entry.size)  # the middle stays empty and takes no disk space
        fh.write(front)
        fh.seek(entry.size - len(tail))
        fh.write(tail)
    return path, len(front)


def complete_rows(path, front_length):
    """How many signal rows, counted from the start, lie entirely in the part we fetched."""
    import pod5
    import pyarrow as pa

    with pod5.Reader(path) as reader:
        where = reader.inner_file_reader.get_file_signal_table_location()
    whole = pa.memory_map(str(path)).read_buffer()
    table = pa.ipc.open_file(whole.slice(where.offset, where.length))
    rows = 0
    for i in range(table.num_record_batches):
        try:
            batch = table.get_batch(i)
        except (pa.ArrowInvalid, OSError):  # the empty middle has begun
            break
        buffers = [b for column in batch.columns for b in column.buffers() if b is not None]
        if max(b.address + b.size for b in buffers) - whole.address > front_length:
            break
        rows += batch.num_rows
    return rows


def copy_reads(partial, front_length, out, wanted=None):
    """Copy every read whose signal lies in the front, or only the wanted ones. Returns the number copied."""
    import pod5

    rows, copied = complete_rows(partial, front_length), 0
    with pod5.Reader(partial) as reader, pod5.Writer(out) as writer:
        for batch in reader.read_batches():
            last_row = [max(r.as_py()) for r in batch.columns.signal]
            if min(last_row) >= rows:
                break
            for record, last in zip(batch.reads(), last_row, strict=True):
                if last < rows and (wanted is None or str(record.read_id) in wanted):
                    writer.add_read(record.to_read())
                    copied += 1
    return copied


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--gigabytes", type=float, default=1.0)
    p.add_argument("--read-ids")
    args = p.parse_args(argv)
    wanted = set(Path(args.read_ids).read_text().split()) if args.read_ids else None
    with tempfile.TemporaryDirectory(dir=Path(args.out).parent) as workdir:
        partial, length = build(int(args.gigabytes * 1e9), workdir)
        print(copy_reads(partial, length, args.out, wanted), "reads")


if __name__ == "__main__":
    main()
