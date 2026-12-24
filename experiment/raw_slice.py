"""Take chosen reads out of 22 GB raw files in the middle of the archive, one small piece at a time.

Raw signal hardly compresses, so gzip stores it almost as it is and decoding can start at any stored block. A POD5 file
keeps its signal first and its list of reads last. We fetch the two ends once, which say where every batch of signal
sits, then any run of batches, put them at their true place in an otherwise empty file, and copy the reads out with
the official library.
"""

import os
import struct
import tarfile
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from experiment.download import ResumingReader
from experiment.samples import URL


@dataclass(frozen=True)
class RawFile:
    name: str
    header_at: int  # where its entry starts in the archive
    size: int


RAW_FILES = (
    RawFile("curlcake_mod_pool1/pod5/PAW60109_cfd439ee_21ec890c_8.pod5", 17_228_376_284, 22_257_743_784),
    RawFile("curlcake_mod_pool1/pod5/PAW60109_cfd439ee_21ec890c_7.pod5", 39_488_668_887, 21_774_058_360),
)
HEAD = 4096
TAIL = 90_000_000  # generous: the read list takes about 57 MB
DRIFT = 2_548_307 / 22_257_743_784  # gzip adds a little per byte; measured over the whole first file
MARGIN = 3_000_000
BATCH_START = bytes.fromhex("fffffffff80000001400000000000000")  # how every batch of signal begins in these files
PIECE = 280  # batches, about 1 GB
SPARE = 3  # extra batches at the end of a piece, for reads that run on into the next one


def fetch(start, length, connections=8):
    """Bytes start to start + length of the archive."""
    source = ResumingReader(URL, connections=connections, chunk=8 << 20, start=start)
    out = bytearray()
    try:
        while len(out) < length:
            if not (block := source.read(min(1 << 22, length - len(out)))):
                raise OSError("the archive ended early")
            out += block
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
        if raw[end : end + 1100].lstrip(b"\0").startswith(b"curlcake_mod_pool1/"):
            return end
        at = raw.find(mark, at + 1)
    raise ValueError("end of the raw file not found")


def archive_position(raw_file, offset):
    return raw_file.header_at + 512 + int(offset * (1 + DRIFT))


def fetch_head(raw_file):
    """The first bytes of a raw file, which describe its signal table."""
    raw = inflate_from_middle(fetch(raw_file.header_at - MARGIN, 2 * MARGIN, 2))
    at, entry = tar_entry(raw, raw_file.name)
    if entry.size != raw_file.size:
        raise ValueError("the raw file does not have the expected size")
    return raw[at + 512 : at + 512 + HEAD]


def fetch_tail(raw_file):
    """The end of a raw file, which holds the list of its reads."""
    raw = inflate_from_middle(fetch(archive_position(raw_file, raw_file.size) - TAIL, TAIL + MARGIN))
    return raw[: find_end(raw)]


def fetch_ends(raw_file, path):
    """Save the first and last bytes of a raw file, one after the other."""
    partial = Path(f"{path}.part")
    partial.write_bytes(fetch_head(raw_file) + fetch_tail(raw_file))
    partial.rename(path)


def lay_out(path, size, ends, parts=()):
    """A raw file of the given size with its two ends and any (offset, bytes) parts in place.

    The rest is empty and takes no disk space.
    """
    head, tail = ends[:HEAD], ends[HEAD:]
    with open(path, "wb") as fh:
        os.truncate(fh.fileno(), size)
        for offset, data in [(0, head), (size - len(tail), tail), *parts]:
            fh.seek(offset)
            fh.write(data)


def batch_starts(path):
    """Position in the file of every batch of signal, from the index at the end of the signal table."""
    import pod5

    with pod5.Reader(path) as reader:
        where = reader.inner_file_reader.get_file_signal_table_location()
        rows = reader.signal_batch_row_count
    with open(path, "rb") as fh:
        end = where.offset + where.length
        fh.seek(end - 10)
        length = struct.unpack("<i", fh.read(4))[0]
        fh.seek(end - 10 - length)
        footer = fh.read(length)
    # Arrow footer, a flatbuffer: its fourth field lists the batches as (offset, header length, padding, body length)
    root = struct.unpack_from("<I", footer, 0)[0]
    vtable = root - struct.unpack_from("<i", footer, root)[0]
    field = root + struct.unpack_from("<H", footer, vtable + 4 + 2 * 3)[0]
    listing = field + struct.unpack_from("<I", footer, field)[0]
    count = struct.unpack_from("<I", footer, listing)[0]
    starts = [struct.unpack_from("<q", footer, listing + 4 + 24 * i)[0] + where.offset for i in range(count)]
    return np.array([*starts, end]), rows


def read_rows(path):
    """(read ids, first signal row, last signal row) for every read in the file."""
    import pod5

    ids, first, last = [], [], []
    with pod5.Reader(path) as reader:
        for batch in reader.read_batches():
            signal = batch.columns.signal
            offsets, rows = signal.offsets.to_numpy(), signal.values.to_numpy()
            first.append(np.minimum.reduceat(rows, offsets[:-1] - offsets[0]))
            last.append(np.maximum.reduceat(rows, offsets[:-1] - offsets[0]))
        ids = [str(i) for i in reader.read_ids]
    return ids, np.concatenate(first).astype(int), np.concatenate(last).astype(int)


def align(raw, starts, expected):
    """How far to shift positions in raw to get positions in the file.

    The gaps between batches differ, so a run of batch beginnings with the right gaps fits in one place only.
    """
    found, at = set(), raw.find(BATCH_START)
    while at >= 0:
        found.add(at)
        at = raw.find(BATCH_START, at + 1)
    inside = [int(s) for s in starts if expected <= s < expected + len(raw)]
    for candidate in sorted(found)[:4]:
        for start in inside[:8]:
            shift = start - candidate
            due = [s - shift for s in inside if 0 <= s - shift < len(raw) - len(BATCH_START)]
            if len(due) >= 3 and all(d in found for d in due):
                return shift
    raise ValueError("this piece does not fit the index of the raw file")


def fetch_piece(raw_file, starts, first, last, path, ends):
    """Lay out batches first to last - 1 of a raw file, with its read list, as a file the official library can open."""
    begin, end = int(starts[first]), int(starts[last])
    where = archive_position(raw_file, begin) - MARGIN
    raw = inflate_from_middle(fetch(where, end - begin + 2 * MARGIN))
    shift = align(raw, starts[:-1], begin - 2 * MARGIN)
    signal = raw[begin - shift : end - shift]
    if begin - shift < 0 or len(signal) != end - begin:
        raise ValueError("this piece is incomplete")
    lay_out(path, raw_file.size, ends, [(begin, signal)])


def copy_reads(partial, out, wanted):
    """Copy the wanted reads into a normal small POD5 file. Returns how many were copied."""
    import pod5

    copied = 0
    with pod5.Reader(partial) as reader, pod5.Writer(out) as writer:
        for record in reader.reads(selection=wanted):
            writer.add_read(record.to_read())
            copied += 1
    return copied
