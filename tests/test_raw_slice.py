import gzip
import io
import json
import stat
import sys
import tarfile
from collections import Counter
from dataclasses import fields
from datetime import UTC, datetime
from uuid import UUID

import numpy as np
import pysam
import pytest

from experiment import m6a_calls, raw_slice
from experiment.m6a_trial import LEVEL, summarise
from experiment.samples import TEST, TRAIN
from tests.test_cli import write_bam

NAME = "curlcake_mod_pool1/pod5/this.pod5"
READS = 2000


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """A real raw file of about 50 MB in the middle of a packed archive, like the public one but small."""
    pod5 = pytest.importorskip("pod5")
    moment = datetime(2026, 1, 1, tzinfo=UTC)
    values = {"datetime": moment, "dict": {}, "int": 4000, "str": "x"}
    kinds = {"acquisition_start_time": "datetime", "protocol_start_time": "datetime", "context_tags": "dict"}
    kinds |= {"tracking_id": "dict", "adc_max": "int", "adc_min": "int", "sample_rate": "int"}
    run = pod5.RunInfo(**{f.name: values[kinds.get(f.name, "str")] for f in fields(pod5.RunInfo)})
    end = pod5.EndReason.from_reason_with_default_forced(pod5.EndReasonEnum.SIGNAL_POSITIVE)
    rng = np.random.default_rng(2)
    path = tmp_path_factory.mktemp("raw") / "whole.pod5"
    signals = {}
    with pod5.Writer(path) as writer:
        for k in range(READS):
            read_id = UUID(int=int(rng.integers(1, 2**60)))
            signals[str(read_id)] = signal = rng.integers(0, 2000, int(rng.integers(8_000, 24_000))).astype(np.int16)
            pore, scale = pod5.Pore(1, 1, "x"), pod5.Calibration(0.0, 1.0)
            writer.add_read(pod5.Read(read_id, pore, scale, k, 0, 0.0, end, run, signal=signal))
    body = path.read_bytes()
    noise = rng.integers(0, 256, 3_000_000, dtype=np.uint8).tobytes()
    plain = io.BytesIO()
    with tarfile.open(fileobj=plain, mode="w") as tar:
        for name, content in (("a", noise), (NAME, body), ("curlcake_mod_pool1/pod5/next.pod5", noise)):
            info = tarfile.TarInfo(name)
            info.size = len(content)
            tar.addfile(info, io.BytesIO(content))
    packed = gzip.compress(plain.getvalue(), 1)
    header = plain.getvalue().find(NAME.encode())
    return {"body": body, "signals": signals, "packed": packed, "header": header}


@pytest.fixture
def archive(world, monkeypatch):
    packed = world["packed"]
    raw_file = raw_slice.RawFile(NAME, world["header"], len(world["body"]))

    def fetch(start, length, connections=8):
        assert start >= 0
        return packed[start : start + length]

    monkeypatch.setattr(raw_slice, "fetch", fetch)
    monkeypatch.setattr(raw_slice, "MARGIN", 1_500_000)
    monkeypatch.setattr(raw_slice, "TAIL", 8_000_000)
    monkeypatch.setattr(raw_slice, "DRIFT", 0)
    monkeypatch.setattr(m6a_calls, "RAW_FILES", (raw_file,))
    monkeypatch.setattr(m6a_calls, "PIECE", 7)
    monkeypatch.setattr(m6a_calls, "SPARE", 1)
    monkeypatch.setattr(m6a_calls.time, "sleep", lambda s: None)
    return raw_file


def test_the_ends_of_a_file_in_the_middle_of_the_archive_are_found(world, archive, tmp_path):
    raw_slice.fetch_ends(archive, tmp_path / "ends")
    ends, body = (tmp_path / "ends").read_bytes(), world["body"]
    assert ends[: raw_slice.HEAD] == body[: raw_slice.HEAD]
    assert body.endswith(ends[raw_slice.HEAD :]) and len(ends) > 5_000_000


def test_every_read_comes_back_from_the_pieces_with_its_own_signal(world, archive, tmp_path):
    import pod5

    index = m6a_calls.Index(archive, tmp_path)
    assert set(index.batches) == set(world["signals"])
    assert len(index.pieces()) >= 3
    seen, lost = [], 0
    for first in index.pieces():
        small, _copied, missed = m6a_calls.prepare(index, first, world["signals"], tmp_path, f"p{first}")
        lost += missed
        with pod5.Reader(small) as reader:
            for record in reader.reads():
                seen.append(str(record.read_id))
                assert np.array_equal(record.signal, world["signals"][seen[-1]])
    assert sorted(seen) == sorted(world["signals"]) and lost == 0


def test_a_piece_from_the_wrong_place_is_refused():
    starts = np.cumsum([1000, 3000, 3500, 2900, 3300, 3100])
    raw = bytearray(20_000)
    for s in starts:
        raw[s - 400 : s - 400 + 16] = raw_slice.BATCH_START
    assert raw_slice.align(bytes(raw), starts, 0) == 400
    with pytest.raises(ValueError, match="does not fit"):
        raw_slice.align(bytes(raw), starts + np.arange(6) * 10, 0)


FAKE_DORADO = """#!{python}
import sys
sys.path[:0] = {path!r}
import pod5, pysam
from array import array
raw, ref = sys.argv[3], sys.argv[5]
assert "--modified-bases-threshold" in sys.argv
names = {names!r}
header = {{"HD": {{"VN": "1.6"}}, "SQ": [{{"SN": n, "LN": 40}} for n in names]}}
with pod5.Reader(raw) as reader, pysam.AlignmentFile("-", "wb", header=header) as out:
    for record in reader.reads():
        r = pysam.AlignedSegment(out.header)
        r.query_name, r.query_sequence, r.flag = str(record.read_id), "AT" * 20, 0
        r.reference_id, r.reference_start = record.read_id.int % 4, 0
        r.cigartuples = [(0, 40)]
        r.set_tag("MM", "A+a.,0,0;T+17802.,0;")
        r.set_tag("ML", array("B", [250, 9, 77]))
        r.set_tag("NM", 0)
        out.write(r)
"""


def test_the_job_resumes_after_a_stop_and_collects_every_read(world, archive, tmp_path, monkeypatch, capsys):
    names = list(TRAIN + TEST)
    dorado = tmp_path / "dorado"
    dorado.write_text(FAKE_DORADO.format(python=sys.executable, path=sys.path, names=names))
    dorado.chmod(dorado.stat().st_mode | stat.S_IXUSR)
    ref = tmp_path / "ref.fa"
    ref.write_text("".join(f">{n}\n{'AT' * 20}\n" for n in names))
    chosen = {i: 19 if k % 2 else 31 for k, i in enumerate(world["signals"])}
    with gzip.open(tmp_path / "reads.tsv.gz", "wt") as fh:
        fh.write("".join(f"{i}\t{b}\n" for i, b in chosen.items()))
    monkeypatch.setattr(m6a_calls.read_choice, "__defaults__", (tmp_path / "reads.tsv.gz",))
    save, out = tmp_path / "save", tmp_path / "out"

    m6a_calls.run(save, tmp_path / "work", dorado, tmp_path, ref, limit=1)
    with pytest.raises(SystemExit, match="1 of"):
        m6a_calls.collect(save, ref, out)
    (save / "file0_batch0007.bam").write_bytes(b"half")  # stopped while saving: no record, so it is done again
    m6a_calls.run(save, tmp_path / "new_machine", dorado, tmp_path, ref)
    m6a_calls.collect(save, ref, out)

    report = json.loads((out / "report.json").read_text())
    assert (report["reads"], report["lost"]) == (READS, 0)
    m6a = {k: n for k, n in report["molecules"].items() if k.startswith("m6A")}
    assert sum(m6a.values()) == READS and len(m6a) == 8
    with np.load(out / f"m6A.bc31.{TEST[0]}.npz") as f:
        assert f["prob"][0, :3].tolist() == [250, 9, 0] and f["positions"][:3].tolist() == [0, 2, 4]
    capsys.readouterr()


def test_dorado_problems_stop_the_job(tmp_path):
    with pytest.raises(RuntimeError, match="Dorado stopped"):
        m6a_calls.call_marks("/bin/ls", tmp_path, "no", "no", tmp_path / "b", tmp_path / "log")


def test_reads_are_chosen_per_sample_and_rna_the_same_way_every_time(tmp_path, monkeypatch):
    monkeypatch.setattr(m6a_calls, "PER_RNA", 5)
    ids = {b: [f"{b}-{k}" for k in range(40)] for b in LEVEL}
    for b, names in ids.items():
        (tmp_path / f"bc{b}.tsv").write_text("".join(f"{n}\t{(TRAIN + TEST)[k % 4]}\n" for k, n in enumerate(names)))
    available = {n for names in ids.values() for n in names[:36]}
    chosen = m6a_calls.choose(tmp_path, available)
    assert len(chosen) == len(LEVEL) * 4 * 5 and set(chosen) <= available
    assert all(name.startswith(f"{b}-") for name, b in chosen.items())
    assert chosen == m6a_calls.choose(tmp_path, available)


def test_the_read_list_in_the_repository_covers_every_sample():
    counts = Counter(m6a_calls.read_choice().values())
    assert set(counts) == set(LEVEL) and sum(counts.values()) == 127_389
    assert max(counts.values()) <= 4 * m6a_calls.PER_RNA


def test_trial_summary_follows_the_known_levels_and_leaves_the_test_rnas_alone(tmp_path):
    from tests.simulate import molecules

    rng = np.random.default_rng(3)
    labels, results = {}, {}
    barcode = {0: 1, 25: 22, 100: 31}
    sets = {c: molecules(rng, n=90, sites=30, rate=0.0) for c in TRAIN + TEST}
    for m in sets.values():
        for k in range(90):
            level = sorted(barcode)[k % 3]
            m.prob[k] = np.where(rng.random(30) < level / 100, 250, 5)
    bam, fasta = write_bam(tmp_path / "x.bam", sets, base="A", code="a")
    for name in sets:
        labels |= {f"{name}.{k}": barcode[sorted(barcode)[k % 3]] for k in range(90)}
    with pysam.FastxFile(fasta) as records:
        sequences = {r.name: r.sequence for r in records if r.name in TRAIN}  # touching a test RNA would fail
    results = summarise(bam, sequences, labels, seconds=36.0)
    assert results["seconds_per_read"] == pytest.approx(0.1)
    assert {float(k): v["molecules_measured"] for k, v in results["levels"].items()} == {0: 60, 25: 60, 100: 60}
    assert results["rises_with_level"]
    assert results["levels"]["100"]["m6A_called"] == 1
    assert LEVEL[22] == 25
