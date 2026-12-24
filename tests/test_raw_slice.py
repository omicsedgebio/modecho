import gzip
import io
import tarfile
from dataclasses import fields

import numpy as np
import pysam
import pytest

from experiment import raw_slice
from experiment.m6a_trial import LEVEL, summarise
from experiment.samples import TEST, TRAIN
from tests.test_cli import write_bam

MARK = b"\x8bPOD\r\n\x1a\n"


def archive(first, second):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tar:
        for name, body in (
            ("a", b"x" * 700_000),
            (raw_slice.NAME, first),
            ("curlcake_mod_pool1/pod5/next.pod5", second),
        ):
            info = tarfile.TarInfo(name)
            info.size = len(body)
            tar.addfile(info, io.BytesIO(body))
    return buf.getvalue()


def test_a_file_in_the_middle_of_the_archive_is_rebuilt_from_its_two_ends(tmp_path, monkeypatch):
    rng = np.random.default_rng(1)
    noise = [rng.integers(0, 256, 3_000_000, dtype=np.uint8).tobytes() for _ in range(3)]
    body = MARK + noise[0] + MARK + noise[1] + MARK  # a mark inside the file must not be taken for its end
    plain = archive(body, noise[2])
    packed = gzip.compress(noise[2] + plain)  # noise first: decoding has to start in the middle
    drift = len(packed) - len(noise[2] + plain)
    monkeypatch.setattr(raw_slice, "HEADER_AT", len(noise[2]) + plain.find(raw_slice.NAME.encode()) + drift // 2)
    monkeypatch.setattr(raw_slice, "TAIL", 4_000_000)
    monkeypatch.setattr(raw_slice, "DRIFT", 500_000)
    monkeypatch.setattr(raw_slice, "fetch", lambda start, length, connections=8: packed[start : start + length])
    path, front = raw_slice.build(1_000_000, tmp_path)
    got = path.read_bytes()
    assert len(got) == len(body)
    assert front >= 1_000_000 and got[:front] == body[:front]
    assert got[-2_000_000:] == body[-2_000_000:]
    assert not any(got[front + 10 : front + 1000])


def test_only_reads_complete_in_the_front_are_copied(tmp_path):
    pod5 = pytest.importorskip("pod5")
    from datetime import UTC, datetime
    from uuid import UUID

    moment = datetime(2026, 1, 1, tzinfo=UTC)
    values = {"datetime": moment, "dict": {}, "int": 4000, "str": "x"}
    kinds = {"acquisition_start_time": "datetime", "protocol_start_time": "datetime", "context_tags": "dict"}
    kinds |= {"tracking_id": "dict", "adc_max": "int", "adc_min": "int", "sample_rate": "int"}
    run = pod5.RunInfo(**{f.name: values[kinds.get(f.name, "str")] for f in fields(pod5.RunInfo)})
    rng = np.random.default_rng(2)
    end = pod5.EndReason.from_reason_with_default_forced(pod5.EndReasonEnum.SIGNAL_POSITIVE)
    path = tmp_path / "whole.pod5"
    signals = {UUID(int=k + 1): rng.integers(0, 2000, 60_000).astype(np.int16) for k in range(600)}
    with pod5.Writer(path) as writer:
        for k, (read_id, signal) in enumerate(signals.items()):
            writer.add_read(
                pod5.Read(read_id, pod5.Pore(1, 1, "x"), pod5.Calibration(0.0, 1.0), k, 0, 0.0, end, run, signal=signal)
            )
    size = path.stat().st_size
    out = tmp_path / "some.pod5"
    copied = raw_slice.copy_reads(path, size // 2, out)
    assert 0 < copied < 400
    with pod5.Reader(out) as reader:
        for record in reader.reads():
            assert np.array_equal(record.signal, signals[record.read_id])
    one = str(UUID(int=3))
    assert raw_slice.copy_reads(path, size // 2, tmp_path / "one.pod5", {one}) == 1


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
