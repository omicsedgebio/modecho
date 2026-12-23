import io
import tarfile

import numpy as np
import pytest

from experiment import analyze
from experiment.extract import stream_bams
from experiment.samples import LEVELS, TEST, TRAIN, UNMODIFIED, wanted_barcodes


def archive(names):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        for n in names:
            info = tarfile.TarInfo(n)
            info.size = 4
            t.addfile(info, io.BytesIO(b"data"))
    buf.seek(0)
    return buf


def test_barcodes_are_the_33_samples_and_skip_the_excluded_duplicates():
    assert len(wanted_barcodes()) == 33
    assert not wanted_barcodes() & {16, 17, 18}


def test_stream_keeps_wanted_bams_only(tmp_path):
    names = [f"p/bam/pod5---bc_{n}" for n in ("1_s.bam.bai", "1_s.bam", "9_s.bam", "2_s.bam")]
    assert [b for b, _ in stream_bams(archive(names), tmp_path, {1, 2})] == [1, 2]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["bc1.bam", "bc2.bam"]


def test_missing_barcode_is_an_error(tmp_path):
    with pytest.raises(RuntimeError, match=r"\[2\]"):
        list(stream_bams(archive(["p/bam/pod5---bc_1_s.bam", "p/pod5/x.pod5"]), tmp_path, {1, 2}))


def write_fake(folder, echo):
    rng = np.random.default_rng(7)
    pos = np.arange(60) * 2
    levels = {bc: lv / 100 for lv, reps in LEVELS["m6A"].items() for bc in reps} | dict.fromkeys(UNMODIFIED, 0.0)
    for bc, rate in levels.items():
        for contig in TRAIN + TEST:
            truth = rng.random((700, 60)) < rate
            calls = (truth & (rng.random(truth.shape) < 0.9)) | (rng.random(truth.shape) < 0.02)
            calls[:, 1:] |= truth[:, :-1] & (rng.random((700, 59)) < echo)
            np.savez_compressed(folder / f"m6A.bc{bc}.{contig}.npz", calls=calls.astype(np.int8), positions=pos)


@pytest.mark.parametrize(("echo", "expected"), [(0.3, "PASS"), (0.0, "FAIL")])
def test_verdict_passes_with_echo_and_fails_without(tmp_path, echo, expected):
    write_fake(tmp_path, echo)
    r = analyze.evaluate(tmp_path, "m6A", 500)
    assert r["verdict"] == expected
    assert r["gates"]["G1 problem exists"] == (echo > 0)
    assert r["linked_strong"]["near"]["cutoff5"] == 0
