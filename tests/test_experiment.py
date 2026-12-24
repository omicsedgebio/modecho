import io
import json
import tarfile

import numpy as np
import pytest

from experiment import analyze, extract
from experiment.extract import stream_bams
from experiment.samples import LEVELS, TEST, TRAIN, UNMODIFIED, wanted_barcodes
from tests.simulate import molecules


def archive(names):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        for n in names:
            info = tarfile.TarInfo(n)
            info.size = 4
            t.addfile(info, io.BytesIO(b"data"))
    buf.seek(0)
    return buf


def test_barcodes_are_the_unmodified_and_pseudouridine_samples():
    assert wanted_barcodes() == {1, 2, 3} | set(range(34, 49))


def test_an_incomplete_set_of_files_is_refused(tmp_path):
    for bc in wanted_barcodes() - {40}:
        for contig in TRAIN + TEST:
            (tmp_path / f"pseU.bc{bc}.{contig}.npz").touch()
    with pytest.raises(SystemExit, match=r"4 files missing.*bc40"):
        analyze.main([tmp_path, tmp_path / "out.json"])
    assert not (tmp_path / "out.json").exists()


def test_stream_keeps_wanted_bams_only(tmp_path):
    names = [f"p/bam/pod5---bc_{n}" for n in ("1_s.bam.bai", "1_s.bam", "9_s.bam", "2_s.bam")]
    assert [b for b, _ in stream_bams(archive(names), tmp_path, {1, 2})] == [1, 2]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["bc1.bam", "bc2.bam"]


def test_missing_barcode_is_an_error(tmp_path):
    with pytest.raises(RuntimeError, match=r"\[2\]"):
        list(stream_bams(archive(["p/bam/pod5---bc_1_s.bam", "p/pod5/x.pod5"]), tmp_path, {1, 2}))


@pytest.mark.parametrize(
    ("artefact", "false_exclusion", "verdict"),
    [({"hide": 0.5}, "COMMON", "PASS"), ({"echo": 0.4}, "RARE", "PASS"), ({}, "RARE", "FAIL")],
    ids=["hide", "echo", "none"],
)
def test_conclusions_follow_the_simulated_truth(tmp_path, artefact, false_exclusion, verdict):
    rng = np.random.default_rng(7)
    rate = {bc: level / 100 for level, reps in LEVELS["pseU"].items() for bc in reps} | dict.fromkeys(UNMODIFIED, 0.0)
    for bc, r in rate.items():
        for contig in TRAIN + TEST:
            m = molecules(rng, n=2000, sites=50, rate=r, spacing=1, **artefact)
            path = tmp_path / f"pseU.bc{bc}.{contig}.npz"
            np.savez(path, prob=m.prob, positions=m.positions, identity=m.identity)
    r = analyze.evaluate(tmp_path, "pseU", **analyze.MAIN)
    assert (r["false_exclusion"], r["verdict"]) == (false_exclusion, verdict), r["gates"]
    assert r["linked_strong"]["near"]["adjusted_10nt"]["link"] == 0


def test_a_real_artefact_with_too_few_molecules_is_unclear_not_rare():
    group = {"pairs": 500, "usual": {"link": 0.0, "exclusion": 0.01, "exclusion_ci95": [0.0, 0.02]}}
    group["modecho"] = {"link": 0.0, "exclusion": 0.0}
    truth = {"near": group, "far": group}
    r = {"independent": truth, "linked_strong": truth, "artefact": {"mu": [-0.6] + [0.0] * 7}}
    assert analyze.conclude(r)["false_exclusion"] == "UNCLEAR"
    r["artefact"]["mu"][0] = 0.0
    assert analyze.conclude(r)["false_exclusion"] == "RARE"


def test_a_report_survives_a_failure_in_the_matrices(tmp_path, monkeypatch):
    def broken(*args):
        raise ValueError("bad read")

    monkeypatch.setattr(extract, "preflight", lambda barcode, path: {"barcode": barcode, "reads": {}, "codes": {}})
    monkeypatch.setattr(extract, "matrices", broken)
    bam = tmp_path / "bc1.bam"
    bam.write_bytes(b"data")
    with pytest.raises(ValueError, match="bad read"):
        extract.work((1, bam, {}, tmp_path))
    assert json.loads((tmp_path / "report.bc1.json").read_text())["bam_bytes"] == 4
    assert not bam.exists()
