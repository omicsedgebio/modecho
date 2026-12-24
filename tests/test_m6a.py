import json

import numpy as np
import pytest

from experiment import m6a
from experiment.analyze import COMMON
from experiment.m6a_trial import M6A_LEVELS
from experiment.samples import TEST, TRAIN, UNMODIFIED
from tests.simulate import molecules

SITES = 60


def make_folder(folder, echo=0.0, n=700):
    rng = np.random.default_rng(5)
    rates = {0: UNMODIFIED} | M6A_LEVELS
    for level, barcodes in rates.items():
        for barcode in barcodes:
            for contig in TRAIN + TEST:
                m = molecules(rng, n=n, sites=SITES, rate=level / 100, echo=echo)
                np.savez(
                    folder / f"m6A.bc{barcode}.{contig}.npz", prob=m.prob, positions=m.positions, identity=m.identity
                )


@pytest.fixture
def sequences():
    return dict.fromkeys(TRAIN + TEST, "GGACT" + "CCCCC" + "GGACT" * 3 + "C" * 200)


@pytest.fixture
def small(monkeypatch):
    monkeypatch.setattr(m6a, "MAIN", {"depth": 700, "confidence": 0.7})
    monkeypatch.setattr(m6a, "SENSITIVITY", ())


def test_nothing_is_analysed_before_the_plan_is_locked(tmp_path, monkeypatch):
    plan = tmp_path / "plan.md"
    plan.write_text("Status: **draft**")
    monkeypatch.setattr(m6a, "PLAN", plan)
    with pytest.raises(SystemExit, match="not locked"):
        m6a.main([str(tmp_path), "ref.fa", str(tmp_path / "x.json")])


def test_a_missing_sample_stops_the_analysis(tmp_path, monkeypatch):
    plan = tmp_path / "plan.md"
    plan.write_text("Status: **locked**")
    monkeypatch.setattr(m6a, "PLAN", plan)
    make_folder(tmp_path, n=3)
    assert m6a.missing_files(tmp_path) == []
    (tmp_path / f"m6A.bc26.{TEST[0]}.npz").unlink()
    with pytest.raises(SystemExit, match="1 files missing"):
        m6a.main([str(tmp_path), "ref.fa", str(tmp_path / "x.json")])


@pytest.mark.parametrize(("echo", "expected"), [(0.0, "good enough"), (0.5, "add m6A to the tool")])
def test_the_decision_follows_what_is_in_the_data(tmp_path, monkeypatch, sequences, small, echo, expected):
    plan, fasta, out = tmp_path / "plan.md", tmp_path / "ref.fa", tmp_path / "x.json"
    plan.write_text("Status: **locked**")
    monkeypatch.setattr(m6a, "PLAN", plan)
    fasta.write_text("".join(f">{n}\n{s}\n" for n, s in sequences.items()))
    make_folder(tmp_path, echo=echo)
    m6a.main([str(tmp_path), str(fasta), str(out)])
    result = json.loads(out.read_text())
    assert expected in result["decision"]


def test_unmodified_molecules_are_pooled_and_halves_are_equal(tmp_path):
    make_folder(tmp_path, n=40)
    rng = np.random.default_rng(0)
    strong = list(m6a.linked_sets(tmp_path, TEST, 2000, rng, 0, 100))
    assert [len(m.prob) for _, m in strong] == [80] * 6  # 120 unmodified are available, but only 40 fully modified
    assert len(list(m6a.independent_sets(tmp_path, TEST, 2000, rng))) == 4 * 3 * 2


def test_drach_keeps_only_the_methylated_a_of_each_motif(sequences):
    rng = np.random.default_rng(0)
    m = molecules(rng, n=5, sites=40)
    m.positions = np.arange(40)
    ((_, kept),) = m6a.drach_only([(TEST[0], m)], sequences)
    assert kept.positions.tolist() == [2, 12, 17, 22]
    assert np.array_equal(kept.prob, m.prob[:, [2, 12, 17, 22]])


def group(pairs, false):
    return {"pairs": pairs, "usual": {"link": false, "exclusion": 0.0}}


def test_the_far_question_needs_enough_pairs_and_a_real_problem():
    assert m6a.problem(group(99, 0.5)) == "NOT ENOUGH DATA"
    assert (m6a.problem(group(500, 0.10)), m6a.problem(group(500, 0.09))) == ("YES", "NO")
    assert COMMON == 0.10


def test_every_row_of_the_decision_table():
    good = {"G1 problem exists": True, "G2 few false calls": True, "G3 keeps real neighbours": True}
    case = {"verdict": "PASS", "gates": good, "problem_far": "YES"}
    assert "11-50" in m6a.decide(case)
    assert "close pairs only" in m6a.decide(case | {"problem_far": "NO"})
    assert "does not solve" in m6a.decide(case | {"gates": good | {"G2 few false calls": False}})
    assert "good enough" in m6a.decide(case | {"gates": good | {"G1 problem exists": False}})
    assert "not enough data" in m6a.decide({"verdict": "NOT ENOUGH DATA"})
