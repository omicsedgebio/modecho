import csv

import numpy as np
import pytest

from experiment import natural
from modecho import cli
from tests.simulate import molecules
from tests.test_cli import write_bam

SITES = 60


def build(folder, false_truth, **effect):
    """Transcript 'psi' has known marks only, 'none' has none. The copies carry hardly any calls."""
    rng = np.random.default_rng(11)
    for sample in natural.SAMPLES:
        rate = 0.4 if sample.startswith("natural") else 0.05
        sets = {
            "psi": molecules(rng, n=400, sites=20, rate=rate, truth="linked", spacing=4),
            "none": molecules(rng, n=400, sites=SITES, rate=rate, truth=false_truth, spacing=4, **effect),
        }
        write_bam(folder / f"{sample}.bam", sets)
    sequences = {
        n: "".join("T" if i in m.positions else "A" for i in range(m.positions[-1] + 5)) for n, m in sets.items()
    }
    return sequences, {("psi", int(p)): "Ψ" for p in sets["psi"].positions}


def test_unlinked_false_pairs_pass_and_real_pairs_are_listed_for_both_replicates(tmp_path):
    result = natural.score(tmp_path, *build(tmp_path, "independent"))
    assert result["verdict"] == "PASS"
    assert len(result["known_pairs"]) > 100
    assert all({"natural_1", "natural_2"} <= set(p) for p in result["known_pairs"])
    assert result["natural_2"]["false_pairs_also_in_copy"]["pairs"] == 0


def test_linked_false_pairs_fail(tmp_path):
    result = natural.score(tmp_path, *build(tmp_path, "linked"))
    assert result["gates"] == {"N1 few false alarms": False, "N2 gives answers": True}


def test_pairs_touching_another_mark_are_left_out(tmp_path):
    sequences, known = build(tmp_path, "independent")
    before = natural.score(tmp_path, sequences, known)["natural_2"]
    after = natural.score(tmp_path, sequences, known | {("none", 40): "Um"})["natural_2"]
    left_out = after["left_out_other_mark"]
    assert left_out > 0
    assert before["false_pairs"]["pairs"] - after["false_pairs"]["pairs"] == left_out


def test_same_labels_as_the_command(tmp_path):
    sequences, _ = build(tmp_path, "independent", echo=0.3)
    names, pairs, labels, _, _ = natural.judge(str(tmp_path / "natural_2.bam"), sequences)
    cli.main([str(tmp_path / "natural_2.bam"), str(tmp_path / "natural_2.fa"), "-o", str(tmp_path / "t.tsv")])
    with open(tmp_path / "t.tsv") as fh:
        table = [
            (r["transcript"], int(r["position_a"]) - 1, int(r["position_b"]) - 1, r["label"])
            for r in csv.DictReader(fh, delimiter="\t")
        ]
    assert table == list(zip(names.tolist(), pairs.pos_a.tolist(), pairs.pos_b.tolist(), labels.tolist(), strict=True))


@pytest.mark.parametrize(
    ("pairs", "share", "upper", "answered", "verdict"),
    [
        (99, 0.0, 0.0, 1.0, "NOT ENOUGH DATA"),
        (100, 0.05, 0.10, 0.8, "PASS"),
        (100, 0.051, 0.08, 1.0, "FAIL"),
        (100, 0.04, 0.11, 1.0, "FAIL"),
        (100, 0.0, 0.0, 0.79, "FAIL"),
    ],
)
def test_verdict_follows_the_plan(pairs, share, upper, answered, verdict):
    group = {"pairs": pairs, "answered": answered, "modecho": {"either": share, "either_ci95": [0.0, upper]}}
    assert natural.conclude(group)["verdict"] == verdict
