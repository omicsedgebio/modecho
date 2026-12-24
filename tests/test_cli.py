"""Runs the whole command on small BAM files with known content."""

import csv
from array import array

import numpy as np
import pysam
import pytest

from modecho import cli
from modecho.links import link_pairs
from modecho.null import ARTEFACT, CANNOT_TELL, REAL_LINK, ArtefactLevel, label_pairs
from tests.simulate import molecules

RNG = np.random.default_rng
TESTED = "rna004_130bps_sup@v5.1.0_pseU@v1"


def write_bam(path, sets, model=TESTED, base="T", code="17802", length=None):
    """One transcript per entry in sets: `base` at every site and another letter elsewhere."""
    names = list(sets)
    seqs = {}
    for name, m in sets.items():
        seq = ["C" if base == "A" else "A"] * (m.positions[-1] + 5)
        for p in m.positions:
            seq[p] = base
        seqs[name] = "".join(seq)
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": length or len(seqs[n])} for n in names],
    }
    if model:
        header["RG"] = [{"ID": "1", "DS": f"basecall_model=x modbase_models={model}"}]
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for t, name in enumerate(names):
            for k, prob in enumerate(sets[name].prob):
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.query_sequence, r.flag = f"{name}.{k}", seqs[name], 0
                r.reference_id, r.reference_start, r.mapping_quality = t, 0, 60
                r.cigartuples = [(0, len(seqs[name]))]
                r.set_tag("MM", f"{base}+{code}." + ",0" * len(prob) + ";")
                r.set_tag("ML", array("B", prob.tolist()))
                r.set_tag("NM", 0)
                out.write(r)
    pysam.index(str(path))
    fasta = path.with_suffix(".fa")
    fasta.write_text("".join(f">{n} description\n{s}\n" for n, s in seqs.items()))
    return str(path), str(fasta)


def run(tmp_path, *args):
    out = tmp_path / "pairs.tsv"
    cli.main([*args, "-o", str(out)])
    with open(out) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_table_matches_the_tested_method(tmp_path, capsys):
    sets = {
        "linked": molecules(RNG(1), n=600, sites=20, rate=0.4, truth="linked", spacing=3),
        "independent": molecules(RNG(2), n=600, sites=20, rate=0.4, echo=0.3, spacing=1),
    }
    table = run(tmp_path, *write_bam(tmp_path / "x.bam", sets))
    level = ArtefactLevel.load(cli.CALIBRATION)
    for name, m in sets.items():
        pairs = link_pairs(m.calls(), m.positions)
        got = {(int(r["position_a"]) - 1, int(r["position_b"]) - 1): r for r in table if r["transcript"] == name}
        assert set(got) == set(zip(pairs.pos_a.tolist(), pairs.pos_b.tolist(), strict=True))
        for k in range(len(pairs)):
            r = got[pairs.pos_a[k], pairs.pos_b[k]]
            assert [int(r[c]) for c in ("molecules", "both", "only_a", "only_b")] == [
                int(x[k]) for x in (pairs.n, pairs.both, pairs.only_a, pairs.only_b)
            ]
            assert sum(int(r[c]) for c in ("both", "only_a", "only_b", "neither")) == int(r["molecules"])
    far = [r["label"] for r in table if r["transcript"] == "linked" and int(r["distance"]) > 10]
    assert far.count(REAL_LINK) > 0.9 * len(far)
    near = [r["label"] for r in table if r["transcript"] == "independent" and int(r["distance"]) <= 2]
    # the false signal varies so much between direct neighbours that most of them cannot be judged
    assert near.count(CANNOT_TELL) >= 0.9 * len(near)
    assert ARTEFACT in {r["label"] for r in table}
    assert level.mu[0] == pytest.approx(np.log(1.98), abs=0.01)  # the published level is the one in use
    assert "pairs judged" in capsys.readouterr().err


@pytest.mark.parametrize("sites", [499, 500, 501, 1203])
def test_working_in_blocks_changes_nothing(sites):
    m = molecules(RNG(3), n=300, sites=sites, spacing=2)
    whole, blocks = link_pairs(m.calls(), m.positions), cli.pairs_in_blocks(m.calls(), m.positions, 100)
    for name, value in vars(whole).items():
        assert np.array_equal(value, getattr(blocks, name)), name


def test_reads_are_limited_to_the_same_random_looking_choice(tmp_path):
    bam, _ = write_bam(tmp_path / "x.bam", {"t": molecules(RNG(4), n=400, sites=10)})
    with pysam.AlignmentFile(bam) as f:
        first, again = ([r.query_name for r in cli.choose_reads(f, "t", 150)] for _ in range(2))
    assert first == again and len(set(first)) == 150
    assert first != [f"t.{k}" for k in range(150)]


def test_short_pieces_still_fill_the_whole_transcript(tmp_path):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "t", "LN": 1000}]}
    path = str(tmp_path / "pieces.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for k in range(4000):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag = f"r{k}", "A" * 100, 0
            r.reference_id, r.reference_start, r.cigartuples = 0, k // 400 * 100, [(0, 100)]
            out.write(r)
    pysam.index(path)
    with pysam.AlignmentFile(path) as f:
        starts = [r.reference_start for r in cli.choose_reads(f, "t", 50)]
    assert [starts.count(s) for s in range(0, 1000, 100)] == [50] * 10


def test_another_model_is_refused_unless_allowed(tmp_path, capsys):
    paths = write_bam(tmp_path / "x.bam", {"t": molecules(RNG(5), n=200, sites=10)}, "rna004_130bps_sup@v5.2.0_pseU@v1")
    with pytest.raises(SystemExit, match=r"v5\.2\.0.*--allow-untested-model"):
        run(tmp_path, *paths)
    assert not (tmp_path / "pairs.tsv").exists()
    assert run(tmp_path, *paths, "--allow-untested-model")
    assert "may be wrong" in capsys.readouterr().err


def test_an_unrecorded_model_gives_a_warning(tmp_path, capsys):
    paths = write_bam(tmp_path / "x.bam", {"t": molecules(RNG(6), n=200, sites=10)}, model=None)
    assert run(tmp_path, *paths)
    assert "does not record" in capsys.readouterr().err


def test_problems_are_explained(tmp_path):
    m = {"t": molecules(RNG(7), n=150, sites=10)}
    bam, fasta = write_bam(tmp_path / "x.bam", m)
    with pytest.raises(SystemExit, match="not in the BAM: nope"):
        run(tmp_path, bam, fasta, "-t", "nope")
    (tmp_path / "other.fa").write_text(">other\nACGT\n")
    with pytest.raises(SystemExit, match="missing from the FASTA, such as t"):
        run(tmp_path, bam, str(tmp_path / "other.fa"))
    with pytest.raises(SystemExit, match="no pseudouridine calls"):
        run(tmp_path, *write_bam(tmp_path / "m5u.bam", m, code="16450"))
    with pytest.raises(SystemExit, match="aligned to a genome"):
        run(tmp_path, *write_bam(tmp_path / "chr.bam", m, length=1_000_000))
    (tmp_path / "x.bam.bai").unlink()
    with pytest.raises(SystemExit, match="samtools index"):
        run(tmp_path, bam, fasta)


def test_too_few_reads_gives_an_empty_table(tmp_path):
    assert run(tmp_path, *write_bam(tmp_path / "x.bam", {"t": molecules(RNG(8), n=50, sites=10)})) == []


def test_labels_are_judged_over_the_whole_file(tmp_path):
    sets = {n: molecules(RNG(s), n=300, sites=12, truth=t) for n, s, t in (("a", 1, "linked"), ("b", 2, "independent"))}
    table = run(tmp_path, *write_bam(tmp_path / "x.bam", sets))
    parts = [link_pairs(m.calls(), m.positions) for m in sets.values()]
    together = label_pairs(cli.pool(parts), ArtefactLevel.load(cli.CALIBRATION))
    assert [r["label"] for r in table] == list(together)
