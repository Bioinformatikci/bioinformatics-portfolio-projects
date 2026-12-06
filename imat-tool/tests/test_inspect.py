"""Unit tests for imat_core.inspect_* and gurobi_status (no model, no solver)."""
from __future__ import annotations

import gzip
import sys

import pytest

import imat_core
from conftest import DEMO
from imat_core import InputError

HEADER = "gene_id\tgene_name\tbiotype"
ROWS = [("ENSG00000000003", "TSPAN6", "protein_coding"), ("ENSG00000000005", "TNMD", "protein_coding"),
        ("ENSG00000000419", "DPM1", "protein_coding"), ("ENSG00000000457", "SCYL3", "protein_coding"),
        ("ENSG00000000460", "C1orf112", "protein_coding"), ("ENSG00000001036", "FUCA2", "protein_coding"),
        ("ENSG00000999999", "X", "lncRNA")]


def write_expression(path, samples=("s1", "s2"), cell=None, header=None):
    lines = [header or HEADER + "".join(f"\t{s}" for s in samples)]
    for number, row in enumerate(ROWS):
        values = [str(float(number + index)) for index, _ in enumerate(samples)]
        if cell is not None and number == cell[0]:
            values[cell[1]] = cell[2]
        lines.append("\t".join([*row, *values]))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_tsv(path, text):
    path.write_text(text, encoding="utf-8")
    return path


def test_inspect_demo_expression():
    result = imat_core.inspect_expression(DEMO / "expression_4_control_4_ad.tsv.gz")
    assert result["samples"] == ["control_001", "control_002", "control_003", "control_004",
                                 "ad_001", "ad_002", "ad_003", "ad_004"]
    assert result["genes"] >= result["protein_coding"] > 0
    assert len(result["preview"]) == 5 and len(result["preview"][0]) == 6


def test_inspect_expression_writes_nothing(tmp_path):
    path = write_expression(tmp_path / "e.tsv")
    result = imat_core.inspect_expression(path)
    assert result == {**result, "samples": ["s1", "s2"], "genes": 7, "protein_coding": 6}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["e.tsv"]


def test_expression_missing_file(tmp_path):
    with pytest.raises(InputError, match="Expression matrix not found"):
        imat_core.inspect_expression(tmp_path / "nope.tsv")


def test_expression_missing_columns(tmp_path):
    path = write_tsv(tmp_path / "e.tsv", "gene_id\ts1\nENSG00000000003\t1\n")
    with pytest.raises(InputError, match="missing columns: biotype"):
        imat_core.inspect_expression(path)


def test_expression_duplicate_samples(tmp_path):
    path = write_expression(tmp_path / "e.tsv", samples=("s1", "s1"))
    with pytest.raises(InputError, match="duplicate sample columns: s1"):
        imat_core.inspect_expression(path)


def test_expression_duplicate_samples_gzip(tmp_path):
    plain = write_expression(tmp_path / "e.tsv", samples=("a", "b", "a"))
    packed = tmp_path / "e.tsv.gz"
    packed.write_bytes(gzip.compress(plain.read_bytes()))
    with pytest.raises(InputError, match="duplicate sample columns: a"):
        imat_core.inspect_expression(packed)


def test_expression_non_numeric(tmp_path):
    path = write_expression(tmp_path / "e.tsv", cell=(2, 1, "abc"))
    with pytest.raises(InputError, match=r"not numeric: sample s2, gene ENSG00000000419, value 'abc'"):
        imat_core.inspect_expression(path)


def test_expression_missing_value(tmp_path):
    path = write_expression(tmp_path / "e.tsv", cell=(1, 0, ""))
    with pytest.raises(InputError, match="finite numbers without missing cells"):
        imat_core.inspect_expression(path)


def test_expression_no_protein_coding(tmp_path):
    path = write_tsv(tmp_path / "e.tsv", f"{HEADER}\ts1\nENSG1\tX\tlncRNA\t1\n")
    with pytest.raises(InputError, match="No protein_coding rows"):
        imat_core.inspect_expression(path)


def test_inspect_demo_metadata():
    result = imat_core.inspect_metadata(DEMO / "metadata_4_control_4_ad.tsv")
    assert result["labels"] == ["control", "ad"]
    assert result["counts"] == {"control": 4, "ad": 4}
    assert result["suggested_control"] == "control" and result["problems"] == []


def test_metadata_missing_columns(tmp_path):
    path = write_tsv(tmp_path / "m.tsv", "sample\tgroup\ns1\tctrl\n")
    with pytest.raises(InputError, match="exactly these columns: sample_id, group"):
        imat_core.inspect_metadata(path)


def test_metadata_missing_file(tmp_path):
    with pytest.raises(InputError, match="Sample metadata not found"):
        imat_core.inspect_metadata(tmp_path / "m.tsv")


def test_metadata_mismatched_samples(tmp_path):
    path = write_tsv(tmp_path / "m.tsv", "sample_id\tgroup\ns1\tcontrol\ns3\tParkinson\n")
    result = imat_core.inspect_metadata(path, ["s1", "s2"])
    assert len(result["problems"]) == 1
    problem = result["problems"][0]
    assert "match the expression columns" in problem
    assert "in expression but not in metadata: s2" in problem
    assert "in metadata but not in expression: s3" in problem



def test_metadata_numeric_sample_ids(tmp_path):
    path = write_tsv(tmp_path / "m.tsv", "sample_id\tgroup\n001\tcontrol\n102\tPD\n")
    assert imat_core.inspect_metadata(path, ["001", "102"])["problems"] == []


def test_metadata_unclear_control_and_bad_values(tmp_path):
    path = write_tsv(tmp_path / "m.tsv", "sample_id\tgroup\ns1\tgroupA\ns1\tgroupB\nbad id\tgroupB\n")
    result = imat_core.inspect_metadata(path)
    assert result["suggested_control"] is None and result["control_candidates"] == []
    assert any("duplicates: s1" in p for p in result["problems"])
    assert any("safe file names" in p and "bad id" in p for p in result["problems"])


def test_metadata_three_groups(tmp_path):
    path = write_tsv(tmp_path / "m.tsv", "sample_id\tgroup\ns1\thealthy\ns2\tPD\ns3\tAD\n")
    result = imat_core.inspect_metadata(path)
    assert result["suggested_control"] == "healthy"
    assert any("exactly one other case label" in p for p in result["problems"])


def test_read_metadata_raises_input_error(tmp_path):
    from expression_only_workflow import read_metadata
    path = write_tsv(tmp_path / "m.tsv", "sample_id\tgroup\ns1\tA\ns2\tB\n")
    with pytest.raises(InputError, match="Control group could not be identified uniquely"):
        read_metadata(path, ["s1", "s2"])
    assert read_metadata(path, ["s2", "s1"], "B").attrs == {"case_label": "A", "control_label": "B"}


@pytest.fixture()
def step2(tmp_path):
    mapped = tmp_path / "mapped.tsv"
    write_tsv(mapped, "gene_id\tc1\tc2\tp1\tp2\nENSG00000000003\t1\t2\t3\t4\nENSG00000000005\t0\t1\t2\t3\n")
    metadata = write_tsv(tmp_path / "meta.tsv", "sample_id\tgroup\nc1\thealthy\nc2\thealthy\np1\tPD\np2\tPD\n")
    return {"mapped_file": mapped}, metadata


def test_targets_ok(tmp_path, step2):
    info, metadata = step2
    path = write_tsv(tmp_path / "t.tsv", "sample_id\tgene_id\treason\np1\tENSG00000000003.5\tx\np2\tENSG00000000005\t\n")
    result = imat_core.inspect_targets(path, info, metadata, "healthy")
    assert result == {"pairs": 2, "samples": ["p1", "p2"], "problems": []}


def test_targets_control_rejected(tmp_path, step2):
    info, metadata = step2
    path = write_tsv(tmp_path / "t.tsv", "sample_id\tgene_id\nc1\tENSG00000000003\nzz\tENSG00000000003\n")
    result = imat_core.inspect_targets(path, info, metadata, "healthy")
    assert len(result["problems"]) == 1
    assert "never controls: c1, zz" in result["problems"][0]
    assert "1 control sample(s)" in result["problems"][0] and "1 sample(s) not in the metadata" in result["problems"][0]


def test_targets_duplicates_and_unknown_gene(tmp_path, step2):
    info, metadata = step2
    path = write_tsv(tmp_path / "t.tsv", "sample_id\tgene_id\np1\tENSG00000000003\np1\tG_ENSG00000000003\np2\tENSG00000099999\n")
    result = imat_core.inspect_targets(path, info, metadata, "healthy")
    assert result["problems"][0] == "Target TSV has duplicate sample_id/gene_id pairs: p1:ENSG00000000003"
    assert "absent from Human-GEM mapped expression: ENSG00000099999" in result["problems"][1]
    from expression_only_workflow import internal_groups, read_metadata
    from target_zeroing_workflow import read_targets
    import pandas as pd
    groups = internal_groups(read_metadata(metadata, ["c1", "c2", "p1", "p2"], "healthy"))
    with pytest.raises(InputError, match="duplicate sample_id/gene_id pairs"):
        read_targets(path, pd.read_csv(info["mapped_file"], sep="\t", index_col=0), groups)


def test_targets_missing_columns(tmp_path, step2):
    info, metadata = step2
    path = write_tsv(tmp_path / "t.tsv", "sample\tgene_id\np1\tENSG00000000003\n")
    with pytest.raises(InputError, match="needs sample_id and gene_id columns"):
        imat_core.inspect_targets(path, info, metadata, "healthy")


def test_targets_incomplete_row(tmp_path, step2):
    info, metadata = step2
    path = write_tsv(tmp_path / "t.tsv", "sample_id\tgene_id\np1\t\n")
    result = imat_core.inspect_targets(path, info, metadata, "healthy")
    assert result["pairs"] == 0 and "at least one complete" in result["problems"][0]


def test_gurobi_status_without_probe():
    before = "gurobipy" in sys.modules
    status = imat_core.gurobi_status(probe=False)
    assert status["license_works"] is None and isinstance(status["package"], bool)
    assert ("gurobipy" in sys.modules) == before


def test_gurobi_status_missing_license_file(tmp_path):
    status = imat_core.gurobi_status(tmp_path / "gurobi.lic", probe=False)
    assert status["license_works"] is False and "not found" in status["message"]


def test_core_import_is_stdlib_only():
    import subprocess
    code = ("import sys, imat_core\n"
            "heavy = [m for m in ('pandas', 'numpy', 'cobra', 'troppo', 'cobamp', 'scipy', 'matplotlib') if m in sys.modules]\n"
            "print(heavy); sys.exit(1 if heavy else 0)")
    from conftest import ROOT
    assert subprocess.run([sys.executable, "-B", "-c", code], cwd=ROOT).returncode == 0


def test_mock_requires_env(monkeypatch):
    monkeypatch.delenv("IMAT_ALLOW_MOCK", raising=False)
    with pytest.raises(InputError, match="IMAT_ALLOW_MOCK=1"):
        imat_core.run_expression_only({}, "x", "MOCK", None)
    with pytest.raises(InputError, match="GUROBI or GLPK"):
        imat_core.check_solver("CPLEX")


def test_checkpoints_never_cross_solvers(tmp_path):
    from pipeline_common import find_checkpoint, write_checkpoint
    mock_dir, glpk_dir = tmp_path / "mock", tmp_path / "glpk"
    mock_dir.mkdir()
    glpk_dir.mkdir()
    write_checkpoint(mock_dir / "s1.json", {"fingerprint": "f", "reaction_count": 3, "solver": "MOCK",
                                            "kept_indices": [0], "objective": 1.0})
    assert find_checkpoint([mock_dir], "s1", "f", 3, "GLPK") is None
    assert find_checkpoint([mock_dir], "s1", "f", 3, "GUROBI") is None
    assert find_checkpoint([mock_dir], "s1", "f", 3, "MOCK")[1] == mock_dir / "s1.json"
    assert find_checkpoint([mock_dir], "s1", "other", 3, "MOCK") is None
    write_checkpoint(glpk_dir / "s1.json", {"fingerprint": "f", "reaction_count": 3, "solver": "GLPK",
                                            "kept_indices": [1], "objective": 1.0})
    assert find_checkpoint([mock_dir, glpk_dir], "s1", "f", 3, "GLPK")[1] == glpk_dir / "s1.json"
    write_checkpoint(glpk_dir / "s2.json", {"fingerprint": "f", "reaction_count": 3, "kept_indices": []})
    assert find_checkpoint([glpk_dir], "s2", "f", 3, "GUROBI") is not None  # legacy = Gurobi
    assert find_checkpoint([glpk_dir], "s2", "f", 3, "MOCK") is None


def test_mock_kept_is_deterministic():
    import numpy as np
    from pipeline_common import mock_imat_kept
    values = np.r_[np.linspace(0, 10, 900), [np.nan] * 100]
    first, second = mock_imat_kept(values, "abcdef01" * 8), mock_imat_kept(values, "abcdef01" * 8)
    assert np.array_equal(first, second)
    assert 0.3 < len(first) / len(values) < 0.5
    finite_kept = first[first < 900]
    assert finite_kept.mean() > 600  # high scores are kept preferentially
