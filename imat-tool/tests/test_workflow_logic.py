"""Fast checks of the analysis logic; these need the pinned packages but no solver."""
from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from expression_only_workflow import internal_groups, read_metadata, split_samples
from pipeline_common import _bh, run_fisher, validate_zeroing, zero_ad_targets
from reporter_like import run_reporter_like
from target_zeroing_workflow import read_targets


SAMPLES = ["c1", "c2", "a1", "a2"]


def expression() -> pd.DataFrame:
    return pd.DataFrame(np.arange(1.0, 13.0).reshape(3, 4), columns=SAMPLES,
                        index=["ENSG1", "ENSG2", "ENSG3"])


def groups() -> pd.DataFrame:
    return pd.DataFrame({"sample_id": SAMPLES, "group": ["control", "control", "ad", "ad"]})


def write_tsv(folder: str, name: str, frame: pd.DataFrame) -> Path:
    path = Path(folder) / name
    frame.to_csv(path, sep="\t", index=False)
    return path


class Metadata(unittest.TestCase):
    def test_custom_case_label_maps_to_internal_schema(self) -> None:
        with tempfile.TemporaryDirectory() as folder:
            path = write_tsv(folder, "meta.tsv", groups().assign(
                group=["ctrl", "ctrl", "Parkinson", "Parkinson"]))
            parsed = read_metadata(path, SAMPLES)
        self.assertEqual(parsed.attrs["case_label"], "Parkinson")
        self.assertEqual(internal_groups(parsed).group.tolist(), ["control", "control", "ad", "ad"])

    def test_sample_mismatch_and_third_group_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as folder:
            mismatch = write_tsv(folder, "mismatch.tsv", groups().assign(sample_id=["c1", "c2", "a1", "x"]))
            third = write_tsv(folder, "third.tsv", groups().assign(group=["control", "control", "ad", "pd"]))
            with self.assertRaises(ValueError):
                read_metadata(mismatch, SAMPLES)
            with self.assertRaises(ValueError):
                read_metadata(third, SAMPLES)


class Workers(unittest.TestCase):
    def test_worker_count_controls_the_split(self) -> None:
        with mock.patch.dict(os.environ, {"IMAT_WORKERS": "2"}):
            self.assertEqual(split_samples(SAMPLES), [["c1", "c2"], ["a1", "a2"]])
            self.assertEqual(split_samples(["c1"]), [["c1"]])
        with mock.patch.dict(os.environ, {"IMAT_WORKERS": "1"}):
            self.assertEqual(split_samples(SAMPLES), [SAMPLES])
        with mock.patch.dict(os.environ, {"IMAT_WORKERS": "3"}):
            with self.assertRaises(ValueError):
                split_samples(SAMPLES)


class Zeroing(unittest.TestCase):
    def test_only_the_listed_case_cell_changes(self) -> None:
        before = expression()
        targets = pd.DataFrame({"sample_id": ["a1"], "gene_id": ["ENSG2.7"]})
        after, audit = zero_ad_targets(before, groups(), targets, "test")
        qc = validate_zeroing(before, after, groups(), targets)
        self.assertEqual(after.at["ENSG2", "a1"], 0.0)
        self.assertEqual(int((before.to_numpy() != after.to_numpy()).sum()), 1)
        self.assertEqual(audit.status.tolist(), ["newly_zeroed"])
        self.assertTrue(bool(qc.at[0, "passed"]))

    def test_control_change_fails_quality_control(self) -> None:
        before = expression()
        after = before.copy()
        after.at["ENSG1", "c1"] = 0.0
        targets = pd.DataFrame({"sample_id": ["a1"], "gene_id": ["ENSG1"]})
        with self.assertRaises(RuntimeError):
            validate_zeroing(before, after, groups(), targets)

    def test_target_file_rules(self) -> None:
        cases = {
            "control": pd.DataFrame({"sample_id": ["c1"], "gene_id": ["ENSG1"]}),
            "duplicate": pd.DataFrame({"sample_id": ["a1", "a1"], "gene_id": ["ENSG1", "ENSG1.2"]}),
            "unknown_gene": pd.DataFrame({"sample_id": ["a1"], "gene_id": ["ENSG9"]}),
        }
        with tempfile.TemporaryDirectory() as folder:
            for name, frame in cases.items():
                with self.subTest(name), self.assertRaises(ValueError):
                    read_targets(write_tsv(folder, f"{name}.tsv", frame), expression(), groups())
            valid = write_tsv(folder, "valid.tsv", pd.DataFrame({"sample_id": ["a2"], "gene_id": ["ENSG3.1"]}))
            self.assertEqual(read_targets(valid, expression(), groups()).gene_id.tolist(), ["ENSG3"])


class Statistics(unittest.TestCase):
    def test_benjamini_hochberg_values(self) -> None:
        adjusted = _bh(np.array([0.01, 0.04, 0.03, 0.2]))
        np.testing.assert_allclose(adjusted, [0.04, 0.0533333333, 0.0533333333, 0.2])

    def test_fisher_separates_perfectly_split_reaction(self) -> None:
        sample_groups = pd.DataFrame({
            "sample_id": [f"c{i}" for i in range(5)] + [f"a{i}" for i in range(5)],
            "group": ["control"] * 5 + ["ad"] * 5,
        })
        matrix = pd.DataFrame({
            sample: [int(sample.startswith("a")), 1] for sample in sample_groups.sample_id
        }, index=["split", "constant"])
        result = run_fisher(matrix, sample_groups).set_index("reaction_id")
        self.assertAlmostEqual(result.at["split", "p_value"], 2 / 252)
        self.assertEqual(result.at["constant", "p_value"], 1.0)

    def test_reporter_like_is_seeded(self) -> None:
        fisher = pd.DataFrame({
            "reaction_id": [f"R{i}" for i in range(6)], "ad_present": 1, "ad_absent": 1,
            "control_present": 1, "control_absent": 1, "odds_ratio": 1.0,
            "p_value": [0.001, 0.002, 0.003, 0.02, 0.03, 0.9],
        })
        annotation = pd.DataFrame({"reaction_id": [f"R{i}" for i in range(6)],
                                   "SUBSYSTEM": ["A", "A", "A", "B", "B", "B"]})
        with tempfile.TemporaryDirectory() as folder:
            fisher_path = write_tsv(folder, "fisher.tsv", fisher)
            annotation_path = write_tsv(folder, "annotation.tsv", annotation)
            tables = []
            for run in ("one", "two"):
                run_reporter_like(fisher_path, annotation_path, Path(folder) / run, 7)
                tables.append(pd.read_csv(Path(folder) / run / "reporter_like.tsv", sep="\t"))
        pd.testing.assert_frame_equal(tables[0], tables[1])
        self.assertEqual(sorted(tables[0].SUBSYSTEM), ["A", "B"])
        self.assertEqual(tables[0].set_index("SUBSYSTEM").at["A", "freq"], 3)


class DemoResults(unittest.TestCase):
    def test_summaries_match_their_tables(self) -> None:
        for stage in ("expression_only", "target_zeroed"):
            folder = ROOT / "demo_results" / stage
            summary = pd.read_csv(folder / "analysis_summary.tsv", sep="\t").iloc[0]
            fisher = pd.read_csv(folder / "fisher_all_reactions.tsv.gz", sep="\t")
            reporter = pd.read_csv(folder / "reporter_like_all_pathways.tsv", sep="\t")
            with self.subTest(stage):
                self.assertEqual(len(fisher), 13070)
                self.assertEqual(summary.fisher_raw_p_lt_0_05, fisher.p_value.lt(0.05).sum())
                self.assertEqual(summary.fisher_bh_p_lt_0_05, fisher.p_adjusted_bh.lt(0.05).sum())
                self.assertEqual(summary.reporter_corrected_p_lt_0_05,
                                 reporter.reporter_p_corrected.lt(0.05).sum())

    def test_controls_never_change(self) -> None:
        changes = pd.read_csv(ROOT / "demo_results" / "target_zeroed" / "sample_reaction_changes.tsv", sep="\t")
        controls = changes.loc[changes.group.eq("control")]
        self.assertEqual(len(controls), 10)
        self.assertEqual(int(controls[["reactions_gained", "reactions_lost"]].to_numpy().sum()), 0)
        edited = set(changes.loc[changes.reactions_gained.add(changes.reactions_lost).gt(0), "sample_id"])
        self.assertEqual(edited, {"ad_001", "ad_002"})


if __name__ == "__main__":
    unittest.main()
