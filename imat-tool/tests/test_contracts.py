from __future__ import annotations

import csv
import gzip
import hashlib
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from control_labels import control_candidates
from model_validation import EXPECTED_SHA256, verify_model


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class RepositoryContract(unittest.TestCase):
    def test_committed_input_checksums(self) -> None:
        for raw in (ROOT / "input_checksums.sha256").read_text(encoding="utf-8").splitlines():
            expected, relative = raw.split("  ", 1)
            self.assertEqual(sha256(ROOT / relative), expected, relative)

    def test_model_identity(self) -> None:
        model = ROOT / "model" / "Human-GEM-1.12.0.xml"
        verify_model(model)
        self.assertEqual(sha256(model), EXPECTED_SHA256)

    def test_demo_sample_contract(self) -> None:
        with gzip.open(ROOT / "demo_data" / "expression_10_control_10_ad.tsv.gz",
                       "rt", encoding="utf-8", newline="") as stream:
            expression_header = next(csv.reader(stream, delimiter="\t"))
        with (ROOT / "demo_data" / "metadata_10_control_10_ad.tsv").open(
                encoding="utf-8", newline="") as stream:
            metadata = list(csv.DictReader(stream, delimiter="\t"))
        samples = expression_header[3:]
        self.assertEqual(samples, [row["sample_id"] for row in metadata])
        self.assertEqual(len(samples), 20)
        self.assertEqual(sum(row["group"] == "control" for row in metadata), 10)
        self.assertEqual(sum(row["group"] == "ad" for row in metadata), 10)

    def test_demo_targets_are_case_only(self) -> None:
        with (ROOT / "demo_data" / "metadata_10_control_10_ad.tsv").open(
                encoding="utf-8", newline="") as stream:
            groups = {row["sample_id"]: row["group"]
                      for row in csv.DictReader(stream, delimiter="\t")}
        with (ROOT / "demo_data" / "sample_gene_targets_example.tsv").open(
                encoding="utf-8", newline="") as stream:
            targets = list(csv.DictReader(stream, delimiter="\t"))
        self.assertGreater(len(targets), 0)
        self.assertTrue(all(groups[row["sample_id"]] == "ad" for row in targets))

    def test_control_label_detection(self) -> None:
        self.assertEqual(control_candidates(["Parkinson", "ctrl"]), ["ctrl"])
        self.assertEqual(control_candidates(["normal", "tumour"]), ["normal"])


if __name__ == "__main__":
    unittest.main()
