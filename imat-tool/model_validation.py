"""Verify the bundled Human-GEM 1.12.0 model before analysis."""
from __future__ import annotations

import hashlib
from pathlib import Path


EXPECTED_SHA256 = "53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"


def verify_model(path: Path) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"Human-GEM model is missing: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != EXPECTED_SHA256:
        raise ValueError(f"Human-GEM 1.12.0 SHA-256 mismatch: {path}")
