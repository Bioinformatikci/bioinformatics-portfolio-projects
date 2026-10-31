"""Recognize common control group labels without analysis dependencies."""
from __future__ import annotations


CONTROL_NAMES = {"control", "controls", "control group", "ctrl", "ctrl group",
                 "healthy", "healthy control", "healthy controls", "normal", "normals",
                 "unaffected", "reference"}


def control_candidates(labels: list[str]) -> list[str]:
    return [label for label in labels
            if label.strip().casefold().replace("_", " ").replace("-", " ") in CONTROL_NAMES]
