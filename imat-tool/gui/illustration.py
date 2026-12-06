"""Illustrative (simulated) reporter-like result for the Example results page.

The real 4 vs 4 demo yields no pathway with corrected p < 0.05, so the Example results
page also shows what a significant result looks like. Everything here is a FIXED,
hand-written illustration in the same style as expression_only_workflow.plot_reporter.
It is not computed from any data and is labelled that way on the image and in the UI.

Run `python -m gui.illustration` to (re)generate the PNG; the GUI also creates it on
first use if it is missing.
"""
from __future__ import annotations

import os
from pathlib import Path

LABEL = "Simulated for illustration — not computed from this data."
PNG = Path(__file__).resolve().parent / "assets" / "illustrative_reporter_pathways.png"

# subsystem, reactions in subsystem, corrected reporter-like p (illustrative values)
ROWS: tuple[tuple[str, int, float], ...] = (
    ("Fatty acid oxidation", 524, 0.0004),
    ("Oxidative phosphorylation", 48, 0.0011),
    ("Glycolysis / Gluconeogenesis", 85, 0.0032),
    ("Tricarboxylic acid cycle and glyoxylate/dicarboxylate metabolism", 79, 0.0068),
    ("Fatty acid synthesis", 117, 0.0125),
    ("Cholesterol biosynthesis 1 (Bloch pathway)", 25, 0.0190),
    ("Purine metabolism", 186, 0.0310),
    ("Pyruvate metabolism", 67, 0.0420),
    ("Pentose phosphate pathway", 46, 0.0870),
    ("Sphingolipid metabolism", 152, 0.1400),
)


def generate(path: Path = PNG) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    rows = sorted(ROWS, key=lambda row: row[2])[::-1]
    names = [n if len(n) <= 58 else n[:55] + "..." for n, _, _ in rows]
    values = -np.log10([p for _, _, p in rows])
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.barh(names, values, color="#d6784c")
    ax.axvline(-np.log10(0.05), color="#173349", linestyle="--", label="Corrected p = 0.05")
    ax.set_xlabel("-log10(reporter-like corrected p-value)")
    ax.legend(frameon=False, loc="lower right")
    ax.set_title("ILLUSTRATION ONLY: reporter-like subsystem results", color="#9B2226", fontweight="bold")
    ax.text(0.5, 0.5, "SIMULATED", transform=ax.transAxes, fontsize=64, color="#9B2226", alpha=0.10,
            ha="center", va="center", rotation=18, fontweight="bold")
    ax.text(0.01, -0.12, LABEL, transform=ax.transAxes, fontsize=9, color="#9B2226", fontweight="bold")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)
    return path


def ensure() -> Path:
    """The illustration PNG; generated once if missing. A read-only install (AppImage)
    ships it pre-generated; otherwise it is cached in the writable state folder."""
    if PNG.is_file():
        return PNG
    from common import CACHE, FROZEN
    if FROZEN or not os.access(PNG.parent if PNG.parent.is_dir() else PNG.parent.parent, os.W_OK):
        cached = CACHE / PNG.name
        return cached if cached.is_file() else generate(cached)
    return generate()


if __name__ == "__main__":
    print(generate())
