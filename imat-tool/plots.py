"""Result figures for both stages (visual only; no numbers are computed here).

Figures are sized for a ~600 px wide GUI panel at 150 dpi. Colours: control
#2f7181, case #d6784c, reference lines #173349. User labels are shown everywhere.
"""
from __future__ import annotations

import textwrap
from functools import lru_cache
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker  # noqa: F401
import numpy as np
import pandas as pd

from expression_step import INDEX


CONTROL_COLOR = "#2f7181"
CASE_COLOR = "#d6784c"
LINE_COLOR = "#173349"
MUTED = "#6b7a86"
LIGHT_CASE = "#e8b8a0"
STYLE = {
    "font.size": 10, "axes.titlesize": 13, "axes.titleweight": "bold", "axes.labelsize": 11,
    "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#9aa5ad",
}
TOP_REACTIONS = 15
# Fisher and reporter figures are shown ~460 px wide in the GUI: 4.6 in at 150 dpi = 690 px,
# so a 10 pt tick (~21 px) displays at ~14 px and the 9 pt footnote at ~13 px.
NARROW = {"xtick.labelsize": 10, "ytick.labelsize": 10, "axes.labelsize": 11}
# Every figure uses the same tile width and fonts so tiles look consistent side by side.
WIDTH = 4.6
TILE = {**STYLE, **NARROW}
TOP_PATHWAYS = 12


def shorten(text: str, limit: int) -> str:
    text = str(text)
    return text if len(text) <= limit else text[:limit - 1].rstrip() + "…"


@lru_cache(maxsize=1)
def reaction_subsystem_names() -> dict[str, str]:
    """reaction_id -> subsystem name(s) from the bundled Human-GEM index."""
    index = pd.read_csv(INDEX, sep="\t", compression="gzip", usecols=["reaction_id", "subsystems"])
    return {str(reaction): ("" if pd.isna(names) else str(names).replace(";", " / "))
            for reaction, names in zip(index.reaction_id, index.subsystems)}


def finish(fig: plt.Figure, path: Path, title: str, subtitle: str | None = None, footnote: str | None = None,
           legend: tuple[list, list] | None = None, legend_columns: int = 3) -> None:
    """Figure-level header (title + subtitle lines), optional legend and footnote, then save.

    Everything is anchored to the figure, so long texts never run past the image edge.
    """
    height_pt = fig.get_figheight() * 72
    width_pt = fig.get_figwidth() * 72 * 0.97
    top = 1 - 6 / height_pt
    fig.text(0.015, top, title, fontsize=13, fontweight="bold", color="#111111", ha="left", va="top")
    header = 13 * 1.45 + 6
    if subtitle:
        lines = [part for line in subtitle.splitlines() for part in textwrap.wrap(line, int(width_pt / (9.5 * 0.56)))]
        fig.text(0.015, top - 13 * 1.45 / height_pt, "\n".join(lines), fontsize=9.5, color=MUTED,
                 ha="left", va="top", linespacing=1.3)
        header += len(lines) * 9.5 * 1.32
    bottom = 4.0
    if footnote:
        lines = textwrap.wrap(footnote, int(width_pt / (8.5 * 0.56)))
        fig.text(0.015, 4 / height_pt, "\n".join(lines), fontsize=8.5, color=MUTED, ha="left", va="bottom",
                 linespacing=1.25)
        bottom += len(lines) * 8.5 * 1.3 + 4
    if legend is not None:
        handles, labels = legend
        rows = -(-len(labels) // legend_columns)
        fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, bottom / height_pt),
                   ncol=legend_columns, frameon=False, fontsize=9.5, handlelength=1.6, columnspacing=1.4)
        bottom += rows * 9.5 * 1.6 + 6
    fig.tight_layout(rect=(0, bottom / height_pt, 1, 1 - (header + 4) / height_pt))
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def _empty_panel(ax, headline: str, detail: str) -> None:
    ax.set_axis_off()
    ax.add_patch(plt.Rectangle((0.04, 0.2), 0.92, 0.6, transform=ax.transAxes, facecolor="#f4f6f7",
                               edgecolor="#c9d1d6", linewidth=1.0, linestyle=(0, (4, 3))))
    ax.text(0.5, 0.64, "\n".join(textwrap.wrap(headline, 32)), transform=ax.transAxes, ha="center", va="center", fontsize=12,
            color=LINE_COLOR, fontweight="bold")
    ax.text(0.5, 0.36, "\n".join(textwrap.wrap(detail, 44)), transform=ax.transAxes, ha="center",
            va="center", fontsize=10, color=MUTED)


def _patch(color: str):
    return plt.Rectangle((0, 0), 1, 1, color=color)


def _dashed():
    return plt.Line2D([0], [0], color=LINE_COLOR, linestyle="--", linewidth=1.1)


def plot_activity(summary: pd.DataFrame, path: Path, control_label: str, case_label: str) -> None:
    """Active reactions per sample by group (summary.group uses internal case/control)."""
    with plt.rc_context(TILE):
        fig, ax = plt.subplots(figsize=(WIDTH, 5.0))
        handles, labels = [], []
        for position, (group, label, color) in enumerate((("control", control_label, CONTROL_COLOR),
                                                          ("case", case_label, CASE_COLOR)), 1):
            values = summary.loc[summary.group.eq(group), "active_reactions"].to_numpy()
            ax.boxplot(values, positions=[position], widths=0.45, showfliers=False,
                       medianprops={"color": LINE_COLOR, "linewidth": 1.6})
            jitter = np.linspace(-0.08, 0.08, len(values)) if len(values) > 1 else np.zeros(len(values))
            handles.append(ax.scatter(position + jitter, values, color=color, alpha=0.85, s=34, zorder=3))
            labels.append(f"{label} (n={len(values)})")
        ax.set_xticks([1, 2], [control_label, case_label])
        ax.set_xlim(0.4, 2.6)
        ax.set_ylabel("Active reactions per sample")
        ax.grid(axis="y", alpha=0.25)
        finish(fig, path, "Expression-only iMAT reaction activity",
               f"Active reactions per sample: {control_label} versus {case_label}",
               "Each dot is one sample; boxes show median and quartiles. "
               "Interpret contrasts in the context of the supplied cohort.", (handles, labels), 2)


def _p_text(value: float) -> str:
    return f"{value:.3g}" if value >= 1e-3 else f"{value:.2e}"


def plot_fisher(fisher: pd.DataFrame, path: Path, case_label: str = "case", control_label: str = "control",
                reaction_filter: str = "raw") -> None:
    """Top reactions by Fisher raw p (same selection as before), coloured by direction."""
    top = fisher.nsmallest(TOP_REACTIONS, "p_value")
    significant = int(fisher.p_value.lt(0.05).sum())
    names = reaction_subsystem_names()
    labels = [f"{reaction} · {shorten(names.get(str(reaction), ''), 18)}" if names.get(str(reaction))
              else str(reaction) for reaction in top.reaction_id]
    if "case_minus_control_activity" in top.columns:
        difference = top.case_minus_control_activity.to_numpy(dtype=float)
    else:
        difference = np.zeros(len(top))
    colors = [CASE_COLOR if value > 0 else CONTROL_COLOR if value < 0 else MUTED for value in difference]

    if significant:
        subtitle = f"{min(len(top), significant)} of {significant} reactions with raw p < 0.05 shown"
    else:
        subtitle = "No reaction reaches raw p < 0.05; the smallest p-values are shown"
    if len(top):
        cut = float(top.p_value.max())
        tied = int(np.isclose(fisher.p_value.to_numpy(dtype=float), cut, rtol=1e-12, atol=0).sum())
        if tied > int(np.isclose(top.p_value.to_numpy(dtype=float), cut, rtol=1e-12, atol=0).sum()):
            subtitle += f"\n{tied} reactions tie at p = {_p_text(cut)}; the order among tied reactions is arbitrary"
    if reaction_filter == "bh":
        subtitle += f"\nBH-adjusted p < 0.05: {int(fisher.p_adjusted_bh.lt(0.05).sum())} reactions"

    with plt.rc_context(TILE):
        fig, ax = plt.subplots(figsize=(WIDTH, 5.8))
        y = np.arange(len(top))[::-1]
        ax.barh(y, -np.log10(top.p_value.clip(lower=1e-300).to_numpy(dtype=float)), color=colors, height=0.7)
        ax.set_yticks(y, labels)
        ax.axvline(-np.log10(0.05), color=LINE_COLOR, linestyle="--", linewidth=1.1)
        ax.set_xlabel("−log10 raw p (Fisher)")
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        ax.grid(axis="x", alpha=0.25)
        legend = ([_patch(CASE_COLOR), _patch(CONTROL_COLOR), _dashed()],
                  [f"more active in {case_label}", f"more active in {control_label}", "raw p = 0.05"])
        finish(fig, path, "Top reaction-level Fisher contrasts", subtitle,
               f"Two-sided Fisher test, {case_label} versus {control_label}. "
               "Labels: Human-GEM reaction ID · subsystem.", legend, 2)


def plot_reporter(reporter: pd.DataFrame, path: Path, input_reactions: int | None = None,
                  reaction_filter: str = "raw") -> None:
    valid = reporter.dropna(subset=["reporter_p_corrected"]).nsmallest(TOP_PATHWAYS, "reporter_p_corrected").iloc[::-1]
    rule = "BH-adjusted p < 0.05" if reaction_filter == "bh" else "raw p < 0.05"
    footnote = f"Python reporter-like method; altered reactions = Fisher {rule}; 1,000 permutations."
    if input_reactions is not None:
        footnote += f" Altered reactions used: {input_reactions}."
    with plt.rc_context(TILE):
        if valid.empty:
            fig, ax = plt.subplots(figsize=(WIDTH, 3.6))
            headline = "No reporter-like pathway could be scored"
            if input_reactions == 0:
                detail = f"No reaction had Fisher {rule}, so there was nothing to aggregate into subsystems."
            elif len(reporter):
                headline = "No reporter-like pathway could be tested"
                detail = (f"Every altered reaction had the same Fisher p-value, so permutation cannot test any of "
                          f"the {len(reporter)} subsystems. More samples per group are needed.")
            else:
                detail = "No subsystem had enough altered reactions to be scored."
            _empty_panel(ax, headline, detail)
            finish(fig, path, "Reporter-like subsystem results", "This is an expected outcome, not an error.",
                   footnote)
            return
        fig, ax = plt.subplots(figsize=(WIDTH, 5.4))
        significant = int(reporter.reporter_p_corrected.lt(0.05).sum())
        names = [shorten(name, 26) for name in valid.subsystem.astype(str)]
        values = -np.log10(valid.reporter_p_corrected.clip(lower=1e-300).to_numpy(dtype=float))
        colors = [CASE_COLOR if p < 0.05 else LIGHT_CASE for p in valid.reporter_p_corrected]
        ax.barh(names, values, color=colors, height=0.7)
        ax.axvline(-np.log10(0.05), color=LINE_COLOR, linestyle="--", linewidth=1.1)
        ax.set_xlabel("−log10 corrected p")
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        ax.grid(axis="x", alpha=0.25)
        legend = ([_patch(CASE_COLOR), _patch(LIGHT_CASE), _dashed()],
                  ["corrected p < 0.05", "not significant", "corrected p = 0.05"])
        finish(fig, path, "Reporter-like subsystem results",
               f"{len(valid)} of {len(reporter)} scored subsystems shown; {significant} with corrected p < 0.05",
               footnote, legend, 2)


def plot_zeroing_activity(before: pd.Series, after: pd.Series, groups: pd.DataFrame, path: Path,
                          control_label: str, case_label: str) -> None:
    """Paired before/after active reactions per case sample; controls as unchanged reference.

    before/after: active reactions per sample; groups: sample_id + internal group.
    """
    cases = groups.loc[groups.group.eq("case"), "sample_id"].astype(str).tolist()
    controls = groups.loc[groups.group.eq("control"), "sample_id"].astype(str).tolist()
    with plt.rc_context(TILE):
        fig, ax = plt.subplots(figsize=(WIDTH, 5.4))
        handles = []
        for sample in controls:
            line, = ax.plot([0, 1], [before[sample], after[sample]], color=CONTROL_COLOR, alpha=0.4,
                            linewidth=1.2, marker="o", markersize=4)
        if controls:
            handles.append(line)
        for sample in cases:
            line, = ax.plot([0, 1], [before[sample], after[sample]], color=CASE_COLOR, alpha=0.9, linewidth=1.8,
                            marker="o", markersize=6, zorder=3)
        if cases:
            handles.append(line)
        if len(cases) <= 12:
            for sample in cases:
                ax.annotate(sample, (1, after[sample]), xytext=(6, 0), textcoords="offset points",
                            va="center", fontsize=8.5, color=LINE_COLOR)
        ax.set_xticks([0, 1], ["Expression-only", "After zeroing"])
        ax.set_xlim(-0.25, 1.45)
        ax.set_ylabel("Active reactions per sample")
        ax.grid(axis="y", alpha=0.25)
        labels = ([f"{control_label} (unchanged reference)"] if controls else []) + ([case_label] if cases else [])
        changed = sum(int(before[sample] != after[sample]) for sample in cases)
        finish(fig, path, "Active reactions before and after zeroing",
               f"{changed} of {len(cases)} {case_label} samples changed their active-reaction count",
               f"Only the listed {case_label} sample-gene values were set to 0; "
               f"{control_label} vectors are reused unchanged.", (handles, labels), 2)


def plot_zeroing_changes(changes: pd.DataFrame, case_samples: list[str], path: Path, case_label: str) -> None:
    """Reactions gained (up) and lost (down) per case sample after zeroing."""
    data = changes.set_index("sample_id").loc[case_samples]
    x = np.arange(len(data))
    with plt.rc_context(TILE):
        fig, ax = plt.subplots(figsize=(WIDTH, 5.0))
        gained = data.reactions_gained.to_numpy(dtype=float)
        lost = data.reactions_lost.to_numpy(dtype=float)
        up = ax.bar(x, gained, color=CASE_COLOR, width=0.6)
        down = ax.bar(x, -lost, color=LINE_COLOR, width=0.6)
        ax.axhline(0, color="#9aa5ad", linewidth=0.8)
        span = max(1.0, float(np.max(np.r_[gained, lost])) if len(data) else 1.0)
        if len(data) <= 20:
            for position, plus, minus in zip(x, gained, lost):
                if plus == 0 and minus == 0:
                    ax.text(position, span * 0.02, "no change", ha="center", va="bottom", fontsize=8.5, color=MUTED)
                    continue
                ax.text(position, plus + span * 0.02, f"+{int(plus)}", ha="center", va="bottom", fontsize=8.5)
                ax.text(position, -minus - span * 0.02, f"−{int(minus)}", ha="center", va="top", fontsize=8.5)
        ax.set_ylim(-span * 1.2, span * 1.2)
        rotate = len(data) > 4
        ax.set_xticks(x, [shorten(sample, 14) for sample in data.index],
                      rotation=45 if rotate else 0, ha="right" if rotate else "center")
        ax.set_ylabel("Reactions changed")
        ax.grid(axis="y", alpha=0.25)
        total = int((gained + lost).sum())
        finish(fig, path, f"Reaction changes per {case_label} sample",
               f"{total} reaction state changes across {len(data)} {case_label} samples",
               "Compared with the expression-only vector of the same sample.",
               ([up, down], ["gained (inactive → active)", "lost (active → inactive)"]), 1)


# --------------------------------------------------------------------------- whole-stage figure sets

EXPRESSION_FIGURES = ("active_reactions.png", "fisher_reactions.png", "reporter_pathways.png")
ZEROED_FIGURES = ("active_reactions_before_after.png", "reaction_changes.png", "fisher_reactions.png",
                  "reporter_pathways.png")


def draw_expression_figures(folder: Path, summary: pd.DataFrame, fisher: pd.DataFrame, reporter: pd.DataFrame,
                            input_reactions: int, case_label: str, control_label: str,
                            reaction_filter: str = "raw", report=None) -> None:
    """The three expression-only figures. summary.group uses internal case/control."""
    folder.mkdir(parents=True, exist_ok=True)
    report = report or (lambda done, total: None)
    report(0, 3)
    plot_activity(summary, folder / "active_reactions.png", control_label, case_label)
    report(1, 3)
    plot_fisher(fisher, folder / "fisher_reactions.png", case_label, control_label, reaction_filter)
    report(2, 3)
    plot_reporter(reporter, folder / "reporter_pathways.png", input_reactions, reaction_filter)
    report(3, 3)


def draw_zeroed_figures(folder: Path, changes: pd.DataFrame, groups: pd.DataFrame, fisher: pd.DataFrame,
                        reporter: pd.DataFrame, input_reactions: int, case_label: str, control_label: str,
                        reaction_filter: str = "raw", report=None) -> None:
    """The four target-zeroed figures. changes: sample_reaction_changes table; groups: internal labels."""
    folder.mkdir(parents=True, exist_ok=True)
    report = report or (lambda done, total: None)
    per_sample = changes.assign(sample_id=changes.sample_id.astype(str)).set_index("sample_id")
    case_samples = groups.loc[groups.group.eq("case"), "sample_id"].astype(str).tolist()
    report(0, 4)
    plot_zeroing_activity(per_sample.active_before, per_sample.active_after, groups,
                          folder / "active_reactions_before_after.png", control_label, case_label)
    report(1, 4)
    plot_zeroing_changes(changes.assign(sample_id=changes.sample_id.astype(str)), case_samples,
                         folder / "reaction_changes.png", case_label)
    report(2, 4)
    plot_fisher(fisher, folder / "fisher_reactions.png", case_label, control_label, reaction_filter)
    report(3, 4)
    plot_reporter(reporter, folder / "reporter_pathways.png", input_reactions, reaction_filter)
    report(4, 4)
