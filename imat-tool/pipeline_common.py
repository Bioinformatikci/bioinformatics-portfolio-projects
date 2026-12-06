"""Shared Human-GEM scoring, iMAT, zeroing, and Fisher functions."""
from __future__ import annotations

import warnings
import hashlib
import json
import os
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
from cobamp.wrappers.cobra import COBRAModelObjectReader
from cobamp.core import linear_systems as cobamp_linear_systems
from cobra.util.array import create_stoichiometric_matrix
from scipy.stats import fisher_exact
from troppo.methods.reconstruction.imat import IMAT, IMATProperties


from common import MODEL as MODEL_PATH, normalise_gene_id, verify_model
from imat_core import mock_allowed

SEED = 20261010
ESSENTIAL_BOUNDS = {"MAR09034": (None, -0.01), "MAR09048": (None, -0.01), "MAR13082": (0.0001, None)}


def omitnan_min(values) -> float:
    """COBAMP-compatible AND: minimum among available gene scores."""
    present = [float(x) for x in values if pd.notna(x)]
    return min(present) if present else np.nan


def omitnan_max(values) -> float:
    """COBAMP-compatible OR: maximum among available gene scores."""
    present = [float(x) for x in values if pd.notna(x)]
    return max(present) if present else np.nan


def selected_solver(solver: str | None = None) -> str:
    """Use the selected Gurobi or GLPK interface for the current run.

    MOCK (tests/GUI development only, needs IMAT_ALLOW_MOCK=1) uses GLPK for model
    loading and replaces only the TROPPO iMAT solve with a deterministic fake.
    """
    solver = (solver if solver is not None else os.environ.get("IMAT_SOLVER", "GUROBI")).strip().upper()
    if solver == "MOCK":
        if not mock_allowed():
            raise ValueError("The MOCK solver is only available when IMAT_ALLOW_MOCK=1.")
        if "GLPK" not in cobamp_linear_systems.SOLVER_INTERFACES:
            raise RuntimeError("GLPK is unavailable. Install its system library and swiglpk.")
        cobamp_linear_systems.CUSTOM_DEFAULT_SOLVER = "GLPK"
        return solver
    if solver not in {"GUROBI", "GLPK"}:
        raise ValueError("IMAT_SOLVER must be GUROBI or GLPK.")
    if solver not in cobamp_linear_systems.SOLVER_INTERFACES:
        if solver == "GUROBI":
            raise RuntimeError(
                "Gurobi is unavailable. Install gurobipy==11.0.3 and activate a Gurobi "
                "license. GLPK (free) is supported but very slow on the full Human-GEM "
                "model; Gurobi is strongly recommended. To use it, run with IMAT_SOLVER=GLPK; "
                "alternate optimal reaction sets can differ from the Gurobi results."
            )
        raise RuntimeError("GLPK is unavailable. Install its system library and swiglpk.")
    cobamp_linear_systems.CUSTOM_DEFAULT_SOLVER = solver
    return solver


def load_model(solver: str | None = None):
    verify_model(MODEL_PATH)
    solver = selected_solver(solver)
    cobra.Configuration().solver = "glpk" if solver == "MOCK" else solver.lower()
    try:
        model = cobra.io.read_sbml_model(str(MODEL_PATH))
    except Exception as exc:
        # cobra reports a Gurobi start failure (e.g. an expired license) as an invalid SBML model.
        cause = exc.__cause__
        if cause is not None and type(cause).__module__.startswith("gurobipy"):
            raise RuntimeError(f"Gurobi could not start: {cause}. Check the Gurobi license (GRB_LICENSE_FILE "
                               "or ~/gurobi.lic), or run with GLPK.") from exc
        raise
    for reaction_id, (lower, upper) in ESSENTIAL_BOUNDS.items():
        reaction = model.reactions.get_by_id(reaction_id)
        if lower is not None:
            reaction.lower_bound = lower
        if upper is not None:
            reaction.upper_bound = upper
    return model


def zero_case_targets(before: pd.DataFrame, groups: pd.DataFrame, targets: pd.DataFrame, category: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    after = before.copy()
    case_samples = set(groups.loc[groups.group.eq("case"), "sample_id"].astype(str))
    audit = []
    for row in targets.itertuples(index=False):
        sample, gene = str(row.sample_id), normalise_gene_id(row.gene_id)
        if sample not in case_samples or sample not in after.columns or gene not in after.index:
            raise ValueError(f"Invalid {category} target: {sample}:{gene}")
        value = float(after.at[gene, sample])
        after.at[gene, sample] = 0.0
        audit.append({"sample_id": sample, "gene_id": gene, "category": category,
                      "value_before": value, "value_after": 0.0,
                      "status": "newly_zeroed" if value != 0 else "already_zero"})
    return after, pd.DataFrame(audit)


def validate_zeroing(before: pd.DataFrame, after: pd.DataFrame, groups: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    if not before.index.equals(after.index) or not before.columns.equals(after.columns):
        raise RuntimeError("Expression axes changed during zeroing.")
    allowed = np.zeros(before.shape, dtype=bool)
    row_number = {gene: i for i, gene in enumerate(before.index)}
    column_number = {sample: i for i, sample in enumerate(before.columns)}
    for target in targets.itertuples(index=False):
        allowed[row_number[normalise_gene_id(target.gene_id)], column_number[str(target.sample_id)]] = True
    changed = before.to_numpy() != after.to_numpy()
    controls = [column_number[s] for s in groups.loc[groups.group.eq("control"), "sample_id"].astype(str)]
    summary = pd.DataFrame([{
        "allowed_target_cells": int(allowed.sum()), "changed_cells": int(changed.sum()),
        "unauthorised_changed_cells": int((changed & ~allowed).sum()),
        "control_cells_changed": int(changed[:, controls].sum()),
        "zero_to_nonzero_cells": int(((before.to_numpy() == 0) & (after.to_numpy() != 0)).sum()),
        "targets_not_zero_after": int((after.to_numpy()[allowed] != 0).sum()),
    }])
    summary["passed"] = (summary.unauthorised_changed_cells.eq(0) & summary.control_cells_changed.eq(0)
                          & summary.zero_to_nonzero_cells.eq(0) & summary.targets_not_zero_after.eq(0))
    if not bool(summary.at[0, "passed"]):
        raise RuntimeError("Zeroing quality control failed.")
    return summary


def score_reactions(expression: pd.DataFrame, model, progress=None) -> pd.DataFrame:
    """COBAMP reaction scores per sample; progress(done, total) is called after each sample."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Could not normalize this rule: .*")
        reader = COBRAModelObjectReader(model, gpr_gene_parse_function=normalise_gene_id)
    scores = {}
    for number, sample in enumerate(expression.columns, 1):
        scores[sample] = reader.get_reaction_scores(expression[sample].dropna().to_dict(),
                                                    and_fx=omitnan_min, or_fx=omitnan_max)
        if progress is not None:
            progress(number, len(expression.columns))
    return pd.DataFrame(scores).replace({None: np.nan})


def score_fingerprint(values: np.ndarray, cutoffs: tuple[float, float]) -> str:
    """Fingerprint exactly the numeric iMAT input for one sample."""
    return hashlib.sha256(np.nan_to_num(np.asarray(values, dtype=np.float64), nan=-1.0).tobytes() +
                          np.asarray(cutoffs, dtype=np.float64).tobytes()).hexdigest()


def find_checkpoint(directories, sample: str, fingerprint: str, reaction_count: int,
                    solver: str) -> tuple[dict, Path] | None:
    """First checkpoint (in directory order) for exactly this iMAT input and solver.

    A checkpoint is only accepted when the numeric input fingerprint, the reaction
    count and the solver all match, so MOCK checkpoints are never used by GLPK or
    GUROBI runs (and vice versa). Checkpoints without a solver field predate GLPK
    support and were produced by Gurobi.
    """
    for directory in directories:
        if directory is None:
            continue
        candidate = Path(directory) / f"{sample}.json"
        if not candidate.is_file():
            continue
        try:
            with candidate.open(encoding="utf-8") as stream:
                potential = json.load(stream)
        except (OSError, ValueError):
            continue
        if (potential.get("fingerprint") == fingerprint
                and potential.get("reaction_count") == reaction_count
                and potential.get("solver", "GUROBI") == solver):
            return potential, candidate
    return None


def write_checkpoint(path: Path, payload: dict) -> None:
    temporary = path.with_suffix(".json.tmp")
    with temporary.open("w", encoding="utf-8") as stream:
        json.dump(payload, stream, separators=(",", ":"))
    temporary.replace(path)


def mock_imat_kept(values: np.ndarray, fingerprint: str) -> np.ndarray:
    """Deterministic stand-in for TROPPO iMAT (MOCK solver only; tests/GUI development).

    Keeps about 40% of reactions. Reactions with a score are kept when their
    within-sample score percentile plus a little noise is >= 0.6, so group
    differences in expression produce group differences in the kept sets.
    Reactions without a score are kept at random with probability 0.4.
    """
    rng = np.random.RandomState(int(fingerprint[:8], 16))
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    percentile = rng.uniform(0.0, 1.0, size=len(values))
    if finite.any():
        ranks = pd.Series(values[finite]).rank(method="average", pct=True).to_numpy()
        percentile[finite] = ranks + rng.normal(0.0, 0.05, size=int(finite.sum()))
    return np.flatnonzero(percentile >= 0.6)


def solve_imat_matrix(scores: pd.DataFrame, groups: pd.DataFrame, model, cutoffs: tuple[float, float],
                      checkpoint_dir: Path, reuse_from=None, solver: str | None = None,
                      log=print) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Solve (or reuse) one TROPPO iMAT vector per sample.

    reuse_from is None or a list of directories searched in order after checkpoint_dir. log receives one protocol line per sample:
    "<sample>: TROPPO iMAT n/N (source)" (parsed by the parent process).
    """
    solver = selected_solver(solver)
    reuse_dirs = [Path(directory) for directory in reuse_from or ()]
    reaction_ids = [reaction.id for reaction in model.reactions]
    scores = scores.reindex(reaction_ids)
    stoichiometry = None
    lower = np.array([reaction.lower_bound for reaction in model.reactions])
    upper = np.array([reaction.upper_bound for reaction in model.reactions])
    matrix = pd.DataFrame(0, index=reaction_ids, columns=groups.sample_id.astype(str), dtype=np.int8)
    diagnostics = []
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    low_cutoff, high_cutoff = cutoffs
    for number, sample in enumerate(matrix.columns, 1):
        values = scores[sample].to_numpy(dtype=float)
        fingerprint = score_fingerprint(values, cutoffs)
        checkpoint = checkpoint_dir / f"{sample}.json"
        found = find_checkpoint([checkpoint_dir, *reuse_dirs], sample, fingerprint, len(reaction_ids), solver)
        if found is not None:
            saved, location = found
            kept = np.asarray(saved["kept_indices"], dtype=int)
            objective = float(saved["objective"])
            status = "optimal"
            if location == checkpoint:
                source = "checkpoint"
            else:
                source = "reused"
                write_checkpoint(checkpoint, dict(saved, solver=solver))
        else:
            if solver == "MOCK":
                kept = mock_imat_kept(values, fingerprint)
                status = "optimal"
                objective = float(len(kept))
            else:
                if stoichiometry is None:
                    stoichiometry = create_stoichiometric_matrix(model, array_type="dense", dtype=np.float64)
                properties = IMATProperties(exp_vector=values, exp_thresholds=(low_cutoff, high_cutoff), tolerance=1e-8, epsilon=1)
                algorithm = IMAT(stoichiometry, lower, upper, properties)
                kept = np.asarray(algorithm.run(), dtype=int)
                status = algorithm.sol.status()
                if status != "optimal":
                    raise RuntimeError(f"{sample}: TROPPO iMAT status={status}")
                objective = float(algorithm.sol.objective_value())
            payload = {"sample_id": sample, "fingerprint": fingerprint, "reaction_count": len(reaction_ids),
                       "solver": solver,
                       "kept_indices": kept.tolist(), "objective": objective, "troppo_status": status}
            write_checkpoint(checkpoint, payload)
            source = "solved"
        matrix.iloc[kept, matrix.columns.get_loc(sample)] = 1
        # Same numbers as before: 0 when the sample has no finite score at all.
        has_scores = bool(np.isfinite(values).any())
        high_reactions = int((values >= high_cutoff).sum()) if has_scores else 0
        low_reactions = int(((values >= 0) & (values < low_cutoff)).sum()) if has_scores else 0
        diagnostics.append({"sample_id": sample, "group": groups.set_index("sample_id").at[sample, "group"],
                            "active_reactions": int(matrix[sample].sum()), "imat_objective": objective,
                            "high_reactions": high_reactions,
                            "low_reactions": low_reactions,
                            "troppo_status": status, "solver": solver,
                            "result_type": "reaction_matrix_no_gem", "source": source})
        log(f"{sample}: TROPPO iMAT {number}/{len(matrix.columns)} ({source})")
    matrix.index.name = "reaction_id"
    return matrix, pd.DataFrame(diagnostics)


def run_fisher(matrix: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    case = groups.loc[groups.group.eq("case"), "sample_id"].astype(str).tolist()
    control = groups.loc[groups.group.eq("control"), "sample_id"].astype(str).tolist()
    rows = []
    for reaction_id, values in matrix.iterrows():
        case_present, control_present = int(values[case].sum()), int(values[control].sum())
        odds, p_value = fisher_exact([[case_present, len(case) - case_present], [control_present, len(control) - control_present]])
        rows.append({"reaction_id": reaction_id, "case_present": case_present, "case_absent": len(case) - case_present,
                     "control_present": control_present, "control_absent": len(control) - control_present,
                     "odds_ratio": odds, "p_value": p_value})
    result = pd.DataFrame(rows).sort_values("p_value", kind="stable").reset_index(drop=True)
    result["p_adjusted_bh"] = _bh(result.p_value.to_numpy())
    return result


def _bh(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    ranked = p_values[order] * len(p_values) / np.arange(1, len(p_values) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result
