#!/usr/bin/env python3
"""Independent rarefaction and economic-feasibility analysis for the DES study.

The rarefaction analysis exhaustively enumerates every k-conformer subset within
an observed microstate. It quantifies recovery of that microstate's *observed*
energy range; it does not estimate the unobserved global conformational space.

The economic analysis recomputes cycle thresholds from the manuscript's
illustrative assumptions and derives the asymptotic feasibility boundary.
No chemical speciation, metal-binding, or extraction performance is inferred.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

HARTREE_TO_KCAL_MOL = 627.509474
REQUIRED_JOB_COLUMNS = {
    "ligand", "display_name", "state", "net_charge", "conformer_number",
    "returncode", "timed_out", "successful", "total_energy_hartree",
}


def _as_bool(value: Any) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return bool(value)
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def validate_job_table(jobs: pd.DataFrame) -> dict[str, Any]:
    missing = sorted(REQUIRED_JOB_COLUMNS - set(jobs.columns))
    if missing:
        raise ValueError(f"Missing required job columns: {missing}")
    if jobs.empty:
        raise ValueError("The xTB job table is empty")
    if jobs.duplicated(["ligand", "state", "conformer_number"]).any():
        raise ValueError("Duplicate ligand/state/conformer identifiers")
    energies = pd.to_numeric(jobs["total_energy_hartree"], errors="coerce")
    if not np.isfinite(energies.to_numpy(dtype=float)).all():
        raise ValueError("Non-finite total energies detected")
    returncodes = pd.to_numeric(jobs["returncode"], errors="coerce")
    timeouts = jobs["timed_out"].map(_as_bool)
    successes = jobs["successful"].map(_as_bool)
    failed = (returncodes != 0) | timeouts | (~successes)
    state_counts = jobs.groupby(["ligand", "state"]).size()
    if (state_counts > 10).any():
        raise ValueError("Unexpected state with more than ten conformers")
    return {
        "job_count": int(len(jobs)),
        "ligand_identity_count": int(jobs["ligand"].nunique()),
        "microstate_count": int(state_counts.size),
        "successful_jobs": int((~failed).sum()),
        "failed_jobs": int(failed.sum()),
        "singleton_microstates": int((state_counts == 1).sum()),
        "multi_conformer_microstates": int((state_counts > 1).sum()),
        "conformer_count_distribution": {
            str(k): int(v) for k, v in state_counts.value_counts().sort_index().items()
        },
        "median_runtime_seconds": (
            float(pd.to_numeric(jobs["elapsed_seconds"], errors="coerce").median())
            if "elapsed_seconds" in jobs else None
        ),
        "maximum_runtime_seconds": (
            float(pd.to_numeric(jobs["elapsed_seconds"], errors="coerce").max())
            if "elapsed_seconds" in jobs else None
        ),
    }


def exhaustive_rarefaction(jobs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Enumerate all k-subsets for every microstate with at least two conformers."""
    validate_job_table(jobs)
    state_rows: list[dict[str, Any]] = []
    for (ligand, display_name, state, charge), group in jobs.groupby(
        ["ligand", "display_name", "state", "net_charge"], sort=True
    ):
        group = group.sort_values("conformer_number")
        energies = group["total_energy_hartree"].to_numpy(dtype=float) * HARTREE_TO_KCAL_MOL
        n = len(energies)
        if n < 2:
            continue
        full_span = float(np.ptp(energies))
        if full_span <= 1e-12:
            # A zero full span is real but provides no scale for a recovery ratio.
            continue
        for k in range(2, n + 1):
            subset_spans = np.fromiter(
                (float(np.ptp(energies[list(indices)]))
                 for indices in itertools.combinations(range(n), k)),
                dtype=float,
            )
            state_rows.append({
                "ligand": ligand,
                "display_name": display_name,
                "state": state,
                "net_charge": int(charge),
                "available_conformers": int(n),
                "subset_size_k": int(k),
                "number_of_subsets": int(len(subset_spans)),
                "full_observed_span_kcal_mol": full_span,
                "mean_subset_span_kcal_mol": float(subset_spans.mean()),
                "median_subset_span_kcal_mol": float(np.median(subset_spans)),
                "mean_observed_range_recovery": float(subset_spans.mean() / full_span),
                "median_observed_range_recovery": float(np.median(subset_spans) / full_span),
            })
    by_state = pd.DataFrame(state_rows)
    if by_state.empty:
        raise ValueError("No microstates have at least two conformers with nonzero span")
    rows = []
    for k, group in by_state.groupby("subset_size_k", sort=True):
        values = group["mean_observed_range_recovery"].to_numpy(dtype=float)
        rows.append({
            "subset_size_k": int(k),
            "microstates_in_summary": int(len(group)),
            "total_subsets_enumerated": int(group["number_of_subsets"].sum()),
            "mean_state_recovery": float(values.mean()),
            "median_state_recovery": float(np.median(values)),
            "q25_state_recovery": float(np.quantile(values, 0.25)),
            "q75_state_recovery": float(np.quantile(values, 0.75)),
            "microstates_with_mean_recovery_ge_90pct": int((values >= 0.90).sum()),
            "fraction_of_states_ge_90pct": float((values >= 0.90).mean()),
            "interpretation": "recovery of each state’s finite observed sample range, not global conformational completeness",
        })
    summary = pd.DataFrame(rows)
    return summary, by_state


def cycles_to_benchmark(c1: float, loss: float, opex: float, benchmark: float) -> float:
    if c1 <= 0 or not 0 <= loss < 1 or opex < 0 or benchmark <= 0:
        raise ValueError("Invalid economic model input")
    asymptote = loss * c1 + opex
    if asymptote >= benchmark:
        return math.inf
    return float(max(1, math.ceil((1 - loss) * c1 / (benchmark - opex - loss * c1) - 1e-12)))


def economic_boundary(scenarios: pd.DataFrame, benchmark: float = 9.0,
                      opex: float = 1.5) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any], pd.DataFrame]:
    required = {"des_cost_usd_per_kg", "loading_g_cu_per_kg_des"}
    if not required.issubset(scenarios.columns):
        raise ValueError(f"Scenario file missing columns: {sorted(required-set(scenarios.columns))}")
    cost = float(scenarios.iloc[0]["des_cost_usd_per_kg"])
    capacity = float(scenarios.iloc[0]["loading_g_cu_per_kg_des"])
    if cost <= 0 or capacity <= 0 or benchmark <= opex:
        raise ValueError("Economics require positive cost/loading and benchmark > OPEX")

    selected_loadings = sorted({25.0, 45.0, round(capacity, 3)})
    loss_values = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15]
    rows = []
    for loading in selected_loadings:
        c1 = cost / (loading / 1000.0)
        max_loss = (benchmark - opex) / c1
        for loss_pct in loss_values:
            loss = loss_pct / 100.0
            asymptote = loss * c1 + opex
            nstar = cycles_to_benchmark(c1, loss, opex, benchmark)
            rows.append({
                "loading_g_cu_per_kg_medium": loading,
                "assumed_loss_pct_per_cycle": loss_pct,
                "initial_solvent_cost_usd_per_kg_cu": c1,
                "asymptotic_cost_usd_per_kg_cu": asymptote,
                "strict_maximum_loss_pct_for_any_finite_solution": max_loss * 100,
                "minimum_cycles": nstar if math.isfinite(nstar) else np.nan,
                "finite_break_even_exists": math.isfinite(nstar),
                "benchmark_usd_per_kg_cu": benchmark,
                "opex_usd_per_kg_cu": opex,
            })
    selected = pd.DataFrame(rows)

    # Rebuild the full 19 x 16 loading/loss grid from the stated inputs.
    grid_rows = []
    for utilization_pct in range(10, 101, 5):
        loading = capacity * utilization_pct / 100.0
        c1 = cost / (loading / 1000.0)
        for loss_pct in range(0, 16):
            loss = loss_pct / 100.0
            nstar = cycles_to_benchmark(c1, loss, opex, benchmark)
            grid_rows.append({
                "stoichiometric_utilization_pct": utilization_pct,
                "loading_g_cu_per_kg_des": loading,
                "solvent_loss_pct_per_cycle": loss_pct,
                "initial_solvent_cost_usd_per_kg_cu": c1,
                "asymptotic_cost_usd_per_kg_cu": loss * c1 + opex,
                "break_even_cycles": nstar if math.isfinite(nstar) else np.nan,
                "break_even_possible": math.isfinite(nstar),
                "assumed_copper_benchmark_usd_per_kg": benchmark,
                "assumed_opex_usd_per_kg_cu": opex,
            })
    grid = pd.DataFrame(grid_rows)

    loss_grid = np.arange(0, 15.0001, 1.0)
    boundary_rows = []
    for loss_pct in loss_grid:
        alpha = loss_pct / 100.0
        min_loading = 1000.0 * cost * alpha / (benchmark - opex)
        boundary_rows.append({
            "assumed_loss_pct_per_cycle": int(loss_pct),
            "minimum_loading_g_cu_per_kg_medium_for_finite_solution": min_loading,
            "fresh_medium_cost_usd_per_kg": cost,
            "benchmark_usd_per_kg_cu": benchmark,
            "opex_usd_per_kg_cu": opex,
            "boundary_type": "strict inequality: loading must be greater than this value",
        })
    boundary = pd.DataFrame(boundary_rows)
    assumptions = {
        "fresh_medium_cost_usd_per_kg": cost,
        "bookkeeping_capacity_g_cu_per_kg_medium": capacity,
        "copper_benchmark_usd_per_kg": benchmark,
        "variable_opex_usd_per_kg_cu": opex,
        "minimum_loading_formula_g_per_kg": "1000 * c_medium * alpha / (P_Cu - c_op)",
        "loss_ceiling_formula": "alpha_max = (P_Cu - c_op) / C1; finite solution requires alpha < alpha_max",
        "scope": "conditional arithmetic from illustrative assumptions; not a measured process model",
    }
    return selected, boundary, assumptions, grid


def make_figures(rarefaction: pd.DataFrame, grid: pd.DataFrame, out_dir: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    out_dir.mkdir(parents=True, exist_ok=True)
    # Rarefaction curve: across microstates, each state's all-subsets mean is one observation.
    x = rarefaction["subset_size_k"].to_numpy(dtype=int)
    med = rarefaction["median_state_recovery"].to_numpy(dtype=float) * 100
    lo = rarefaction["q25_state_recovery"].to_numpy(dtype=float) * 100
    hi = rarefaction["q75_state_recovery"].to_numpy(dtype=float) * 100
    fig, ax = plt.subplots(figsize=(8.3, 5.1))
    ax.fill_between(x, lo, hi, alpha=0.20, label="Interquartile range across microstates")
    ax.plot(x, med, marker="o", linewidth=2, label="Median state-level recovery")
    ax.axhline(90, linestyle="--", linewidth=1, label="90% observed-range reference")
    for xi, yi, n in zip(x, med, rarefaction["microstates_in_summary"]):
        ax.annotate(f"n={int(n)}", (xi, yi), xytext=(0, 8), textcoords="offset points",
                    ha="center", fontsize=8)
    ax.set(xlabel="Conformers included in a subset, k",
           ylabel="Recovered fraction of full observed energy span (%)",
           title="Exhaustive conformer-sampling rarefaction")
    ax.set_ylim(0, 108); ax.set_xticks(x); ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, fontsize=8); fig.tight_layout()
    fig.savefig(out_dir / "conformer_sampling_rarefaction.png", dpi=240)
    plt.close(fig)

    # Regenerate the economic heat map without clipping high finite cycle counts.
    pivot = grid.pivot(index="solvent_loss_pct_per_cycle",
                       columns="stoichiometric_utilization_pct",
                       values="break_even_cycles")
    values = pivot.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise ValueError("Economic sensitivity grid contains no finite break-even cases")
    vmax = float(finite.max())
    positive_min = max(1.0, float(finite.min()))
    fig, ax = plt.subplots(figsize=(10, 6.0))
    masked = np.ma.masked_invalid(values)
    image = ax.imshow(masked, origin="lower", aspect="auto", interpolation="nearest",
                      norm=LogNorm(vmin=positive_min, vmax=max(positive_min * 1.001, vmax)))
    ax.set_xticks(range(len(pivot.columns)), [str(int(v)) for v in pivot.columns])
    ax.set_yticks(range(len(pivot.index)), [str(int(v)) for v in pivot.index])
    ax.set_xlabel("Utilization of bookkeeping loading ceiling (%)")
    ax.set_ylabel("Assumed medium inventory loss per cycle (%)")
    ax.set_title("Reuse-cycle threshold: full finite range shown (log scale)")
    colorbar = fig.colorbar(image, ax=ax)
    colorbar.set_label("Minimum cycles to reach assumed benchmark (log scale)")
    for iy, ix in zip(*np.where(~np.isfinite(values))):
        ax.text(ix, iy, "×", ha="center", va="center", fontsize=8)
    ax.text(0.01, -0.16,
            f"Finite cases: {finite.size}; maximum finite threshold: {int(vmax):,} cycles; × = no finite solution.",
            transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / "tea_sensitivity_full_range.png", dpi=240, bbox_inches="tight")
    plt.close(fig)


def run(results_dir: Path, output_dir: Path) -> dict[str, Any]:
    jobs_path = results_dir / "xtb_ligand_conformers.csv"
    scenarios_path = results_dir / "tea_scenarios.csv"
    if not jobs_path.exists() or not scenarios_path.exists():
        raise FileNotFoundError(f"Expected {jobs_path} and {scenarios_path}")
    jobs = pd.read_csv(jobs_path)
    scenarios = pd.read_csv(scenarios_path)
    audit = validate_job_table(jobs)
    if audit["failed_jobs"]:
        raise RuntimeError(f"Found {audit['failed_jobs']} unsuccessful xTB jobs")
    rarefaction, rarefaction_by_state = exhaustive_rarefaction(jobs)
    selected, boundary, assumptions, grid = economic_boundary(scenarios)

    output_dir.mkdir(parents=True, exist_ok=True)
    rarefaction.to_csv(output_dir / "conformer_sampling_rarefaction.csv", index=False)
    rarefaction_by_state.to_csv(output_dir / "conformer_sampling_rarefaction_by_state.csv", index=False)
    selected.to_csv(output_dir / "economic_feasibility_selected_scenarios.csv", index=False)
    boundary.to_csv(output_dir / "economic_feasibility_loading_boundary.csv", index=False)
    grid.to_csv(output_dir / "economic_feasibility_sensitivity_grid.csv", index=False)
    make_figures(rarefaction, grid, output_dir)

    summary = {
        "dataset_audit": audit,
        "rarefaction": {
            "method": "exhaustive enumeration of all k-subsets within each microstate",
            "states_used": int(jobs.groupby(["ligand", "state"]).size().gt(1).sum()),
            "states_omitted_as_singletons": int(jobs.groupby(["ligand", "state"]).size().eq(1).sum()),
            "primary_metric": "mean subset range / full observed within-state range",
            "k2_median_recovery_pct": float(rarefaction.loc[rarefaction.subset_size_k.eq(2), "median_state_recovery"].iloc[0] * 100),
            "k4_median_recovery_pct": float(rarefaction.loc[rarefaction.subset_size_k.eq(4), "median_state_recovery"].iloc[0] * 100),
            "k6_median_recovery_pct": float(rarefaction.loc[rarefaction.subset_size_k.eq(6), "median_state_recovery"].iloc[0] * 100),
            "k6_q25_q75_pct": [
                float(rarefaction.loc[rarefaction.subset_size_k.eq(6), "q25_state_recovery"].iloc[0] * 100),
                float(rarefaction.loc[rarefaction.subset_size_k.eq(6), "q75_state_recovery"].iloc[0] * 100),
            ],
            "caveat": "The denominator is the observed range of the generated sample, not a converged global conformational range.",
        },
        "economic_feasibility": {
            **assumptions,
            "sensitivity_grid_cases": int(len(grid)),
            "finite_break_even_cases": int(grid["break_even_possible"].sum()),
            "no_finite_break_even_cases": int((~grid["break_even_possible"]).sum()),
            "median_finite_cycle_threshold": float(grid.loc[grid.break_even_possible, "break_even_cycles"].median()),
            "maximum_finite_cycle_threshold": int(grid["break_even_cycles"].max()),
            "minimum_loading_at_5pct_loss_g_per_kg": float(boundary.loc[boundary.assumed_loss_pct_per_cycle.eq(5), "minimum_loading_g_cu_per_kg_medium_for_finite_solution"].iloc[0]),
            "minimum_loading_at_8pct_loss_g_per_kg": float(boundary.loc[boundary.assumed_loss_pct_per_cycle.eq(8), "minimum_loading_g_cu_per_kg_medium_for_finite_solution"].iloc[0]),
            "strict_inequality_note": "At the boundary itself the asymptotic cost equals the benchmark, so no finite cycle count reaches or beats it.",
        },
        "claims_not_made": [
            "No claim that the candidate composition is an experimentally validated deep eutectic solvent.",
            "No claim of copper binding, extraction yield, or measured loading.",
            "No global conformational convergence claim from at most ten generated conformers.",
            "No probabilistic economic forecast from illustrative price, loss, loading, or OPEX inputs.",
        ],
    }
    (output_dir / "extended_research_analysis_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    run(args.results_dir, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())