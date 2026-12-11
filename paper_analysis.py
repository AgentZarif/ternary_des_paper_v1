#!/usr/bin/env python3
"""Independent QC, conformer-geometry and cost-sensitivity analysis for the DES study.

Consumes archived GFN2-xTB results. It performs data analysis only; it does not
model an extraction protocol or assign Cu-binding ability from isolated ligands.
"""
from __future__ import annotations
import argparse
import json
import math
import re
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd

HARTREE_TO_KCAL_MOL = 627.5094740631

def read_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed XYZ: {path}")
    n = int(lines[0].strip())
    atoms, coords = [], []
    for line in lines[2:2+n]:
        p = line.split()
        if len(p) < 4:
            raise ValueError(f"Malformed atom line in {path}: {line!r}")
        atoms.append(p[0].capitalize())
        coords.append([float(p[1]), float(p[2]), float(p[3])])
    if len(atoms) != n:
        raise ValueError(f"XYZ atom count mismatch in {path}")
    xyz = np.asarray(coords, dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError(f"Non-finite XYZ coordinates in {path}")
    return atoms, xyz

def kabsch_rmsd(mobile: np.ndarray, reference: np.ndarray) -> float:
    """Rigid-body RMSD with fixed atom correspondence; no symmetry permutation."""
    if mobile.shape != reference.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("Coordinate arrays must have matching (N, 3) shapes")
    if not len(mobile):
        raise ValueError("Cannot calculate RMSD for zero atoms")
    p, q = mobile-mobile.mean(0), reference-reference.mean(0)
    u, _, vt = np.linalg.svd(p.T @ q)
    correction = np.eye(3)
    correction[2, 2] = np.linalg.det(u @ vt)
    fitted = p @ (u @ correction @ vt)
    return float(np.sqrt(np.mean(np.sum((fitted-q)**2, axis=1))))

def intramolecular_oh_o_contacts(elements: list[str], xyz: np.ndarray) -> int:
    """Count O-H...O geometric contacts (not hydrogen-bond energies)."""
    oxy = [i for i, e in enumerate(elements) if e == "O"]
    hyd = [i for i, e in enumerate(elements) if e == "H"]
    count = 0
    for donor in oxy:
        for h in hyd:
            dh = xyz[donor] - xyz[h]
            d_oh = float(np.linalg.norm(dh))
            if not 0.70 <= d_oh <= 1.25:
                continue
            for acceptor in oxy:
                if acceptor == donor:
                    continue
                ha = xyz[acceptor] - xyz[h]
                d_ha = float(np.linalg.norm(ha))
                if not 1e-8 < d_ha <= 2.70:
                    continue
                cosine = float(np.dot(dh, ha)/(d_oh*d_ha))
                angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
                if angle >= 120.0:
                    count += 1
    return count

def _bool(value: Any) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)) and value in (0, 1):
        return bool(value)
    if isinstance(value, str) and value.strip().lower() in {"true", "false", "1", "0"}:
        return value.strip().lower() in {"true", "1"}
    raise ValueError(f"Cannot safely parse Boolean value: {value!r}")

def audit_xtb_outputs(results: Path, jobs: pd.DataFrame) -> dict[str, Any]:
    errors, warnings = [], []
    root = results / "xtb_jobs"
    for row in jobs.to_dict(orient="records"):
        rel = Path(str(row["ligand"])) / str(row["state"]) / f"conf_{int(row['conformer_number']):02d}"
        folder = root / rel
        needed = ["job_metadata.json", "input.xyz", "xtbopt.xyz", "stdout.log", "stderr.log"]
        missing = [x for x in needed if not (folder/x).is_file()]
        if missing:
            errors.append({"job": str(rel), "issue": "missing_files:" + ",".join(missing)})
            continue
        try:
            meta = json.loads((folder/"job_metadata.json").read_text())
            atom0, xyz0 = read_xyz(folder/"input.xyz")
            atom1, xyz1 = read_xyz(folder/"xtbopt.xyz")
            stdout = (folder/"stdout.log").read_text(errors="replace")
            stderr = (folder/"stderr.log").read_text(errors="replace").lower()
            if "normal termination of xtb" not in stderr:
                errors.append({"job": str(rel), "issue": "missing_normal_termination"})
            if not re.search(r"GEOMETRY OPTIMIZATION CONVERGED", stdout, re.I):
                errors.append({"job": str(rel), "issue": "missing_geometry_convergence"})
            if int(row["returncode"]) != 0 or _bool(row["timed_out"]):
                errors.append({"job": str(rel), "issue": "nonzero_exit_or_timeout"})
            if not _bool(row["optimization_converged"]) or not _bool(row["successful"]):
                errors.append({"job": str(rel), "issue": "job_not_marked_successful"})
            if atom0 != atom1 or len(xyz0) != len(xyz1):
                errors.append({"job": str(rel), "issue": "atom_identity_or_order_changed"})
            e_csv, e_meta = float(row["total_energy_hartree"]), float(meta["total_energy_hartree"])
            if not math.isclose(e_csv, e_meta, rel_tol=0.0, abs_tol=5e-8):
                errors.append({"job": str(rel), "issue": "energy_metadata_csv_mismatch"})
            for key in ("net_charge", "uhf_unpaired_electrons"):
                if int(meta[key]) != int(row[key]):
                    errors.append({"job": str(rel), "issue": key + "_metadata_csv_mismatch"})
            if _bool(meta.get("timed_out", False)):
                warnings.append({"job": str(rel), "issue": "metadata_timeout_flagged"})
        except Exception as exc:
            errors.append({"job": str(rel), "issue": f"audit_exception:{type(exc).__name__}:{exc}"})
    manifest_path = results/"xtb_run_manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    expected = int(manifest.get("jobs_attempted", len(jobs)))
    if expected != len(jobs):
        errors.append({"job": "manifest", "issue": f"manifest={expected}; rows={len(jobs)}"})
    failed_ids = {e["job"] for e in errors if e["job"] != "manifest"}
    return {
        "jobs_in_csv": int(len(jobs)), "jobs_audited": int(len(jobs)),
        "manifest_jobs_attempted": expected,
        "manifest_jobs_successful": int(manifest.get("jobs_successful", -1)),
        "jobs_passing_raw_output_checks": int(len(jobs)-len(failed_ids)),
        "error_count": len(errors), "warning_count": len(warnings),
        "errors": errors, "warnings": warnings,
        "checks": ["zero exit/no timeout", "normal xTB termination", "geometry convergence",
                   "metadata/CSV charge and energy agreement", "finite XYZ coordinates",
                   "input/optimized atom identity and order"],
    }

def build_geometry_tables(results: Path, jobs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    conf_rows, state_rows = [], []
    keys = ["ligand", "display_name", "state", "net_charge"]
    for (ligand, display, state, charge), group in jobs.groupby(keys, sort=True):
        entries = []
        for row in group.sort_values("conformer_number").to_dict(orient="records"):
            folder = results/"xtb_jobs"/str(ligand)/str(state)/f"conf_{int(row['conformer_number']):02d}"
            elements, xyz = read_xyz(folder/"xtbopt.xyz")
            heavy = np.asarray([i for i, e in enumerate(elements) if e != "H"], dtype=int)
            entries.append((row, elements, xyz, heavy))
        reference_elements = entries[0][1]
        if any(item[1] != reference_elements for item in entries):
            raise ValueError(f"Atom order differs within {ligand}/{state}")
        energies = np.asarray([float(item[0]["total_energy_hartree"]) for item in entries])
        excess = (energies-energies.min())*HARTREE_TO_KCAL_MOL
        rmsds = []
        for i in range(len(entries)):
            for j in range(i+1, len(entries)):
                rmsds.append(kabsch_rmsd(entries[i][2][entries[i][3]], entries[j][2][entries[j][3]]))
        contacts = []
        for idx, (row, elements, xyz, heavy) in enumerate(entries):
            hcount = intramolecular_oh_o_contacts(elements, xyz)
            contacts.append(hcount)
            conf_rows.append({
                "ligand": ligand, "display_name": display, "state": state,
                "net_charge": int(charge), "conformer_number": int(row["conformer_number"]),
                "energy_hartree": float(energies[idx]),
                "relative_energy_kcal_mol": float(excess[idx]),
                "energy_rank_within_state": int(np.sum(energies < energies[idx]-1e-12)+1),
                "heavy_atom_count": int(len(heavy)),
                "intramolecular_OH_O_contacts": int(hcount),
            })
        state_rows.append({
            "ligand": ligand, "display_name": display, "state": state,
            "net_charge": int(charge), "conformers": int(len(entries)),
            "min_energy_hartree": float(energies.min()),
            "max_energy_hartree": float(energies.max()),
            "energy_span_kcal_mol": float(excess.max()) if len(entries) > 1 else float("nan"),
            "median_relative_energy_kcal_mol": float(np.median(excess)),
            "median_pairwise_heavy_atom_RMSD_A": float(np.median(rmsds)) if rmsds else np.nan,
            "max_pairwise_heavy_atom_RMSD_A": float(max(rmsds)) if rmsds else np.nan,
            "mean_intramolecular_OH_O_contacts": float(np.mean(contacts)),
            "RMSD_note": "fixed atom order; not symmetry-corrected",
            "energy_note": "within same ligand identity and fixed formal charge state only",
        })
    return pd.DataFrame(conf_rows), pd.DataFrame(state_rows)

def cycles_to_benchmark(c1: float, loss: float, opex: float, copper_price: float) -> float:
    if c1 <= 0 or not 0 <= loss < 1 or opex < 0 or copper_price <= 0:
        raise ValueError("Invalid economic input")
    asymptote = loss*c1 + opex
    if asymptote >= copper_price:
        return math.inf
    return float(max(1, math.ceil((1-loss)*c1/(copper_price-opex-loss*c1)-1e-12)))

def build_tea_sensitivity(results: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    base = pd.read_csv(results/"tea_scenarios.csv")
    des_cost = float(base.iloc[0]["des_cost_usd_per_kg"])
    capacity = float(base.iloc[0]["loading_g_cu_per_kg_des"])
    copper_price, opex = 9.0, 1.5
    rows = []
    for utilization in range(10, 101, 5):
        loading = capacity*utilization/100.0
        c1 = des_cost/(loading/1000.0)
        for loss_pct in range(0, 16):
            loss = loss_pct/100.0
            nstar = cycles_to_benchmark(c1, loss, opex, copper_price)
            rows.append({
                "stoichiometric_utilization_pct": utilization,
                "loading_g_cu_per_kg_des": loading,
                "solvent_loss_pct_per_cycle": loss_pct,
                "initial_solvent_cost_usd_per_kg_Cu": c1,
                "asymptotic_cost_usd_per_kg_Cu": loss*c1+opex,
                "break_even_cycles": nstar if math.isfinite(nstar) else np.nan,
                "break_even_possible": math.isfinite(nstar),
                "assumed_copper_benchmark_usd_per_kg": copper_price,
                "assumed_OPEX_usd_per_kg_Cu": opex,
            })
    grid = pd.DataFrame(rows)
    assumptions = {
        "fresh_DES_cost_usd_per_kg": des_cost,
        "stoichiometric_capacity_g_Cu_per_kg_DES": capacity,
        "copper_benchmark_usd_per_kg": copper_price,
        "OPEX_usd_per_kg_Cu": opex,
        "model": "C_N = (c_DES/L) * (alpha + (1-alpha)/N) + OPEX",
        "status": "illustrative assumptions; not observed process economics or supplier quotations",
    }
    return grid, base, assumptions

def make_figures(states: pd.DataFrame, grid: pd.DataFrame, out: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figdir = out/"figures"
    figdir.mkdir(parents=True, exist_ok=True)
    ordered = states.loc[states["conformers"] > 1].sort_values("energy_span_kcal_mol")
    fig, ax = plt.subplots(figsize=(9, max(7, .22*len(ordered))))
    ax.barh([f"{r.display_name} ({r.state})" for r in ordered.itertuples()], ordered.energy_span_kcal_mol)
    ax.set_xlabel("Within-state sampled energy span (kcal mol$^{-1}$)")
    ax.set_title("GFN2-xTB conformer spans within fixed ligand microstates")
    ax.grid(axis="x", alpha=.25); fig.tight_layout()
    fig.savefig(figdir/"within_state_energy_spans.png", dpi=220); plt.close(fig)
    pivot = grid.pivot(index="solvent_loss_pct_per_cycle", columns="stoichiometric_utilization_pct", values="break_even_cycles")
    values = pivot.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(9, 5.8))
    im = ax.imshow(np.ma.masked_invalid(values), origin="lower", aspect="auto", interpolation="nearest", vmin=1, vmax=100)
    ax.set_xticks(range(len(pivot.columns)), [str(x) for x in pivot.columns])
    ax.set_yticks(range(len(pivot.index)), [str(x) for x in pivot.index])
    ax.set_xlabel("Utilization of the assumed 1:1 Cu:HBD bookkeeping capacity (%)")
    ax.set_ylabel("Assumed DES inventory loss per cycle (%)")
    ax.set_title("Reuse-cycle threshold at illustrative USD 9 kg$^{-1}$ Cu benchmark")
    fig.colorbar(im, ax=ax, label="Minimum cycles (values above 100 clipped)")
    for iy, ix in zip(*np.where(~np.isfinite(values))):
        ax.text(ix, iy, "×", ha="center", va="center", fontsize=8)
    fig.tight_layout(); fig.savefig(figdir/"tea_break_even_sensitivity.png", dpi=220); plt.close(fig)

def run_analysis(results: Path, out: Path) -> dict[str, Any]:
    jobs_path = results/"xtb_ligand_conformers.csv"
    if not jobs_path.exists():
        raise FileNotFoundError(jobs_path)
    jobs = pd.read_csv(jobs_path)
    required = {"ligand", "display_name", "state", "net_charge", "uhf_unpaired_electrons",
                "conformer_number", "returncode", "timed_out", "optimization_converged",
                "successful", "total_energy_hartree"}
    missing = sorted(required-set(jobs.columns))
    if missing:
        raise ValueError(f"Missing xTB job-table fields: {missing}")
    for col in ("timed_out", "optimization_converged", "successful"):
        jobs[col] = jobs[col].map(_bool)
    if jobs.duplicated(["ligand", "state", "conformer_number"]).any():
        raise ValueError("Duplicate ligand/state/conformer identifiers")
    if not np.isfinite(pd.to_numeric(jobs.total_energy_hartree, errors="coerce")).all():
        raise ValueError("Non-finite total energy in xTB job table")
    qc = audit_xtb_outputs(results, jobs)
    conf, states = build_geometry_tables(results, jobs)
    grid, scenarios, assumptions = build_tea_sensitivity(results)
    out.mkdir(parents=True, exist_ok=True)
    conf.to_csv(out/"conformer_geometry.csv", index=False)
    states.to_csv(out/"microstate_summary.csv", index=False)
    grid.to_csv(out/"tea_sensitivity_grid.csv", index=False)
    (out/"xtb_raw_output_audit.json").write_text(json.dumps(qc, indent=2)+"\n")
    (out/"tea_assumptions.json").write_text(json.dumps(assumptions, indent=2)+"\n")
    make_figures(states, grid, out)
    estimable_spans = states.loc[states["conformers"] > 1, "energy_span_kcal_mol"].dropna()
    report = {
        "xTB_raw_output_audit": qc,
        "ligand_count": int(jobs.ligand.nunique()),
        "microstate_count": int(jobs.groupby(["ligand", "state"]).ngroups),
        "optimization_count": int(len(jobs)),
        "conformer_count_distribution": {str(k): int(v) for k, v in states.conformers.value_counts().sort_index().items()},
        "microstates_with_multiple_conformers": int((states.conformers > 1).sum()),
        "microstates_with_single_conformer_span_not_estimable": int((states.conformers == 1).sum()),
        "energy_span_statistics_n": int(estimable_spans.size),
        "energy_span_median_kcal_mol": float(estimable_spans.median()),
        "energy_span_q75_kcal_mol": float(estimable_spans.quantile(.75)),
        "energy_span_q90_kcal_mol": float(estimable_spans.quantile(.90)),
        "energy_span_max_kcal_mol": float(estimable_spans.max()),
        "highest_span_state": states.loc[states.energy_span_kcal_mol.idxmax(), ["display_name", "state", "energy_span_kcal_mol"]].to_dict(),
        "tea_sensitivity_grid_rows": int(len(grid)),
        "tea_sensitivity_no_finite_break_even_rows": int((~grid.break_even_possible).sum()),
        "tea_assumptions": assumptions,
        "interpretation": [
            "Never compare absolute electronic energies between distinct ligands or charge states.",
            "RMSD uses fixed atom indexing and is not symmetry-corrected.",
            "O-H...O contacts are geometric descriptors, not hydrogen-bond energies.",
            "No Cu complexes, ligand-exchange energies, DES speciation, or extraction free energies are calculated.",
            "Economic results are conditional on illustrative inputs, not measurements or quotations."
        ],
    }
    (out/"paper_analysis_summary.json").write_text(json.dumps(report, indent=2)+"\n")
    if qc["error_count"]:
        raise RuntimeError(f"Raw xTB audit failed with {qc['error_count']} error(s)")
    print(json.dumps(report, indent=2))
    return report

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    run_analysis(args.results_dir, args.output_dir)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
