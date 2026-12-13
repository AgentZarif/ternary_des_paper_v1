#!/usr/bin/env python3
"""Validate manuscript metadata, math delimiters, and live Cu dataset consistency."""
from __future__ import annotations

import csv
import json
import statistics
import sys
from pathlib import Path

path = Path(sys.argv[1] if len(sys.argv) > 1 else "manuscript.md").resolve()
text = path.read_text(encoding="utf-8")
root = path.parent
errors: list[str] = []

for needle, message in [
    (r"\(", r"raw \( delimiter found; use dollar math delimiters"),
    (r"\)", r"raw \) delimiter found; use dollar math delimiters"),
    (r"\[", r"raw \[ delimiter found; use dollar math delimiters"),
    (r"\]", r"raw \] delimiter found; use dollar math delimiters"),
]:
    if needle in text:
        errors.append(message)
if "O-HO" in text:
    errors.append("legacy O-HO typography found; use O···H–O")
if "**Hasanul H. Zarif**" not in text:
    errors.append("author name missing")
if "Independent Researcher, Sylhet, Bangladesh" not in text:
    errors.append("author affiliation missing")
if "189 geometries" not in text:
    errors.append("original 189-conformer dataset reference missing")
if "5,207" not in text:
    errors.append("original rarefaction dataset reference missing")
if "copper_substitution_energy_comparison.png" not in text:
    errors.append("Cu substitution-energy figure is not embedded")
if not (root / "ternary_des_paper_v1" / "results" / "copper_competition" / "copper_substitution_energy_comparison.png").is_file():
    errors.append("Cu substitution-energy figure file is missing")

data_dir = root / "ternary_des_paper_v1" / "results" / "copper_competition"
try:
    summary = json.loads((data_dir / "copper_competition_summary.json").read_text(encoding="utf-8"))
    audit = json.loads((data_dir / "audit" / "copper_job_audit_summary.json").read_text(encoding="utf-8"))
    with (data_dir / "copper_competition_best_by_microstate.csv").open(newline="", encoding="utf-8") as f:
        best_rows = list(csv.DictReader(f))
    with (data_dir / "copper_ON_contacts_le_2p60A.csv").open(newline="", encoding="utf-8") as f:
        contact_rows = list(csv.DictReader(f))

    aqua_values = [float(r["best_deltaE_aqua_exchange_kcal_mol"]) for r in best_rows
                   if r.get("best_deltaE_aqua_exchange_kcal_mol", "").strip()]
    chloride_values = [float(r["best_deltaE_chloride_exchange_kcal_mol"]) for r in best_rows
                       if r.get("best_deltaE_chloride_exchange_kcal_mol", "").strip()]
    family: dict[tuple[str, bool, str], int] = {}
    for row in contact_rows:
        key = (row["model"], row["is_ligand_donor"].lower() == "true", row["donor_element"])
        family[key] = family.get(key, 0) + 1

    def fmt(value: float) -> str:
        return f"{value:+.2f}".replace("-", "−")

    expected = [
        f'{summary["successful_aqua_complexes"]}/172',
        f'{summary["successful_chloride_complexes"]}/172',
        f'{summary["successful_aqua_complexes"] + summary["successful_chloride_complexes"]}/344',
        str(audit["job_directories_found"]),
        str(audit["converged_jobs"]),
        str(audit["missing_optimized_xyz_jobs"]),
        str(audit["incomplete_log_jobs"]),
        str(audit["not_converged_jobs"]),
        str(audit["Cu_O_N_contacts_all_available_optimized_xyz_within_2p60A"]["total"]),
        str(audit["Cu_O_N_contacts_converged_jobs_within_2p60A"]["total"]),
        str(audit["Cu_O_N_contacts_nonconverged_or_incomplete_jobs_within_2p60A"]["total"]),
        fmt(statistics.median(aqua_values)),
        fmt(statistics.median(chloride_values)),
        fmt(min(aqua_values)),
        fmt(max(aqua_values)),
        fmt(min(chloride_values)),
        fmt(max(chloride_values)),
    ]
    for token in expected:
        if token not in text:
            errors.append(f"manuscript is missing current Cu dataset value: {token}")

    contact_expectations = {
        "aqua accepted contact pairs": sum(v for (model, _, _), v in family.items() if model == "aqua"),
        "chloride accepted contact pairs": sum(v for (model, _, _), v in family.items() if model == "chloride"),
        "aqua ligand O contacts": family.get(("aqua", True, "O"), 0),
        "aqua ligand N contacts": family.get(("aqua", True, "N"), 0),
        "aqua spectator O contacts": family.get(("aqua", False, "O"), 0),
        "chloride ligand O contacts": family.get(("chloride", True, "O"), 0),
        "chloride ligand N contacts": family.get(("chloride", True, "N"), 0),
    }
    for label, value in contact_expectations.items():
        if str(value) not in text:
            errors.append(f"manuscript is missing current {label}: {value}")

    # Check exact rendered rows in Table 5, not merely the presence of numbers elsewhere.
    exact_table_rows = [
        "| Candidate donor-site optimizations | 172 | 172 |",
        f'| Converged complex optimizations | {summary["successful_aqua_complexes"]} | {summary["successful_chloride_complexes"]} |',
        f'| Total accepted Cu–O/N contacts ≤2.60 Å | {contact_expectations["aqua accepted contact pairs"]} | {contact_expectations["chloride accepted contact pairs"]} |',
        f'| Ligand Cu–O contacts ≤2.60 Å | {contact_expectations["aqua ligand O contacts"]} | {contact_expectations["chloride ligand O contacts"]} |',
        f'| Ligand Cu–N contacts ≤2.60 Å | {contact_expectations["aqua ligand N contacts"]} | {contact_expectations["chloride ligand N contacts"]} |',
        f'| Spectator-water Cu–O contacts ≤2.60 Å | {contact_expectations["aqua spectator O contacts"]} | 0 |',
        f'| Eligible microstates contributing to median | {len(aqua_values)} | {len(chloride_values)} |',
        f'| Median best-site ΔE across eligible microstates (kcal mol⁻¹) | {fmt(statistics.median(aqua_values))} | {fmt(statistics.median(chloride_values))} |',
    ]
    for row in exact_table_rows:
        if row not in text:
            errors.append(f"Table 5 is missing or mismatches current result row: {row}")
    if len(contact_rows) != summary["contact_pairs_le_2p60A"]:
        errors.append("accepted contact CSV row count disagrees with calculation summary")
    if audit["Cu_O_N_contacts_converged_jobs_within_2p60A"]["total"] != summary["contact_pairs_le_2p60A"]:
        errors.append("independent audit and calculation summary disagree on accepted contacts")
except Exception as exc:
    errors.append(f"could not reconcile manuscript against committed Cu dataset: {exc}")

if errors:
    print("\n".join(errors), file=sys.stderr)
    raise SystemExit(1)
print(f"Manuscript validation passed against committed calculation data: {path}")
