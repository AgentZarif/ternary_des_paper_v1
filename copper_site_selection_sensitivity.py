#!/usr/bin/env python3
"""Quantify how choosing the most exothermic Cu donor site affects summaries.

This is a post-processing analysis of copper_competition_all_donor_sites.csv.
Only successful optimizations whose selected Cu--donor distance remained
within the pipeline's 2.8 Å retention criterion are included. For each
ligand microstate and reference family, the script records the minimum,
median, and maximum donor-site electronic substitution energies. Family-level
summaries weight each microstate equally; they are not ensemble free energies.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

MODELS = {
    "aqua": (
        "aqua_successful",
        "aqua_site_retained_2p8A",
        "deltaE_aqua_exchange_kcal_mol",
    ),
    "chloride": (
        "chloride_successful",
        "chloride_site_retained_2p8A",
        "deltaE_chloride_exchange_kcal_mol",
    ),
}


def as_bool(value: str, *, field: str, row_number: int) -> bool:
    normalized = value.strip().lower()
    if normalized in {"true", "1", "yes"}:
        return True
    if normalized in {"false", "0", "no", ""}:
        return False
    raise ValueError(f"Invalid boolean {value!r} in {field}, CSV row {row_number}")


def analyze_rows(rows: list[dict[str, str]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if not rows:
        raise ValueError("Input donor-site CSV contains no data rows")
    required = {
        "ligand", "display_name", "state", "net_charge",
        *(column for triple in MODELS.values() for column in triple),
    }
    missing = required - set(rows[0])
    if missing:
        raise ValueError("Input donor-site CSV is missing columns: " + ", ".join(sorted(missing)))

    grouped: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    metadata: dict[tuple[str, str, str], dict[str, str]] = {}
    seen: set[tuple[str, str, str, str]] = set()

    for row_number, row in enumerate(rows, start=2):
        ligand, state = row["ligand"], row["state"]
        if not ligand or not state:
            raise ValueError(f"Missing ligand/state identifier in CSV row {row_number}")
        for model, (success_col, retained_col, energy_col) in MODELS.items():
            success = as_bool(row[success_col], field=success_col, row_number=row_number)
            retained = as_bool(row[retained_col], field=retained_col, row_number=row_number)
            raw_energy = row[energy_col].strip()
            if not success or not retained or not raw_energy:
                continue
            energy = float(raw_energy)
            if not math.isfinite(energy):
                raise ValueError(f"Non-finite {energy_col} in CSV row {row_number}")
            donor_atom = row.get("donor_atom_index_1based", "")
            unique_key = (model, ligand, state, donor_atom)
            if donor_atom and unique_key in seen:
                raise ValueError(f"Duplicate donor-site row for {model}/{ligand}/{state}/{donor_atom}")
            if donor_atom:
                seen.add(unique_key)
            key = (model, ligand, state)
            grouped[key].append(energy)
            metadata[key] = {
                "ligand": ligand,
                "display_name": row["display_name"],
                "state": state,
                "net_charge": row["net_charge"],
            }

    per_microstate: list[dict[str, Any]] = []
    for (model, ligand, state), energies in sorted(grouped.items()):
        ordered = sorted(energies)
        best, median, worst = min(ordered), statistics.median(ordered), max(ordered)
        record = {
            "model": model,
            **metadata[(model, ligand, state)],
            "accepted_retained_donor_site_count": len(ordered),
            "best_deltaE_kcal_mol": best,
            "median_deltaE_kcal_mol": median,
            "worst_deltaE_kcal_mol": worst,
            "median_minus_best_kcal_mol": median - best,
            "best_site_energy_negative": best < 0,
            "within_microstate_median_negative": median < 0,
        }
        per_microstate.append(record)

    summary: dict[str, Any] = {
        "input_rows": len(rows),
        "retention_criterion_A": 2.8,
        "inclusion": "successful optimization and selected Cu-donor distance <= 2.8 Å",
        "aggregation": "calculate donor-site statistics within each ligand microstate, then give every microstate equal weight in family-level medians",
        "families": {},
        "limitations": [
            "The within-microstate median is a descriptive site-selection sensitivity statistic, not a Boltzmann-weighted ensemble or free energy.",
            "The 2.8 Å retention threshold is a pipeline screening criterion, not a universal coordination-bond definition.",
            "The candidate sites share the same input ligand microstate and are not independent experimental observations.",
        ],
    }

    for model in MODELS:
        records = [r for r in per_microstate if r["model"] == model]
        if not records:
            raise ValueError(f"No successful retained donor sites found for model {model}")
        best_values = [r["best_deltaE_kcal_mol"] for r in records]
        site_medians = [r["median_deltaE_kcal_mol"] for r in records]
        shifts = [r["median_minus_best_kcal_mol"] for r in records]
        counts = [r["accepted_retained_donor_site_count"] for r in records]
        summary["families"][model] = {
            "microstates": len(records),
            "accepted_retained_donor_site_optimizations": sum(counts),
            "median_best_site_energy_kcal_mol": statistics.median(best_values),
            "median_of_within_microstate_site_medians_kcal_mol": statistics.median(site_medians),
            "median_within_microstate_median_minus_best_kcal_mol": statistics.median(shifts),
            "median_retained_donor_sites_per_microstate": statistics.median(counts),
            "microstates_with_negative_best_site_energy": sum(v < 0 for v in best_values),
            "microstates_with_negative_within_microstate_median": sum(v < 0 for v in site_medians),
        }
    return per_microstate, summary


def run(input_csv: Path, output_dir: Path) -> dict[str, Any]:
    with input_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    records, summary = analyze_rows(rows)
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "copper_site_selection_sensitivity.csv"
    json_path = output_dir / "copper_site_selection_sensitivity_summary.json"
    fields = [
        "model", "ligand", "display_name", "state", "net_charge",
        "accepted_retained_donor_site_count", "best_deltaE_kcal_mol",
        "median_deltaE_kcal_mol", "worst_deltaE_kcal_mol",
        "median_minus_best_kcal_mol", "best_site_energy_negative",
        "within_microstate_median_negative",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            writer.writerow(record)
    json_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, allow_nan=False))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-csv", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    run(args.input_csv, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
