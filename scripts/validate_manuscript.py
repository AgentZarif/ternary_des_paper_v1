#!/usr/bin/env python3
"""Validate manuscript metadata, math delimiters, and live Cu dataset consistency."""
from __future__ import annotations

import csv
import json
import math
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

# Reconcile the original conformer, rarefaction, and economic results as well.
results_root = root / "ternary_des_paper_v1" / "results"
try:
    paper_summary = json.loads((results_root / "paper_analysis" / "paper_analysis_summary.json").read_text(encoding="utf-8"))
    extended_summary = json.loads((results_root / "extended_research_analysis" / "extended_research_analysis_summary.json").read_text(encoding="utf-8"))
    with (results_root / "extended_research_analysis" / "conformer_sampling_rarefaction.csv").open(newline="", encoding="utf-8") as f:
        rarefaction_rows = {int(r["subset_size_k"]): r for r in csv.DictReader(f)}
    with (results_root / "extended_research_analysis" / "economic_feasibility_sensitivity_grid.csv").open(newline="", encoding="utf-8") as f:
        economic_grid = list(csv.DictReader(f))
    with (results_root / "paper_analysis" / "microstate_summary.csv").open(newline="", encoding="utf-8") as f:
        microstate_rows = list(csv.DictReader(f))

    audit0 = paper_summary["xTB_raw_output_audit"]
    if audit0["jobs_passing_raw_output_checks"] != paper_summary["optimization_count"]:
        errors.append("paper-analysis audit and optimization count disagree")
    if paper_summary["optimization_count"] != extended_summary["dataset_audit"]["job_count"]:
        errors.append("paper-analysis and extended-analysis conformer job counts disagree")
    if paper_summary["ligand_count"] != extended_summary["dataset_audit"]["ligand_identity_count"]:
        errors.append("paper-analysis and extended-analysis ligand counts disagree")
    if paper_summary["microstate_count"] != extended_summary["dataset_audit"]["microstate_count"]:
        errors.append("paper-analysis and extended-analysis microstate counts disagree")

    # Exact table values are derived from the corresponding machine-readable result files.
    total_subsets = sum(int(r["total_subsets_enumerated"]) for r in rarefaction_rows.values())
    if total_subsets != 5207:
        errors.append(f"rarefaction CSV subset total changed: {total_subsets}")
    for k in (2, 4, 6, 7):
        row = rarefaction_rows[k]
        states = int(row["microstates_in_summary"])
        subsets = int(row["total_subsets_enumerated"])
        median_pct = 100.0 * float(row["median_state_recovery"])
        q25_pct = 100.0 * float(row["q25_state_recovery"])
        q75_pct = 100.0 * float(row["q75_state_recovery"])
        n90 = int(row["microstates_with_mean_recovery_ge_90pct"])
        expected_row = (
            f"| {k} | {states} | {subsets:,} | {median_pct:.1f}% | "
            f"{q25_pct:.1f}–{q75_pct:.1f}% | {n90}/{states} |"
        )
        if expected_row not in text:
            errors.append(f"Table 2 is missing or mismatches current rarefaction row: {expected_row}")

    span = paper_summary
    span_phrase = (
        f"median observed span was {span['energy_span_median_kcal_mol']:.2f} kcal mol⁻¹, "
        f"the 75th percentile was {span['energy_span_q75_kcal_mol']:.2f} kcal mol⁻¹, "
        f"the 90th percentile was {span['energy_span_q90_kcal_mol']:.2f} kcal mol⁻¹, "
        f"and the maximum was {span['energy_span_max_kcal_mol']:.2f} kcal mol⁻¹"
    )
    if span_phrase not in text:
        errors.append("within-state energy-span statistics do not match paper_analysis_summary.json")

    econ = extended_summary["economic_feasibility"]
    if len(economic_grid) != econ["sensitivity_grid_cases"]:
        errors.append("economic sensitivity CSV row count disagrees with extended summary")
    finite_cycles = [int(float(r["break_even_cycles"])) for r in economic_grid
                     if r.get("break_even_possible", "").lower() == "true" and r.get("break_even_cycles", "").strip()]
    impossible = sum(r.get("break_even_possible", "").lower() != "true" for r in economic_grid)
    if len(finite_cycles) != econ["finite_break_even_cases"] or impossible != econ["no_finite_break_even_cases"]:
        errors.append("economic sensitivity CSV finite/no-finite counts disagree with extended summary")
    if finite_cycles and max(finite_cycles) != econ["maximum_finite_cycle_threshold"]:
        errors.append("maximum finite reuse-cycle threshold disagrees with extended summary")

    cost_phrase = (
        f"fresh-medium cost was {econ['fresh_medium_cost_usd_per_kg']:.4f} USD kg⁻¹"
    )
    capacity_phrase = (
        f"notional capacity was {econ['bookkeeping_capacity_g_cu_per_kg_medium']:.3f} g Cu kg⁻¹ medium"
    )
    if cost_phrase not in text:
        errors.append("fresh-medium cost in manuscript does not match economic summary")
    if capacity_phrase not in text:
        errors.append("bookkeeping Cu capacity in manuscript does not match economic summary")
    if f"{econ['minimum_loading_at_5pct_loss_g_per_kg']:.2f}" not in text:
        errors.append("5%-loss minimum loading threshold does not match economic summary")
    if f"{econ['minimum_loading_at_8pct_loss_g_per_kg']:.2f}" not in text:
        errors.append("8%-loss minimum loading threshold does not match economic summary")
    grid_phrase = (
        f"Across the {econ['sensitivity_grid_cases']} combinations in the loading-loss grid, "
        f"{econ['finite_break_even_cases']} have a finite break-even reuse count and "
        f"{econ['no_finite_break_even_cases']} do not"
    )
    if grid_phrase not in text:
        errors.append("economic sensitivity counts in manuscript do not match extended summary")

    figure_paths = [
        "paper_analysis/figures/within_state_energy_spans.png",
        "extended_research_analysis/conformer_sampling_rarefaction.png",
        "extended_research_analysis/tea_sensitivity_full_range.png",
        "tea_cost_scenarios.png",
        "copper_competition/copper_substitution_energy_comparison.png",
    ]
    for rel in figure_paths:
        if not (results_root / rel).is_file():
            errors.append(f"required manuscript figure is missing: {rel}")
except Exception as exc:
    errors.append(f"could not reconcile manuscript against conformer/economic datasets: {exc}")

data_dir = root / "ternary_des_paper_v1" / "results" / "copper_competition"
try:
    summary = json.loads((data_dir / "copper_competition_summary.json").read_text(encoding="utf-8"))
    audit = json.loads((data_dir / "audit" / "copper_job_audit_summary.json").read_text(encoding="utf-8"))
    with (data_dir / "copper_competition_best_by_microstate.csv").open(newline="", encoding="utf-8") as f:
        best_rows = list(csv.DictReader(f))
    with (data_dir / "copper_ON_contacts_le_2p60A.csv").open(newline="", encoding="utf-8") as f:
        contact_rows = list(csv.DictReader(f))
    with (data_dir / "copper_competition_all_donor_sites.csv").open(newline="", encoding="utf-8") as f:
        donor_site_rows = list(csv.DictReader(f))
    with (data_dir / "copper_site_selection_sensitivity.csv").open(newline="", encoding="utf-8") as f:
        site_sensitivity_rows = list(csv.DictReader(f))
    site_sensitivity_summary = json.loads(
        (data_dir / "copper_site_selection_sensitivity_summary.json").read_text(encoding="utf-8")
    )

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

    exact_gfn2_reference_doi = "https://doi.org/10.1021/acs.jctc.8b01176."
    if text.count(exact_gfn2_reference_doi) != 1:
        errors.append("GFN2-xTB reference DOI must appear exactly once with the correct final digit")
    if "https://doi.org/10.1021/acs.jctc.8b011766" in text:
        errors.append("GFN2-xTB reference DOI contains a duplicated final digit")
    if "https://doi.org/10.1021/acs.jctc.8b0117 " in text:
        errors.append("GFN2-xTB reference DOI is missing its final digit")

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

    # Confirm the highlighted ligand-specific discussion values against the
    # actual best-by-microstate result rows, including a missing result.
    best_by_key = {(r["ligand"], r["state"]): r for r in best_rows}
    glutaric_aqua = [best_by_key[("glutaric_acid", state)]["best_deltaE_aqua_exchange_kcal_mol"]
                     for state in ("dianion", "monoanion", "neutral")]
    glutaric_chloride = [best_by_key[("glutaric_acid", state)].get("best_deltaE_chloride_exchange_kcal_mol", "").strip()
                         for state in ("dianion", "monoanion", "neutral")]
    glycerol = best_by_key[("glycerol", "neutral")]
    glutaric_aqua_formatted = [fmt(float(x)) for x in glutaric_aqua]
    glutaric_aqua_phrase = (
        "best sampled aqua-reference values were " +
        f"{glutaric_aqua_formatted[0]}, {glutaric_aqua_formatted[1]}, and {glutaric_aqua_formatted[2]} "
        "kcal mol⁻¹ for the dianion, monoanion, and neutral structures, respectively;"
    )
    glutaric_chloride_dianion = (
        "corresponding chloride-reference values were unavailable for the dianion"
        if not glutaric_chloride[0] else
        f"corresponding chloride-reference values were {fmt(float(glutaric_chloride[0]))} kcal mol⁻¹ for the dianion"
    )
    if glutaric_chloride[1] and glutaric_chloride[2]:
        glutaric_chloride_phrase = (
            glutaric_chloride_dianion + ", " +
            f"{fmt(float(glutaric_chloride[1]))} kcal mol⁻¹ for the monoanion, and " +
            f"{fmt(float(glutaric_chloride[2]))} kcal mol⁻¹ for the neutral structure."
        )
    else:
        glutaric_chloride_phrase = ""
    glycerol_phrase = (
        f"the best sampled values were {fmt(float(glycerol['best_deltaE_aqua_exchange_kcal_mol']))} kcal mol⁻¹ "
        f"(aqua reference) and {fmt(float(glycerol['best_deltaE_chloride_exchange_kcal_mol']))} kcal mol⁻¹ "
        "(chloride reference)."
    )
    for label, phrase in [
        ("glutaric-acid aqua values", glutaric_aqua_phrase),
        ("glutaric-acid chloride values", glutaric_chloride_phrase),
        ("glycerol values", glycerol_phrase),
    ]:
        if phrase and phrase not in text:
            errors.append(f"Discussion is missing current {label}: {phrase}")
    if len(contact_rows) != summary["contact_pairs_le_2p60A"]:
        errors.append("accepted contact CSV row count disagrees with calculation summary")
    if audit["Cu_O_N_contacts_converged_jobs_within_2p60A"]["total"] != summary["contact_pairs_le_2p60A"]:
        errors.append("independent audit and calculation summary disagree on accepted contacts")

    # Independently recompute the retained donor-site sensitivity analysis from
    # the raw all-donor-sites table. This prevents the generated summary and
    # Table 6 from drifting away from the calculation-level CSV.
    model_columns = {
        "aqua": ("aqua_successful", "aqua_site_retained_2p8A", "deltaE_aqua_exchange_kcal_mol"),
        "chloride": ("chloride_successful", "chloride_site_retained_2p8A", "deltaE_chloride_exchange_kcal_mol"),
    }
    selection_expected: dict[str, dict[str, float | int]] = {}
    recomputed_site_rows: dict[tuple[str, str, str], list[float]] = {}
    for model, (success_col, retained_col, energy_col) in model_columns.items():
        for row in donor_site_rows:
            if row[success_col].strip().lower() != "true":
                continue
            if row[retained_col].strip().lower() != "true":
                continue
            raw_energy = row.get(energy_col, "").strip()
            if not raw_energy:
                continue
            energy = float(raw_energy)
            if not math.isfinite(energy):
                errors.append(f"non-finite retained Cu donor-site energy in {model} dataset")
                continue
            key = (model, row["ligand"], row["state"])
            recomputed_site_rows.setdefault(key, []).append(energy)

    generated_rows = {
        (row["model"], row["ligand"], row["state"]): row
        for row in site_sensitivity_rows
    }
    if len(generated_rows) != len(site_sensitivity_rows):
        errors.append("Cu site-selection sensitivity CSV contains duplicate microstate rows")
    if set(generated_rows) != set(recomputed_site_rows):
        errors.append("Cu site-selection sensitivity CSV microstate keys disagree with raw donor-site data")

    for (model, ligand, state), values in recomputed_site_rows.items():
        generated = generated_rows.get((model, ligand, state))
        if generated is None:
            continue
        expected_values = {
            "accepted_retained_donor_site_count": len(values),
            "best_deltaE_kcal_mol": min(values),
            "median_deltaE_kcal_mol": statistics.median(values),
            "worst_deltaE_kcal_mol": max(values),
            "median_minus_best_kcal_mol": statistics.median(values) - min(values),
        }
        for column, expected_value in expected_values.items():
            actual_value = float(generated[column])
            if isinstance(expected_value, int):
                if int(actual_value) != expected_value:
                    errors.append(f"Cu site-selection CSV {column} mismatch for {model}/{ligand}/{state}")
            elif not math.isclose(actual_value, float(expected_value), rel_tol=1e-9, abs_tol=1e-8):
                errors.append(f"Cu site-selection CSV {column} mismatch for {model}/{ligand}/{state}")

    for model in ("aqua", "chloride"):
        records = [
            (key, values) for key, values in recomputed_site_rows.items()
            if key[0] == model
        ]
        best_values = [min(values) for _, values in records]
        within_state_medians = [statistics.median(values) for _, values in records]
        paired_gaps = [statistics.median(values) - min(values) for _, values in records]
        counts = [len(values) for _, values in records]
        family_summary = site_sensitivity_summary["families"][model]
        computed = {
            "microstates": len(records),
            "accepted_retained_donor_site_optimizations": sum(counts),
            "median_best_site_energy_kcal_mol": statistics.median(best_values),
            "median_of_within_microstate_site_medians_kcal_mol": statistics.median(within_state_medians),
            "median_within_microstate_median_minus_best_kcal_mol": statistics.median(paired_gaps),
            "microstates_with_negative_best_site_energy": sum(value < 0 for value in best_values),
            "microstates_with_negative_within_microstate_median": sum(value < 0 for value in within_state_medians),
        }
        selection_expected[model] = computed
        for key, expected_value in computed.items():
            actual_value = family_summary[key]
            if isinstance(expected_value, int):
                if int(actual_value) != expected_value:
                    errors.append(f"Cu site-selection summary {model}/{key} disagrees with raw donor-site data")
            elif not math.isclose(float(actual_value), float(expected_value), rel_tol=1e-9, abs_tol=1e-8):
                errors.append(f"Cu site-selection summary {model}/{key} disagrees with raw donor-site data")

    aqua_sel = selection_expected.get("aqua", {})
    chloride_sel = selection_expected.get("chloride", {})
    if aqua_sel and chloride_sel:
        selection_table_rows = [
            f'| Successful retained donor-site optimizations (Cu–donor ≤2.80 Å) | {aqua_sel["accepted_retained_donor_site_optimizations"]} | {chloride_sel["accepted_retained_donor_site_optimizations"]} |',
            f'| Median best-site ΔE across microstates | {fmt(float(aqua_sel["median_best_site_energy_kcal_mol"]))} | {fmt(float(chloride_sel["median_best_site_energy_kcal_mol"]))} |',
            f'| Median of within-microstate site medians | {fmt(float(aqua_sel["median_of_within_microstate_site_medians_kcal_mol"]))} | {fmt(float(chloride_sel["median_of_within_microstate_site_medians_kcal_mol"]))} |',
            f'| Median within-microstate (median − best) | {fmt(float(aqua_sel["median_within_microstate_median_minus_best_kcal_mol"]))} | {fmt(float(chloride_sel["median_within_microstate_median_minus_best_kcal_mol"]))} |',
            f'| Microstates with negative best-site energy | {aqua_sel["microstates_with_negative_best_site_energy"]}/40 | {chloride_sel["microstates_with_negative_best_site_energy"]}/40 |',
            f'| Microstates with negative within-state site median | {aqua_sel["microstates_with_negative_within_microstate_median"]}/40 | {chloride_sel["microstates_with_negative_within_microstate_median"]}/40 |',
        ]
        for row in selection_table_rows:
            if row not in text:
                errors.append(f"Table 6 is missing or mismatches current donor-site sensitivity row: {row}")
except Exception as exc:
    errors.append(f"could not reconcile manuscript against committed Cu dataset: {exc}")

if errors:
    print("\n".join(errors), file=sys.stderr)
    raise SystemExit(1)
print(f"Manuscript validation passed against committed calculation data: {path}")
