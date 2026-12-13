from pathlib import Path
import csv
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from copper_site_selection_sensitivity import analyze_rows, run


def row(ligand, state, model, energy, *, successful=True, retained=True, donor="1"):
    return {
        "ligand": ligand,
        "display_name": ligand,
        "state": state,
        "net_charge": "0",
        "donor_atom_index_1based": donor,
        f"{model}_successful": str(successful).lower(),
        f"{model}_site_retained_2p8A": str(retained).lower(),
        f"deltaE_{model}_exchange_kcal_mol": str(energy),
        "aqua_successful": "false",
        "aqua_site_retained_2p8A": "false",
        "deltaE_aqua_exchange_kcal_mol": "",
        "chloride_successful": "false",
        "chloride_site_retained_2p8A": "false",
        "deltaE_chloride_exchange_kcal_mol": "",
    } | {
        f"{model}_successful": str(successful).lower(),
        f"{model}_site_retained_2p8A": str(retained).lower(),
        f"deltaE_{model}_exchange_kcal_mol": str(energy),
    }


def test_site_selection_summary_uses_successful_retained_sites_only():
    rows = [
        row("ligand_a", "neutral", "aqua", -10.0, donor="1"),
        row("ligand_a", "neutral", "aqua", -8.0, donor="2"),
        row("ligand_a", "neutral", "aqua", -12.0, donor="3"),
        row("ligand_a", "neutral", "aqua", -100.0, successful=False, donor="4"),
        row("ligand_a", "neutral", "aqua", -90.0, retained=False, donor="5"),
        row("ligand_b", "anion", "aqua", -1.0, donor="1"),
        row("ligand_a", "neutral", "chloride", 2.0, donor="1"),
        row("ligand_a", "neutral", "chloride", 4.0, donor="2"),
        row("ligand_b", "anion", "chloride", -3.0, donor="1"),
    ]
    records, summary = analyze_rows(rows)
    aqua = summary["families"]["aqua"]
    chloride = summary["families"]["chloride"]
    assert aqua["microstates"] == 2
    assert aqua["accepted_retained_donor_site_optimizations"] == 4
    assert aqua["median_best_site_energy_kcal_mol"] == -6.5
    assert aqua["median_of_within_microstate_site_medians_kcal_mol"] == -5.5
    assert aqua["median_within_microstate_median_minus_best_kcal_mol"] == 1.0
    assert aqua["microstates_with_negative_within_microstate_median"] == 2
    assert chloride["microstates"] == 2
    assert len(records) == 4


def test_duplicate_donor_site_is_rejected():
    rows = [
        row("ligand_a", "neutral", "aqua", -1.0, donor="1"),
        row("ligand_a", "neutral", "aqua", -2.0, donor="1"),
    ]
    try:
        analyze_rows(rows)
    except ValueError as exc:
        assert "Duplicate donor-site row" in str(exc)
    else:
        raise AssertionError("duplicate donor-site row should be rejected")


def test_run_writes_csv_and_machine_readable_summary(tmp_path):
    input_csv = tmp_path / "sites.csv"
    fields = list(row("ligand_a", "neutral", "aqua", -1.0))
    with input_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerow(row("ligand_a", "neutral", "aqua", -1.0))
        writer.writerow(row("ligand_a", "neutral", "chloride", -0.5))
    summary = run(input_csv, tmp_path / "out")
    assert summary["families"]["aqua"]["microstates"] == 1
    assert (tmp_path / "out" / "copper_site_selection_sensitivity.csv").is_file()
    assert (tmp_path / "out" / "copper_site_selection_sensitivity_summary.json").is_file()
