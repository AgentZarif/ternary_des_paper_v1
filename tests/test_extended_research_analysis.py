import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extended_research_analysis import (
    HARTREE_TO_KCAL_MOL,
    cycles_to_benchmark,
    economic_boundary,
    exhaustive_rarefaction,
    validate_job_table,
)


def jobs(rows):
    base = []
    for ligand, state, q, energies in rows:
        for i, energy in enumerate(energies, 1):
            base.append({
                "ligand": ligand,
                "display_name": ligand.title(),
                "state": state,
                "net_charge": q,
                "conformer_number": i,
                "returncode": 0,
                "timed_out": False,
                "successful": True,
                "total_energy_hartree": energy,
            })
    return pd.DataFrame(base)


def test_rarefaction_exhaustively_enumerates_subsets():
    data = jobs([("demo", "neutral", 0, [-1.0, -0.99, -0.97, -0.96])])
    summary, details = exhaustive_rarefaction(data)
    # For n=4, C(4,2)+C(4,3)+C(4,4) = 11 subsets.
    assert details["number_of_subsets"].sum() == 11
    assert summary["subset_size_k"].tolist() == [2, 3, 4]
    assert summary.iloc[-1]["median_state_recovery"] == pytest.approx(1.0)


def test_rarefaction_uses_state_level_not_pooled_subset_weighting():
    data = jobs([
        ("a", "neutral", 0, [-1.0, -0.99, -0.98, -0.97]),
        ("b", "monoanion", -1, [-2.0, -1.5]),
    ])
    summary, details = exhaustive_rarefaction(data)
    k2 = summary.loc[summary.subset_size_k.eq(2)].iloc[0]
    assert k2.microstates_in_summary == 2
    assert len(details.loc[details.subset_size_k.eq(2)]) == 2


def test_singleton_states_are_excluded_not_assigned_zero_span():
    data = jobs([
        ("a", "neutral", 0, [-1.0, -0.99]),
        ("b", "neutral", 0, [-2.0]),
    ])
    summary, details = exhaustive_rarefaction(data)
    assert len(details) == 1
    assert summary.iloc[0].microstates_in_summary == 1


def test_job_validation_rejects_failed_jobs():
    data = jobs([("a", "neutral", 0, [-1.0, -0.99])])
    data.loc[0, "successful"] = False
    audit = validate_job_table(data)
    assert audit["failed_jobs"] == 1


def test_job_validation_rejects_duplicate_conformer_ids():
    data = jobs([("a", "neutral", 0, [-1.0, -0.99])])
    data.loc[1, "conformer_number"] = 1
    with pytest.raises(ValueError, match="Duplicate"):
        validate_job_table(data)


def test_cycle_threshold_and_infeasibility_boundary():
    assert cycles_to_benchmark(34.7965316464, .05, 1.5, 9.0) == 6
    assert math.isinf(cycles_to_benchmark(128.62374226, .08, 1.5, 9.0))


def test_economic_grid_reproduces_304_cases_and_known_counts():
    scenarios = pd.DataFrame([{
        "des_cost_usd_per_kg": 3.2155935565402394,
        "loading_g_cu_per_kg_des": 92.41132389917443,
    }])
    selected, boundary, assumptions, grid = economic_boundary(scenarios)
    assert len(grid) == 304
    assert int(grid.break_even_possible.sum()) == 215
    assert int((~grid.break_even_possible).sum()) == 89
    assert int(grid.break_even_cycles.max()) == 8586


def test_loading_boundary_at_five_and_eight_percent():
    scenarios = pd.DataFrame([{
        "des_cost_usd_per_kg": 3.2155935565402394,
        "loading_g_cu_per_kg_des": 92.41132389917443,
    }])
    _, boundary, _, _ = economic_boundary(scenarios)
    at5 = boundary.loc[boundary.assumed_loss_pct_per_cycle.eq(5), "minimum_loading_g_cu_per_kg_medium_for_finite_solution"].iloc[0]
    at8 = boundary.loc[boundary.assumed_loss_pct_per_cycle.eq(8), "minimum_loading_g_cu_per_kg_medium_for_finite_solution"].iloc[0]
    assert at5 == pytest.approx(21.4372904, rel=1e-7)
    assert at8 == pytest.approx(34.2996646, rel=1e-7)


def test_strict_boundary_has_no_finite_cycle_solution():
    c_medium = 3.2155935565402394
    price_minus_opex = 9.0 - 1.5
    alpha = 0.05
    loading_kg_per_kg = c_medium * alpha / price_minus_opex
    c1 = c_medium / loading_kg_per_kg
    assert math.isinf(cycles_to_benchmark(c1, alpha, 1.5, 9.0))


def test_unit_conversion_constant_is_physical_factor():
    assert 627.50 < HARTREE_TO_KCAL_MOL < 627.52