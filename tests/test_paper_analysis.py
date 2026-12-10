import math
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from paper_analysis import (
    HARTREE_TO_KCAL_MOL, cycles_to_benchmark,
    intramolecular_oh_o_contacts, kabsch_rmsd, read_xyz,
)

def test_hartree_conversion_factor():
    assert 627.50 < HARTREE_TO_KCAL_MOL < 627.52

def test_kabsch_is_rigid_transform_invariant():
    ref = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.]])
    theta = .73
    rot = np.array([[np.cos(theta), -np.sin(theta), 0.],
                    [np.sin(theta), np.cos(theta), 0.], [0., 0., 1.]])
    mob = ref @ rot + np.array([4., -2., 7.])
    assert kabsch_rmsd(mob, ref) < 1e-12

def test_kabsch_rejects_shape_mismatch():
    with pytest.raises(ValueError):
        kabsch_rmsd(np.zeros((2, 3)), np.zeros((3, 3)))

def test_oh_o_contact_count():
    atoms = ["O", "H", "O"]
    xyz = np.array([[0., 0., 0.], [.96, 0., 0.], [2.70, 0., 0.]])
    assert intramolecular_oh_o_contacts(atoms, xyz) == 1

def test_carbon_bound_hydrogen_not_oh_donor():
    atoms = ["C", "H", "O"]
    xyz = np.array([[0., 0., 0.], [.96, 0., 0.], [2.70, 0., 0.]])
    assert intramolecular_oh_o_contacts(atoms, xyz) == 0

def test_cycle_thresholds():
    assert cycles_to_benchmark(34.796532, 0., 0., 9.) == 4
    assert cycles_to_benchmark(71.457635, .05, 1.5, 9.) == 18

def test_no_finite_threshold_when_asymptote_is_too_high():
    assert math.isinf(cycles_to_benchmark(128.623742, .08, 1.5, 9.))

def test_economic_inputs_are_validated():
    with pytest.raises(ValueError):
        cycles_to_benchmark(-1., 0., 0., 9.)
    with pytest.raises(ValueError):
        cycles_to_benchmark(2., 1., 0., 9.)

def test_read_xyz(tmp_path):
    p = tmp_path / "a.xyz"
    p.write_text("3\ncomment\nC 0 0 0\nO 1 0 0\nH 0 1 0\n")
    atoms, xyz = read_xyz(p)
    assert atoms == ["C", "O", "H"]
    assert xyz.shape == (3, 3)
    assert np.allclose(xyz[1], [1., 0., 0.])

def test_read_xyz_rejects_nan(tmp_path):
    p = tmp_path / "bad.xyz"
    p.write_text("1\ncomment\nH nan 0 0\n")
    with pytest.raises(ValueError):
        read_xyz(p)
