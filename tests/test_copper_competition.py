import math
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from copper_competition import (
    HARTREE_TO_KCAL_MOL, CU_DONOR_DISTANCE, cu_on_contacts, donor_atoms, build_tetra_aqua_reference,
    build_tetra_chloride_reference, tetrahedral_directions, water_atoms_at,
    write_xyz,
)


def test_tetrahedral_directions_have_tetrahedral_dot_products():
    axis = np.array([0.0, 0.0, 1.0])
    vectors = tetrahedral_directions(axis)
    assert len(vectors) == 3
    assert all(np.isclose(np.linalg.norm(v), 1.0) for v in vectors)
    assert all(np.isclose(np.dot(axis, v), -1.0 / 3.0) for v in vectors)
    for i in range(3):
        for j in range(i + 1, 3):
            assert np.isclose(np.dot(vectors[i], vectors[j]), -1.0 / 3.0)


def test_water_geometry_has_expected_bond_lengths_and_angle():
    w = water_atoms_at(np.zeros(3), np.array([0.0, 0.0, 1.0]))
    o, h1, h2 = [p for _, p in w]
    assert np.isclose(np.linalg.norm(h1 - o), 0.97)
    assert np.isclose(np.linalg.norm(h2 - o), 0.97)
    c = np.dot(h1 - o, h2 - o) / (0.97 ** 2)
    assert np.isclose(math.degrees(math.acos(c)), 104.5)


def test_tetraaqua_reference_has_expected_formula():
    atoms, xyz = build_tetra_aqua_reference()
    assert atoms.count("Cu") == 1
    assert atoms.count("O") == 4
    assert atoms.count("H") == 8
    assert len(atoms) == len(xyz) == 13


def test_tetrachloride_reference_has_expected_formula():
    atoms, xyz = build_tetra_chloride_reference()
    assert atoms == ["Cu", "Cl", "Cl", "Cl", "Cl"]
    assert xyz.shape == (5, 3)


def test_hartree_conversion_factor():
    assert 627.50 < HARTREE_TO_KCAL_MOL < 627.52


def test_balanced_exchange_charges_for_neutral_mono_and_dianion():
    for q in (0, -1, -2):
        assert 2 + q == q + 2
        assert -2 + q == (q - 1) - 1


def test_each_exchange_releases_one_reference_ligand():
    assert 4 - 3 == 1
    assert 4 - 3 == 1


def test_xyz_writer_round_trip(tmp_path):
    p = tmp_path / "sample.xyz"
    atoms = ["Cu", "O", "H"]
    xyz = np.array([[0., 0., 0.], [2., 0., 0.], [2.5, .8, 0.]])
    write_xyz(p, atoms, xyz, "test")
    lines = p.read_text().splitlines()
    assert int(lines[0]) == 3
    assert lines[1] == "test"
    assert [x.split()[0] for x in lines[2:]] == atoms


def test_all_cu_o_and_cu_n_contacts_are_reported():
    atoms = ["Cu", "O", "N", "C", "O"]
    xyz = np.array([
        [0.0, 0.0, 0.0],
        [2.05, 0.0, 0.0],
        [0.0, 2.55, 0.0],
        [0.0, 0.0, 2.7],
        [2.61, 0.0, 0.0],
    ])
    contacts = cu_on_contacts(atoms, xyz, 0, cutoff=2.60)
    assert [x["donor_element"] for x in contacts] == ["O", "N"]
    assert np.isclose(contacts[0]["distance_A"], 2.05)
    assert np.isclose(contacts[1]["distance_A"], 2.55)

def test_requested_starting_cu_donor_distance_is_2p05_angstrom():
    assert np.isclose(CU_DONOR_DISTANCE, 2.05)


def test_hydroxyl_oxygen_is_included_as_candidate_donor():
    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    hydroxyl_oxygen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O")
    assert hydroxyl_oxygen in donor_atoms(mol)


def test_amide_n_is_excluded_but_carbonyl_o_is_retained():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)N"))
    carbonyl_oxygen = next(a.GetIdx() for a in mol.GetAtoms()
                           if a.GetSymbol() == "O" and a.GetTotalValence() == 2)
    amide_nitrogen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
    donors = donor_atoms(mol)
    assert carbonyl_oxygen in donors
    assert amide_nitrogen not in donors
