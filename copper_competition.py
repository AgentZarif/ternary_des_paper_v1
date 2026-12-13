#!/usr/bin/env python3
"""GFN2-xTB/ALPB(water) Cu(II) ligand-for-water and ligand-for-chloride screen.

For each explicit ligand microstate, the lowest-energy sampled conformer is
used. Every O/N atom with non-positive formal charge is screened except N atoms
directly conjugated to a carbonyl group. This includes neutral hydroxyl oxygen
atoms that still carry hydrogen; those sites are not filtered by protonation
state or steric accessibility.

Balanced reactions:
 [Cu(H2O)4]2+ + L(q) -> [CuL(H2O)3](q+2) + H2O
 [CuCl4]2- + L(q)      -> [CuLCl3](q-1) + Cl-

The outputs are electronic substitution energies, not solution free energies,
binding constants, or predictions of extraction yield. The tetraaqua species
is a deliberately truncated four-coordinate model, not a complete Cu(II)
aqueous hydration-shell model.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem

HARTREE_TO_KCAL_MOL = 627.509474
WATER_OH = 0.97
WATER_HOH_DEG = 104.5
CU_O_DISTANCE = 2.00  # spectator water ligand distance
CU_N_DISTANCE = 2.02  # retained for reference compatibility
CU_DONOR_DISTANCE = 2.05  # requested common Cu--O/N starting distance
CU_CL_DISTANCE = 2.25
REQUIRED_COLUMNS = {
    "ligand", "display_name", "state", "net_charge", "conformer_number",
    "total_energy_hartree", "successful", "returncode", "timed_out",
}


def unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < 1e-10:
        raise ValueError("Cannot normalize a near-zero vector")
    return v / n


def parse_xyz(path: Path) -> tuple[list[str], np.ndarray, str]:
    lines = path.read_text().splitlines()
    n = int(lines[0].strip())
    if len(lines) < n + 2:
        raise ValueError(f"Truncated XYZ: {path}")
    atoms, xyz = [], []
    for line in lines[2:n + 2]:
        fields = line.split()
        atoms.append(fields[0])
        xyz.append([float(x) for x in fields[1:4]])
    coords = np.asarray(xyz, dtype=float)
    if not np.isfinite(coords).all():
        raise ValueError(f"Non-finite coordinates in {path}")
    return atoms, coords, lines[1]


def write_xyz(path: Path, atoms: list[str], coords: np.ndarray, comment: str) -> None:
    if len(atoms) != len(coords) or not np.isfinite(coords).all():
        raise ValueError("Invalid XYZ atom/coordinate array")
    rows = [str(len(atoms)), comment]
    rows.extend(f"{el:<2s} {p[0]: .9f} {p[1]: .9f} {p[2]: .9f}"
                for el, p in zip(atoms, coords))
    path.write_text("\n".join(rows) + "\n")


def tetrahedral_directions(axis: np.ndarray) -> list[np.ndarray]:
    """Three vectors tetrahedral to the supplied fourth coordination direction."""
    u = unit(axis)
    ref = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(u, ref))) > 0.90:
        ref = np.array([1.0, 0.0, 0.0])
    e1 = unit(np.cross(u, ref))
    e2 = unit(np.cross(u, e1))
    directions = []
    for phi in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0):
        v = -u / 3.0 + math.sqrt(8.0 / 9.0) * (
            math.cos(phi) * e1 + math.sin(phi) * e2
        )
        directions.append(unit(v))
    return directions


def tetrahedron4() -> list[np.ndarray]:
    raw = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    return [unit(np.asarray(v, dtype=float)) for v in raw]


def water_atoms_at(origin: np.ndarray, cu_to_o: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """Place one water with hydrogens oriented away from a coordinating Cu centre."""
    v = unit(cu_to_o)
    ref = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(v, ref))) > 0.90:
        ref = np.array([1.0, 0.0, 0.0])
    tangent = unit(np.cross(v, ref))
    half = math.radians(WATER_HOH_DEG / 2.0)
    radial = math.cos(half)
    tangential = math.sin(half)
    h1 = origin + WATER_OH * (radial * v + tangential * tangent)
    h2 = origin + WATER_OH * (radial * v - tangential * tangent)
    return [("O", origin), ("H", h1), ("H", h2)]


def build_tetra_aqua_reference() -> tuple[list[str], np.ndarray]:
    atoms = ["Cu"]
    coords = [np.zeros(3)]
    for v in tetrahedron4():
        water = water_atoms_at(CU_O_DISTANCE * v, v)
        atoms.extend(el for el, _ in water)
        coords.extend(p for _, p in water)
    return atoms, np.asarray(coords)


def build_tetra_chloride_reference() -> tuple[list[str], np.ndarray]:
    atoms = ["Cu", "Cl", "Cl", "Cl", "Cl"]
    coords = [np.zeros(3)] + [CU_CL_DISTANCE * v for v in tetrahedron4()]
    return atoms, np.asarray(coords)


def donor_atoms(mol: Chem.Mol) -> list[int]:
    """Select O/N donor atoms; exclude N directly conjugated to a carbonyl."""
    out: list[int] = []
    for atom in mol.GetAtoms():
        el = atom.GetSymbol()
        if el not in {"O", "N"} or atom.GetFormalCharge() > 0:
            continue
        if el == "N":
            amide_like = False
            for nbr in atom.GetNeighbors():
                if nbr.GetSymbol() != "C":
                    continue
                carbonyl = any(
                    other.GetSymbol() == "O" and
                    mol.GetBondBetweenAtoms(nbr.GetIdx(), other.GetIdx()).GetBondType()
                    == Chem.BondType.DOUBLE
                    for other in nbr.GetNeighbors() if other.GetIdx() != atom.GetIdx()
                )
                amide_like = amide_like or carbonyl
            if amide_like:
                continue
        out.append(atom.GetIdx())
    return out


def ligand_outward_vector(mol: Chem.Mol, xyz: np.ndarray, donor_idx: int) -> np.ndarray:
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() != "H"]
    centroid = xyz[heavy].mean(axis=0)
    v = xyz[donor_idx] - centroid
    if np.linalg.norm(v) < 0.25:
        neighbors = [n.GetIdx() for n in mol.GetAtomWithIdx(donor_idx).GetNeighbors()]
        v = xyz[donor_idx] - xyz[neighbors].mean(axis=0)
    return unit(v)


def build_mono_complex(
    ligand_atoms: list[str], ligand_xyz: np.ndarray, mol: Chem.Mol,
    donor_idx: int, spectator: str,
) -> tuple[list[str], np.ndarray, int]:
    """Add Cu at an O/N site and three water or chloride spectator ligands."""
    outward = ligand_outward_vector(mol, ligand_xyz, donor_idx)
    r_cu = CU_DONOR_DISTANCE
    cu_xyz = ligand_xyz[donor_idx] + r_cu * outward
    cu_to_donor = unit(ligand_xyz[donor_idx] - cu_xyz)
    other_dirs = tetrahedral_directions(cu_to_donor)

    atoms = list(ligand_atoms) + ["Cu"]
    coords = list(ligand_xyz) + [cu_xyz]
    cu_index = len(ligand_atoms)
    if spectator == "water":
        for v in other_dirs:
            water = water_atoms_at(cu_xyz + CU_O_DISTANCE * v, v)
            atoms.extend(el for el, _ in water)
            coords.extend(p for _, p in water)
    elif spectator == "chloride":
        for v in other_dirs:
            atoms.append("Cl")
            coords.append(cu_xyz + CU_CL_DISTANCE * v)
    else:
        raise ValueError(f"Unknown spectator: {spectator}")
    return atoms, np.asarray(coords), cu_index


def read_homo_lumo_gap(stdout: str) -> float:
    """Extract the xTB HOMO--LUMO gap in eV from its orbital summary."""
    matches = re.findall(r"HOMO[- ]LUMO GAP\s+([-+0-9.Ee]+)\s+eV", stdout, re.I)
    if matches:
        return float(matches[-1])
    matches = re.findall(r"HL-Gap\s+[-+0-9.Ee]+\s+Eh\s+([-+0-9.Ee]+)\s+eV", stdout, re.I)
    return float(matches[-1]) if matches else math.nan


def cu_on_contacts(atoms: list[str], coords: np.ndarray, cu_index: int,
                   cutoff: float = 2.60) -> list[dict[str, Any]]:
    """Return every Cu--O and Cu--N pair at or below the requested cutoff."""
    if not 0 <= cu_index < len(atoms) or atoms[cu_index].lower() != "cu":
        raise ValueError("cu_index must identify a Cu atom")
    out = []
    for i, element in enumerate(atoms):
        if element.upper() not in {"O", "N"}:
            continue
        distance = float(np.linalg.norm(coords[cu_index] - coords[i]))
        if distance <= cutoff:
            out.append({"cu_atom_index_1based": cu_index + 1,
                        "donor_atom_index_1based": i + 1,
                        "donor_element": element.upper(), "distance_A": distance})
    return out


def read_energy(workdir: Path, stdout: str) -> float:
    opt = workdir / "xtbopt.xyz"
    if opt.exists():
        _, _, comment = parse_xyz(opt)
        m = re.search(r"energy:\s*([-+0-9.Ee]+)", comment)
        if m:
            return float(m.group(1))
    for pattern in (r"TOTAL ENERGY\s+([-+0-9.Ee]+)",
                    r"total energy\s*[:=]\s*([-+0-9.Ee]+)"):
        matches = re.findall(pattern, stdout, re.I)
        if matches:
            return float(matches[-1])
    raise ValueError("Could not parse xTB total energy")


def run_xtb_job(
    xtb: str, job_id: str, atoms: list[str], xyz: np.ndarray,
    charge: int, uhf: int, job_root: Path, optimize: bool = True,
    timeout: int = 180,
) -> dict[str, Any]:
    workdir = job_root / job_id
    workdir.mkdir(parents=True, exist_ok=True)
    input_xyz = workdir / "input.xyz"
    write_xyz(input_xyz, atoms, xyz, f"{job_id}; GFN2-xTB; ALPB(water)")
    cmd = [xtb, "input.xyz", "--gfn", "2", "--chrg", str(charge),
           "--uhf", str(uhf), "--alpb", "water"]
    if optimize:
        cmd.extend(["--opt", "normal"])
    started = time.time()
    try:
        proc = subprocess.run(
            cmd, cwd=workdir, capture_output=True, text=True, timeout=timeout,
            env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
        )
        elapsed = time.time() - started
        stdout, stderr = proc.stdout, proc.stderr
        (workdir / "stdout.log").write_text(stdout)
        (workdir / "stderr.log").write_text(stderr)
        normal = ("finished run on" in (stdout + stderr).lower())
        converged = (not optimize) or bool(
            re.search(r"GEOMETRY OPTIMIZATION CONVERGED", stdout, re.I)
        )
        success = proc.returncode == 0 and normal and converged
        energy = read_energy(workdir, stdout) if success else math.nan
        gap = read_homo_lumo_gap(stdout) if success else math.nan
        geom_path = workdir / "xtbopt.xyz" if optimize else input_xyz
        out_atoms, out_xyz, _ = parse_xyz(geom_path) if success else ([], np.empty((0, 3)), "")
        return {
            "job_id": job_id, "charge": charge, "uhf": uhf, "returncode": proc.returncode,
            "timed_out": False, "normal_termination": normal,
            "geometry_converged": converged, "successful": success,
            "energy_hartree": energy, "homo_lumo_gap_eV": gap, "elapsed_seconds": elapsed,
            "output_atoms": out_atoms, "output_xyz": out_xyz.tolist(),
            "command": cmd, "error": "" if success else "xTB exit/termination/convergence check failed",
        }
    except subprocess.TimeoutExpired as exc:
        elapsed = time.time() - started
        stdout = exc.stdout.decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = exc.stderr.decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        (workdir / "stdout.log").write_text(stdout)
        (workdir / "stderr.log").write_text(stderr)
        return {
            "job_id": job_id, "charge": charge, "uhf": uhf, "returncode": -1,
            "timed_out": True, "normal_termination": False,
            "geometry_converged": False, "successful": False,
            "energy_hartree": math.nan, "homo_lumo_gap_eV": math.nan, "elapsed_seconds": elapsed,
            "output_atoms": [], "output_xyz": [], "command": cmd, "error": "timeout",
        }


def prepare_ligand_states(results_dir: Path) -> list[dict[str, Any]]:
    jobs = pd.read_csv(results_dir / "xtb_ligand_conformers.csv")
    missing = sorted(REQUIRED_COLUMNS - set(jobs.columns))
    if missing:
        raise ValueError(f"Missing columns in xTB dataset: {missing}")
    if jobs.duplicated(["ligand", "state", "conformer_number"]).any():
        raise ValueError("Duplicate original xTB job identifiers")
    states = []
    for (ligand, display, state, charge), group in jobs.groupby(
        ["ligand", "display_name", "state", "net_charge"], sort=True
    ):
        valid = group[
            (group["returncode"] == 0) &
            (~jobs.loc[group.index, "timed_out"].map(lambda x: str(x).lower() in {"true", "1"})) &
            (group["successful"].map(lambda x: str(x).lower() in {"true", "1"}))
        ]
        if valid.empty:
            continue
        row = valid.loc[valid["total_energy_hartree"].idxmin()]
        nconf = int(row["conformer_number"])
        folder = results_dir / "xtb_jobs" / ligand / state / f"conf_{nconf:02d}"
        ligand_atoms, ligand_xyz, _ = parse_xyz(folder / "xtbopt.xyz")
        mol = Chem.MolFromMolFile(str(folder / "xtbtopo.mol"), removeHs=False, sanitize=False)
        if mol is None or mol.GetNumAtoms() != len(ligand_atoms):
            raise ValueError(f"Cannot read matching molecular graph for {ligand}/{state}")
        donors = donor_atoms(mol)
        if not donors:
            raise ValueError(f"No O/N donor sites found for {ligand}/{state}")
        states.append({
            "ligand": ligand, "display_name": display, "state": state,
            "net_charge": int(charge), "conformer_number": nconf,
            "source_energy_hartree_gas": float(row["total_energy_hartree"]),
            "atoms": ligand_atoms, "xyz": ligand_xyz, "mol": mol, "donors": donors,
        })
    return states


def optimize_copper_screen(
    results_dir: Path, output_dir: Path, xtb: str = "xtb",
    timeout: int = 180, pilot: bool = False,
) -> dict[str, Any]:
    job_root = output_dir / "jobs"
    job_root.mkdir(parents=True, exist_ok=True)
    states = prepare_ligand_states(results_dir)
    if pilot:
        sample = {
            ("dipicolinic_acid", "dianion"), ("glutaric_acid", "dianion"),
            ("glycerol", "neutral"), ("urea", "neutral"),
            ("iminodiacetic_acid", "dianion"), ("citric_acid", "dianion"),
        }
        states = [s for s in states if (s["ligand"], s["state"]) in sample]

    ref_a_atoms, ref_a_xyz = build_tetra_aqua_reference()
    ref_c_atoms, ref_c_xyz = build_tetra_chloride_reference()
    ref_a = run_xtb_job(xtb, "reference_Cu_H2O4_2plus", ref_a_atoms, ref_a_xyz,
                        +2, 1, job_root, True, timeout)
    ref_c = run_xtb_job(xtb, "reference_CuCl4_2minus", ref_c_atoms, ref_c_xyz,
                        -2, 1, job_root, True, timeout)
    water_xyz = np.asarray([
        [0.0, 0.0, 0.0], [WATER_OH, 0.0, 0.0],
        [WATER_OH * math.cos(math.radians(WATER_HOH_DEG)),
         WATER_OH * math.sin(math.radians(WATER_HOH_DEG)), 0.0],
    ])
    # Optimize isolated water with the same GFN2-xTB/ALPB(water) setup used
    # for the other molecular reference species before using its energy in
    # the balanced aqua-substitution reaction.
    free_water = run_xtb_job(xtb, "free_water", ["O", "H", "H"], water_xyz,
                             0, 0, job_root, True, timeout)
    free_cl = run_xtb_job(xtb, "free_chloride", ["Cl"], np.zeros((1, 3)),
                          -1, 0, job_root, False, timeout)
    refs = [ref_a, ref_c, free_water, free_cl]
    all_jobs = [dict(j) for j in refs]
    contact_rows: list[dict[str, Any]] = []
    if not all(x["successful"] for x in refs):
        raise RuntimeError("At least one shared Cu/water/chloride reference calculation failed")

    site_rows = []
    for st in states:
        ligand_id = f"{st['ligand']}__{st['state']}"
        free_lig = run_xtb_job(
            xtb, f"free_ligand_{ligand_id}", st["atoms"], st["xyz"],
            st["net_charge"], 0, job_root, True, timeout,
        )
        all_jobs.append(dict(free_lig))
        if not free_lig["successful"]:
            raise RuntimeError(f"ALPB(water) free-ligand optimization failed for {ligand_id}")
        for donor_idx in st["donors"]:
            donor_el = st["atoms"][donor_idx]
            tag = f"d{donor_idx + 1:02d}{donor_el}"
            aqua_atoms, aqua_xyz, cu_i = build_mono_complex(
                st["atoms"], st["xyz"], st["mol"], donor_idx, "water"
            )
            chl_atoms, chl_xyz, _ = build_mono_complex(
                st["atoms"], st["xyz"], st["mol"], donor_idx, "chloride"
            )
            aqua = run_xtb_job(
                xtb, f"CuL_H2O3_{ligand_id}_{tag}", aqua_atoms, aqua_xyz,
                st["net_charge"] + 2, 1, job_root, True, timeout,
            )
            chl = run_xtb_job(
                xtb, f"CuLCl3_{ligand_id}_{tag}", chl_atoms, chl_xyz,
                st["net_charge"] - 1, 1, job_root, True, timeout,
            )
            def donor_distance(job: dict[str, Any]) -> float:
                if not job["successful"]:
                    return math.nan
                final = np.asarray(job["output_xyz"], dtype=float)
                return float(np.linalg.norm(final[cu_i] - final[donor_idx]))
            da, dc = donor_distance(aqua), donor_distance(chl)
            all_jobs.extend([dict(aqua), dict(chl)])
            aqua_contacts, chloride_contacts = [], []
            for model_name, job, target in (("aqua", aqua, aqua_contacts), ("chloride", chl, chloride_contacts)):
                if job["successful"]:
                    final_xyz = np.asarray(job["output_xyz"], dtype=float)
                    for contact in cu_on_contacts(job["output_atoms"], final_xyz, cu_i, cutoff=2.60):
                        row = {"ligand": st["ligand"], "state": st["state"], "net_charge": st["net_charge"],
                               "model": model_name, "job_id": job["job_id"],
                               "ligand_atom_count": len(st["atoms"]),
                               "is_ligand_donor": contact["donor_atom_index_1based"] <= len(st["atoms"]),
                               "selected_donor_atom_index_1based": donor_idx + 1, **contact}
                        contact_rows.append(row)
                        target.append(row)
            el = free_lig["energy_hartree"]
            de_a = (aqua["energy_hartree"] + free_water["energy_hartree"]
                    - ref_a["energy_hartree"] - el) if aqua["successful"] else math.nan
            de_c = (chl["energy_hartree"] + free_cl["energy_hartree"]
                    - ref_c["energy_hartree"] - el) if chl["successful"] else math.nan
            site_rows.append({
                "ligand": st["ligand"], "display_name": st["display_name"],
                "state": st["state"], "net_charge": st["net_charge"],
                "source_lowest_conformer": st["conformer_number"],
                "donor_atom_index_1based": donor_idx + 1, "donor_element": donor_el,
                "number_of_candidate_donors": len(st["donors"]),
                "free_ligand_successful": free_lig["successful"],
                "aqua_successful": aqua["successful"], "chloride_successful": chl["successful"],
                "Cu_donor_distance_aqua_A": da, "Cu_donor_distance_chloride_A": dc,
                "HOMO_LUMO_gap_aqua_eV": aqua.get("homo_lumo_gap_eV", math.nan),
                "HOMO_LUMO_gap_chloride_eV": chl.get("homo_lumo_gap_eV", math.nan),
                "Cu_O_contacts_aqua_le_2p60A": sum(x["donor_element"] == "O" for x in aqua_contacts),
                "Cu_N_contacts_aqua_le_2p60A": sum(x["donor_element"] == "N" for x in aqua_contacts),
                "Cu_O_contacts_chloride_le_2p60A": sum(x["donor_element"] == "O" for x in chloride_contacts),
                "Cu_N_contacts_chloride_le_2p60A": sum(x["donor_element"] == "N" for x in chloride_contacts),
                "ligand_Cu_O_contacts_aqua_le_2p60A": sum(x["donor_element"] == "O" and x["donor_atom_index_1based"] <= len(st["atoms"]) for x in aqua_contacts),
                "ligand_Cu_N_contacts_aqua_le_2p60A": sum(x["donor_element"] == "N" and x["donor_atom_index_1based"] <= len(st["atoms"]) for x in aqua_contacts),
                "ligand_Cu_O_contacts_chloride_le_2p60A": sum(x["donor_element"] == "O" and x["donor_atom_index_1based"] <= len(st["atoms"]) for x in chloride_contacts),
                "ligand_Cu_N_contacts_chloride_le_2p60A": sum(x["donor_element"] == "N" and x["donor_atom_index_1based"] <= len(st["atoms"]) for x in chloride_contacts),
                "deltaE_aqua_exchange_kcal_mol": de_a * HARTREE_TO_KCAL_MOL if math.isfinite(de_a) else math.nan,
                "deltaE_chloride_exchange_kcal_mol": de_c * HARTREE_TO_KCAL_MOL if math.isfinite(de_c) else math.nan,
                "delta_deltaE_chloride_minus_aqua_kcal_mol": (
                    (de_c - de_a) * HARTREE_TO_KCAL_MOL
                    if math.isfinite(de_c) and math.isfinite(de_a) else math.nan
                ),
                "aqua_site_retained_2p8A": bool(da <= 2.8) if math.isfinite(da) else False,
                "chloride_site_retained_2p8A": bool(dc <= 2.8) if math.isfinite(dc) else False,
                "aqua_job_id": aqua["job_id"], "chloride_job_id": chl["job_id"],
                "aqua_error": aqua["error"], "chloride_error": chl["error"],
            })

    site_df = pd.DataFrame(site_rows)
    best_rows = []
    for (ligand, state), group in site_df.groupby(["ligand", "state"], sort=True):
        va = group[group["aqua_successful"].fillna(False) & group["aqua_site_retained_2p8A"].fillna(False)]
        vc = group[group["chloride_successful"].fillna(False) & group["chloride_site_retained_2p8A"].fillna(False)]
        ba = va.loc[va["deltaE_aqua_exchange_kcal_mol"].idxmin()] if not va.empty else None
        bc = vc.loc[vc["deltaE_chloride_exchange_kcal_mol"].idxmin()] if not vc.empty else None
        best_rows.append({
            "ligand": ligand, "state": state, "net_charge": int(group["net_charge"].iloc[0]),
            "candidate_donor_sites": int(group["donor_atom_index_1based"].notna().sum()),
            "best_aqua_donor_atom_1based": int(ba["donor_atom_index_1based"]) if ba is not None else None,
            "best_aqua_donor_element": str(ba["donor_element"]) if ba is not None else "",
            "best_deltaE_aqua_exchange_kcal_mol": float(ba["deltaE_aqua_exchange_kcal_mol"]) if ba is not None else math.nan,
            "best_chloride_donor_atom_1based": int(bc["donor_atom_index_1based"]) if bc is not None else None,
            "best_chloride_donor_element": str(bc["donor_element"]) if bc is not None else "",
            "best_deltaE_chloride_exchange_kcal_mol": float(bc["deltaE_chloride_exchange_kcal_mol"]) if bc is not None else math.nan,
            "note": "Most exothermic retained donor-site result in this microstate; not an equilibrium constant.",
        })
    best_df = pd.DataFrame(best_rows)

    output_dir.mkdir(parents=True, exist_ok=True)
    site_df.to_csv(output_dir / "copper_competition_all_donor_sites.csv", index=False)
    best_df.to_csv(output_dir / "copper_competition_best_by_microstate.csv", index=False)
    pd.DataFrame(contact_rows).to_csv(output_dir / "copper_ON_contacts_le_2p60A.csv", index=False)
    manifest_rows = [{k: v for k, v in job.items() if k not in {"output_atoms", "output_xyz"}} for job in all_jobs]
    pd.DataFrame(manifest_rows).to_csv(output_dir / "copper_job_manifest.csv", index=False)
    pd.DataFrame([{k: v for k, v in j.items() if k not in {"output_atoms", "output_xyz"}}
                  for j in refs]).to_csv(output_dir / "copper_reference_species.csv", index=False)
    summary = {
        "method": "GFN2-xTB 6.7.1; ALPB(water); geometry optimization; Cu(II) doublet UHF=1",
        "ligand_microstates_processed": len(states),
        "molecular_identities_processed": len({s["ligand"] for s in states}),
        "candidate_donor_site_count": int(site_df["donor_atom_index_1based"].notna().sum()),
        "successful_aqua_complexes": int(site_df["aqua_successful"].fillna(False).sum()),
        "successful_chloride_complexes": int(site_df["chloride_successful"].fillna(False).sum()),
        "complex_optimization_jobs": int(len(site_df) * 2),
        "contact_pairs_le_2p60A": int(len(contact_rows)),
        "aqua_sites_retained": int(site_df["aqua_site_retained_2p8A"].fillna(False).sum()),
        "chloride_sites_retained": int(site_df["chloride_site_retained_2p8A"].fillna(False).sum()),
        "reference_species_successful": {j["job_id"]: j["successful"] for j in refs},
        "reaction_aqua": "[Cu(H2O)4]2+ + L(q) -> [CuL(H2O)3](q+2) + H2O",
        "reaction_chloride": "[CuCl4]2- + L(q) -> [CuLCl3](q-1) + Cl-",
        "deltaE_formula_aqua": "E[CuL(H2O)3] + E[H2O] - E[Cu(H2O)4] - E[L]",
        "deltaE_formula_chloride": "E[CuLCl3] + E[Cl-] - E[CuCl4] - E[L]",
        "limitations": [
            "The tetraaqua reference is a truncated four-coordinate Cu(II) model, not a complete aqueous hydration-shell model.",
            "The two substitution reactions are balanced separately; their difference is not a concentration-dependent selectivity or equilibrium constant.",
            "The initial Cu--O/N donor separation is 2.05 Å for every starting complex; all final Cu--O and Cu--N pairs within 2.60 Å are enumerated.",
            "ALPB(water) omits explicit ionic strength, chloride activity, DES components, and water activity.",
            "GFN2-xTB electronic energies omit thermal, entropic, and standard-state corrections.",
            "Only monodentate O/N starting sites were screened; chelation and alternative coordination numbers were not exhaustively explored.",
            "Lowest sampled gas-phase ligand conformers are starting structures, not proven global solution minima.",
            "No extraction yield, experimental loading, or process performance is predicted.",
        ],
    }
    (output_dir / "copper_competition_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plot = best_df.dropna(subset=["best_deltaE_aqua_exchange_kcal_mol",
                                      "best_deltaE_chloride_exchange_kcal_mol"])
        if not plot.empty:
            fig, ax = plt.subplots(figsize=(8.5, max(5, 0.28 * len(plot))))
            y = np.arange(len(plot))
            ax.scatter(plot["best_deltaE_aqua_exchange_kcal_mol"], y, label="Replace one water", marker="o")
            ax.scatter(plot["best_deltaE_chloride_exchange_kcal_mol"], y, label="Replace one chloride", marker="s")
            ax.axvline(0, color="black", linewidth=0.8)
            ax.set_yticks(y, [f"{r.ligand} / {r.state}" for r in plot.itertuples()])
            ax.set_xlabel("Balanced substitution electronic energy (kcal mol$^{-1}$)")
            ax.set_title("Cu(II) ligand substitution screen; GFN2-xTB/ALPB(water)")
            ax.grid(axis="x", alpha=0.25)
            ax.legend(frameon=False)
            fig.tight_layout()
            fig.savefig(output_dir / "copper_substitution_energy_comparison.png", dpi=220)
            plt.close(fig)
    except ImportError:
        pass
    print(json.dumps(summary, indent=2))
    return summary


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--xtb", default="xtb")
    p.add_argument("--timeout", type=int, default=180)
    p.add_argument("--pilot", action="store_true")
    args = p.parse_args()
    optimize_copper_screen(args.results_dir, args.output_dir, args.xtb, args.timeout, args.pilot)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
