#!/usr/bin/env python3
"""Audit committed Cu(II) xTB geometries and extract every short Cu-O/N contact.

This is a post-processing audit of existing raw jobs; it does not invent or
rerun calculations. Energies and orbital gaps are read from xTB logs, while
all Cu--O/N distances are recomputed from the optimized XYZ coordinates.
"""
from __future__ import annotations
import argparse, csv, json, math, re
from pathlib import Path
import numpy as np

HOMO_RE = re.compile(r"HOMO[- ]LUMO GAP\s+([-+0-9.Ee]+)\s+eV", re.I)
ENERGY_RE = re.compile(r"TOTAL ENERGY\s+([-+0-9.Ee]+)\s+Eh", re.I)

def read_xyz(path: Path):
    lines = path.read_text().splitlines()
    n = int(lines[0].strip())
    if len(lines) < n + 2: raise ValueError(f"truncated XYZ: {path}")
    atoms, xyz = [], []
    for line in lines[2:n+2]:
        f = line.split()
        atoms.append(f[0])
        xyz.append([float(v) for v in f[1:4]])
    a = np.asarray(xyz, dtype=float)
    if a.shape != (n, 3) or not np.isfinite(a).all(): raise ValueError(f"invalid XYZ: {path}")
    return atoms, a

def parse_job(job_dir: Path, cutoff: float = 2.60):
    xyz_path = job_dir / "xtbopt.xyz"
    log_path = job_dir / "stdout.log"
    if not xyz_path.exists(): return {"job_id": job_dir.name, "status": "missing_optimized_xyz"}, []
    if not log_path.exists(): return {"job_id": job_dir.name, "status": "missing_stdout_log"}, []
    atoms, xyz = read_xyz(xyz_path)
    log = log_path.read_text(errors="replace")
    em = ENERGY_RE.findall(log)
    gm = HOMO_RE.findall(log)
    cu = [i for i, e in enumerate(atoms) if e.lower() == "cu"]
    donors = [i for i, e in enumerate(atoms) if e.upper() in {"O", "N"}]
    contacts = []
    for ci in cu:
        for di in donors:
            d = float(np.linalg.norm(xyz[ci] - xyz[di]))
            if d <= cutoff:
                contacts.append({"job_id": job_dir.name, "cu_atom_index_1based": ci+1,
                                 "donor_atom_index_1based": di+1, "donor_element": atoms[di].upper(),
                                 "distance_A": d})
    converged = (job_dir / ".xtboptok").exists()
    normal = ("normal termination of xtb" in log.lower()) or ("finished run on" in log.lower())
    status = "converged" if converged and normal and em else ("not_converged" if not converged else "incomplete_log")
    for contact in contacts:
        contact["status"] = status
    return {"job_id": job_dir.name, "status": status,
            "total_energy_hartree": float(em[-1]) if em else None,
            "homo_lumo_gap_eV": float(gm[-1]) if gm else None,
            "n_cu_atoms": len(cu), "n_O_N_contacts_within_cutoff": len(contacts)}, contacts

def run(results_dir: Path, output_dir: Path):
    jobs_dir = results_dir / "copper_competition" / "jobs"
    if not jobs_dir.is_dir(): raise FileNotFoundError(jobs_dir)
    rows, contacts = [], []
    for d in sorted(p for p in jobs_dir.iterdir() if p.is_dir() and p.name.startswith(("CuL_H2O3_", "CuLCl3_"))):
        row, pairs = parse_job(d)
        rows.append(row); contacts.extend(pairs)
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, data in [("copper_job_audit.csv", rows), ("copper_ON_contacts_le_2p60A.csv", contacts)]:
        keys = sorted({k for r in data for k in r})
        with (output_dir/name).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(data)
    converged_contacts = [c for c in contacts if c["status"] == "converged"]
    nonconverged_contacts = [c for c in contacts if c["status"] != "converged"]
    def contact_counts(items):
        return {"total": len(items), "O": sum(c["donor_element"] == "O" for c in items),
                "N": sum(c["donor_element"] == "N" for c in items)}
    summary = {
        "job_directories_found": len(rows),
        "converged_jobs": sum(r["status"] == "converged" for r in rows),
        "missing_optimized_xyz_jobs": sum(r["status"] == "missing_optimized_xyz" for r in rows),
        "not_converged_jobs": sum(r["status"] == "not_converged" for r in rows),
        "incomplete_log_jobs": sum(r["status"] == "incomplete_log" for r in rows),
        "jobs_with_missing_homo_lumo_gap": sum(r.get("homo_lumo_gap_eV") is None for r in rows),
        "Cu_O_N_contacts_all_available_optimized_xyz_within_2p60A": contact_counts(contacts),
        "Cu_O_N_contacts_converged_jobs_within_2p60A": contact_counts(converged_contacts),
        "Cu_O_N_contacts_nonconverged_or_incomplete_jobs_within_2p60A": contact_counts(nonconverged_contacts),
        "cutoff_A": 2.60,
        "distance_method": "Euclidean distances recomputed from xTB optimized XYZ; all Cu atoms against every O and N atom",
        "caveat": "Post-processing of committed outputs only; this audit does not establish global minima, solution speciation, or extraction performance."
    }
    (output_dir/"copper_job_audit_summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))
    return summary

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--results-dir",type=Path,required=True)
    p.add_argument("--output-dir",type=Path,required=True)
    a=p.parse_args(); run(a.results_dir,a.output_dir)
