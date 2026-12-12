import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit_copper_outputs import parse_job

def test_extracts_all_cu_o_and_cu_n_contacts_and_homo_gap(tmp_path):
    d=tmp_path/"CuL_demo"; d.mkdir()
    (d/"xtbopt.xyz").write_text("4\noptimized\nCu 0 0 0\nO 2.0 0 0\nN 0 2.5 0\nC 3 3 3\n")
    (d/"stdout.log").write_text("normal termination of xtb\nTOTAL ENERGY -12.345 Eh\nHOMO-LUMO GAP 2.50 eV\n")
    (d/".xtboptok").write_text("")
    row, contacts=parse_job(d)
    assert row["status"]=="converged"
    assert row["total_energy_hartree"]==-12.345
    assert row["homo_lumo_gap_eV"]==2.50
    assert {x["donor_element"] for x in contacts}=={"O","N"}
    assert len(contacts)==2

def test_missing_geometry_is_not_marked_converged(tmp_path):
    d=tmp_path/"CuL_missing"; d.mkdir()
    row, contacts=parse_job(d)
    assert row["status"]=="missing_optimized_xyz"
    assert contacts==[]
