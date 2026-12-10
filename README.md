# Ternary DES copper-recovery study

This repository contains a critical revision and reproducible computational audit of a proposed choline chloride–glutaric acid–glycerol solvent system.

## Automated xTB workflow

The GitHub Actions workflow at [`.github/workflows/ternary-des-xtb.yml`](.github/workflows/ternary-des-xtb.yml) installs xTB 6.7.1 and the scientific Python stack from conda-forge, reconstructs the preserved source archive, applies the current xTB code patch, runs the test suite, then attempts GFN2-xTB optimization of RDKit-generated isolated-ligand conformers. The workflow retains raw logs and optimized geometries as a run artifact and commits result tables to `ternary_des_paper_v1/results/` after a successful run.

## Reproduce locally

```bash
bash restore_and_patch.sh
conda env create -f .github/environment.yml
conda activate ternary-des-xtb
python -m pip install --no-deps -e ternary_des_paper_v1
cd ternary_des_paper_v1
python -m pytest -q
python run_pipeline.py --mode all --outdir results --num-confs 3 --xtb-timeout 600 --require-xtb
```

## Scientific scope and limitations

The new xTB stage optimizes isolated ligand microstates in the gas phase. Each microstate is assigned a formal charge from its explicit SMILES and a closed-shell electronic configuration (`UHF=0`). Conformer-energy spreads are reported only within the same ligand identity and the same charge state. They must not be used to rank different molecular formulas or protonation states.

This stage does **not** model Cu-containing complexes, chloride competition, choline chloride/glycerol solvent effects, ligand-exchange reactions, or extraction free energies. Consequently, it produces no Cu-binding energies and does not validate copper-extraction performance. A Cu-complex study needs chemically defensible coordination structures, spin-state checks, balanced reference reactions, and an appropriate solvent/speciation treatment before calculated energies can be interpreted.

The previous draft's Cu energies remain transcribed source values, not reproduced calculations. The cyclic techno-economic results are sensitivity scenarios based on explicit input assumptions, not verified market quotations or experimental measurements.

## Preserved source snapshot

The `.source_archive_parts/` files hold the earlier source archive. `restore_and_patch.sh` reconstructs it and overlays the current xTB implementation from `.github/patches/patch_bundle.tar.gz.b64`.
