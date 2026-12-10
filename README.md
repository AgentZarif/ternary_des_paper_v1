# Ternary DES copper-recovery study

This repository contains the revised manuscript and its reproducible analysis package for a proposed choline chloride–glutaric acid–glycerol solvent system.

## Project contents

The complete source package is provided in [ternary_des_paper_v1_source.tar.xz](ternary_des_paper_v1_source.tar.xz). It includes:
- The revised research manuscript and critical revision audit.
- The Python analytical package, RDKit conformer-inventory pipeline, and unit tests.
- The transcribed five-candidate dataset and derived TEA/statistical tables.
- Reproducibility instructions and bibliographic references.

## Verification status

- Unit tests: **13 passed** in the local environment.
- Analytical model and RDKit ligand-only inventory: executed successfully; 40 ligand/protonation-state combinations were inventoried.
- xTB and PySCF: unavailable in the execution environment. No new Cu-complex energies or DFT validation are claimed.
- The reported electronic energies remain transcribed from the earlier draft, not independently reproduced.
- Economic prices, loading, loss, and OPEX values are scenario assumptions, not quotations or measured data.

## Local reproduction

Extract the archive, then run:

```bash
python -m pip install -e ".[chem,dev]"
python -m pytest -q
python run_pipeline.py --mode all --outdir results --num-confs 5
```

## Research-integrity note

This project is a data audit and parametric solvent-cost study. It does not establish that glutaric acid is the operative Cu(II) chelator or demonstrate process viability. Chloride-driven copper speciation in ChCl-containing media must be tested directly for the proposed ternary formulation.
