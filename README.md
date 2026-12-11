# Ternary DES copper-recovery study

This repository contains a computational pre-assessment of a proposed choline chloride–glutaric acid–glycerol medium. The research article combines an isolated-molecule conformer dataset with a conditional solvent-reuse cost model; it does not claim to demonstrate copper extraction.

## Manuscript

- [`manuscript.md`](manuscript.md) — research manuscript; the repository version is the primary text.

## Verified computation

GitHub Actions run [`48704419457`](https://github.com/AgentZarif/ternary_des_paper_v1/actions/runs/48704419457) completed successfully on 11 December 2026. It used GFN2-xTB 6.7.1 and RDKit 2026.09.3 to perform 189 isolated-ligand geometry optimizations across 40 explicit ligand-state entries (16 ligand identities). An independent raw-output audit passed all 189 jobs. Singleton states are marked as having an unestimable energy span and excluded from span statistics.

The generated tables, manifest, optimized geometries, job metadata, and raw xTB logs are preserved under [`ternary_des_paper_v1/results/`](ternary_des_paper_v1/results/). The result commit is [`6dc17aa`](https://github.com/AgentZarif/ternary_des_paper_v1/commit/6dc17aaade28b99fd1043fe40b14aae5655dcbae).

## Important scientific limits

The new xTB calculations are **isolated gas-phase ligand conformer optimizations**. They include no copper, chloride, water, choline chloride/glycerol solvent environment, ALPB/GBSA model, or balanced ligand-exchange reaction. They do not calculate Cu-binding energies, predict DES speciation, or demonstrate copper extraction. Their energy spans are compared only among conformers of the same ligand and fixed formal charge state. The old five-candidate Cu-binding energies remain transcribed draft data, not reproduced calculations.

The cyclic solvent-cost model is a sensitivity analysis using illustrative input assumptions, not measured process performance or verified supplier quotations.

## Reproduce the workflow

```bash
bash restore_and_patch.sh
conda env create -f .github/environment.yml
conda activate ternary-des-xtb
python -m pip install --no-deps -e ternary_des_paper_v1
cd ternary_des_paper_v1
python -m pytest -q
python run_pipeline.py --mode all --outdir results --num-confs 3 --xtb-timeout 600 --require-xtb
```

For protocol details and exact counts, see the manuscript and `ternary_des_paper_v1/docs/reproducibility.md` after restoring the source archive.