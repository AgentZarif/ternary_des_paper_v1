# Ternary DES copper-recovery study

This repository hosts a critical audit, a limited isolated-ligand GFN2-xTB conformer screen, and a parametric solvent-reuse cost analysis for a proposed choline chloride–glutaric acid–glycerol formulation.

## Manuscript

- [Revised manuscript v0.4.0](manuscript.md.gz) — gzip-compressed Markdown. Decompress with `gzip -d manuscript.md.gz` to obtain `manuscript.md`.
- [Local plain-Markdown version](https://github.com/AgentZarif/ternary_des_paper_v1/blob/main/manuscript.md.gz) — the repository stores the compressed manuscript to keep the Git history compact.

## Verified computation

GitHub Actions run [48566641030](https://github.com/AgentZarif/ternary_des_paper_v1/actions/runs/48566641030) completed successfully on 10 December 2026. The workflow used GFN2-xTB 6.7.1 and RDKit 2026.09.3 to perform 85 isolated-ligand geometry optimizations across 40 explicit ligand-state entries (16 retained ligand identities). All 85 jobs were recorded as successful and converged; there were no failed jobs, timeouts, or state-generation failures.

The generated tables, manifest, optimized geometries, job metadata, and raw xTB logs are preserved under [`ternary_des_paper_v1/results/`](ternary_des_paper_v1/results/). The current results commit is [`6dc17aa`](https://github.com/AgentZarif/ternary_des_paper_v1/commit/6dc17aaade28b99fd1043fe40b14aae5655dcbae).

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

For method details and interpretation limits, see the manuscript and `ternary_des_paper_v1/docs/reproducibility.md` after restoring the source archive.
