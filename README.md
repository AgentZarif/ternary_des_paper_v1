# Proposed ChCl–glutaric acid–glycerol medium: computational pre-assessment

This repository contains a reproducible computational pre-assessment of a proposed choline chloride–glutaric acid–glycerol composition. The manuscript combines isolated-molecule conformer analysis with a conditional solvent-reuse cost model. It does **not** claim to demonstrate copper extraction or validate the composition as a deep eutectic solvent.

## Manuscript

- [`manuscript.md`](manuscript.md) — full research manuscript and methods.

## Original molecular calculation

GitHub Actions run [48704419457](https://github.com/AgentZarif/ternary_des_paper_v1/actions/runs/48704419457) completed successfully on 11 December 2026. It used GFN2-xTB 6.7.1 and RDKit 2026.09.3 to perform 189 isolated-ligand geometry optimizations across 40 explicit formal-charge microstates (16 molecular identities). The independent raw-output audit passed all 189 jobs. Twelve singleton microstates have undefined within-state energy spans and are excluded from span-distribution statistics.

The calculation tables, run manifest, optimized coordinates, job metadata, and raw xTB logs are preserved under [`ternary_des_paper_v1/results/`](ternary_des_paper_v1/results/).

## New extended research analysis

The root-level [`extended_research_analysis.py`](extended_research_analysis.py) performs two additional analyses directly from the committed run-6 data:

1. **Exhaustive conformer rarefaction.** For every microstate with at least two optimized conformers, it enumerates every possible subset of sizes `k = 2, ..., n`, calculates the subset energy range, and reports its ratio to that microstate's full *observed* range. It does not compare energies between different molecules or charges, and it does not claim global conformational convergence.
2. **Economic feasibility boundary.** It recomputes the 304-case loading/loss grid, shows the complete finite cycle-count range (including thresholds above 100), and calculates the strict loading/loss boundary implied by the asymptotic cost equation.

Reproduce the extended analysis after restoring the source archive and running the original calculation workflow:

```bash
python extended_research_analysis.py \
  --results-dir ternary_des_paper_v1/results \
  --output-dir ternary_des_paper_v1/results/extended_research_analysis
python -m pytest -q tests/test_extended_research_analysis.py
```

A dedicated GitHub Actions workflow runs these tests and analysis against the existing committed results; it does not rerun the 189 xTB jobs. The generated CSVs, JSON summary, and figures are saved under `ternary_des_paper_v1/results/extended_research_analysis/`.

## Scientific limits

The xTB calculations are isolated gas-phase ligand conformer optimizations. They contain no copper, chloride, water, ALPB/GBSA solvent model, or balanced ligand-exchange calculation. They do not calculate Cu-binding energies, predict DES speciation, or demonstrate copper extraction. The old five-candidate Cu-binding values in the preliminary audit are transcribed draft data, not reproduced calculations.

The nominal composition has not been experimentally demonstrated to form a DES. Its phase behaviour, thermal properties, water content, metal loading, selectivity, reuse stability, and extraction performance remain unmeasured. The cyclic solvent-cost model uses illustrative assumptions rather than supplier quotations or process measurements; it omits important capital, energy, labour, purification, and waste-treatment costs.

The results should therefore be read as a methods/data and conditional-feasibility study, not as a validated copper-recovery process or a complete techno-economic assessment.