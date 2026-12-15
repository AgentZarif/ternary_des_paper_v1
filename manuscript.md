---
header-includes:
  - \usepackage{titling}
  - \pretitle{\begin{center}\large\bfseries}
  - \posttitle{\end{center}}
---
# Conformer Rarefaction, Cu(II) Coordination Screening, and Reuse Economics for a Proposed Choline Chloride–Glutaric Acid–Glycerol Medium

**Hasanul H. Zarif**  
Independent Researcher, Sylhet, Bangladesh  

## Abstract

Deep eutectic solvents (DESs) are being investigated as media for metal separation, but a candidate formulation should not be treated as a validated DES or an effective extraction medium before its phase behaviour, composition, and process performance are established. This study presents a reproducible computational pre-assessment of a proposed choline chloride–glutaric acid–glycerol composition, combining isolated-molecule conformer analysis, a chloride-aware Cu(II) ligand-exchange screen, and a conditional solvent-reuse cost model. A workflow using RDKit ETKDGv3 and GFN2-xTB (xTB 6.7.1) optimized 189 geometries across 40 explicitly encoded formal-charge microstates representing 16 molecular identities; all jobs passed the recorded execution and raw-output checks. Because the number of optimized conformers varied from one to ten per microstate, an exhaustive rarefaction analysis enumerated 5,207 within-state conformer subsets. The median fraction of each microstate's full observed electronic-energy range recovered by subsets of two, four, and six conformers was 48.2%, 84.7%, and 96.7%, respectively. At six conformers, 13 of 18 eligible microstates had a mean subset recovery of at least 90%; at seven conformers, all 16 eligible microstates did. These results quantify recovery of the finite observed sample range, not convergence to the complete conformational landscape. The economic model gives an illustrative fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping loading ceiling of 92.411 g Cu kg⁻¹ medium under a stated 1:1 Cu:glutaric-acid assumption. For a 9.00 USD kg⁻¹ Cu benchmark and 1.50 USD kg⁻¹ Cu operating-cost assumption, a finite reuse-cycle threshold requires loading above 21.44 g kg⁻¹ at 5% inventory loss, or above 34.30 g kg⁻¹ at 8% loss. The Cu(II) screen optimized 285 of 344 candidate complex geometries (138 aqua and 147 chloride models) with GFN2-xTB/ALPB(water), using separately charge-balanced tetraaqua and tetrachlorocuprate substitution references; the median best-site electronic substitution energies were −22.04 and −11.64 kcal mol⁻¹, respectively. A donor-site selection-sensitivity analysis gave less exothermic medians of −18.47 and −9.43 kcal mol⁻¹ when within-microstate site medians replaced minima. These are model-dependent electronic-energy summaries, not equilibrium constants or extraction predictions. The study provides reproducible molecular and coordination datasets, a finite-sample diagnostic of conformer sampling, and an analytical economic-feasibility boundary; it does not demonstrate copper recovery or formation of an experimentally validated DES.

**Keywords:** deep eutectic solvents; conformer sampling; rarefaction analysis; GFN2-xTB; reproducible computation; solvent reuse; economic feasibility.

---

## 1. Introduction

The recovery of metals from secondary resources is an important component of resource efficiency and circular-materials research. Deep eutectic solvents (DESs) have attracted interest because their compositions can be varied through combinations of hydrogen-bond acceptors and donors, creating media with tunable acidity, viscosity, water response, and metal-ion interactions [1,2]. Their use in separation processes is not determined by the component list alone. Metal speciation, the availability of coordinating anions, solvent composition, and process losses all affect the behaviour and economics of a DES-based process [2].

Choline chloride (ChCl) is a common hydrogen-bond acceptor in DES formulations. Carboxylic acids and polyols are frequently investigated as hydrogen-bond donors, and binary ChCl systems containing carboxylic acids or glycerol have substantial prior literature [1,3]. The present study concerns a proposed ternary composition containing ChCl, glutaric acid, and glycerol at a nominal molar ratio of 1:0.5:1.5. The available data do not include a phase diagram, differential-scanning-calorimetry measurement, or other experimental evidence that this exact ternary composition forms a deep eutectic phase. It is therefore referred to below as a *proposed medium* or *candidate formulation*, rather than as an experimentally validated DES.

An important mechanistic question for ChCl-containing media is whether the organic donor directly coordinates the metal ion or whether chloride is the dominant ligand. This cannot be answered by calculating the interaction of an isolated metal ion with an isolated organic molecule alone. A 2026 experimental and molecular-dynamics study of a different binary ChCl–malonic-acid formulation reported a maximum Cu recovery of 89.5% under its own optimized conditions and identified stable [CuCl₄]²⁻ first-shell coordination, with negligible direct coordination by malonic acid under the studied conditions [4]. Those results belong to that binary system and are not quantitatively transferable to the ternary formulation considered here; they do, however, demonstrate why chloride must be included in a metal-speciation model. Separately, long-term and thermal degradation through esterification has been reported for ChCl–carboxylic-acid DES families, making solvent stability and inventory loss relevant to reuse economics [5].

Molecular conformer screening can help establish whether the isolated molecular inputs produce reproducible optimized geometries and whether a small number of starting structures adequately samples the conformational landscape. It cannot, by itself, predict the dominant protonation state in a DES, metal-binding selectivity, or extraction yield. The GFN2-xTB method provides a computationally efficient semiempirical approach for molecular structures [6], while ETKDG methods provide a reproducible route to generate starting conformers from molecular graphs [7]. Their use here is intentionally limited to isolated-molecule geometry analysis.

The objectives of this work are therefore: (i) to generate and optimize a reproducible set of isolated-molecule structures across explicitly encoded formal-charge states; (ii) to quantify the achieved conformer sampling and determine, by exhaustive subset enumeration, how much of each microstate’s observed energy range is recovered at reduced sampling depths; (iii) to screen balanced monodentate Cu(II) ligand-for-water and ligand-for-chloride substitution reactions using GFN2-xTB/ALPB(water); and (iv) to derive transparent solvent-reuse cost thresholds and analytical feasibility boundaries under explicitly stated, illustrative assumptions. The paper does not claim an optimized extraction recipe, experimentally validate Cu(II) coordination, or establish process performance.

## 2. Computational and economic methods

### 2.1. Definition of the proposed composition

The notional composition is 1 mol ChCl, 0.5 mol glutaric acid, and 1.5 mol glycerol. Using molar masses of 139.623, 132.115, and 92.094 g mol⁻¹, respectively, the mass associated with one nominal composition unit is

$$
 m_{\mathrm{unit}}=139.623+0.5(132.115)+1.5(92.094)=343.8215\ \mathrm{g}.
$$

This is a compositional bookkeeping unit, not evidence of a discrete molecular complex or an experimentally established eutectic structure.

### 2.2. Conformer generation and GFN2-xTB optimization

The computational dataset contains 40 explicitly encoded formal-charge structures across 16 molecular structure identities. The formal-charge labels describe the structures supplied to the calculation; they are not predictions of solution pKa values or of the dominant species in the proposed medium. Candidate geometries were generated using RDKit 2026.09.3 and its ETKDGv3 distance-geometry procedure [7]. Where available, MMFF94s was used for preliminary geometry cleanup; UFF was used when MMFF94s parameters were unavailable. Up to ten conformers were requested for each formal-charge structure.

The generated geometries were optimized with GFN2-xTB using xTB version 6.7.1 [6]. Formal molecular charges were taken from the input structures, and the calculations used UHF = 0. The calculations were isolated-molecule, gas-phase geometry optimizations: no implicit solvent model, counterions, explicit ChCl, glycerol matrix, water, or copper species were included. The calculations did not include vibrational corrections, thermal corrections, configurational entropy, or Boltzmann population estimates.

For a given structure identity and fixed formal charge, the sampled energy span was defined as

$$
 \Delta E_{\mathrm{span}}=\max_i(E_i)-\min_i(E_i),
$$

where the set of $E_i$ values contains only the optimized conformers of that same input structure and charge state. Energies were converted from Hartree to kcal mol⁻¹ using 627.509474 kcal mol⁻¹ Hartree⁻¹. No absolute-energy comparison was made between different molecular identities or different formal charges. A span is undefined for a state with only one optimized conformer; such singleton states are excluded from the distributional statistics rather than being assigned a physically meaningful zero span.

### 2.3. Calculation and data-integrity checks

The GitHub Actions workflow records the xTB and RDKit versions, the requested conformer count, each job's input and optimized coordinates, job metadata, standard output and standard error, and a machine-readable run manifest. A separate analysis program checks, for every job, the return code, timeout flag, normal-termination message, geometry-optimization convergence marker, atom identity and order, finite coordinates, and consistency of the total energy and charge between job metadata and the result table. The analysis also calculates within-state relative energies and geometric descriptors. Heavy-atom RMSD is evaluated after rigid-body Kabsch alignment while preserving atom order; it is not symmetry-corrected. O···H–O contacts are counted using geometric distance and angle cutoffs and are not interpreted as hydrogen-bond energies.

### 2.4. Exhaustive conformer-sampling rarefaction

Sampling depth was evaluated separately within each molecular identity and fixed formal-charge microstate. For a microstate with $n$ optimized conformers and full observed energy range $R_n=\max_i(E_i)-\min_i(E_i)$, every subset of size $k$ was enumerated for each $k=2,\ldots,n$. For each subset $S$, its range $R(S)$ was calculated and divided by $R_n$. The mean of these ratios over all $\binom{n}{k}$ subsets defines the microstate-level observed-range recovery at depth $k$. The distribution of these microstate-level means was then summarized across eligible microstates using the median and interquartile range. This is an exhaustive finite-sample rarefaction calculation, not a stochastic resampling estimate. Singleton states and states with a zero observed range were not assigned artificial recovery values. The denominator is the full range of the conformers actually generated for that state; it is not a reference for the unknown global conformational space.

### 2.5. Loss-aware solvent-reuse model

The illustrative component-price assumptions are 2.00 USD kg⁻¹ for ChCl, 10.00 USD kg⁻¹ for glutaric acid, and 1.20 USD kg⁻¹ for glycerol. Applying these assumed prices to the mass fractions in the nominal composition gives a fresh-medium cost of

$$
 c_{\mathrm{med}}=3.2155936\ \mathrm{USD\ kg^{-1}}.
$$

These are model inputs, not dated supplier quotations. A notional capacity of 92.411 g Cu kg⁻¹ medium follows if one mole of Cu is assigned per mole of the 0.5 mol glutaric-acid component per composition unit. This is only a bookkeeping ceiling under that specified stoichiometric assumption. It is not measured loading, demonstrated Cu coordination, or an estimate of actual extraction capacity.

Let $L$ denote the assumed Cu loading in kg Cu per kg medium per cycle, $\alpha$ the fractional inventory loss per cycle, and $c_{\mathrm{op}}$ the assumed variable operating cost in USD kg⁻¹ Cu. If the process is operated for $N$ cycles and each cycle requires make-up of fraction $\alpha$ of the initial medium inventory, the total make-up cost divided by total Cu processed is

$$
 C_N=\frac{c_{\mathrm{med}}}{L}\left(\alpha+\frac{1-\alpha}{N}\right)+c_{\mathrm{op}}.
\tag{1}
$$

Defining $C_1=c_{\mathrm{med}}/L$, the asymptotic cost as $N\to\infty$ is

$$
 C_\infty=\alpha C_1+c_{\mathrm{op}}.
\tag{2}
$$

For a chosen benchmark price $P_{\mathrm{Cu}}$, a finite reuse-cycle break-even exists only if $C_\infty<P_{\mathrm{Cu}}$. When this condition is satisfied, the minimum integer cycle count meeting or beating the benchmark is

$$
 N^*=\left\lceil\frac{(1-\alpha)C_1}
 {P_{\mathrm{Cu}}-c_{\mathrm{op}}-\alpha C_1}\right\rceil.
\tag{3}
$$

The finite-cycle condition can also be rearranged into a loading boundary. If $L_g$ is the loading in g Cu kg⁻¹ medium, then

$$
 L_g> L_{g,\min}(\alpha)=\frac{1000c_{\mathrm{med}}\alpha}{P_{\mathrm{Cu}}-c_{\mathrm{op}}}.
$$

Equivalently, at a fixed loading, the strict maximum loss fraction compatible with a finite solution is $\alpha_{\max}=(P_{\mathrm{Cu}}-c_{\mathrm{op}})/C_1$. Equality is not sufficient: at the boundary the asymptotic cost equals the benchmark, so no finite cycle count reaches it.

The scenario table uses an illustrative copper benchmark of 9.00 USD kg⁻¹ and variable OPEX values of 0 or 1.50 USD kg⁻¹ Cu. The loading values are 92.411, 45, and 25 g Cu kg⁻¹ medium; the inventory-loss assumptions are 0%, 5%, and 8%. A grid of 19 loading-utilization levels (10–100% of the bookkeeping ceiling in 5-percentage-point increments) and 16 loss levels (0–15% in 1-percentage-point increments) was evaluated at the 9.00 USD kg⁻¹ benchmark and 1.50 USD kg⁻¹ OPEX. The loss and cost inputs are scenario variables, not measured process parameters.

### 2.6. Cu(II) coordination and ligand-exchange screen

A separate coordination screen was performed for 16 molecular identities represented by 40 explicitly encoded ligand microstates and 172 candidate monodentate O/N donor sites. The ligand geometries were taken from the lowest-energy conformers retained in the preceding isolated-molecule dataset. Candidate donor atoms were all O/N atoms with non-positive formal charge, except N atoms directly conjugated to a carbonyl group. Neutral hydroxyl oxygen atoms retaining an O–H bond were included; the filter did not otherwise account for protonation-state-dependent donor strength or steric accessibility. This broad atom-level filter defines a candidate set rather than asserting that every selected atom is an equally available donor in solution. Each donor-site candidate was used to construct two Cu(II) starting complexes: a water-rich model, [CuL(H2O)3], and a chloride-rich model, [CuLCl3]. In both starting structures, the selected ligand donor atom was placed 2.05 Å from Cu. Cu(II) calculations used GFN2-xTB 6.7.1 with the ALPB water model, charge specified for each complex, and UHF = 1 (doublet). Free-ligand, water, chloride, [Cu(H2O)4]2+, and [CuCl4]2− reference calculations were also performed with ALPB(water).

The two substitution reactions were evaluated separately, using the signed net ligand charge $z_L$:

$$
[\mathrm{Cu(H_2O)_4}]^{2+}+L^{z_L}\rightarrow
[\mathrm{CuL(H_2O)_3}]^{(z_L+2)}+\mathrm{H_2O},
$$

$$
[\mathrm{CuCl_4}]^{2-}+L^{z_L}\rightarrow
[\mathrm{CuLCl_3}]^{(z_L-1)}+\mathrm{Cl^-}.
$$

The corresponding electronic substitution energies were calculated as

$$
\Delta E_{\mathrm{aq}}=E[\mathrm{CuL(H_2O)_3}]+E[\mathrm{H_2O}]
-E[\mathrm{Cu(H_2O)_4}]-E[L],
$$

$$
\Delta E_{\mathrm{Cl}}=E[\mathrm{CuLCl_3}]+E[\mathrm{Cl^-}]
-E[\mathrm{CuCl_4}]-E[L].
$$

All terms in each expression were computed with the same GFN2-xTB/ALPB(water) setup. These are balanced electronic-energy differences for the specified model reactions, not Gibbs free energies, binding constants, or directly comparable solution selectivities. The tetraaqua reference is a truncated four-coordinate model rather than a complete hydration shell. ALPB(water) does not represent the DES matrix, explicit solvent structure, ionic strength, or ion activities. No vibrational, thermal, entropic, or standard-state corrections were applied.

The starting-site screen is monodentate and does not exhaustively explore chelation, alternative coordination numbers, spin-state alternatives, or all possible ligand conformers. A job was classified as successful only when its xTB process, normal-termination record, and geometry-convergence marker passed the pipeline checks. Final Cu–O and Cu–N distances were independently recomputed from optimized coordinates. Ligand-donor contacts and spectator water/chloride contacts were tracked separately; a distance cutoff of 2.60 Å is a geometric reporting threshold, not a universal bond definition. For best-site and site-selection-sensitivity summaries, a candidate was retained only when the optimized selected Cu–donor distance was ≤2.80 Å. For each ligand microstate, the reported best-site value is the most exothermic result among successful retained donor-site candidates. It is therefore a minimum over a screened set and is subject to selection bias. A separate sensitivity analysis also summarizes the median energy across retained donor sites within each microstate, giving each microstate equal weight in the family-level summary; this is descriptive and is not a Boltzmann-weighted ensemble.

## 3. Results

### 3.1. Conformer sampling and optimization completion

The expanded workflow requested up to ten conformers for each of 40 formal-charge structures and produced 189 optimized geometries. The achieved sample size varied because the conformer-generation and pruning stage did not return ten distinct starting structures for every input. Twelve states produced one conformer, three produced two, one produced three, three produced four, three produced five, two produced six, four produced seven, eight produced eight, three produced nine, and one produced ten. Thus, 28 of the 40 states had at least two optimized conformers, while 12 remained singletons.

All 189 xTB jobs returned code zero, were not marked as timed out, and were marked as converged by the pipeline. The independent raw-output check also found the normal-termination and geometry-convergence markers and verified matching input/output atom identities and consistency between the job metadata and aggregate CSV. It reported 189 jobs audited, 189 passing, and zero errors or warnings. The median optimization runtime recorded in the job table was 0.140 s; the maximum was 0.884 s. These execution metrics describe this computational workflow on its hosted environment and are not a measure of scientific accuracy.

\newpage

**Table 1.** Achieved conformer sample size across 40 formal-charge structures.

| Optimized conformers per structure | Number of structures | Number of xTB jobs |
|---:|---:|---:|
| 1 | 12 | 12 |
| 2 | 3 | 6 |
| 3 | 1 | 3 |
| 4 | 3 | 12 |
| 5 | 3 | 15 |
| 6 | 2 | 12 |
| 7 | 4 | 28 |
| 8 | 8 | 64 |
| 9 | 3 | 27 |
| 10 | 1 | 10 |
| **Total** | **40** | **189** |

### 3.2. Within-state electronic-energy spans

The energy-span distribution was calculated only for the 28 formal-charge structures with at least two optimized conformers. The median observed span was 3.03 kcal mol⁻¹, the 75th percentile was 6.21 kcal mol⁻¹, the 90th percentile was 15.18 kcal mol⁻¹, and the maximum was 22.76 kcal mol⁻¹. These values describe the range of electronic energies among the conformers actually sampled; they are not estimates of conformational free-energy differences. In particular, the largest observed range may reflect incomplete sampling of higher-energy starting structures rather than a converged description of a conformational ensemble.

The 12 singleton structures cannot contribute to a within-state span distribution. Assigning them a value of zero would conflate “only one structure was generated” with “no alternative conformations exist,” so they were omitted from the distributional statistics. Figure 1 therefore displays only states with two or more optimized conformers. The median state-level pairwise heavy-atom RMSD was 1.14 Å (interquartile range 1.00–1.28 Å), using fixed atom indexing and no symmetry correction. This supports the conclusion that the generated structures include geometrically distinct conformers, while the numerical RMSD remains dependent on atom mapping and should not be interpreted as a universal measure of molecular flexibility. The observed variation motivates improved sampling and structure-level validation before any selected geometry is used in a more complex physical model.

![Within-state energy spans](ternary_des_paper_v1/results/paper_analysis/figures/within_state_energy_spans.png)

Observed GFN2-xTB electronic-energy spans for the 28 multi-conformer microstates. Singleton states are omitted because a within-state span is not estimable from one geometry. Each bar is restricted to conformers of the same molecular identity and formal charge; the spans are sampling ranges, not free-energy differences.

### 3.3. Conformer-sampling rarefaction

The number of geometries generated for a microstate is not a neutral bookkeeping detail: a maximum-minus-minimum range tends to widen as more conformers are included. To quantify this finite-sample effect, all possible subsets were enumerated within each of the 28 multi-conformer microstates. Across the dataset, 5,207 subsets were evaluated over subset sizes $k=2$ through $10$. For each state and subset size, the mean subset energy range was divided by the full observed range for that same state; no energies or ranges were compared between distinct molecules or formal-charge states.

The median state-level observed-range recovery was 48.2% for two-conformer subsets (28 states; 545 subsets), 84.7% for four-conformer subsets (24 states; 1,336 subsets), 96.7% for six-conformer subsets (18 states; 716 subsets), and 99.1% for seven-conformer subsets (16 states; 296 subsets). At $k=6$, 13 of 18 eligible states had a mean recovery of at least 90%; at $k=7$, all 16 eligible states did. The interquartile ranges were 38.8–55.4%, 69.7–89.7%, 87.5–97.8%, and 92.8–100.0%, respectively. The number of eligible states decreases with $k$ because states with fewer conformers cannot contribute at larger subset sizes.

**Table 2.** Exhaustive rarefaction of the observed within-state energy range. The recovery metric is the mean range across all size-$k$ subsets divided by the full observed range for that state; it is not a measure of global conformational completeness.

| Subset size $k$ | Eligible states | Subsets enumerated | Median recovery | IQR | States with mean recovery ≥90% |
|---:|---:|---:|---:|---:|---:|
| 2 | 28 | 545 | 48.2% | 38.8–55.4% | 3/28 |
| 4 | 24 | 1,336 | 84.7% | 69.7–89.7% | 6/24 |
| 6 | 18 | 716 | 96.7% | 87.5–97.8% | 13/18 |
| 7 | 16 | 296 | 99.1% | 92.8–100.0% | 16/16 |

![Exhaustive conformer-sampling rarefaction](ternary_des_paper_v1/results/extended_research_analysis/conformer_sampling_rarefaction.png)

Median state-level fraction of each microstate’s full observed energy range recovered by every possible size-$k$ subset. Shading shows the interquartile range across eligible microstates; labels give the number of states contributing at each $k$. This is a finite-sample range-recovery diagnostic, not a convergence curve for the full conformational landscape.

### 3.4. Reuse-cost thresholds

At the nominal 1:0.5:1.5 composition and the assumed component prices, the calculated fresh-medium cost was 3.2156 USD kg⁻¹. Under the 1:1 Cu:glutaric-acid bookkeeping assumption, the notional capacity was 92.411 g Cu kg⁻¹ medium. The corresponding initial solvent cost per kg of Cu at this loading is 34.80 USD kg⁻¹ Cu.

\newpage

**Table 3.** Reuse-cost model outputs under illustrative assumptions. Benchmark: 9.00 USD kg⁻¹ Cu. Loading is g Cu kg⁻¹ medium; loss is inventory loss per cycle; OPEX, $C_1$, and $C_\infty$ are USD kg⁻¹ Cu; $N^*$ is cycles. Values are model outputs, not measured operating costs.

| Scenario | Loading | Loss | OPEX | $C_1$ | $C_\infty$ | $N^*$ |
|---|---:|---:|---:|---:|---:|---:|
| Idealized lower bound | 92.411 | 0% | 0.00 | 34.80 | 0.00 | 4 |
| Full loading | 92.411 | 5% | 1.50 | 34.80 | 3.24 | 6 |
| Intermediate loading | 45.000 | 5% | 1.50 | 71.46 | 5.07 | 18 |
| Low loading | 25.000 | 5% | 1.50 | 128.62 | 7.93 | 115 |
| Low loading, high loss | 25.000 | 8% | 1.50 | 128.62 | 11.79 | No finite solution |

The four-cycle result is an idealized lower bound: it assumes the full bookkeeping capacity, zero medium loss, and zero operating cost. With 5% inventory loss and 1.50 USD kg⁻¹ Cu OPEX, the model requires 6 cycles at the full bookkeeping loading, 18 cycles at 45 g kg⁻¹, and 115 cycles at 25 g kg⁻¹. At 25 g kg⁻¹ and 8% loss, the asymptotic model cost is 11.79 USD kg⁻¹ Cu, which remains above the chosen benchmark; therefore no finite reuse count meets the threshold.

Across the 304 combinations in the loading-loss grid, 215 have a finite break-even reuse count and 89 do not, at the fixed 9.00 USD kg⁻¹ Cu benchmark and 1.50 USD kg⁻¹ Cu OPEX. Among the finite cases, the median threshold is 13 cycles; the range is 5 to 8,586 cycles. The upper extreme occurs where the modelled asymptotic cost approaches the benchmark from below, so the cycle count becomes very large. Figure 3 displays this sensitivity on a logarithmic cycle scale, and Figure 4 shows the five named scenarios as cost trajectories. This grid is a mathematical sensitivity study: it does not estimate the real inventory loss, achievable loading, or market value for the proposed formulation.

The asymptotic condition provides a more direct way to interpret the grid. At the assumed $c_{\mathrm{med}}=3.2156$ USD kg⁻¹, benchmark $P_{\mathrm{Cu}}=9.00$ USD kg⁻¹, and OPEX $c_{\mathrm{op}}=1.50$ USD kg⁻¹, the loading must be strictly greater than 21.44 g Cu kg⁻¹ medium at 5% inventory loss, and strictly greater than 34.30 g kg⁻¹ at 8% loss, for any finite reuse count to meet the benchmark. Conversely, at loadings of 25, 45, and 92.411 g kg⁻¹, the strict loss ceilings are 5.83%, 10.50%, and 21.55%, respectively. Thus the 25 g kg⁻¹ / 8% scenario is structurally infeasible under the model, not merely a case requiring many cycles.

**Table 4.** Strict loss ceilings for a finite break-even threshold under the illustrative benchmark and OPEX assumptions.

| Loading (g Cu kg⁻¹ medium) | Initial solvent cost $C_1$ (USD kg⁻¹ Cu) | Maximum loss fraction for any finite threshold | Finite threshold at 5% loss? | Finite threshold at 8% loss? |
|---:|---:|---:|:---:|:---:|
| 25.000 | 128.62 | <5.83% | Yes | No |
| 45.000 | 71.46 | <10.50% | Yes | Yes |
| 92.411 | 34.80 | <21.55% | Yes | Yes |

\clearpage

![Full-range reuse-cycle sensitivity over loading and loss assumptions](ternary_des_paper_v1/results/extended_research_analysis/tea_sensitivity_full_range.png)

Minimum reuse cycles required to reach the illustrative 9.00 USD kg⁻¹ Cu benchmark across the loading-utilization and inventory-loss grid. The colour scale is logarithmic because finite thresholds range from 5 to 8,586 cycles. The loading-utilization denominator is the glutaric-acid-based bookkeeping ceiling defined in Section 2.5; crosses indicate cases with no finite threshold.

\clearpage

![Conditional reuse-cost trajectories](ternary_des_paper_v1/results/tea_cost_scenarios.png)

Modelled solvent-plus-variable-OPEX cost as a function of reuse cycles for the five cases in Table 3. Both axes are logarithmic; the dashed horizontal line is the illustrative copper-price benchmark. Scenario E approaches an asymptote above the benchmark, while the other scenarios cross it at the cycle counts listed in Table 3.

\clearpage

### 3.5. Cu(II) coordination and balanced substitution energies

The coordination workflow evaluated 344 Cu-complex starting geometries (172 donor-site candidates in each of the aqua and chloride reference families). It converged 138/172 aqua complexes and 147/172 chloride complexes, for 285/344 accepted complex optimizations. All 40 free-ligand calculations and all four reference-species calculations completed successfully. An independent audit of all 344 complex job directories classified 285 as converged, 41 as lacking an optimized XYZ file, 13 as having incomplete logs, and five as unconverged. It found 849 Cu–O/N pairs within 2.60 Å in all available optimized-coordinate files; 64 of those pairs came from jobs that did not pass the acceptance checks. Restricting the contact analysis to the 285 accepted converged jobs gives 785 pairs: 591 in the aqua family (169 ligand-donor Cu–O contacts, eight ligand-donor Cu–N contacts, and 414 spectator-water Cu–O contacts) and 194 in the chloride family (189 ligand-donor Cu–O contacts and five ligand-donor Cu–N contacts). These are repeated candidate-geometry contacts, not unique complexes or experimental bond observations. The independent audit is a file- and geometry-integrity check, not validation of the electronic-structure method.

\clearpage

**Table 5.** Summary of the Cu(II) ligand-exchange screen. Contact counts aggregate repeated donor-site candidate optimizations and must not be interpreted as counts of unique complexes or experimentally observed bonds.

| Quantity | Aqua-reference family | Chloride-reference family |
|---|---:|---:|
| Candidate donor-site optimizations | 172 | 172 |
| Converged complex optimizations | 138 | 147 |
| Total accepted Cu–O/N contacts ≤2.60 Å | 591 | 194 |
| Ligand Cu–O contacts ≤2.60 Å | 169 | 189 |
| Ligand Cu–N contacts ≤2.60 Å | 8 | 5 |
| Spectator-water Cu–O contacts ≤2.60 Å | 414 | 0 |
| Median best-site ΔE across eligible microstates (kcal mol⁻¹) | −22.04 | −11.64 |
| Eligible microstates contributing to median | 40 | 40 |

For each microstate, the best-site value is the lowest electronic substitution energy among the successful retained donor-site candidates for that microstate. The aqua and chloride medians each include all 40 microstates. The observed best-site ranges were −47.88 to +6.38 kcal mol⁻¹ for the aqua reaction and −35.05 to +5.86 kcal mol⁻¹ for the chloride reaction. The ranges and medians pool different molecular identities and formal-charge states and are descriptive summaries of the screened set, not a ranking of thermodynamic binding affinities.

The best-site statistic is an extreme-value summary. To test sensitivity to selecting one minimum from a variable number of candidate donor sites, we calculated the median substitution energy across successful retained sites within each microstate and then took the median of those 40 within-state medians. The family-level medians were −18.47 kcal mol⁻¹ for the aqua reference and −9.43 kcal mol⁻¹ for the chloride reference, compared with best-site medians of −22.04 and −11.64 kcal mol⁻¹. The median within-microstate median-minus-best gaps were +2.19 and +1.34 kcal mol⁻¹, respectively. The within-state median remained negative in 35/40 aqua microstates and 27/40 chloride microstates, compared with 38/40 and 29/40 for the minima. This quantifies the impact of the best-site selection rule; it does not produce an ensemble free energy or an experimentally meaningful population.

\clearpage

**Table 6.** Sensitivity of Cu(II) substitution-energy summaries to donor-site selection. All energies are electronic substitution energies in kcal mol⁻¹; each microstate contributes equally to family-level medians.

| Quantity | Aqua-reference family | Chloride-reference family |
|---|---:|---:|
| Successful retained donor-site optimizations (Cu–donor ≤2.80 Å) | 136 | 132 |
| Median best-site ΔE across microstates | −22.04 | −11.64 |
| Median of within-microstate site medians | −18.47 | −9.43 |
| Median within-microstate (median − best) | +2.19 | +1.34 |
| Microstates with negative best-site energy | 38/40 | 29/40 |
| Microstates with negative within-state site median | 35/40 | 27/40 |

The donor-site medians are calculated only from successfully optimized retained candidates. The 2.80 Å retention criterion is a screening threshold for the selected donor atom, not the 2.60 Å contact-reporting threshold used in Table 5. Neither the minimum nor the median across candidate sites is a thermodynamic ensemble average; no Boltzmann weights or solution populations are available.

Figure 5 visualizes the best screened energies for microstates with accepted values in both reference families. The aqua and chloride substitutions are separately balanced reactions with different reference species and products; their horizontal separation is not a selectivity scale or an equilibrium preference.

![Best-site electronic substitution energies for microstates with results in both independently balanced Cu(II) reference families](ternary_des_paper_v1/results/copper_competition/copper_substitution_energy_comparison.png)

The proposed formulation's principal organic components show a clear dependence on the input charge state. For glutaric acid, the best sampled aqua-reference values were −35.44, −31.21, and −4.54 kcal mol⁻¹ for the dianion, monoanion, and neutral structures, respectively; the corresponding chloride-reference values were −21.87 kcal mol⁻¹ for the dianion, −19.25 kcal mol⁻¹ for the monoanion, and +2.61 kcal mol⁻¹ for the neutral structure. For neutral glycerol, the best sampled values were −7.13 kcal mol⁻¹ (aqua reference) and +5.86 kcal mol⁻¹ (chloride reference). These differences are consistent with the expected sensitivity of a metal–ligand electronic interaction to donor protonation and charge, but they do not establish which species is populated in the actual ternary medium. In particular, the more negative electronic energy for an anionic glutarate input cannot be interpreted as proof that the dianion is abundant or that it dominates copper coordination in the proposed formulation.

The two reference reactions must be interpreted independently. Their ΔE values do not by themselves yield a concentration-dependent preference for chloride over water or organic ligand, because the real medium's chemical potentials, protonation equilibria, ion activities, water content, and solvent structure are not represented. The calculations support a narrower conclusion: within these specific monodentate starting geometries and the ALPB(water) approximation, many screened O/N donor-site substitutions are electronically exothermic relative to the chosen reference complex, while several neutral-ligand cases are near thermoneutral or endothermic. This provides a reproducible first-pass coordination dataset for subsequent higher-level and explicitly multicomponent modelling, not evidence of extraction performance.

## 4. Discussion

### 4.1. What the molecular calculations establish

The computational result is a reproducible set of isolated-molecule optimized geometries with complete job-level records. The use of a fixed formal charge for each within-state comparison prevents an invalid interpretation in which absolute energies from different charge states are directly subtracted. Likewise, the conformer-span statistic is restricted to one molecular identity and one formal charge. These controls make the reported energy ranges interpretable as a property of the sampled geometry set rather than as a ranking of unlike chemical species.

The energy spans are not solution-phase conformational free energies. No solvent stabilization, counterion effect, temperature-dependent population, or vibrational contribution was evaluated. The formal-charge structures are input models, not predictions of the composition's acid-base equilibrium. For those reasons, the conformer screen cannot identify a dominant species in the proposed medium or establish its interaction with Cu(II). The nonuniform conformer counts are also important: a state with a single optimized structure has no measured within-state span, and the observed span for a state with multiple structures is only the range of the sampled set. Across the 28 multi-conformer structures, the number of conformers and the observed energy span were positively rank-correlated (Spearman ρ = 0.655). This is interpreted only as a sampling-count diagnostic: the maximum-minus-minimum range is expected to grow as more structures are sampled, so the correlation is not evidence that a particular molecule is intrinsically less stable.

The software validation result should also be interpreted narrowly. A zero exit code, a convergence marker, and consistent files establish that the requested geometry-optimization jobs ran to completion and that the data are internally traceable; they do not validate the electronic-structure approximation. The original GFN2-xTB study notes that SCF convergence can be less robust for metallic systems and polar inorganic clusters [6]. In a direct but chemically narrow copper(I/II) benchmark, GFN2-xTB was computationally efficient for geometry optimization, while TPSSh and B2PLYP showed better agreement with experimental structures and TPSSh offered a better compromise for redox-potential prediction [8]. Those tests involved guanidine–quinoline complexes and do not validate the present ligand set, reference complexes, or substitution energies. A separate transition-metal spin-state benchmark found that baseline GFNn-xTB does not reliably distinguish high-spin and low-spin energetics, motivating spin-polarized extensions [9]. The present calculations fixed Cu(II) to UHF = 1 (doublet), did not compare alternative multiplicities, and did not use the spin-polarized extension; the selected spin surface is therefore an assumption, not an independently validated result. No DFT or experimental benchmark is supplied here, so the Cu values should be treated as first-pass screening descriptors. More generally, successful job-level checks do not establish that the lowest sampled geometry is a global minimum or that calculated structures and energies agree with experiment.

### 4.2. What the rarefaction analysis does and does not show

The exhaustive subset calculation adds a quantitative sampling-depth diagnostic to the original conformer dataset. It shows that a small subset of a generated sample can miss a substantial fraction of that sample’s observed energy range: for the median microstate, two conformers recover less than half of the full observed range, whereas six recover about 97%. This supports reporting the achieved number of conformers alongside every range statistic and cautions against comparing ranges obtained from differently sized samples as if they had equal sampling depth.

The analysis is deliberately bounded. The “full” range is only the range among the conformers generated and optimized in this workflow. Because the initial conformer generation was capped at ten and was not demonstrated to be exhaustive, the rarefaction curve cannot prove that six or seven conformers are sufficient to characterize the true conformational landscape. It is also conditioned on the selected force-field cleanup and geometry-optimization protocol. Its defensible contribution is to characterize how the finite sample behaves under subset reduction, not to establish conformational convergence.

### 4.3. Interpretation and limits of the Cu(II) coordination screen

The balanced substitution calculations extend the earlier isolated-molecule analysis by explicitly including Cu(II), water, and chloride reference species. Charge balance is maintained separately for each reaction, and the free-ligand and reference-species energies are included in each substitution-energy expression. This avoids comparing unbalanced adduct energies or treating isolated-ligand energies as metal-binding energies. The results indicate that the screened electronic interaction is strongly dependent on ligand identity, protonation state, and reference coordination environment.

The screen does not establish the dominant Cu(II) species in the proposed choline chloride–glutaric acid–glycerol composition. The ALPB(water) continuum is a deliberate first-pass solvent approximation, not a model of a DES containing high concentrations of chloride, glutaric acid, glycerol, and potentially water. The tetraaqua and tetrachlorocuprate references are finite coordination models. Protonation-state populations, explicit ion pairing, chloride activity, water activity, ligand competition, and changes in coordination number are not included. The most exothermic donor-site result is selected from multiple candidates and is not a Boltzmann-weighted ensemble average. Nor are the electronic energies corrected for zero-point motion, thermal effects, entropy, or standard states.

The 59 jobs that did not pass the full acceptance checks are retained in the manifest and audit record rather than silently discarded: 41 lack an optimized XYZ file, 13 have incomplete logs, and five are explicitly unconverged. The contact audit separates the 785 contacts in accepted converged jobs from the 64 contacts found in nonconverged or incomplete output files. The median best-site summaries use only microstates with at least one successful candidate in the relevant reference family. The 2.60 Å contact cutoff is a geometric diagnostic; contact counts aggregate multiple optimized candidate structures and are not independent experimental coordination observations. The results therefore warrant follow-up calculations with explicit chloride and solvent components, alternative coordination numbers and chelating geometries, more complete conformer sampling, and higher-level validation. Experimental spectroscopy or structural measurements would be needed before assigning a coordination mechanism to the actual proposed medium.

### 4.4. Interpretation of the reuse-cost model

The model isolates two variables that strongly affect the solvent contribution to unit metal cost: the effective loading per cycle and the fraction of solvent inventory that must be replaced. It shows why a high theoretical loading does not by itself guarantee economic performance. At low loading, the initial solvent cost per kg Cu increases; when inventory loss is also high, the asymptotic cost floor can exceed the benchmark, making additional reuse cycles ineffective within the model.

The model is not a complete techno-economic analysis. It omits capital costs, financing, labour, heat and electricity, solvent purification, water management, impurity accumulation, product recovery losses, waste treatment, solvent composition drift, and time value of money. It also assumes a constant loading and loss fraction across cycles. The selected component prices, copper benchmark, and OPEX are assumptions rather than current quotations or measured operating data. Consequently, the computed cycle counts are conditional thresholds, not forecasts.

The 2019 report of degradation in ChCl–carboxylic-acid solvent families further supports treating long-term composition stability as a variable requiring direct measurement [5]. It does not justify adopting a universal 5% or 8% loss rate for this ternary composition. Those percentages are used only to show how the mathematical model responds to different inventory-loss assumptions.

### 4.5. Scope of the proposed composition

The calculations do not establish that the nominal 1:0.5:1.5 composition forms a deep eutectic phase. Nor do they measure viscosity, density, water content, thermal properties, acidity, or solvent stability. In addition, the literature example in [4] concerns a different binary hydrogen-bond-donor system; it is used only to motivate chloride-aware speciation and is not evidence for the performance or molecular mechanism of the present formulation. Those are separate physical and chemical properties that cannot be inferred from isolated-molecule xTB optimizations. The term “proposed medium” is therefore used throughout the paper to avoid implying that a DES phase or an extraction process has already been experimentally demonstrated.

## 5. Limitations

The study has six principal limitations. First, the conformer dataset comprises isolated-molecule, gas-phase geometry optimizations rather than solution-phase structures. Second, conformer generation is incomplete and uneven: 12 of 40 formal-charge structures have only one optimized conformer, and the rarefaction calculation cannot establish global conformational convergence. Third, the chosen formal-charge inputs do not represent a calculated acid-base distribution in the proposed mixture. Fourth, the Cu(II) screen uses a continuum water model and truncated four-coordinate reference complexes; it samples monodentate starting sites, has 59 complex jobs that did not pass the full acceptance checks (41 missing optimized XYZ files, 13 incomplete logs, and five unconverged jobs), and omits thermal and entropic corrections, explicit DES components, ionic activities, and experimental validation. Fifth, the economic model is conditional on assumed prices, loading, loss, and OPEX, with important process-cost categories omitted. Sixth, no experimental phase-behaviour, copper-loading, extraction, selectivity, or solvent-reuse measurements are available for this specific composition.

These limitations define the valid scope of the results. The work provides reproducible molecular-geometry and Cu(II) coordination datasets together with a closed-form reuse-cost sensitivity model; it does not establish the dominant solution coordination mechanism, extraction yield, or process viability.

## 6. Conclusions

A reproducible RDKit/GFN2-xTB workflow was executed for 40 explicitly encoded formal-charge microstates across 16 molecular identities, producing 189 optimized geometries with no recorded execution or raw-output audit failures. Among the 28 states with at least two conformers, the median sampled within-state energy span was 3.03 kcal mol⁻¹. Exhaustive enumeration of 5,207 conformer subsets quantified the effect of sampling depth: the median state-level recovery of the full observed range was 48.2%, 84.7%, and 96.7% for subset sizes of two, four, and six conformers, respectively. This provides a reproducible finite-sample diagnostic, but does not establish convergence to the global conformational landscape.

The additional Cu(II) coordination screen evaluated 172 candidate O/N donor sites against separate tetraaqua and tetrachlorocuprate reference complexes using GFN2-xTB 6.7.1 with ALPB(water). Of 344 candidate complex optimizations, 285 converged (138 aqua and 147 chloride); all 40 free-ligand and all four reference-species calculations completed. The median best-site electronic substitution energies were −22.04 kcal mol⁻¹ for the aqua reference and −11.64 kcal mol⁻¹ for the chloride reference, with all 40 microstates contributing to both medians. When each microstate was summarized by its median rather than its minimum across successful retained donor sites, the family-level medians shifted to −18.47 and −9.43 kcal mol⁻¹. This sensitivity confirms that the best-site summaries are affected by selecting the most exothermic candidate; neither statistic is a Boltzmann-weighted ensemble or free energy. The screen reports model-dependent electronic substitution energies, not validated binding free energies, equilibrium constants, solution selectivities, or predictions of copper extraction. It establishes a reproducible computational dataset and a balanced starting point for more complete coordination modelling, not a validated coordination mechanism.

The conditional reuse model gives a fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping loading ceiling of 92.411 g Cu kg⁻¹ under an explicit stoichiometric assumption. Under the selected benchmark and OPEX assumptions, the finite-break-even boundary requires loading above 21.44 g kg⁻¹ at 5% inventory loss or above 34.30 g kg⁻¹ at 8% loss. The model therefore identifies combinations that cannot reach the benchmark regardless of reuse-cycle count, as well as feasible but potentially very high cycle thresholds.

The work remains a computational pre-assessment rather than a demonstration of copper recovery or a validated DES formulation. The Cu screen reports model-specific electronic substitution energies, but no validated binding free energies, extraction free energies, experimental phase behaviour, or process-performance measurements are available. The strongest results are the reproducible conformer and coordination datasets, the explicit donor-site selection-sensitivity analysis, the exhaustive rarefaction diagnostic, and the analytical boundary for the stated economic assumptions; broader claims require independent higher-level and experimental validation.

---
header-includes:
  - \usepackage{titling}
  - \pretitle{\begin{center}\large\bfseries}
  - \posttitle{\end{center}}
---
# Conformer Rarefaction, Cu(II) Coordination Screening, and Reuse Economics for a Proposed Choline Chloride–Glutaric Acid–Glycerol Medium

**Hasanul H. Zarif**  
Independent Researcher, Sylhet, Bangladesh  

## Abstract

Deep eutectic solvents (DESs) are being investigated as media for metal separation, but a candidate formulation should not be treated as a validated DES or an effective extraction medium before its phase behaviour, composition, and process performance are established. This study presents a reproducible computational pre-assessment of a proposed choline chloride–glutaric acid–glycerol composition, combining isolated-molecule conformer analysis, a chloride-aware Cu(II) ligand-exchange screen, and a conditional solvent-reuse cost model. A workflow using RDKit ETKDGv3 and GFN2-xTB (xTB 6.7.1) optimized 189 geometries across 40 explicitly encoded formal-charge microstates representing 16 molecular identities; all jobs passed the recorded execution and raw-output checks. Because the number of optimized conformers varied from one to ten per microstate, an exhaustive rarefaction analysis enumerated 5,207 within-state conformer subsets. The median fraction of each microstate's full observed electronic-energy range recovered by subsets of two, four, and six conformers was 48.2%, 84.7%, and 96.7%, respectively. At six conformers, 13 of 18 eligible microstates had a mean subset recovery of at least 90%; at seven conformers, all 16 eligible microstates did. These results quantify recovery of the finite observed sample range, not convergence to the complete conformational landscape. The economic model gives an illustrative fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping loading ceiling of 92.411 g Cu kg⁻¹ medium under a stated 1:1 Cu:glutaric-acid assumption. For a 9.00 USD kg⁻¹ Cu benchmark and 1.50 USD kg⁻¹ Cu operating-cost assumption, a finite reuse-cycle threshold requires loading above 21.44 g kg⁻¹ at 5% inventory loss, or above 34.30 g kg⁻¹ at 8% loss. The Cu(II) screen optimized 285 of 344 candidate complex geometries (138 aqua and 147 chloride models) with GFN2-xTB/ALPB(water), using separately charge-balanced tetraaqua and tetrachlorocuprate substitution references; the median best-site electronic substitution energies were −22.04 and −11.64 kcal mol⁻¹, respectively. A donor-site selection-sensitivity analysis gave less exothermic medians of −18.47 and −9.43 kcal mol⁻¹ when within-microstate site medians replaced minima. These are model-dependent electronic-energy summaries, not equilibrium constants or extraction predictions. The study provides reproducible molecular and coordination datasets, a finite-sample diagnostic of conformer sampling, and an analytical economic-feasibility boundary; it does not demonstrate copper recovery or formation of an experimentally validated DES.

**Keywords:** deep eutectic solvents; conformer sampling; rarefaction analysis; GFN2-xTB; reproducible computation; solvent reuse; economic feasibility.

---

## 1. Introduction

The recovery of metals from secondary resources is an important component of resource efficiency and circular-materials research. Deep eutectic solvents (DESs) have attracted interest because their compositions can be varied through combinations of hydrogen-bond acceptors and donors, creating media with tunable acidity, viscosity, water response, and metal-ion interactions [1,2]. Their use in separation processes is not determined by the component list alone. Metal speciation, the availability of coordinating anions, solvent composition, and process losses all affect the behaviour and economics of a DES-based process [2].

Choline chloride (ChCl) is a common hydrogen-bond acceptor in DES formulations. Carboxylic acids and polyols are frequently investigated as hydrogen-bond donors, and binary ChCl systems containing carboxylic acids or glycerol have substantial prior literature [1,3]. The present study concerns a proposed ternary composition containing ChCl, glutaric acid, and glycerol at a nominal molar ratio of 1:0.5:1.5. The available data do not include a phase diagram, differential-scanning-calorimetry measurement, or other experimental evidence that this exact ternary composition forms a deep eutectic phase. It is therefore referred to below as a *proposed medium* or *candidate formulation*, rather than as an experimentally validated DES.

An important mechanistic question for ChCl-containing media is whether the organic donor directly coordinates the metal ion or whether chloride is the dominant ligand. This cannot be answered by calculating the interaction of an isolated metal ion with an isolated organic molecule alone. A 2026 experimental and molecular-dynamics study of a different binary ChCl–malonic-acid formulation reported a maximum Cu recovery of 89.5% under its own optimized conditions and identified stable [CuCl₄]²⁻ first-shell coordination, with negligible direct coordination by malonic acid under the studied conditions [4]. Those results belong to that binary system and are not quantitatively transferable to the ternary formulation considered here; they do, however, demonstrate why chloride must be included in a metal-speciation model. Separately, long-term and thermal degradation through esterification has been reported for ChCl–carboxylic-acid DES families, making solvent stability and inventory loss relevant to reuse economics [5].

Molecular conformer screening can help establish whether the isolated molecular inputs produce reproducible optimized geometries and whether a small number of starting structures adequately samples the conformational landscape. It cannot, by itself, predict the dominant protonation state in a DES, metal-binding selectivity, or extraction yield. The GFN2-xTB method provides a computationally efficient semiempirical approach for molecular structures [6], while ETKDG methods provide a reproducible route to generate starting conformers from molecular graphs [7]. Their use here is intentionally limited to isolated-molecule geometry analysis.

The objectives of this work are therefore: (i) to generate and optimize a reproducible set of isolated-molecule structures across explicitly encoded formal-charge states; (ii) to quantify the achieved conformer sampling and determine, by exhaustive subset enumeration, how much of each microstate’s observed energy range is recovered at reduced sampling depths; (iii) to screen balanced monodentate Cu(II) ligand-for-water and ligand-for-chloride substitution reactions using GFN2-xTB/ALPB(water); and (iv) to derive transparent solvent-reuse cost thresholds and analytical feasibility boundaries under explicitly stated, illustrative assumptions. The paper does not claim an optimized extraction recipe, experimentally validate Cu(II) coordination, or establish process performance.

## 2. Computational and economic methods

### 2.1. Definition of the proposed composition

The notional composition is 1 mol ChCl, 0.5 mol glutaric acid, and 1.5 mol glycerol. Using molar masses of 139.623, 132.115, and 92.094 g mol⁻¹, respectively, the mass associated with one nominal composition unit is

$$
 m_{\mathrm{unit}}=139.623+0.5(132.115)+1.5(92.094)=343.8215\ \mathrm{g}.
$$

This is a compositional bookkeeping unit, not evidence of a discrete molecular complex or an experimentally established eutectic structure.

### 2.2. Conformer generation and GFN2-xTB optimization

The computational dataset contains 40 explicitly encoded formal-charge structures across 16 molecular structure identities. The formal-charge labels describe the structures supplied to the calculation; they are not predictions of solution pKa values or of the dominant species in the proposed medium. Candidate geometries were generated using RDKit 2026.09.3 and its ETKDGv3 distance-geometry procedure [7]. Where available, MMFF94s was used for preliminary geometry cleanup; UFF was used when MMFF94s parameters were unavailable. Up to ten conformers were requested for each formal-charge structure.

The generated geometries were optimized with GFN2-xTB using xTB version 6.7.1 [6]. Formal molecular charges were taken from the input structures, and the calculations used UHF = 0. The calculations were isolated-molecule, gas-phase geometry optimizations: no implicit solvent model, counterions, explicit ChCl, glycerol matrix, water, or copper species were included. The calculations did not include vibrational corrections, thermal corrections, configurational entropy, or Boltzmann population estimates.

For a given structure identity and fixed formal charge, the sampled energy span was defined as

$$
 \Delta E_{\mathrm{span}}=\max_i(E_i)-\min_i(E_i),
$$

where the set of $E_i$ values contains only the optimized conformers of that same input structure and charge state. Energies were converted from Hartree to kcal mol⁻¹ using 627.509474 kcal mol⁻¹ Hartree⁻¹. No absolute-energy comparison was made between different molecular identities or different formal charges. A span is undefined for a state with only one optimized conformer; such singleton states are excluded from the distributional statistics rather than being assigned a physically meaningful zero span.

### 2.3. Calculation and data-integrity checks

The GitHub Actions workflow records the xTB and RDKit versions, the requested conformer count, each job's input and optimized coordinates, job metadata, standard output and standard error, and a machine-readable run manifest. A separate analysis program checks, for every job, the return code, timeout flag, normal-termination message, geometry-optimization convergence marker, atom identity and order, finite coordinates, and consistency of the total energy and charge between job metadata and the result table. The analysis also calculates within-state relative energies and geometric descriptors. Heavy-atom RMSD is evaluated after rigid-body Kabsch alignment while preserving atom order; it is not symmetry-corrected. O···H–O contacts are counted using geometric distance and angle cutoffs and are not interpreted as hydrogen-bond energies.

### 2.4. Exhaustive conformer-sampling rarefaction

Sampling depth was evaluated separately within each molecular identity and fixed formal-charge microstate. For a microstate with $n$ optimized conformers and full observed energy range $R_n=\max_i(E_i)-\min_i(E_i)$, every subset of size $k$ was enumerated for each $k=2,\ldots,n$. For each subset $S$, its range $R(S)$ was calculated and divided by $R_n$. The mean of these ratios over all $\binom{n}{k}$ subsets defines the microstate-level observed-range recovery at depth $k$. The distribution of these microstate-level means was then summarized across eligible microstates using the median and interquartile range. This is an exhaustive finite-sample rarefaction calculation, not a stochastic resampling estimate. Singleton states and states with a zero observed range were not assigned artificial recovery values. The denominator is the full range of the conformers actually generated for that state; it is not a reference for the unknown global conformational space.

### 2.5. Loss-aware solvent-reuse model

The illustrative component-price assumptions are 2.00 USD kg⁻¹ for ChCl, 10.00 USD kg⁻¹ for glutaric acid, and 1.20 USD kg⁻¹ for glycerol. Applying these assumed prices to the mass fractions in the nominal composition gives a fresh-medium cost of

$$
 c_{\mathrm{med}}=3.2155936\ \mathrm{USD\ kg^{-1}}.
$$

These are model inputs, not dated supplier quotations. A notional capacity of 92.411 g Cu kg⁻¹ medium follows if one mole of Cu is assigned per mole of the 0.5 mol glutaric-acid component per composition unit. This is only a bookkeeping ceiling under that specified stoichiometric assumption. It is not measured loading, demonstrated Cu coordination, or an estimate of actual extraction capacity.

Let $L$ denote the assumed Cu loading in kg Cu per kg medium per cycle, $\alpha$ the fractional inventory loss per cycle, and $c_{\mathrm{op}}$ the assumed variable operating cost in USD kg⁻¹ Cu. If the process is operated for $N$ cycles and each cycle requires make-up of fraction $\alpha$ of the initial medium inventory, the total make-up cost divided by total Cu processed is

$$
 C_N=\frac{c_{\mathrm{med}}}{L}\left(\alpha+\frac{1-\alpha}{N}\right)+c_{\mathrm{op}}.
\tag{1}
$$

Defining $C_1=c_{\mathrm{med}}/L$, the asymptotic cost as $N\to\infty$ is

$$
 C_\infty=\alpha C_1+c_{\mathrm{op}}.
\tag{2}
$$

For a chosen benchmark price $P_{\mathrm{Cu}}$, a finite reuse-cycle break-even exists only if $C_\infty<P_{\mathrm{Cu}}$. When this condition is satisfied, the minimum integer cycle count meeting or beating the benchmark is

$$
 N^*=\left\lceil\frac{(1-\alpha)C_1}
 {P_{\mathrm{Cu}}-c_{\mathrm{op}}-\alpha C_1}\right\rceil.
\tag{3}
$$

The finite-cycle condition can also be rearranged into a loading boundary. If $L_g$ is the loading in g Cu kg⁻¹ medium, then

$$
 L_g> L_{g,\min}(\alpha)=\frac{1000c_{\mathrm{med}}\alpha}{P_{\mathrm{Cu}}-c_{\mathrm{op}}}.
$$

Equivalently, at a fixed loading, the strict maximum loss fraction compatible with a finite solution is $\alpha_{\max}=(P_{\mathrm{Cu}}-c_{\mathrm{op}})/C_1$. Equality is not sufficient: at the boundary the asymptotic cost equals the benchmark, so no finite cycle count reaches it.

The scenario table uses an illustrative copper benchmark of 9.00 USD kg⁻¹ and variable OPEX values of 0 or 1.50 USD kg⁻¹ Cu. The loading values are 92.411, 45, and 25 g Cu kg⁻¹ medium; the inventory-loss assumptions are 0%, 5%, and 8%. A grid of 19 loading-utilization levels (10–100% of the bookkeeping ceiling in 5-percentage-point increments) and 16 loss levels (0–15% in 1-percentage-point increments) was evaluated at the 9.00 USD kg⁻¹ benchmark and 1.50 USD kg⁻¹ OPEX. The loss and cost inputs are scenario variables, not measured process parameters.

### 2.6. Cu(II) coordination and ligand-exchange screen

A separate coordination screen was performed for 16 molecular identities represented by 40 explicitly encoded ligand microstates and 172 candidate monodentate O/N donor sites. The ligand geometries were taken from the lowest-energy conformers retained in the preceding isolated-molecule dataset. Candidate donor atoms were all O/N atoms with non-positive formal charge, except N atoms directly conjugated to a carbonyl group. Neutral hydroxyl oxygen atoms retaining an O–H bond were included; the filter did not otherwise account for protonation-state-dependent donor strength or steric accessibility. This broad atom-level filter defines a candidate set rather than asserting that every selected atom is an equally available donor in solution. Each donor-site candidate was used to construct two Cu(II) starting complexes: a water-rich model, [CuL(H2O)3], and a chloride-rich model, [CuLCl3]. In both starting structures, the selected ligand donor atom was placed 2.05 Å from Cu. Cu(II) calculations used GFN2-xTB 6.7.1 with the ALPB water model, charge specified for each complex, and UHF = 1 (doublet). Free-ligand, water, chloride, [Cu(H2O)4]2+, and [CuCl4]2− reference calculations were also performed with ALPB(water).

The two substitution reactions were evaluated separately, using the signed net ligand charge $z_L$:

$$
[\mathrm{Cu(H_2O)_4}]^{2+}+L^{z_L}\rightarrow
[\mathrm{CuL(H_2O)_3}]^{(z_L+2)}+\mathrm{H_2O},
$$

$$
[\mathrm{CuCl_4}]^{2-}+L^{z_L}\rightarrow
[\mathrm{CuLCl_3}]^{(z_L-1)}+\mathrm{Cl^-}.
$$

The corresponding electronic substitution energies were calculated as

$$
\Delta E_{\mathrm{aq}}=E[\mathrm{CuL(H_2O)_3}]+E[\mathrm{H_2O}]
-E[\mathrm{Cu(H_2O)_4}]-E[L],
$$

$$
\Delta E_{\mathrm{Cl}}=E[\mathrm{CuLCl_3}]+E[\mathrm{Cl^-}]
-E[\mathrm{CuCl_4}]-E[L].
$$

All terms in each expression were computed with the same GFN2-xTB/ALPB(water) setup. These are balanced electronic-energy differences for the specified model reactions, not Gibbs free energies, binding constants, or directly comparable solution selectivities. The tetraaqua reference is a truncated four-coordinate model rather than a complete hydration shell. ALPB(water) does not represent the DES matrix, explicit solvent structure, ionic strength, or ion activities. No vibrational, thermal, entropic, or standard-state corrections were applied.

The starting-site screen is monodentate and does not exhaustively explore chelation, alternative coordination numbers, spin-state alternatives, or all possible ligand conformers. A job was classified as successful only when its xTB process, normal-termination record, and geometry-convergence marker passed the pipeline checks. Final Cu–O and Cu–N distances were independently recomputed from optimized coordinates. Ligand-donor contacts and spectator water/chloride contacts were tracked separately; a distance cutoff of 2.60 Å is a geometric reporting threshold, not a universal bond definition. For best-site and site-selection-sensitivity summaries, a candidate was retained only when the optimized selected Cu–donor distance was ≤2.80 Å. For each ligand microstate, the reported best-site value is the most exothermic result among successful retained donor-site candidates. It is therefore a minimum over a screened set and is subject to selection bias. A separate sensitivity analysis also summarizes the median energy across retained donor sites within each microstate, giving each microstate equal weight in the family-level summary; this is descriptive and is not a Boltzmann-weighted ensemble.

## 3. Results

### 3.1. Conformer sampling and optimization completion

The expanded workflow requested up to ten conformers for each of 40 formal-charge structures and produced 189 optimized geometries. The achieved sample size varied because the conformer-generation and pruning stage did not return ten distinct starting structures for every input. Twelve states produced one conformer, three produced two, one produced three, three produced four, three produced five, two produced six, four produced seven, eight produced eight, three produced nine, and one produced ten. Thus, 28 of the 40 states had at least two optimized conformers, while 12 remained singletons.

All 189 xTB jobs returned code zero, were not marked as timed out, and were marked as converged by the pipeline. The independent raw-output check also found the normal-termination and geometry-convergence markers and verified matching input/output atom identities and consistency between the job metadata and aggregate CSV. It reported 189 jobs audited, 189 passing, and zero errors or warnings. The median optimization runtime recorded in the job table was 0.140 s; the maximum was 0.884 s. These execution metrics describe this computational workflow on its hosted environment and are not a measure of scientific accuracy.

\newpage

**Table 1.** Achieved conformer sample size across 40 formal-charge structures.

| Optimized conformers per structure | Number of structures | Number of xTB jobs |
|---:|---:|---:|
| 1 | 12 | 12 |
| 2 | 3 | 6 |
| 3 | 1 | 3 |
| 4 | 3 | 12 |
| 5 | 3 | 15 |
| 6 | 2 | 12 |
| 7 | 4 | 28 |
| 8 | 8 | 64 |
| 9 | 3 | 27 |
| 10 | 1 | 10 |
| **Total** | **40** | **189** |

### 3.2. Within-state electronic-energy spans

The energy-span distribution was calculated only for the 28 formal-charge structures with at least two optimized conformers. The median observed span was 3.03 kcal mol⁻¹, the 75th percentile was 6.21 kcal mol⁻¹, the 90th percentile was 15.18 kcal mol⁻¹, and the maximum was 22.76 kcal mol⁻¹. These values describe the range of electronic energies among the conformers actually sampled; they are not estimates of conformational free-energy differences. In particular, the largest observed range may reflect incomplete sampling of higher-energy starting structures rather than a converged description of a conformational ensemble.

The 12 singleton structures cannot contribute to a within-state span distribution. Assigning them a value of zero would conflate “only one structure was generated” with “no alternative conformations exist,” so they were omitted from the distributional statistics. Figure 1 therefore displays only states with two or more optimized conformers. The median state-level pairwise heavy-atom RMSD was 1.14 Å (interquartile range 1.00–1.28 Å), using fixed atom indexing and no symmetry correction. This supports the conclusion that the generated structures include geometrically distinct conformers, while the numerical RMSD remains dependent on atom mapping and should not be interpreted as a universal measure of molecular flexibility. The observed variation motivates improved sampling and structure-level validation before any selected geometry is used in a more complex physical model.

![Within-state energy spans](ternary_des_paper_v1/results/paper_analysis/figures/within_state_energy_spans.png)

Observed GFN2-xTB electronic-energy spans for the 28 multi-conformer microstates. Singleton states are omitted because a within-state span is not estimable from one geometry. Each bar is restricted to conformers of the same molecular identity and formal charge; the spans are sampling ranges, not free-energy differences.

### 3.3. Conformer-sampling rarefaction

The number of geometries generated for a microstate is not a neutral bookkeeping detail: a maximum-minus-minimum range tends to widen as more conformers are included. To quantify this finite-sample effect, all possible subsets were enumerated within each of the 28 multi-conformer microstates. Across the dataset, 5,207 subsets were evaluated over subset sizes $k=2$ through $10$. For each state and subset size, the mean subset energy range was divided by the full observed range for that same state; no energies or ranges were compared between distinct molecules or formal-charge states.

The median state-level observed-range recovery was 48.2% for two-conformer subsets (28 states; 545 subsets), 84.7% for four-conformer subsets (24 states; 1,336 subsets), 96.7% for six-conformer subsets (18 states; 716 subsets), and 99.1% for seven-conformer subsets (16 states; 296 subsets). At $k=6$, 13 of 18 eligible states had a mean recovery of at least 90%; at $k=7$, all 16 eligible states did. The interquartile ranges were 38.8–55.4%, 69.7–89.7%, 87.5–97.8%, and 92.8–100.0%, respectively. The number of eligible states decreases with $k$ because states with fewer conformers cannot contribute at larger subset sizes.

**Table 2.** Exhaustive rarefaction of the observed within-state energy range. The recovery metric is the mean range across all size-$k$ subsets divided by the full observed range for that state; it is not a measure of global conformational completeness.

| Subset size $k$ | Eligible states | Subsets enumerated | Median recovery | IQR | States with mean recovery ≥90% |
|---:|---:|---:|---:|---:|---:|
| 2 | 28 | 545 | 48.2% | 38.8–55.4% | 3/28 |
| 4 | 24 | 1,336 | 84.7% | 69.7–89.7% | 6/24 |
| 6 | 18 | 716 | 96.7% | 87.5–97.8% | 13/18 |
| 7 | 16 | 296 | 99.1% | 92.8–100.0% | 16/16 |

![Exhaustive conformer-sampling rarefaction](ternary_des_paper_v1/results/extended_research_analysis/conformer_sampling_rarefaction.png)

Median state-level fraction of each microstate’s full observed energy range recovered by every possible size-$k$ subset. Shading shows the interquartile range across eligible microstates; labels give the number of states contributing at each $k$. This is a finite-sample range-recovery diagnostic, not a convergence curve for the full conformational landscape.

### 3.4. Reuse-cost thresholds

At the nominal 1:0.5:1.5 composition and the assumed component prices, the calculated fresh-medium cost was 3.2156 USD kg⁻¹. Under the 1:1 Cu:glutaric-acid bookkeeping assumption, the notional capacity was 92.411 g Cu kg⁻¹ medium. The corresponding initial solvent cost per kg of Cu at this loading is 34.80 USD kg⁻¹ Cu.

\newpage

**Table 3.** Reuse-cost model outputs under illustrative assumptions. Benchmark: 9.00 USD kg⁻¹ Cu. Loading is g Cu kg⁻¹ medium; loss is inventory loss per cycle; OPEX, $C_1$, and $C_\infty$ are USD kg⁻¹ Cu; $N^*$ is cycles. Values are model outputs, not measured operating costs.

| Scenario | Loading | Loss | OPEX | $C_1$ | $C_\infty$ | $N^*$ |
|---|---:|---:|---:|---:|---:|---:|
| Idealized lower bound | 92.411 | 0% | 0.00 | 34.80 | 0.00 | 4 |
| Full loading | 92.411 | 5% | 1.50 | 34.80 | 3.24 | 6 |
| Intermediate loading | 45.000 | 5% | 1.50 | 71.46 | 5.07 | 18 |
| Low loading | 25.000 | 5% | 1.50 | 128.62 | 7.93 | 115 |
| Low loading, high loss | 25.000 | 8% | 1.50 | 128.62 | 11.79 | No finite solution |

The four-cycle result is an idealized lower bound: it assumes the full bookkeeping capacity, zero medium loss, and zero operating cost. With 5% inventory loss and 1.50 USD kg⁻¹ Cu OPEX, the model requires 6 cycles at the full bookkeeping loading, 18 cycles at 45 g kg⁻¹, and 115 cycles at 25 g kg⁻¹. At 25 g kg⁻¹ and 8% loss, the asymptotic model cost is 11.79 USD kg⁻¹ Cu, which remains above the chosen benchmark; therefore no finite reuse count meets the threshold.

Across the 304 combinations in the loading-loss grid, 215 have a finite break-even reuse count and 89 do not, at the fixed 9.00 USD kg⁻¹ Cu benchmark and 1.50 USD kg⁻¹ Cu OPEX. Among the finite cases, the median threshold is 13 cycles; the range is 5 to 8,586 cycles. The upper extreme occurs where the modelled asymptotic cost approaches the benchmark from below, so the cycle count becomes very large. Figure 3 displays this sensitivity on a logarithmic cycle scale, and Figure 4 shows the five named scenarios as cost trajectories. This grid is a mathematical sensitivity study: it does not estimate the real inventory loss, achievable loading, or market value for the proposed formulation.

The asymptotic condition provides a more direct way to interpret the grid. At the assumed $c_{\mathrm{med}}=3.2156$ USD kg⁻¹, benchmark $P_{\mathrm{Cu}}=9.00$ USD kg⁻¹, and OPEX $c_{\mathrm{op}}=1.50$ USD kg⁻¹, the loading must be strictly greater than 21.44 g Cu kg⁻¹ medium at 5% inventory loss, and strictly greater than 34.30 g kg⁻¹ at 8% loss, for any finite reuse count to meet the benchmark. Conversely, at loadings of 25, 45, and 92.411 g kg⁻¹, the strict loss ceilings are 5.83%, 10.50%, and 21.55%, respectively. Thus the 25 g kg⁻¹ / 8% scenario is structurally infeasible under the model, not merely a case requiring many cycles.

**Table 4.** Strict loss ceilings for a finite break-even threshold under the illustrative benchmark and OPEX assumptions.

| Loading (g Cu kg⁻¹ medium) | Initial solvent cost $C_1$ (USD kg⁻¹ Cu) | Maximum loss fraction for any finite threshold | Finite threshold at 5% loss? | Finite threshold at 8% loss? |
|---:|---:|---:|:---:|:---:|
| 25.000 | 128.62 | <5.83% | Yes | No |
| 45.000 | 71.46 | <10.50% | Yes | Yes |
| 92.411 | 34.80 | <21.55% | Yes | Yes |

\clearpage

![Full-range reuse-cycle sensitivity over loading and loss assumptions](ternary_des_paper_v1/results/extended_research_analysis/tea_sensitivity_full_range.png)

Minimum reuse cycles required to reach the illustrative 9.00 USD kg⁻¹ Cu benchmark across the loading-utilization and inventory-loss grid. The colour scale is logarithmic because finite thresholds range from 5 to 8,586 cycles. The loading-utilization denominator is the glutaric-acid-based bookkeeping ceiling defined in Section 2.5; crosses indicate cases with no finite threshold.

\clearpage

![Conditional reuse-cost trajectories](ternary_des_paper_v1/results/tea_cost_scenarios.png)

Modelled solvent-plus-variable-OPEX cost as a function of reuse cycles for the five cases in Table 3. Both axes are logarithmic; the dashed horizontal line is the illustrative copper-price benchmark. Scenario E approaches an asymptote above the benchmark, while the other scenarios cross it at the cycle counts listed in Table 3.

\clearpage

### 3.5. Cu(II) coordination and balanced substitution energies

The coordination workflow evaluated 344 Cu-complex starting geometries (172 donor-site candidates in each of the aqua and chloride reference families). It converged 138/172 aqua complexes and 147/172 chloride complexes, for 285/344 accepted complex optimizations. All 40 free-ligand calculations and all four reference-species calculations completed successfully. An independent audit of all 344 complex job directories classified 285 as converged, 41 as lacking an optimized XYZ file, 13 as having incomplete logs, and five as unconverged. It found 849 Cu–O/N pairs within 2.60 Å in all available optimized-coordinate files; 64 of those pairs came from jobs that did not pass the acceptance checks. Restricting the contact analysis to the 285 accepted converged jobs gives 785 pairs: 591 in the aqua family (169 ligand-donor Cu–O contacts, eight ligand-donor Cu–N contacts, and 414 spectator-water Cu–O contacts) and 194 in the chloride family (189 ligand-donor Cu–O contacts and five ligand-donor Cu–N contacts). These are repeated candidate-geometry contacts, not unique complexes or experimental bond observations. The independent audit is a file- and geometry-integrity check, not validation of the electronic-structure method.

\clearpage

**Table 5.** Summary of the Cu(II) ligand-exchange screen. Contact counts aggregate repeated donor-site candidate optimizations and must not be interpreted as counts of unique complexes or experimentally observed bonds.

| Quantity | Aqua-reference family | Chloride-reference family |
|---|---:|---:|
| Candidate donor-site optimizations | 172 | 172 |
| Converged complex optimizations | 138 | 147 |
| Total accepted Cu–O/N contacts ≤2.60 Å | 591 | 194 |
| Ligand Cu–O contacts ≤2.60 Å | 169 | 189 |
| Ligand Cu–N contacts ≤2.60 Å | 8 | 5 |
| Spectator-water Cu–O contacts ≤2.60 Å | 414 | 0 |
| Median best-site ΔE across eligible microstates (kcal mol⁻¹) | −22.04 | −11.64 |
| Eligible microstates contributing to median | 40 | 40 |

For each microstate, the best-site value is the lowest electronic substitution energy among the successful retained donor-site candidates for that microstate. The aqua and chloride medians each include all 40 microstates. The observed best-site ranges were −47.88 to +6.38 kcal mol⁻¹ for the aqua reaction and −35.05 to +5.86 kcal mol⁻¹ for the chloride reaction. The ranges and medians pool different molecular identities and formal-charge states and are descriptive summaries of the screened set, not a ranking of thermodynamic binding affinities.

The best-site statistic is an extreme-value summary. To test sensitivity to selecting one minimum from a variable number of candidate donor sites, we calculated the median substitution energy across successful retained sites within each microstate and then took the median of those 40 within-state medians. The family-level medians were −18.47 kcal mol⁻¹ for the aqua reference and −9.43 kcal mol⁻¹ for the chloride reference, compared with best-site medians of −22.04 and −11.64 kcal mol⁻¹. The median within-microstate median-minus-best gaps were +2.19 and +1.34 kcal mol⁻¹, respectively. The within-state median remained negative in 35/40 aqua microstates and 27/40 chloride microstates, compared with 38/40 and 29/40 for the minima. This quantifies the impact of the best-site selection rule; it does not produce an ensemble free energy or an experimentally meaningful population.

\clearpage

**Table 6.** Sensitivity of Cu(II) substitution-energy summaries to donor-site selection. All energies are electronic substitution energies in kcal mol⁻¹; each microstate contributes equally to family-level medians.

| Quantity | Aqua-reference family | Chloride-reference family |
|---|---:|---:|
| Successful retained donor-site optimizations (Cu–donor ≤2.80 Å) | 136 | 132 |
| Median best-site ΔE across microstates | −22.04 | −11.64 |
| Median of within-microstate site medians | −18.47 | −9.43 |
| Median within-microstate (median − best) | +2.19 | +1.34 |
| Microstates with negative best-site energy | 38/40 | 29/40 |
| Microstates with negative within-state site median | 35/40 | 27/40 |

The donor-site medians are calculated only from successfully optimized retained candidates. The 2.80 Å retention criterion is a screening threshold for the selected donor atom, not the 2.60 Å contact-reporting threshold used in Table 5. Neither the minimum nor the median across candidate sites is a thermodynamic ensemble average; no Boltzmann weights or solution populations are available.

Figure 5 visualizes the best screened energies for microstates with accepted values in both reference families. The aqua and chloride substitutions are separately balanced reactions with different reference species and products; their horizontal separation is not a selectivity scale or an equilibrium preference.

![Best-site electronic substitution energies for microstates with results in both independently balanced Cu(II) reference families](ternary_des_paper_v1/results/copper_competition/copper_substitution_energy_comparison.png)

The proposed formulation's principal organic components show a clear dependence on the input charge state. For glutaric acid, the best sampled aqua-reference values were −35.44, −31.21, and −4.54 kcal mol⁻¹ for the dianion, monoanion, and neutral structures, respectively; the corresponding chloride-reference values were −21.87 kcal mol⁻¹ for the dianion, −19.25 kcal mol⁻¹ for the monoanion, and +2.61 kcal mol⁻¹ for the neutral structure. For neutral glycerol, the best sampled values were −7.13 kcal mol⁻¹ (aqua reference) and +5.86 kcal mol⁻¹ (chloride reference). These differences are consistent with the expected sensitivity of a metal–ligand electronic interaction to donor protonation and charge, but they do not establish which species is populated in the actual ternary medium. In particular, the more negative electronic energy for an anionic glutarate input cannot be interpreted as proof that the dianion is abundant or that it dominates copper coordination in the proposed formulation.

The two reference reactions must be interpreted independently. Their ΔE values do not by themselves yield a concentration-dependent preference for chloride over water or organic ligand, because the real medium's chemical potentials, protonation equilibria, ion activities, water content, and solvent structure are not represented. The calculations support a narrower conclusion: within these specific monodentate starting geometries and the ALPB(water) approximation, many screened O/N donor-site substitutions are electronically exothermic relative to the chosen reference complex, while several neutral-ligand cases are near thermoneutral or endothermic. This provides a reproducible first-pass coordination dataset for subsequent higher-level and explicitly multicomponent modelling, not evidence of extraction performance.

## 4. Discussion

### 4.1. What the molecular calculations establish

The computational result is a reproducible set of isolated-molecule optimized geometries with complete job-level records. The use of a fixed formal charge for each within-state comparison prevents an invalid interpretation in which absolute energies from different charge states are directly subtracted. Likewise, the conformer-span statistic is restricted to one molecular identity and one formal charge. These controls make the reported energy ranges interpretable as a property of the sampled geometry set rather than as a ranking of unlike chemical species.

The energy spans are not solution-phase conformational free energies. No solvent stabilization, counterion effect, temperature-dependent population, or vibrational contribution was evaluated. The formal-charge structures are input models, not predictions of the composition's acid-base equilibrium. For those reasons, the conformer screen cannot identify a dominant species in the proposed medium or establish its interaction with Cu(II). The nonuniform conformer counts are also important: a state with a single optimized structure has no measured within-state span, and the observed span for a state with multiple structures is only the range of the sampled set. Across the 28 multi-conformer structures, the number of conformers and the observed energy span were positively rank-correlated (Spearman ρ = 0.655). This is interpreted only as a sampling-count diagnostic: the maximum-minus-minimum range is expected to grow as more structures are sampled, so the correlation is not evidence that a particular molecule is intrinsically less stable.

The software validation result should also be interpreted narrowly. A zero exit code, a convergence marker, and consistent files establish that the requested geometry-optimization jobs ran to completion and that the data are internally traceable; they do not validate the electronic-structure approximation. The original GFN2-xTB study notes that SCF convergence can be less robust for metallic systems and polar inorganic clusters [6]. In a direct but chemically narrow copper(I/II) benchmark, GFN2-xTB was computationally efficient for geometry optimization, while TPSSh and B2PLYP showed better agreement with experimental structures and TPSSh offered a better compromise for redox-potential prediction [8]. Those tests involved guanidine–quinoline complexes and do not validate the present ligand set, reference complexes, or substitution energies. A separate transition-metal spin-state benchmark found that baseline GFNn-xTB does not reliably distinguish high-spin and low-spin energetics, motivating spin-polarized extensions [9]. The present calculations fixed Cu(II) to UHF = 1 (doublet), did not compare alternative multiplicities, and did not use the spin-polarized extension; the selected spin surface is therefore an assumption, not an independently validated result. No DFT or experimental benchmark is supplied here, so the Cu values should be treated as first-pass screening descriptors. More generally, successful job-level checks do not establish that the lowest sampled geometry is a global minimum or that calculated structures and energies agree with experiment.

### 4.2. What the rarefaction analysis does and does not show

The exhaustive subset calculation adds a quantitative sampling-depth diagnostic to the original conformer dataset. It shows that a small subset of a generated sample can miss a substantial fraction of that sample’s observed energy range: for the median microstate, two conformers recover less than half of the full observed range, whereas six recover about 97%. This supports reporting the achieved number of conformers alongside every range statistic and cautions against comparing ranges obtained from differently sized samples as if they had equal sampling depth.

The analysis is deliberately bounded. The “full” range is only the range among the conformers generated and optimized in this workflow. Because the initial conformer generation was capped at ten and was not demonstrated to be exhaustive, the rarefaction curve cannot prove that six or seven conformers are sufficient to characterize the true conformational landscape. It is also conditioned on the selected force-field cleanup and geometry-optimization protocol. Its defensible contribution is to characterize how the finite sample behaves under subset reduction, not to establish conformational convergence.

### 4.3. Interpretation and limits of the Cu(II) coordination screen

The balanced substitution calculations extend the earlier isolated-molecule analysis by explicitly including Cu(II), water, and chloride reference species. Charge balance is maintained separately for each reaction, and the free-ligand and reference-species energies are included in each substitution-energy expression. This avoids comparing unbalanced adduct energies or treating isolated-ligand energies as metal-binding energies. The results indicate that the screened electronic interaction is strongly dependent on ligand identity, protonation state, and reference coordination environment.

The screen does not establish the dominant Cu(II) species in the proposed choline chloride–glutaric acid–glycerol composition. The ALPB(water) continuum is a deliberate first-pass solvent approximation, not a model of a DES containing high concentrations of chloride, glutaric acid, glycerol, and potentially water. The tetraaqua and tetrachlorocuprate references are finite coordination models. Protonation-state populations, explicit ion pairing, chloride activity, water activity, ligand competition, and changes in coordination number are not included. The most exothermic donor-site result is selected from multiple candidates and is not a Boltzmann-weighted ensemble average. Nor are the electronic energies corrected for zero-point motion, thermal effects, entropy, or standard states.

The 59 jobs that did not pass the full acceptance checks are retained in the manifest and audit record rather than silently discarded: 41 lack an optimized XYZ file, 13 have incomplete logs, and five are explicitly unconverged. The contact audit separates the 785 contacts in accepted converged jobs from the 64 contacts found in nonconverged or incomplete output files. The median best-site summaries use only microstates with at least one successful candidate in the relevant reference family. The 2.60 Å contact cutoff is a geometric diagnostic; contact counts aggregate multiple optimized candidate structures and are not independent experimental coordination observations. The results therefore warrant follow-up calculations with explicit chloride and solvent components, alternative coordination numbers and chelating geometries, more complete conformer sampling, and higher-level validation. Experimental spectroscopy or structural measurements would be needed before assigning a coordination mechanism to the actual proposed medium.

### 4.4. Interpretation of the reuse-cost model

The model isolates two variables that strongly affect the solvent contribution to unit metal cost: the effective loading per cycle and the fraction of solvent inventory that must be replaced. It shows why a high theoretical loading does not by itself guarantee economic performance. At low loading, the initial solvent cost per kg Cu increases; when inventory loss is also high, the asymptotic cost floor can exceed the benchmark, making additional reuse cycles ineffective within the model.

The model is not a complete techno-economic analysis. It omits capital costs, financing, labour, heat and electricity, solvent purification, water management, impurity accumulation, product recovery losses, waste treatment, solvent composition drift, and time value of money. It also assumes a constant loading and loss fraction across cycles. The selected component prices, copper benchmark, and OPEX are assumptions rather than current quotations or measured operating data. Consequently, the computed cycle counts are conditional thresholds, not forecasts.

The 2019 report of degradation in ChCl–carboxylic-acid solvent families further supports treating long-term composition stability as a variable requiring direct measurement [5]. It does not justify adopting a universal 5% or 8% loss rate for this ternary composition. Those percentages are used only to show how the mathematical model responds to different inventory-loss assumptions.

### 4.5. Scope of the proposed composition

The calculations do not establish that the nominal 1:0.5:1.5 composition forms a deep eutectic phase. Nor do they measure viscosity, density, water content, thermal properties, acidity, or solvent stability. In addition, the literature example in [4] concerns a different binary hydrogen-bond-donor system; it is used only to motivate chloride-aware speciation and is not evidence for the performance or molecular mechanism of the present formulation. Those are separate physical and chemical properties that cannot be inferred from isolated-molecule xTB optimizations. The term “proposed medium” is therefore used throughout the paper to avoid implying that a DES phase or an extraction process has already been experimentally demonstrated.

## 5. Limitations

The study has six principal limitations. First, the conformer dataset comprises isolated-molecule, gas-phase geometry optimizations rather than solution-phase structures. Second, conformer generation is incomplete and uneven: 12 of 40 formal-charge structures have only one optimized conformer, and the rarefaction calculation cannot establish global conformational convergence. Third, the chosen formal-charge inputs do not represent a calculated acid-base distribution in the proposed mixture. Fourth, the Cu(II) screen uses a continuum water model and truncated four-coordinate reference complexes; it samples monodentate starting sites, has 59 complex jobs that did not pass the full acceptance checks (41 missing optimized XYZ files, 13 incomplete logs, and five unconverged jobs), and omits thermal and entropic corrections, explicit DES components, ionic activities, and experimental validation. Fifth, the economic model is conditional on assumed prices, loading, loss, and OPEX, with important process-cost categories omitted. Sixth, no experimental phase-behaviour, copper-loading, extraction, selectivity, or solvent-reuse measurements are available for this specific composition.

These limitations define the valid scope of the results. The work provides reproducible molecular-geometry and Cu(II) coordination datasets together with a closed-form reuse-cost sensitivity model; it does not establish the dominant solution coordination mechanism, extraction yield, or process viability.

## 6. Conclusions

A reproducible RDKit/GFN2-xTB workflow was executed for 40 explicitly encoded formal-charge microstates across 16 molecular identities, producing 189 optimized geometries with no recorded execution or raw-output audit failures. Among the 28 states with at least two conformers, the median sampled within-state energy span was 3.03 kcal mol⁻¹. Exhaustive enumeration of 5,207 conformer subsets quantified the effect of sampling depth: the median state-level recovery of the full observed range was 48.2%, 84.7%, and 96.7% for subset sizes of two, four, and six conformers, respectively. This provides a reproducible finite-sample diagnostic, but does not establish convergence to the global conformational landscape.

The additional Cu(II) coordination screen evaluated 172 candidate O/N donor sites against separate tetraaqua and tetrachlorocuprate reference complexes using GFN2-xTB 6.7.1 with ALPB(water). Of 344 candidate complex optimizations, 285 converged (138 aqua and 147 chloride); all 40 free-ligand and all four reference-species calculations completed. The median best-site electronic substitution energies were −22.04 kcal mol⁻¹ for the aqua reference and −11.64 kcal mol⁻¹ for the chloride reference, with all 40 microstates contributing to both medians. When each microstate was summarized by its median rather than its minimum across successful retained donor sites, the family-level medians shifted to −18.47 and −9.43 kcal mol⁻¹. This sensitivity confirms that the best-site summaries are affected by selecting the most exothermic candidate; neither statistic is a Boltzmann-weighted ensemble or free energy. The screen reports model-dependent electronic substitution energies, not validated binding free energies, equilibrium constants, solution selectivities, or predictions of copper extraction. It establishes a reproducible computational dataset and a balanced starting point for more complete coordination modelling, not a validated coordination mechanism.

The conditional reuse model gives a fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping loading ceiling of 92.411 g Cu kg⁻¹ under an explicit stoichiometric assumption. Under the selected benchmark and OPEX assumptions, the finite-break-even boundary requires loading above 21.44 g kg⁻¹ at 5% inventory loss or above 34.30 g kg⁻¹ at 8% loss. The model therefore identifies combinations that cannot reach the benchmark regardless of reuse-cycle count, as well as feasible but potentially very high cycle thresholds.

The work remains a computational pre-assessment rather than a demonstration of copper recovery or a validated DES formulation. The Cu screen reports model-specific electronic substitution energies, but no validated binding free energies, extraction free energies, experimental phase behaviour, or process-performance measurements are available. The strongest results are the reproducible conformer and coordination datasets, the explicit donor-site selection-sensitivity analysis, the exhaustive rarefaction diagnostic, and the analytical boundary for the stated economic assumptions; broader claims require independent higher-level and experimental validation.

## Data and code availability

The manuscript and associated research record are archived on Zenodo: https://doi.org/10.5281/zenodo.25148578. The computational source code, committed numerical outputs, validation scripts, and reproducibility workflows are maintained in the accompanying GitHub repository: https://github.com/AgentZarif/ternary_des_paper_v1.

\clearpage

## References

1. Smith, E. L.; Abbott, A. P.; Ryder, K. S. Deep Eutectic Solvents (DESs) and Their Applications. *Chemical Reviews* **2014**, *114*(21), 11060–11082. https://doi.org/10.1021/cr300162p.
2. Yuan, Z.; Liu, H.; Yong, W. F.; She, Q.; Esteban, J. Status and Advances of Deep Eutectic Solvents for Metal Separation and Recovery. *Green Chemistry* **2022**, *24*, 1895–1929. https://doi.org/10.1039/D1GC03851F.
3. Abbott, A. P.; Capper, G.; Davies, D. L.; McKenzie, K. J.; Obi, S. U. Solubility of Metal Oxides in Deep Eutectic Solvents Based on Choline Chloride. *Journal of Chemical & Engineering Data* **2006**, *51*(4), 1280–1282. https://doi.org/10.1021/je060038c.
4. Bedrodian, P.; Karimi, S.; Esmailzadeh, M. Copper Recovery from Printed Circuit Boards Using an Oxidant-Free Deep Eutectic Solvent: Experimental and Molecular Dynamics Approach. *Scientific Reports* **2026**, *16*, 19984. https://doi.org/10.1038/s41598-026-42446-7.
5. Rodriguez Rodriguez, N.; van den Bruinhorst, A.; Kollau, L. J. B. M.; Kroon, M. C.; Binnemans, K. Degradation of Deep-Eutectic Solvents Based on Choline Chloride and Carboxylic Acids. *ACS Sustainable Chemistry & Engineering* **2019**, *7*(13), 11521–11528. https://doi.org/10.1021/acssuschemeng.9b01378.
6. Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. *Journal of Chemical Theory and Computation* **2019**, *15*(3), 1652–1671. \newline
   https://doi.org/10.1021/acs.jctc.8b01176.
7. Riniker, S.; Landrum, G. A. Better Informed Distance Geometry: Using What We Know To Improve Conformation Generation. *Journal of Chemical Information and Modeling* **2015**, *55*(12), 2562–2574. https://doi.org/10.1021/acs.jcim.5b00654.
8. Raßpe-Lange, L.; Hoffmann, A.; Gertig, C.; Heck, J.; Leonhard, K.; Herres-Pawlis, S. Geometrical Benchmarking and Analysis of Redox Potentials of Copper(I/II) Guanidine-Quinoline Complexes: Comparison of Semi-Empirical Tight-Binding and DFT Methods and the Challenge of Describing the Entatic State (Part III). *Journal of Computational Chemistry* **2023**, *44*(3), 319–328. https://doi.org/10.1002/jcc.26927.
9. Neugebauer, H.; Bädorf, B.; Ehlert, S.; Hansen, A.; Grimme, S. High-Throughput Screening of Spin States for Transition Metal Complexes with Spin-Polarized Extended Tight-Binding Methods. *Journal of Computational Chemistry* **2023**, *44*(27), 2120–2129. https://doi.org/10.1002/jcc.27185.
