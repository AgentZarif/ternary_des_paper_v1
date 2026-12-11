# Conformer Sampling and Conditional Reuse-Cost Analysis of a Proposed Choline Chloride–Glutaric Acid–Glycerol Medium

**Hasanul H. Zarif**  

## Abstract

Deep eutectic solvents (DESs) are being investigated as media for metal separation, but a proposed formulation should not be treated as a validated DES or an effective extraction medium before its phase behaviour, metal speciation, and reuse performance are established. This study presents a reproducible computational pre-assessment and a loss-aware solvent-reuse cost model for a proposed choline chloride–glutaric acid–glycerol composition. A conformer workflow combining RDKit ETKDGv3 generation with GFN2-xTB geometry optimization (xTB 6.7.1) was executed for 40 explicitly encoded formal-charge structures across 16 molecular structure identities. Ten conformers per state were requested; the embedding and pruning stages yielded 1–10 structures per state and 189 optimizations in total. All 189 jobs completed with zero nonzero exits, timeouts, or raw-output consistency errors. Among the 28 states with more than one optimized conformer, the median sampled within-state energy span was 3.03 kcal mol⁻¹, the 90th percentile was 15.18 kcal mol⁻¹, and the maximum was 22.76 kcal mol⁻¹. These are gas-phase electronic-energy ranges within a fixed structure and formal charge, not conformational free energies or evidence of metal binding. No Cu complex, chloride competition, solvent-phase speciation, or extraction free energy was calculated. A separate cyclic cost model gives an illustrative fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping loading ceiling of 92.411 g Cu kg⁻¹ medium under a stated 1:1 Cu:glutaric-acid assumption. At 5% inventory loss per cycle, the model requires 6, 18, and 115 reuse cycles at assumed loadings of 92.411, 45, and 25 g Cu kg⁻¹, respectively; at 25 g kg⁻¹ and 8% loss, the selected benchmark cannot be reached at any cycle count. The results establish a reproducible ligand-geometry dataset and transparent economic thresholds, but do not demonstrate copper recovery or validate the proposed ternary mixture as a DES.

**Keywords:** deep eutectic solvents; copper recovery; conformer sampling; GFN2-xTB; reproducible computation; solvent reuse; techno-economic model.

---

## 1. Introduction

The recovery of metals from secondary resources is an important component of resource efficiency and circular-materials research. Deep eutectic solvents (DESs) have attracted interest because their compositions can be varied through combinations of hydrogen-bond acceptors and donors, creating media with tunable acidity, viscosity, water response, and metal-ion interactions [1,2]. Their use in separation processes is not determined by the component list alone. Metal speciation, the availability of coordinating anions, solvent composition, and process losses all affect the behaviour and economics of a DES-based process [2].

Choline chloride (ChCl) is a common hydrogen-bond acceptor in DES formulations. Carboxylic acids and polyols are frequently investigated as hydrogen-bond donors, and binary ChCl systems containing carboxylic acids or glycerol have substantial prior literature [1,3]. The present study concerns a proposed ternary composition containing ChCl, glutaric acid, and glycerol at a nominal molar ratio of 1:0.5:1.5. The available data do not include a phase diagram, differential-scanning-calorimetry measurement, or other experimental evidence that this exact ternary composition forms a deep eutectic phase. It is therefore referred to below as a *proposed medium* or *candidate formulation*, rather than as an experimentally validated DES.

An important mechanistic question for ChCl-containing media is whether the organic donor directly coordinates the metal ion or whether chloride is the dominant ligand. This cannot be answered by calculating the interaction of an isolated metal ion with an isolated organic molecule alone. A 2026 experimental and molecular-dynamics study of a different binary ChCl–malonic-acid formulation reported a maximum Cu recovery of 89.5% under its own optimized conditions and identified chloride-rich Cu(II) coordination, with negligible direct coordination by malonic acid under the studied conditions [4]. Those results belong to that binary system and are not quantitatively transferable to the ternary formulation considered here; they do, however, demonstrate why chloride must be included in any future metal-speciation model. Separately, long-term and thermal degradation through esterification has been reported for ChCl–carboxylic-acid DES families, making solvent stability and inventory loss relevant to reuse economics [5].

Molecular conformer screening can help establish whether the isolated molecular inputs produce reproducible optimized geometries and whether a small number of starting structures adequately samples the conformational landscape. It cannot, by itself, predict the dominant protonation state in a DES, metal-binding selectivity, or extraction yield. The GFN2-xTB method provides a computationally efficient semiempirical approach for molecular structures [6], while ETKDG methods provide a reproducible route to generate starting conformers from molecular graphs [7]. Their use here is intentionally limited to isolated-molecule geometry analysis.

The objectives of this work are therefore: (i) to generate and optimize a reproducible set of isolated-molecule structures across explicitly encoded formal-charge states; (ii) to quantify the achieved conformer sampling and the distribution of within-state electronic-energy spans without ranking unlike molecules or charge states; and (iii) to derive transparent solvent-reuse cost thresholds under explicitly stated, illustrative assumptions. The paper does not claim an optimized extraction recipe, demonstrate Cu(II) complex formation, or establish process performance.

## 2. Computational and economic methods

### 2.1. Definition of the proposed composition

The notional composition is 1 mol ChCl, 0.5 mol glutaric acid, and 1.5 mol glycerol. Using molar masses of 139.623, 132.115, and 92.094 g mol⁻¹, respectively, the mass associated with one nominal composition unit is

\[
 m_{\mathrm{unit}}=139.623+0.5(132.115)+1.5(92.094)=343.8215\ \mathrm{g}.
\]

This is a compositional bookkeeping unit, not evidence of a discrete molecular complex or an experimentally established eutectic structure.

### 2.2. Conformer generation and GFN2-xTB optimization

The computational dataset contains 40 explicitly encoded formal-charge structures across 16 molecular structure identities. The formal-charge labels describe the structures supplied to the calculation; they are not predictions of solution pKa values or of the dominant species in the proposed medium. Candidate geometries were generated using RDKit 2026.09.3 and its ETKDGv3 distance-geometry procedure [7]. Where available, MMFF94s was used for preliminary geometry cleanup; UFF was used when MMFF94s parameters were unavailable. Up to ten conformers were requested for each formal-charge structure.

The generated geometries were optimized with GFN2-xTB using xTB version 6.7.1 [6]. Formal molecular charges were taken from the input structures, and the calculations used UHF = 0. The calculations were isolated-molecule, gas-phase geometry optimizations: no implicit solvent model, counterions, explicit ChCl, glycerol matrix, water, or copper species were included. The calculations did not include vibrational corrections, thermal corrections, configurational entropy, or Boltzmann population estimates.

For a given structure identity and fixed formal charge, the sampled energy span was defined as

\[
 \Delta E_{\mathrm{span}}=\max_i(E_i)-\min_i(E_i),
\]

where the set of \(E_i\) values contains only the optimized conformers of that same input structure and charge state. Energies were converted from Hartree to kcal mol⁻¹ using 627.509474 kcal mol⁻¹ Hartree⁻¹. No absolute-energy comparison was made between different molecular identities or different formal charges. A span is undefined for a state with only one optimized conformer; such singleton states are excluded from the distributional statistics rather than being assigned a physically meaningful zero span.

### 2.3. Calculation and data-integrity checks

The GitHub Actions workflow records the xTB and RDKit versions, the requested conformer count, each job's input and optimized coordinates, job metadata, standard output and standard error, and a machine-readable run manifest. A separate analysis program checks, for every job, the return code, timeout flag, normal-termination message, geometry-optimization convergence marker, atom identity and order, finite coordinates, and consistency of the total energy and charge between job metadata and the result table. The analysis also calculates within-state relative energies and geometric descriptors. Heavy-atom RMSD is evaluated after rigid-body Kabsch alignment while preserving atom order; it is not symmetry-corrected. O–H···O contacts are counted using geometric distance and angle cutoffs and are not interpreted as hydrogen-bond energies.

### 2.4. Loss-aware solvent-reuse model

The illustrative component-price assumptions are 2.00 USD kg⁻¹ for ChCl, 10.00 USD kg⁻¹ for glutaric acid, and 1.20 USD kg⁻¹ for glycerol. Applying these assumed prices to the mass fractions in the nominal composition gives a fresh-medium cost of

\[
 c_{\mathrm{med}}=3.2155936\ \mathrm{USD\ kg^{-1}}.
\]

These are model inputs, not dated supplier quotations. A notional capacity of 92.411 g Cu kg⁻¹ medium follows if one mole of Cu is assigned per mole of the 0.5 mol glutaric-acid component per composition unit. This is only a bookkeeping ceiling under that specified stoichiometric assumption. It is not measured loading, demonstrated Cu coordination, or an estimate of actual extraction capacity.

Let \(L\) denote the assumed Cu loading in kg Cu per kg medium per cycle, \(\alpha\) the fractional inventory loss per cycle, and \(c_{\mathrm{op}}\) the assumed variable operating cost in USD kg⁻¹ Cu. If the process is operated for \(N\) cycles and each cycle requires make-up of fraction \(\alpha\) of the initial medium inventory, the total make-up cost divided by total Cu processed is

\[
 C_N=\frac{c_{\mathrm{med}}}{L}\left(\alpha+\frac{1-\alpha}{N}\right)+c_{\mathrm{op}}.
\tag{1}
\]

Defining \(C_1=c_{\mathrm{med}}/L\), the asymptotic cost as \(N\to\infty\) is

\[
 C_\infty=\alpha C_1+c_{\mathrm{op}}.
\tag{2}
\]

For a chosen benchmark price \(P_{\mathrm{Cu}}\), a finite reuse-cycle break-even exists only if \(C_\infty<P_{\mathrm{Cu}}\). When this condition is satisfied, the minimum integer cycle count meeting or beating the benchmark is

\[
 N^*=\left\lceil\frac{(1-\alpha)C_1}
 {P_{\mathrm{Cu}}-c_{\mathrm{op}}-\alpha C_1}\right\rceil.
\tag{3}
\]

The scenario table uses an illustrative copper benchmark of 9.00 USD kg⁻¹ and variable OPEX values of 0 or 1.50 USD kg⁻¹ Cu. The loading values are 92.411, 45, and 25 g Cu kg⁻¹ medium; the inventory-loss assumptions are 0%, 5%, and 8%. A grid of 19 loading-utilization levels (10–100% of the bookkeeping ceiling in 5-percentage-point increments) and 16 loss levels (0–15% in 1-percentage-point increments) was evaluated at the 9.00 USD kg⁻¹ benchmark and 1.50 USD kg⁻¹ OPEX. The loss and cost inputs are scenario variables, not measured process parameters.

## 3. Results

### 3.1. Conformer sampling and optimization completion

The expanded workflow requested up to ten conformers for each of 40 formal-charge structures and produced 189 optimized geometries. The achieved sample size varied because the conformer-generation and pruning stage did not return ten distinct starting structures for every input. Twelve states produced one conformer, three produced two, one produced three, three produced four, three produced five, two produced six, four produced seven, eight produced eight, three produced nine, and one produced ten. Thus, 28 of the 40 states had at least two optimized conformers, while 12 remained singletons.

All 189 xTB jobs returned code zero, were not marked as timed out, and were marked as converged by the pipeline. The independent raw-output check also found the normal-termination and geometry-convergence markers and verified matching input/output atom identities and consistency between the job metadata and aggregate CSV. It reported 189 jobs audited, 189 passing, and zero errors or warnings. The median optimization runtime recorded in the job table was 0.122 s; the maximum was 0.724 s. These execution metrics describe this computational workflow on its hosted environment and are not a measure of scientific accuracy.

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

![Figure 1. Within-state energy spans](ternary_des_paper_v1/results/paper_analysis/figures/within_state_energy_spans.png)

**Figure 1.** Observed GFN2-xTB electronic-energy spans for the 28 multi-conformer microstates. Singleton states are omitted because a within-state span is not estimable from one geometry. Each bar is restricted to conformers of the same molecular identity and formal charge; the spans are sampling ranges, not free-energy differences.

### 3.3. Reuse-cost thresholds

At the nominal 1:0.5:1.5 composition and the assumed component prices, the calculated fresh-medium cost was 3.2156 USD kg⁻¹. Under the 1:1 Cu:glutaric-acid bookkeeping assumption, the notional capacity was 92.411 g Cu kg⁻¹ medium. The corresponding initial solvent cost per kg of Cu at this loading is 34.80 USD kg⁻¹ Cu.

**Table 2.** Reuse-cost model outputs under illustrative assumptions. The benchmark is 9.00 USD kg⁻¹ Cu. Values are model outputs, not measured operating costs.

| Scenario | Loading (g Cu kg⁻¹ medium) | Inventory loss per cycle | OPEX (USD kg⁻¹ Cu) | Initial solvent cost \(C_1\) | Asymptotic cost \(C_\infty\) | Minimum cycles \(N^*\) |
|---|---:|---:|---:|---:|---:|---:|
| Idealized bookkeeping lower bound | 92.411 | 0% | 0.00 | 34.80 | 0.00 | 4 |
| Full bookkeeping loading | 92.411 | 5% | 1.50 | 34.80 | 3.24 | 6 |
| Intermediate loading | 45.000 | 5% | 1.50 | 71.46 | 5.07 | 18 |
| Lower loading | 25.000 | 5% | 1.50 | 128.62 | 7.93 | 115 |
| Lower loading, higher loss | 25.000 | 8% | 1.50 | 128.62 | 11.79 | No finite solution |

The four-cycle result is an idealized lower bound: it assumes the full bookkeeping capacity, zero medium loss, and zero operating cost. With 5% inventory loss and 1.50 USD kg⁻¹ Cu OPEX, the model requires 6 cycles at the full bookkeeping loading, 18 cycles at 45 g kg⁻¹, and 115 cycles at 25 g kg⁻¹. At 25 g kg⁻¹ and 8% loss, the asymptotic model cost is 11.79 USD kg⁻¹ Cu, which remains above the chosen benchmark; therefore no finite reuse count meets the threshold.

Across the 304 combinations in the loading-loss grid, 215 have a finite break-even reuse count and 89 do not, at the fixed 9.00 USD kg⁻¹ Cu benchmark and 1.50 USD kg⁻¹ Cu OPEX. Among the finite cases, the median threshold is 13 cycles; the range is 5 to 8,586 cycles. The upper extreme occurs where the modelled asymptotic cost approaches the benchmark from below, so the cycle count becomes very large. Figure 2 displays this sensitivity on a logarithmic cycle scale, and Figure 3 shows the five named scenarios as cost trajectories. This grid is a mathematical sensitivity study: it does not estimate the real inventory loss, achievable loading, or market value for the proposed formulation.

![Figure 2. Reuse-cycle sensitivity over loading and loss assumptions](ternary_des_paper_v1/results/paper_analysis/figures/tea_break_even_sensitivity.png)

**Figure 2.** Minimum reuse cycles required to reach the illustrative 9.00 USD kg⁻¹ Cu benchmark across the loading-utilization and inventory-loss grid. The colour scale is logarithmic because finite thresholds range from 5 to 8,586 cycles. The loading-utilization denominator is the glutaric-acid-based bookkeeping ceiling defined in Section 2.4; crosses indicate cases with no finite threshold.

![Figure 3. Conditional reuse-cost trajectories](ternary_des_paper_v1/results/tea_cost_scenarios.png)

**Figure 3.** Modelled solvent-plus-variable-OPEX cost as a function of reuse cycles for the five cases in Table 2. Both axes are logarithmic; the dashed horizontal line is the illustrative copper-price benchmark. Scenario E approaches an asymptote above the benchmark, while the other scenarios cross it at the cycle counts listed in Table 2.

## 4. Discussion

### 4.1. What the molecular calculations establish

The computational result is a reproducible set of isolated-molecule optimized geometries with complete job-level records. The use of a fixed formal charge for each within-state comparison prevents an invalid interpretation in which absolute energies from different charge states are directly subtracted. Likewise, the conformer-span statistic is restricted to one molecular identity and one formal charge. These controls make the reported energy ranges interpretable as a property of the sampled geometry set rather than as a ranking of unlike chemical species.

The energy spans are not solution-phase conformational free energies. No solvent stabilization, counterion effect, temperature-dependent population, or vibrational contribution was evaluated. The formal-charge structures are input models, not predictions of the composition's acid-base equilibrium. For those reasons, the conformer screen cannot identify a dominant species in the proposed medium or establish its interaction with Cu(II). The nonuniform conformer counts are also important: a state with a single optimized structure has no measured within-state span, and the observed span for a state with multiple structures is only the range of the sampled set. Across the 28 multi-conformer structures, the number of conformers and the observed energy span were positively rank-correlated (Spearman ρ = 0.655). This is interpreted only as a sampling-count diagnostic: the maximum-minus-minimum range is expected to grow as more structures are sampled, so the correlation is not evidence that a particular molecule is intrinsically less stable.

The software validation result should also be interpreted narrowly. A zero exit code, a convergence marker, and consistent files establish that the requested geometry-optimization jobs ran to completion and that the data are internally traceable. These checks do not validate the GFN2-xTB approximation for every chemical environment, demonstrate that the lowest sampled geometry is the global minimum, or establish agreement with experimental structure or energy measurements.

### 4.2. Why isolated-ligand energies do not establish copper coordination

Copper coordination in a ChCl-containing medium is a multicomponent speciation problem. Chloride, water, the organic components, and their protonation states can all affect the coordination environment. The 2026 ChCl–malonic-acid study provides direct evidence, for that specific binary system, of chloride-rich Cu(II) coordination and weak direct malonic-acid contribution [4]. It is therefore not scientifically justified to interpret an isolated-organic-molecule energy span as an indicator of Cu-binding strength or as evidence that a hydrogen-bond donor is the primary coordinating ligand.

The present manuscript intentionally does not report new Cu-binding energies. The 2026 ChCl–malonic-acid report provides a useful mechanistic comparator, but it does not remove the need to characterize the glutaric-acid/glycerol-containing formulation independently. A meaningful future metal-speciation calculation would need balanced chemical transformations and reference states that include the relevant chloride-containing species, appropriate protonation states, charge balance, spin-state treatment, and a solvent model consistent with the medium. Such calculations would also require validation against independent structural or spectroscopic evidence. Until these pieces are available, neither metal-binding mechanism nor extraction performance is established.

### 4.3. Interpretation of the reuse-cost model

The model isolates two variables that strongly affect the solvent contribution to unit metal cost: the effective loading per cycle and the fraction of solvent inventory that must be replaced. It shows why a high theoretical loading does not by itself guarantee economic performance. At low loading, the initial solvent cost per kg Cu increases; when inventory loss is also high, the asymptotic cost floor can exceed the benchmark, making additional reuse cycles ineffective within the model.

The model is not a complete techno-economic analysis. It omits capital costs, financing, labour, heat and electricity, solvent purification, water management, impurity accumulation, product recovery losses, waste treatment, solvent composition drift, and time value of money. It also assumes a constant loading and loss fraction across cycles. The selected component prices, copper benchmark, and OPEX are assumptions rather than current quotations or measured operating data. Consequently, the computed cycle counts are conditional thresholds, not forecasts.

The 2019 report of degradation in ChCl–carboxylic-acid solvent families further supports treating long-term composition stability as a variable requiring direct measurement [5]. It does not justify adopting a universal 5% or 8% loss rate for this ternary composition. Those percentages are used only to show how the mathematical model responds to different inventory-loss assumptions.

### 4.4. Scope of the proposed composition

The calculations do not establish that the nominal 1:0.5:1.5 composition forms a deep eutectic phase. Nor do they measure viscosity, density, water content, thermal properties, acidity, or solvent stability. In addition, the literature example in [4] concerns a different binary hydrogen-bond-donor system; it is used only to motivate chloride-aware speciation and is not evidence for the performance or molecular mechanism of the present formulation. Those are separate physical and chemical properties that cannot be inferred from isolated-molecule xTB optimizations. The term “proposed medium” is therefore used throughout the paper to avoid implying that a DES phase or an extraction process has already been experimentally demonstrated.

## 5. Limitations

The study has five principal limitations. First, its molecular calculations are isolated-molecule, gas-phase geometry optimizations rather than solution-phase or metal-complex calculations. Second, conformer generation is incomplete and uneven: 12 of 40 formal-charge structures have only one optimized conformer. Third, the chosen formal-charge inputs do not represent a calculated acid-base distribution in the proposed mixture. Fourth, the economic model is conditional on assumed prices, loading, loss, and OPEX, with important process-cost categories omitted. Fifth, no experimental phase-behaviour, copper-loading, extraction, selectivity, or solvent-reuse measurements are available for this specific composition.

These limitations define the valid scope of the results. The work provides a reproducible molecular-geometry dataset and a closed-form reuse-cost sensitivity model; it does not establish a Cu-binding mechanism, extraction yield, or process viability.

## 6. Conclusions

A reproducible RDKit/GFN2-xTB workflow was executed for 40 explicitly encoded formal-charge structures across 16 molecular structure identities. The expanded run requested up to ten conformers per state and produced 189 optimized geometries. All 189 jobs completed successfully, and an independent audit of their raw outputs reported zero errors. Among the 28 states with at least two conformers, the median sampled within-state energy span was 3.03 kcal mol⁻¹ and the 90th percentile was 15.18 kcal mol⁻¹. These gas-phase spans describe only the structures sampled within each fixed input and formal charge.

A separate cyclic cost model gives an illustrative fresh-medium cost of 3.2156 USD kg⁻¹ and a bookkeeping capacity of 92.411 g Cu kg⁻¹ under an explicit 1:1 Cu:glutaric-acid assumption. At 5% inventory loss, the model requires 6, 18, and 115 cycles at assumed loadings of 92.411, 45, and 25 g Cu kg⁻¹, respectively. At 25 g kg⁻¹ loading and 8% loss, the model's asymptotic cost exceeds the selected copper benchmark, so no finite reuse count reaches it.

The present results are a computational pre-assessment, not a demonstration of copper recovery. The proposed ternary formulation has not been established as a DES by phase-behaviour measurements, and no Cu-containing complex, chloride competition, ligand-exchange energy, or extraction free energy has been calculated. The conclusions should therefore be restricted to the reproducibility of the isolated-molecule calculations and the conditional implications of the stated economic model.

## Data and code availability

The source code, tests, workflow definition, calculation manifests, per-job metadata, input and optimized coordinates, raw xTB logs, CSV result tables, publication metrics, publication figures, and the supplementary microstate table are stored in the associated GitHub repository: `https://github.com/AgentZarif/ternary_des_paper_v1`. The expanded calculation is recorded as GitHub Actions run `48600320324` (10 December 2026); the uploaded artifact is `ternary-des-xtb-results-4`. The run manifest records GFN2-xTB 6.7.1, RDKit 2026.09.3, 40 requested formal-charge structures, 189 attempted optimizations, and 189 successful optimizations. No Cu-complex or extraction-energy data are included.

## References

1. Smith, E. L.; Abbott, A. P.; Ryder, K. S. Deep Eutectic Solvents (DESs) and Their Applications. *Chemical Reviews* **2014**, *114*(21), 11060–11082. https://doi.org/10.1021/cr300162p.
2. Yuan, Z.; Liu, H.; Yong, W. F.; She, Q.; Esteban, J. Status and Advances of Deep Eutectic Solvents for Metal Separation and Recovery. *Green Chemistry* **2022**, *24*, 1895–1929. https://doi.org/10.1039/D1GC03851F.
3. Abbott, A. P.; Capper, G.; Davies, D. L.; McKenzie, K. J.; Obi, S. U. Solubility of Metal Oxides in Deep Eutectic Solvents Based on Choline Chloride. *Journal of Chemical & Engineering Data* **2006**, *51*(4), 1280–1282. https://doi.org/10.1021/je060038c.
4. Bedrodian, P.; Karimi, S.; Esmailzadeh, M. Copper Recovery from Printed Circuit Boards Using an Oxidant-Free Deep Eutectic Solvent: Experimental and Molecular Dynamics Approach. *Scientific Reports* **2026**, *16*, 19984. https://doi.org/10.1038/s41598-026-42446-7.
5. Rodriguez Rodriguez, N.; van den Bruinhorst, A.; Kollau, L. J. B. M.; Kroon, M. C.; Binnemans, K. Degradation of Deep-Eutectic Solvents Based on Choline Chloride and Carboxylic Acids. *ACS Sustainable Chemistry & Engineering* **2019**, *7*(13), 11521–11528. https://doi.org/10.1021/acssuschemeng.9b01378.
6. Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. *Journal of Chemical Theory and Computation* **2019**, *15*(3), 1652–1671. https://doi.org/10.1021/acs.jctc.8b01176.
7. Riniker, S.; Landrum, G. A. Better Informed Distance Geometry: Using What We Know To Improve Conformation Generation. *Journal of Chemical Information and Modeling* **2015**, *55*(12), 2562–2574. https://doi.org/10.1021/acs.jcim.5b00654.