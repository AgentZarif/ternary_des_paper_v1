# Critical Audit and Loss-Adjusted Techno-Economic Analysis of a Proposed Choline-Chloride–Glutaric-Acid–Glycerol Solvent for Copper Recovery

**Author:** Hasanul H. Zarif  
**Affiliation:** To be completed by the author  
**Manuscript type:** Computational-data audit and parametric process-economics study  
**Version:** 0.4.0 (10 December 2026)

## Abstract

Deep eutectic solvents (DESs) are being investigated for metal separation and recovery, including from waste printed circuit boards. Their use should not, however, be equated automatically with environmental benignity or practical process performance. This work critically audits a proposed choline chloride (ChCl)–glutaric acid–glycerol formulation, adds an exploratory gas-phase GFN2-xTB conformer screen for isolated ligand microstates, and develops a transparent cyclic solvent-cost model. The five-candidate Cu-binding energies and orbital gaps examined in the earlier draft remain transcribed baseline values because their original molecular geometries and calculation inputs were unavailable; they are not reproduced here. Separately, GitHub Actions executed 85 GFN2-xTB geometry optimizations across 40 explicit ligand-state entries from 16 screen-retained ligand identities. All 85 jobs returned successfully and were recorded as converged. The calculations used isolated gas-phase molecules without ALPB/GBSA solvent, and their energy differences are interpreted only within the same ligand identity and formal charge state. Among entries with at least two sampled conformers, the largest observed within-state energy span was 18.13 kcal mol⁻¹ for malic-acid monoanion; the sampling yielded only one to three conformers per entry and is not a thermodynamic ensemble. No Cu-containing complex, chloride competition, ligand-exchange free energy, or extraction free energy was calculated. Across the five earlier reported candidates, the gap-collapse descriptor has the same rank ordering as the free-ligand HOMO–LUMO gap (Spearman ρ = 1.00), while its rank correlation with the magnitude of the reported ALPB binding energy is 0.60; this selected data set is descriptive only. A negative reported solvent shift for glycerol (−15.22 kcal mol⁻¹) remains unresolved because matched original geometries are unavailable. A 2026 experimental and molecular-dynamics study of a different ChCl–malonic-acid DES reports predominantly chloride-driven [CuCl₄]²⁻ coordination and negligible direct coordination by malonic acid, illustrating why chloride competition must be represented before assigning a Cu-chelating role to an HBD. For a 1:0.5:1.5 ChCl:glutaric-acid:glycerol molar formulation, the illustrative fresh-solvent cost is 3.2156 USD kg⁻¹ and the 1:1 Cu:HBD bookkeeping capacity is 92.411 g Cu kg⁻¹ DES. Under selected loading, solvent-loss, and operating-cost assumptions, the reuse model gives break-even cycle counts from 4 to 115; the 25 g kg⁻¹ loading, 8% loss case does not reach the illustrative copper-price benchmark at any cycle count. These are sensitivity results, not verified market economics or measured process outcomes. The combined results improve computational traceability but do not establish glutaric acid as the operative Cu(II) chelator or demonstrate process viability.

**Keywords:** deep eutectic solvents; copper recovery; electronic waste; GFN2-xTB; ALPB; ligand-exchange thermodynamics; solvent reuse; techno-economic analysis.

---

## 1. Introduction

Waste electrical and electronic equipment is a growing source of both recoverable metals and environmental contaminants. The *Global E-waste Monitor 2024* country profile reports that Bangladesh generated 367 kt of e-waste in 2022, corresponding to 2.2 kg per capita; the same profile lists formally collected e-waste as 0 kt. These figures describe the monitor's standardized estimates and should not be interpreted as a complete mass balance of every informal recycling stream [1]. Measurements from informal e-waste recycling shops in Dhaka have reported elevated metal concentrations in indoor dust and air, providing local evidence of occupational and environmental concerns [2].

DESs have attracted attention as alternative media for extraction and metal recovery. Reviews emphasize that DES behaviour depends on composition, water content, viscosity, acidity, and metal speciation, and that the label “deep eutectic solvent” does not by itself establish that a formulation is green, non-toxic, recyclable, or economically viable [3,4]. ChCl–carboxylic-acid systems also require stability assessment: esterification involving the carboxylic acid and the alcohol functionality of the cholinium component has been reported during thermal or long-term exposure [7]. This evidence motivates treating solvent loss and composition drift as explicit process variables rather than assuming perfect reuse.

An earlier project draft proposed a ternary ChCl–glutaric-acid–glycerol mixture and ranked hydrogen-bond donors (HBDs) partly through GFN2-xTB/ALPB binding energies to an isolated Cu(II) ion. That approach raises a central speciation issue. In a ChCl-rich medium, chloride is present at substantial concentration and can be part of the metal's first coordination shell. A 2026 study of a *different* binary ChCl–malonic-acid DES reported stable \([\mathrm{CuCl}_4]^{2-}\) complexes, strong first-shell chloride coordination, and negligible direct Cu(II) interaction with malonic acid after leaching [11]. The result cannot be transferred quantitatively to the proposed ternary solvent, but it is a directly relevant warning against assuming that the carboxylic-acid HBD is necessarily the dominant Cu ligand.

The present study has three deliberately limited aims: (i) audit the arithmetic and interpretation of the five-candidate Cu-binding data reported in the earlier draft; (ii) carry out an exploratory GFN2-xTB conformer screen on isolated ligand microstates, without treating it as a Cu-binding calculation; and (iii) replace the earlier idealized zero-loss reuse calculation with a transparent parametric model. It does **not** report new Cu-complex energies, balanced ligand-exchange free energies, experimental extraction yields, or a validated process design.

## 2. Data and methods

### 2.1 Provenance and limits of the reported quantum-chemical data

The five-candidate table reproduced in Section 3 was supplied in the earlier project draft. It contains gas-phase and ALPB binding energies, free-ligand and complex HOMO–LUMO gaps, and an oxygen-only proximity count described there as denticity. The raw XYZ coordinates, conformer files, xTB logs, exact software version, optimization settings, and input charge/spin files were not present in the material available for this revision. Consequently:

1. the listed electronic energies and gaps are **reported baseline values**, not recalculated or independently reproduced results;
2. the reported O-only proximity count is not a validated denticity assignment;
3. no value in the table is used as proof of extraction performance or selectivity in a bulk DES; and
4. the new GFN2-xTB calculations described in Section 3.2 are a separate, ligand-only gas-phase conformer screen. They do not reproduce the earlier Cu-binding table or validate its energies.

The method references are distinguished carefully. The 2017 Grimme–Bannwarth–Shushkov paper is the GFN1-xTB reference [8]. The GFN2-xTB method is described by Bannwarth, Ehlert, and Grimme (2019) [9], while the ALPB implicit-solvation model is described by Ehlert and co-workers (2021) [10]. A calculation described as GFN2-xTB/ALPB should cite the latter two method papers, not use the 2017 GFN1-xTB paper as its GFN2 citation.

### 2.2 Arithmetic diagnostics

For each reported candidate, the solvent shift and gap-collapse quantity are recalculated as

\[
\Delta\Delta E_{\mathrm{solv}} = \Delta E_{\mathrm{ALPB}}-\Delta E_{\mathrm{gas}},
\qquad
\Delta E_{\mathrm{gap}}=E_{\mathrm{gap,free}}-E_{\mathrm{gap,complex}}.
\]

Spearman rank correlations are calculated across the five reported finalists. Because the candidates were selected in a prior screening and \(n=5\), these statistics are descriptive only; they are not treated as inferential evidence of a general relationship. The software records the correlations but does not compute or emphasize p-values for this selected, very small data set.

### 2.3 Parametric cyclic techno-economic model

The assumed formulation is 1 mol ChCl : 0.5 mol glutaric acid : 1.5 mol glycerol. With molar masses \(M_{\mathrm{ChCl}}=139.623\), \(M_{\mathrm{GA}}=132.115\), and \(M_{\mathrm{Gly}}=92.094\) g mol\(^{-1}\), the formula-unit mass is

\[
m_{\mathrm{unit}}=M_{\mathrm{ChCl}}+0.5M_{\mathrm{GA}}+1.5M_{\mathrm{Gly}}=343.8215\ \mathrm{g}.
\]

Illustrative component-price inputs are 2.00, 10.00, and 1.20 USD kg\(^{-1}\) for ChCl, glutaric acid, and glycerol, respectively. They are user-selected scenario assumptions; no dated supplier quotations are supplied. The resulting fresh-solvent cost is

\[
c_{\mathrm{DES}}=\frac{\sum_i m_i p_i}{m_{\mathrm{unit}}}=3.2156\ \mathrm{USD\ kg^{-1}\ DES}.
\]

Assuming one mole Cu per mole HBD solely for a bookkeeping upper-bound calculation gives

\[
L_{\mathrm{stoich}}=\frac{0.5M_{\mathrm{Cu}}}{m_{\mathrm{unit}}}
=0.092411\ \mathrm{kg\ Cu\ kg^{-1}\ DES}
=92.411\ \mathrm{g\ Cu\ kg^{-1}\ DES}.
\]

This is not an experimentally demonstrated capacity and does not establish that the HBD is the Cu-binding species. Let \(L_{\mathrm{eff}}\) be the assumed Cu recovered per kg DES per cycle, \(\alpha\in[0,1)\) the fractional make-up loss per reuse cycle, and \(c_{\mathrm{op}}\) the assumed variable operating cost in USD kg\(^{-1}\) Cu. The first-cycle solvent cost per kg Cu is

\[
C_1=\frac{c_{\mathrm{DES}}}{L_{\mathrm{eff}}},
\]

where \(L_{\mathrm{eff}}\) is expressed in kg Cu per kg DES. If each subsequent cycle requires make-up equal to fraction \(\alpha\) of the initial DES inventory, the cumulative make-up cost after \(N\) cycles is \(c_{\mathrm{DES}}[1+(N-1)\alpha]\), and total Cu recovered is \(NL_{\mathrm{eff}}\). Thus,

\[
C_{\mathrm{eff}}(N)=C_1\left(\alpha+\frac{1-\alpha}{N}\right)+c_{\mathrm{op}}.
\]

The asymptotic cost floor is

\[
C_\infty=\alpha C_1+c_{\mathrm{op}}.
\]

For an illustrative copper benchmark \(P_{\mathrm{Cu}}\), the strict loss ceiling is

\[
\alpha_{\max}=\frac{P_{\mathrm{Cu}}-c_{\mathrm{op}}}{C_1}.
\]

When \(C_\infty<P_{\mathrm{Cu}}\), the smallest integer cycle count for which the modelled cost is at or below the benchmark is

\[
N^*=\left\lceil\frac{(1-\alpha)C_1}
{P_{\mathrm{Cu}}-c_{\mathrm{op}}-\alpha C_1}\right\rceil.
\]

If \(C_\infty\ge P_{\mathrm{Cu}}\), no finite cycle count reaches the benchmark. The code includes explicit input validation and this boundary condition.

The numerical scenarios use \(P_{\mathrm{Cu}}=9.00\) USD kg\(^{-1}\), loadings of 92.411, 45, and 25 g Cu kg\(^{-1}\) DES, loss fractions of 0%, 5%, and 8%, and OPEX of 0 or 1.50 USD kg\(^{-1}\) Cu. These values are **illustrative sensitivity inputs**, not current market quotations or measured operating values. In particular, the 5% and 8% loss values are not claimed to be universal esterification rates; published degradation work establishes a stability concern but does not justify treating one fixed loss fraction as universal [7].

### 2.4 Computational support code and GFN2-xTB protocol

The reproducible workflow contains the analytical model, reported-data audit, preliminary candidate-flag filter, RDKit conformer generation, and a batch GFN2-xTB execution stage. For the new ligand-only screen, RDKit ETKDGv3 was used to generate candidate geometries, followed by MMFF94s optimization where parameters were available and UFF otherwise. Three conformers were requested per explicit ligand-state SMILES; RDKit pruning and embedding outcomes resulted in one to three structures for each state. The workflow then ran GFN2-xTB 6.7.1 geometry optimizations with the formal molecular charge encoded by the SMILES state and UHF = 0. No ALPB or GBSA solvent model was used. The recorded energy spread for each state is the maximum minus minimum optimized electronic energy among the sampled conformers of that same ligand identity and formal charge state. No cross-ligand or cross-charge energy ranking is performed.

The microstate labels (neutral, monoanion, and dianion) describe the specific structures encoded in the supplied SMILES. They are not a prediction of the dominant species in the DES: the formulation's acidity, water content, temperature, and ion activities were not modelled. The calculations are geometry-optimization jobs, not a conformational free-energy calculation; no vibrational/thermal corrections or Boltzmann populations were computed. A single conformer in a state cannot establish conformational uniqueness, and the limited one-to-three conformers per state are not an exhaustive search.

The original draft's proposed end-to-end QM stage was not retained as a validated Cu-binding workflow. Its runner evaluated a complex and an isolated Cu(II) reference but passed zero for the free-ligand energy, did not calculate a balanced ligand-exchange cycle, and discarded the computed intermediate. Its output therefore could not support the reported binding energies. The new xTB stage fixes the narrower software-execution gap for isolated ligand geometries only; it does not fix the absent Cu-complex reference protocol. A Cu-containing study still requires chemically defensible coordination structures, chloride-containing reference species, justified protonation and spin states, balanced reactions, and a solvent/speciation treatment appropriate to the DES.

## 3. Results and discussion

### 3.1 Audit of the five reported quantum-chemical candidates

**Table 1.** Values transcribed from the earlier draft and arithmetic diagnostics recalculated in this work. They are not new xTB results.

| Candidate | Reported gas binding energy (kcal mol\(^{-1}\)) | Reported ALPB binding energy (kcal mol\(^{-1}\)) | Recalculated solvent shift (kcal mol\(^{-1}\)) | Reported free gap (eV) | Reported complex gap (eV) | Recalculated gap collapse (eV) |
|---|---:|---:|---:|---:|---:|---:|
| Glutaric acid | -198.69 | -175.26 | +23.43 | 7.40 | 1.45 | 5.95 |
| Glycerol | -158.23 | -173.45 | **-15.22** | 8.22 | 1.73 | 6.49 |
| Iminodiacetic acid | -200.33 | -170.40 | +29.93 | 6.26 | 0.94 | 5.32 |
| Mandelic acid | -220.56 | -166.11 | +54.45 | 6.24 | 1.04 | 5.20 |
| Citric acid | -209.63 | -159.41 | +50.22 | 7.06 | 1.25 | 5.81 |

The glycerol solvent shift is negative, whereas those of the four acids are positive. This discrepancy should trigger a geometry-resolved check. It does **not**, by itself, prove that conformational switching occurred: that diagnosis requires access to the gas and ALPB geometries and consistent single-point calculations on matched structures. Without those structures and energies, the cause remains unresolved.

The reported gap-collapse values have the same rank ordering as the free-ligand gaps across these five rows (\(\rho=1.00\)); the rank correlation with the absolute ALPB energy is 0.60. The gap-collapse descriptor therefore adds no independent ranking information within this particular selected table beyond the free-gap ordering. This observation is a warning against using the descriptor as an independent measure of Cu–ligand bond strength. It is not a general theorem about frontier-orbital gaps, nor does it establish a causal relation.

The earlier table's O-only cutoff also cannot establish true denticity. Nitrogen-containing ligands may coordinate through N as well as O, and O/N proximity should be reviewed against the ligand's protonation state, orbital/electronic structure, and optimized geometry. The revised code makes this limitation explicit and reports heteroatom contacts rather than claiming to infer denticity from a distance cutoff.

### 3.2 Exploratory GFN2-xTB conformer screen of isolated ligand microstates

The automated GitHub Actions workflow ran GFN2-xTB 6.7.1 optimizations for 40 ligand-state entries drawn from 16 screen-retained ligand identities. The explicit structures covered the neutral, monoanionic, and/or dianionic SMILES states available for each candidate; neutral glycerol and urea were represented only in their neutral forms. Three conformers were requested per state, but ETKDGv3 embedding and RMS pruning produced a variable sample: 17 state entries had three conformers, 11 had two, and 12 had one. This yielded 85 xTB geometry optimizations. The manifest records 85 successful jobs, zero failed jobs, zero timed-out jobs, and zero state-generation failures; each job was marked as a completed optimization. The full metadata, input coordinates, xTB stdout/stderr, optimized coordinates, and ancillary xTB files are preserved under `ternary_des_paper_v1/results/xtb_jobs/`.

All calculations used isolated gas-phase molecules with no ALPB/GBSA solvent. The energies are therefore not solution-phase ligand energies and do not describe the ChCl–glutaric-acid–glycerol liquid. The only reported comparison is the conformer-energy span within a fixed ligand identity and fixed formal charge state. Table 2 lists the five largest observed spans. The largest sampled span was 18.13 kcal mol⁻¹ for malic-acid monoanion, followed by 8.40 kcal mol⁻¹ for citric-acid monoanion. Among the 28 state entries with at least two conformers, the median span was 1.14 kcal mol⁻¹. The 12 single-conformer entries have a formally zero span in the summary file only because no within-state comparison is possible for a singleton; they do not show that those molecules have no accessible alternative conformations.

**Table 2.** Five largest sampled within-state GFN2-xTB conformer-energy spans. Each span is calculated only among conformers of the same ligand and same formal charge state; it must not be used to compare different ligands or protonation states.

| Ligand microstate | Conformers optimized | Sampled energy span (kcal mol⁻¹) |
|---|---:|---:|
| Malic acid, monoanion | 3 | 18.13 |
| Citric acid, monoanion | 3 | 8.40 |
| Tartaric acid, dianion | 3 | 6.33 |
| Malic acid, dianion | 3 | 6.17 |
| Glutaric acid, monoanion | 3 | 5.11 |

These results show that the sampled starting geometries can relax to minima with appreciably different electronic energies for some fixed microstates. They do not show which protonation state is populated in the DES, which ligand binds Cu(II), or whether the conformers are thermally populated in solution. The high spans, particularly for malic-acid monoanion, are a reason to increase conformer sampling and inspect the corresponding optimized structures before using any single optimized geometry in a metal-complex calculation. The new screen is thus a reproducible geometry-screening result, not evidence of Cu extraction or a candidate-ligand ranking.

### 3.3 Metal speciation in ChCl-containing solvents

The largest interpretive problem is the use of an isolated Cu(II) ion as the sole binding reference for a ChCl-containing solvent. Bare-ion association energies are strongly affected by electrostatics and do not directly represent the free energy of ligand exchange in a medium containing water, chloride, and competing solvent components. In 2026, Bedrodian, Karimi, and Esmailzadeh reported experimental and molecular-dynamics evidence for stable \([\mathrm{CuCl}_4]^{2-}\) formation in a ChCl–malonic-acid DES, with chloride making the dominant first-shell contribution and malonic acid interacting only weakly with Cu(II) [11]. This is a different HBD and formulation, so it does not determine speciation in ChCl–glutaric-acid–glycerol. It does establish that chloride competition is a material hypothesis that cannot be omitted.

Accordingly, the earlier ranking of glutaric acid as the “best Cu chelator” is not retained. At most, the reported table makes it a candidate for further investigation in a formulation where acidity, hydrogen-bond-network structure, viscosity, and metal speciation may all matter. Establishing a metal-binding role would require balanced exchange calculations and/or experiments that compare chloride-containing Cu species with the relevant HBD-containing complexes under the same medium and protonation conditions.

### 3.4 Loss-adjusted solvent-reuse scenarios

**Table 3.** Analytical results from the closed-form model. All component prices, copper benchmark, loading levels, losses, and OPEX values are illustrative inputs rather than measured or quoted process data.

| Scenario | Loading (g Cu kg\(^{-1}\) DES) | Loss per cycle | OPEX (USD kg\(^{-1}\) Cu) | \(C_1\) (USD kg\(^{-1}\) Cu) | Strict loss ceiling (%) | \(C_{\mathrm{eff}}(4)\) | \(C_{\mathrm{eff}}(20)\) | \(C_\infty\) | Break-even cycles \(N^*\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A: idealized stoichiometric lower bound | 92.411 | 0% | 0.00 | 34.80 | 25.86 | 8.70 | 1.74 | 0.00 | 4 |
| B: stoichiometric loading | 92.411 | 5% | 1.50 | 34.80 | 21.55 | 11.50 | 4.89 | 3.24 | 6 |
| C: moderate loading | 45.000 | 5% | 1.50 | 71.46 | 10.50 | 22.04 | 8.47 | 5.07 | 18 |
| D: low loading | 25.000 | 5% | 1.50 | 128.62 | 5.83 | 38.48 | 14.04 | 7.93 | 115 |
| E: low loading, higher loss | 25.000 | 8% | 1.50 | 128.62 | 5.83 | 41.37 | 17.71 | 11.79 | No finite solution |

The idealized four-cycle result follows only when the assumed capacity is fully realized and solvent loss and operating cost are both zero. Under the model's selected 25 g kg\(^{-1}\) loading, 5% loss, and 1.50 USD kg\(^{-1}\) OPEX assumptions, the cost approaches 7.93 USD kg\(^{-1}\) Cu and reaches the 9.00 USD kg\(^{-1}\) benchmark at 115 cycles. Raising the assumed loss to 8% lifts the asymptotic cost to 11.79 USD kg\(^{-1}\), above the benchmark, so no number of cycles can meet it. These calculations identify which assumed variables dominate the result; they do not show that the system achieves these loadings, losses, or operating costs.

The model is intentionally simple. It omits solvent inventory financing, discounting, fixed capital, labour, water management, impurity removal, separation and purification losses, corrosion, waste treatment, process heat integration, and changes in solvent composition other than the single make-up fraction. It should therefore be read as a solvent-cost sensitivity model, not a complete techno-economic assessment.

## 4. Limitations and requirements for a stronger study

1. **The earlier Cu-binding table remains unverified.** Its original geometries, input decks, xTB logs, and calculation settings were not supplied. The new calculations do not reproduce those Cu-binding energies.
2. **The new xTB screen is ligand-only and gas-phase.** It contains no Cu complexes, chloride, ChCl/glycerol environment, ALPB/GBSA solvent, balanced ligand-exchange reaction, or extraction free energy.
3. **Conformer sampling is limited.** Each state produced only one to three xTB-optimized conformers. The observed spans are sample ranges, not converged conformational free-energy distributions; the higher spans warrant additional sampling and geometry inspection.
4. **The explicit charge states are model inputs, not predicted DES speciation.** Protonation equilibria, water activity, acidity, chloride concentration, counterions, and Cu coordination structures must be represented before interpreting metal-binding behaviour.
5. **Semiempirical results need validation.** GFN2-xTB is used here for exploratory isolated-ligand geometry optimization. Any future transition-metal coordination energies should be benchmarked against appropriate higher-level methods and/or experimentally constrained structures. Method selection alone does not validate a result.
6. **The preliminary exclusion flags are not a formal safety assessment.** The 20-candidate list's tags must be independently checked against current safety data, exposure pathways, and the hazards of the complete formulation. “Retained for screening” does not mean “safe” or “green.”
7. **Economic inputs are assumptions.** No dated supplier quotations, copper price series, measured loading, solvent loss, or operating-cost dataset accompanies the current model.
8. **No experimental process validation exists in this work.** Solvent composition stability, viscosity, phase behaviour, metal selectivity, copper recovery, and reuse performance remain unmeasured for the proposed ternary formulation.

## 5. Conclusions

This revision does not substantiate a claim that glutaric acid is the dominant Cu(II) chelator in a ChCl–glutaric-acid–glycerol DES, and it does not demonstrate industrial or laboratory process viability. The original isolated-ion binding-energy ranking is not an adequate proxy for ligand exchange in a chloride-containing solvent. The new GFN2-xTB jobs establish that the isolated-ligand geometry-optimization workflow can be run and that 85 recorded optimizations completed successfully across 40 explicit ligand-state entries. Their gas-phase, within-state conformer spans are useful for identifying geometries that merit more sampling, but they do not rank Cu-binding ability or predict DES speciation. The 2026 ChCl–malonic-acid study provides a concrete reason to include chloride-driven Cu speciation in future work, while remaining a different formulation whose quantitative results should not be transferred directly.

The revised software and workflow make the reported-data audit, ligand-only conformer screen, and cyclic cost assumptions reproducible. Under the specified illustrative economic inputs, the break-even cycle requirement increases from 4 cycles in the idealized lower bound to 6, 18, and 115 cycles in selected scenarios, while the higher-loss low-loading case never reaches the chosen benchmark. The practical next step is to expand conformer sampling, inspect high-span structures, and then construct balanced chloride-versus-HBD Cu-speciation reactions with justified protonation/spin states, solvent treatment, and independent validation. Until those calculations or corresponding experiments are complete, the work should remain framed as an audit plus exploratory ligand geometry screen and parametric economics study.

## Data and code availability

The source package and tests are preserved in the source archive and reconstructed under `ternary_des_paper_v1/` by `restore_and_patch.sh`; the workflow configuration is stored under `.github/workflows/`. `ternary_des_paper_v1/data/reported_top5.csv` records the five-candidate values transcribed from the earlier draft. `ternary_des_paper_v1/results/xtb_ligand_conformers.csv` contains the 85 individual GFN2-xTB job records; `ternary_des_paper_v1/results/xtb_ligand_state_summary.csv` contains the 40 ligand-state summaries; `ternary_des_paper_v1/results/xtb_run_manifest.json` records the method and scope; and `ternary_des_paper_v1/results/xtb_jobs/` preserves input structures, optimized geometries, metadata, and raw xTB logs. The automated runs are recorded as GitHub Actions runs `48566641030` and `48572530651` (10 December 2026); the latter produced the current committed result set. No Cu-complex quantum-chemical dataset or Cu-binding energy is included. All new xTB geometries are isolated ligand structures and must not be represented as metal-complex results.

## References

1. Baldé, C. P.; Kuehr, R.; Yamamoto, T.; McDonald, R.; D'Angelo, E.; et al. *The Global E-waste Monitor 2024*. UNITAR and ITU, 2024. Bangladesh country statistics for 2022: 367 kt generated and 0 kt documented as formally collected. https://globalewaste.org/statistics/country/bangladesh/2022/.
2. Mowla, M.; Rahman, E.; Islam, N.; Aich, N. Assessment of Heavy Metal Contamination and Health Risk from Indoor Dust and Air of Informal E-waste Recycling Shops in Dhaka, Bangladesh. *J. Hazard. Mater. Adv.* **2021**, *4*, 100025. https://doi.org/10.1016/j.hazadv.2021.100025.
3. Smith, E. L.; Abbott, A. P.; Ryder, K. S. Deep Eutectic Solvents (DESs) and Their Applications. *Chem. Rev.* **2014**, *114*(21), 11060–11082. https://doi.org/10.1021/cr300162p.
4. Yuan, Z.; Liu, H.; Yong, W. F.; She, Q.; Esteban, J. Status and Advances of Deep Eutectic Solvents for Metal Separation and Recovery. *Green Chem.* **2022**, *24*, 1895–1929. https://doi.org/10.1039/D1GC03851F.
5. Abbott, A. P.; Capper, G.; Davies, D. L.; McKenzie, K. J.; Obi, S. U. Solubility of Metal Oxides in Deep Eutectic Solvents Based on Choline Chloride. *J. Chem. Eng. Data* **2006**, *51*(4), 1280–1282. https://doi.org/10.1021/je060038c.
6. Florindo, C.; Oliveira, F. S.; Rebelo, L. P. N.; Fernandes, A. M.; Marrucho, I. M. Insights into the Synthesis and Properties of Deep Eutectic Solvents Based on Cholinium Chloride and Carboxylic Acids. *ACS Sustainable Chem. Eng.* **2014**, *2*(10), 2416–2425. https://doi.org/10.1021/sc500439w.
7. Rodriguez Rodriguez, N.; van den Bruinhorst, A.; Kollau, L. J. B. M.; Kroon, M. C.; Binnemans, K. Degradation of Deep-Eutectic Solvents Based on Choline Chloride and Carboxylic Acids. *ACS Sustainable Chem. Eng.* **2019**, *7*(13), 11521–11528. https://doi.org/10.1021/acssuschemeng.9b01378.
8. Grimme, S.; Bannwarth, C.; Shushkov, P. A Robust and Accurate Tight-Binding Quantum Chemical Method for Structures, Vibrational Frequencies, and Noncovalent Interactions of Large Molecular Systems Parametrized for All spd-Block Elements (Z = 1–86). *J. Chem. Theory Comput.* **2017**, *13*(5), 1989–2009. https://doi.org/10.1021/acs.jctc.7b00118. (GFN1-xTB.)
9. Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. *J. Chem. Theory Comput.* **2019**, *15*(3), 1652–1671. https://doi.org/10.1021/acs.jctc.8b01176.
10. Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S. Robust and Efficient Implicit Solvation Model for Fast Semiempirical Methods. *J. Chem. Theory Comput.* **2021**, *17*(7), 4250–4261. https://doi.org/10.1021/acs.jctc.1c00471.
11. Bedrodian, P.; Karimi, S.; Esmailzadeh, M. Copper Recovery from Printed Circuit Boards Using an Oxidant-Free Deep Eutectic Solvent: Experimental and Molecular Dynamics Approach. *Sci. Rep.* **2026**, *16*, 19984. https://doi.org/10.1038/s41598-026-42446-7.
12. RDKit: Open-Source Cheminformatics Software. https://www.rdkit.org/ (accessed 10 December 2026).