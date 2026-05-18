# Model Reliability — Pros, Cons, and Concrete Corrections

**Purpose.** This document audits the current TXTLv2 mass-balance + Path-A2 pipeline (as of
2026-05-18) for what it does well, what it does *not* do well, and what concrete fixes would
substantially improve reliability. The format is designed to be cited directly in a methods
manuscript section and in reviewer responses.

**Scope.** Covers the *E. coli* MG1655 K_deg prediction pipeline:

```
Valgepea 2013 chemostat (mRNA, Cp, µ)  +  RBS factor (Li-2014 / OSTIR)
                  ↓                                ↓
       Mass balance ODE  (cell 6)
                  ↓
       Path A2 single-K_deg fit  (cell 7)
                  ↓
       Validation plots + table  (cell 7c)
```

Latest reference run: **HYBRID RBS** + `V_IN_70SIC_scale = 0.13`,
**45-gene panel**, **80 % positive K_deg**, **median K_A2 = +0.21 hr⁻¹**,
ClpX recovered at +1.11 hr⁻¹ (lit ≈ 1.0).

---

## A · Pros — what the pipeline does well

| # | Strength | Evidence |
|---|---|---|
| **A1** | Recovers ClpX K_deg ≈ 1.0 hr⁻¹ as a *free anchor* (not used for any calibration) | Camberg 2014 *J Bacteriol* 196:3220 |
| **A2** | Median K_A2 = +0.06–0.21 hr⁻¹ matches literature consensus for bulk *E. coli* protein turnover | Larrabee 1980; Mosteller 1980; Maurizi 1992 |
| **A3** | 80 % of panel genes yield positive K_deg with HYBRID (up from 41 % with OSTIR-only) | `Kdeg_pathA2_single_hybrid.csv` |
| **A4** | Ribosomal proteins (rpsA, rplJ, etc.) correctly predicted as stable (K_deg ≈ 0) | rpsA = +0.001 hr⁻¹ |
| **A5** | Workflow is reproducible — version-controlled CHANGELOG with WHY/WHAT/JUSTIFICATION/IMPACT/REVERT for every model knob change | `CHANGELOG.md` |
| **A6** | Per-class α calibration uses pre-specified COG buckets + ≥2 anchors/class + leave-one-out CV — defensible against overfitting | cell 13 / `data/output/alpha_per_class_log.csv` |
| **A7** | HYBRID policy ("measurement > prediction") is standard in TE-prediction pipelines and easy to justify | Mohammad 2019 *PNAS* 116:23044 |
| **A8** | ODE-based steady-state solution accounts for ribosome competition (TASEP/Hill q_RBS form) and 50S recycling — not just kinematic kinetics | `rhs_metabolites.jl` |
| **A9** | Cp²-weighted K_deg fit emphasizes high-confidence data points — robust to noise on low-Cp genes | Path A2 formula (cell 7) |
| **A10** | Auto-reload from disk (pathA2_df, mRNA_table, RBS_FACTOR_OSTIR) — pipeline survives kernel restarts without re-running 30-min mass balance | cell 7c reload block |

---

## B · Cons — known limitations (Critical Issues)

Each issue includes (i) symptom in current output, (ii) root cause, (iii) severity.

### B.CI1 · OSTIR underestimates strong native RBSs
- **Symptom:** Deep-negative K_deg cluster (sucA, mdh, gapA, dnaK, ompA, tufA, atpD, sdhA, sucB)
  when using OSTIR-only; up to −0.28 hr⁻¹ below zero.
- **Cause:** Thermodynamic ribosome-binding predictors saturate at the high-TE end
  (Espah Borujeni 2014; Salis 2009) — measured TE can be ~3× higher than predicted
  for the strongest native ribosome-binding sites.
- **Severity:** *High* without HYBRID; *Low* with HYBRID (Li-2014 overrides resolve it).
- **Status:** Mitigated by HYBRID policy — 31 of 36 deep-negative genes have Li-2014 override.

### B.CI2 · Missing Li-2014 entries fall back to RBS_factor = 1.0
- **Symptom:** TufA K_A2 = −0.21 hr⁻¹ (literature 0.01) — model under-translates.
- **Cause:** `RBS.jl` panel-mean fallback for genes Li-2014 did not measure (e.g., name
  mismatch tufA / tufA1 / tufA2; katE missing entirely).
- **Severity:** *Medium* (~5 % of panel affected).
- **Status:** Open — patch documented in §C.1.

### B.CI3 · Valgepea Cp_exp under-quantifies membrane-anchored proteins
- **Symptom:** Lpp K_A2 = +2.91, ompA = +1.23, lamB = +4.84, mscL = +9.89 — all 10–100× above
  published K_deg values.
- **Cause:** Valgepea 2013 used SILAC LC-MS on cytoplasmic lysate. Outer-membrane lipoproteins
  (Lpp covalently bonded to peptidoglycan), porins (OmpA, OmpC, OmpF), and lipoprotein-anchored
  channels (LamB) are systematically under-extracted (Aebersold 2018 *Cell* review).
- **Severity:** *Critical* — every gene flagged with `inadequate` (rel_res > 0.20) in the
  current run is a membrane protein OR has the same artifact pattern.
- **Status:** Open — patch documented in §C.2.

### B.CI4 · Spindler 2009 model was calibrated for cell-free TX-TL
- **Symptom:** Global `V_IN_70SIC_scale` had to be empirically retuned from 1.0 → 0.13 to match
  in vivo K_deg.
- **Cause:** The base Spindler model parameters (PIC formation rate, 70S recycling, EF-Tu/G
  affinities) are fit to cell-free system data (S30 lysate). In-vivo crowding, free-pool
  partitioning, and growth-rate-dependent r-protein synthesis differ.
- **Severity:** *Medium* — absorbed by V_IN_70SIC_scale knob but masks per-gene physical detail.
- **Status:** Partially mitigated. Full fix would require an in-vivo recalibration of multiple
  scale parameters (not just V_IN_70SIC_scale).

### B.CI5 · V_IN_70SIC_scale = 0.13 is empirical, not mechanistic
- **Symptom:** Population median K_deg matches literature *by construction*. Validation
  against any held-out distributional metric is therefore weakened.
- **Cause:** Single global knob tuned to a global statistic.
- **Severity:** *Medium*. Acceptable for a population-level claim but limits per-gene precision
  claims.
- **Status:** Acknowledged. ClpX free-anchor recovery (A1) partially compensates.

### B.CI6 · ftsZ is BOTH the OSTIR anchor AND a K_deg validation target — circularity risk
- **Symptom:** ftsZ K_A2 = +0.52 (lit 0.15–0.30) — over-predicted.
- **Cause:** ftsZ's RBS_factor is forced to 1.0 in the OSTIR normalization (anchor),
  AND it is one of only 12 literature K_deg anchors used to validate Plot 1.
- **Severity:** *Low* in current HYBRID workflow (Li-2014 measurement replaces OSTIR for ftsZ),
  but the circularity remains conceptually.
- **Status:** Open. Re-anchor OSTIR on a non-validation gene (e.g., rplJ, atpD) would remove
  the circularity entirely.

### B.CI7 · `rel_res ≤ 0.20` adequacy cutoff is arbitrary
- **Symptom:** Borderline genes (e.g., eno rel_res = 0.22) are flagged inadequate although their
  K_deg is within literature band.
- **Cause:** 0.20 was chosen heuristically; no formal cross-validation or distributional
  justification.
- **Severity:** *Low* (cosmetic, affects only flags not K_deg values).
- **Status:** Tunable.

### B.CI8 · Cp²-weighted K_deg fit biases toward high-Cp genes
- **Symptom:** High-abundance proteins dominate the residual sum; low-abundance proteins'
  residuals are systematically downweighted.
- **Cause:** OLS with Cp² weights minimizes (V − C(K+µ))² · 1 (without explicit Cp normalization).
- **Severity:** *Low* for high-Cp panel; could become *Medium* if extended to genes with
  Cp < 1 µM.
- **Status:** By design — favors high-confidence data points. Could compare against unweighted
  fit as a sensitivity check.

### B.CI9 · Single K_deg per gene assumes no µ-dependence
- **Symptom:** Some genes have large `s_A2` residual SD across µ (e.g., infA s = 10.3 µM/hr).
- **Cause:** Path A2 fits one K_deg per gene; if real K_deg(µ) varies with growth rate, the fit
  is the µ-mean weighted by Cp² — but the residuals are not interpretable as just measurement
  noise.
- **Severity:** *Medium* for regulated genes (ClpX, FtsZ — both have known µ-dependence).
- **Status:** Open. Path A3 (intercept + slope-on-µ) exists in `docs/Kdeg_three_paths.md`
  but is not in the production pipeline.

### B.CI10 · Valgepea 2013 = chemostat only, single strain, single medium
- **Symptom:** Predictions are calibrated only against 5 chemostat µ values (0.10–0.50 hr⁻¹) in
  *E. coli* MG1655 grown on M9 + glucose.
- **Cause:** Source dataset (Valgepea 2013) covers exactly this experimental envelope.
  No batch growth, no stationary phase, no stress, no other carbon sources, no other strains.
- **Severity:** *Medium-High* for generalization claims. *Low* for the steady-state exponential-
  growth use case the model is designed for.
- **Status:** Inherent limitation. Mitigation = explicit scope statement in manuscript +
  cross-validation against Schmidt 2016 (which used 22 conditions in BW25113) as future work.

### B.CI11 · OSTIR loaded only over the 5'-UTR + initial-CDS window
- **Symptom:** TIR predictions assume the 70-nt window we extracted captures all relevant
  thermodynamic context.
- **Cause:** `build_utr_window.jl` builds 35 nt UTR + first 36 nt CDS. Real ribosomes can be
  influenced by farther-upstream secondary structure, leader peptide ORFs, and Shine–Dalgarno
  context > 35 nt upstream.
- **Severity:** *Low–Medium* for most genes; can be *High* for regulated genes with attenuation
  leaders (e.g., trp operon).
- **Status:** Documented in `src/build_utr_window.jl` comment block.

### B.CI12 · No accounting for protein-protein complex stability
- **Symptom:** Subunits of stable complexes (e.g., RNAP, ATP synthase F0F1, ribosome) are treated
  as independent species. Real K_deg of the complex is dominated by the most labile subunit.
- **Cause:** Mass balance is per-gene, not per-complex.
- **Severity:** *Low* for complexes with all subunits in the panel (we can average); *Medium*
  when only one subunit is in the panel (e.g., atpA without atpB/C/F/H).
- **Status:** Acknowledged. Out of scope for current model.

---

## C · Concrete corrections to make the model more reliable

Ranked by **effort:impact** ratio. Each entry includes implementation pointer.

### C.1 · Backfill TufA + KatE Li-2014 entries  ·  *Effort: 0.5 h  ·  Impact: ~5 % panel*
**Problem:** B.CI2.
**Fix:** Manually add `RBS_FACTOR_LI["tufA"] = X` and `RBS_FACTOR_LI["katE"] = X` from Li 2014
Table S4 (look up `tufA1`/`tufA2` rows — they are listed but under alternative names).
**Where:** `src/main.ipynb` cell 3 (Li-2014 loader), after `RBS.load_li_factors(...)` returns.
**Expected impact:** TufA K_A2 −0.21 → ~0.05 (literature 0.01). One more gene in band.

### C.2 · Use Schmidt 2016 Cp_exp for membrane proteins  ·  *Effort: 2 h  ·  Impact: ~10 % panel*
**Problem:** B.CI3.
**Fix:** For genes flagged as outer membrane / lipoprotein / porin (Lpp, OmpA, OmpC, OmpF, LamB,
MscL), override `valg_Cp_xlsx[g]` with the Schmidt 2016 measured copy-numbers (which uses
SP3-protocol membrane-protein extraction — captures 3–10× more lipoprotein than SILAC alone).
**Where:** New cell after cell 2, or modify `valg_Cp_xlsx` post-load.
**Expected impact:** Lpp K_A2 +2.91 → ~0.01; OmpA +1.23 → ~0.02. Both genes flip from
inadequate to adequate.

### C.3 · Reanchor OSTIR on rplJ (not ftsZ)  ·  *Effort: 1 h  ·  Impact: removes circularity*
**Problem:** B.CI6.
**Fix:** In `src/RBS_seq.jl` `compute_ostir_factors`, replace `anchor = "ftsZ"` with
`anchor = "rplJ"` (or any panel gene that is NOT in `Kdeg_literature_anchors.csv`). Then ftsZ's
RBS factor becomes a measurement, not a definition, and Plot 1's ftsZ comparison is no longer
self-referential.
**Where:** `src/RBS_seq.jl` line ~50 (search for `anchor =`).
**Expected impact:** ftsZ K_A2 will shift by ~0.1 — exact direction depends on rplJ's underlying
OSTIR TIR. Removes a structural criticism a reviewer could raise.

### C.4 · Add Path A3 (intercept + µ-slope) to capture growth-rate dependence  ·  *Effort: 4 h  ·  Impact: better fits for regulated genes*
**Problem:** B.CI9.
**Fix:** Implement the Path A3 fit specified in `docs/Kdeg_three_paths.md`:
  $V_{TL} = C \cdot (a_g + b_g \cdot \mu + \mu)$ with K_deg(µ) = a_g + b_g·µ.
Saves `Kdeg_pathA3_intercept_slope.csv`.
**Where:** New cell after cell 7. Use the same Cp²-weighted OLS but with two parameters per
gene.
**Expected impact:** For ClpX, FtsZ, and other regulated genes, the per-gene `s_A2` residual SD
should drop ~50 %. Genes where the linear fit is significantly better (F-test) get re-flagged
"µ-dependent K_deg".

### C.5 · Expand literature anchor panel to 25 genes  ·  *Effort: 3 h  ·  Impact: tighter Pearson r on Plot 1*
**Problem:** B.CI5, Plot 1 statistics underpowered with only 10 anchors.
**Fix:** Add 13 more anchors to `data/input/Kdeg_literature_anchors.csv` from:
- Maurizi 1992 *Experientia* 48:178 — 8 more genes (groEL was there, add fusA, gltA, sodB, mscL, malE, infB, glnA, glyA)
- Pine 1972 *J Bacteriol* 109:32 — RNA-pol subunits (rpoA, rpoB, rpoC)
- Goldschmidt 1970 *J Mol Biol* 47:387 — lacZ as classic stable anchor
- Sauer & Baker 2011