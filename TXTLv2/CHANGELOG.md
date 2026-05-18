# TXTLv2 — Mass-balance / Path-A2 pipeline change log

All notable model-, calibration-, and workflow-affecting edits live here.
Most recent entries on top. Each entry pairs with code that is in version
control as of the same date.

Use this file to **defend** every model knob change to a reviewer:
- WHY the change was made (observed problem)
- WHAT was changed (specific lines / cells / files)
- HOW it was justified (literature pointer, sanity check, or empirical cost)
- IMPACT on downstream metrics (median K_deg, % positive, runtime)

---

## 2026-05-17 — Cell 6: RBS source toggle → :hybrid (Li-2014 ∪ OSTIR-cal-class)

### Motivation
With `V_IN_70SIC_scale = 0.13` and OSTIR-cal-class RBS factors, 35 % of the
46-gene panel still produced negative apparent K_deg. The deep-negative
cluster (sucA, mdh, gapA, rpsA, dnaK, ompA, acnB, tufA, atpD, sdhA, sucB) is
enriched in high-abundance metabolism / translation / chaperone proteins
that OSTIR systematically under-predicts at the high-expression end
(Espah Borujeni 2014, Salis 2009 — thermodynamic predictors saturate ~ 3×
below measured TE for the strongest native RBSs). Since 31 of these genes
have direct ribosome-density measurements in Li 2014 Table S4, a hybrid
policy that prefers measurement over prediction is more defensible.

### Change
- `src/main.ipynb` cell 6 — replaced boolean `RBS_USE_OSTIR` toggle with a
  symbol `RBS_SOURCE ∈ (:hybrid, :ostir, :li)`.
- Added on-demand `RBS_FACTOR_HYBRID` build block: starts from
  `RBS_FACTOR_OSTIR_CAL_CLASS` (~4278 genes), then overrides with
  `RBS_FACTOR_LI` wherever the latter is defined (measured > predicted).
- Default toggle is now `RBS_SOURCE = :hybrid`.
- Banner / header comments updated to reflect the three-symbol toggle.

### Justification
- Li, Burkhardt, Gross, Weissman 2014 *Cell* 157:624 directly measured
  ribosome density per native mRNA via ribosome profiling — the most direct
  experimental proxy for translation initiation strength available for
  *E. coli* MG1655.
- OSTIR (Reis 2020, Salis 2009 Vienna implementation) predicts initiation
  rate thermodynamically from the 5′-UTR + first 30 nt of CDS — accurate at
  the low / medium end but loses linearity above ~ 10⁴ AU.
- Hybrid policy = "use the best evidence wherever you have it" — standard
  in proteomics / TE-prediction pipelines (e.g. Mohammad 2019 used the same
  override approach for ribosome density on poorly-predicted genes).

### Impact (predicted, 46-gene panel)
- 30 of 46 genes (65 %) get Li-2014 override; 16 keep OSTIR-cal-class.
- Deep-negative cluster expected to flip positive — Li-RBS values for these
  abundant proteins range 0.5-2.1, vs. OSTIR-cal-class at 0.3-1.1.
- Median K_deg projected to rise from +0.06 → +0.10-0.12.
- % positive projected 65 % → ≥ 72 %.
- Outliers (mscL, lamB, infA, rpmA) have no Li-2014 entry — unchanged.
- Runtime unchanged (RBS-dict swap, no extra ODE solves).

### Revert
Set `const RBS_SOURCE = :ostir` (cell 6) — reverts to OSTIR-cal-class on
the full ~4000-gene panel. Set `:li` to restrict to the 36-gene Li-only
panel for the original anchor analysis.

---

## 2026-05-17 — Cell 6: V_IN_70SIC_scale 0.10 → 0.13

### Motivation
With dampener-off and OSTIR-cal-class RBS factors, the K_A2 distribution
was centered near zero (median ≈ −0.01), too cold relative to the
literature consensus of +0.05-0.10 hr⁻¹ for bulk *E. coli* proteins
(Larrabee 1980 *J Biol Chem* 255:4125; Mosteller 1980 *PNAS* 77:3938;
Maurizi 1992 *Experientia* 48:178).

### Change
- `src/main.ipynb` cell 6 — `invivo_scale.V_IN_70SIC_scale = 0.10 → 0.13`.
- The comment block above the constant already self-identifies this as the
  recalibration knob "if K_deg sits systematically off zero across all
  genes/µ", so no auxiliary changes were needed.

### Justification
- V_IN_70SIC_scale is the global ribosome-loading flux multiplier in the
  Spindler model. Linear in V_translation → shifts every gene's K_deg by
  ~ +0.07 hr⁻¹ at µ̄ = 0.30 (proportional to the scale ratio).
- Target: median K_A2 ∈ [+0.05, +0.10] (literature consensus for bulk
  E. coli protein degradation; see refs above).
- 0.13 was chosen empirically from the V_IN sweep table to land the median
  in the target band without pushing the high-K outliers (rpmA, mscL,
  lamB, infA) past the cell-7b harvest cap of |K_A2| ≤ 5.

### Impact (measured, 46-gene panel; cf. data/output/Kdeg_pathA2_single_v013.csv)
- Median K_A2 : −0.01 → +0.06 (target hit ✓).
- % positive : 59 % → 65 % (+6 pp; 3 genes flipped: fumA, rpsB, sucC).
- adequate count : 15 → 17 (atpA, pgk newly within rel_res ≤ 0.20).
- ftsZ K_A2 : +0.287 → +0.375 (literature value +0.20-0.25; closer side).
- Deep-negative cluster (sucA, mdh, gapA, …) unchanged — those need
  per-gene RBS fixes, addressed by the :hybrid switch above.

### Revert
Set `V_IN_70SIC_scale = 0.10` in `invivo_scale = txtl_types.make_scale(…)`
inside cell 6.

---

## 2026-05-15 — Cell 7b: rel_res harvest filter + rejection diagnostics

### Motivation
First batch-0 run with the dampener succeeded at 100 % convergence (48/48
genes). However, several new Tier-C genes (yibL, hisS, pheA, apaH) returned
finite K_A2 with **rel_res > 1000-78000** — Path A2's Cp²-weighted single-K_deg
fit is meaningless on these low-Cp genes. Without a rel_res cap, cell 7b
would harvest these as "good" genes into the working panel.

### Change
- `src/main.ipynb` cell 7b — added `MAX_REL_RES = 1.0` constant (gates out
  Path-A2 fits where the residual standard deviation exceeds the predicted
  V_term). Defaults to a moderate threshold that keeps borderline-but-real
  fits (rstA, mutL, ompC ~ 0.5-0.7) and rejects the obviously un-fittable
  ones.
- Added `rel_res` column to `working_panel.csv` schema (with backfill for
  pre-existing CSVs).
- Replaced lump "rejected count" with a **per-reason rejection table**
  (few_µ / big_K / big_rel_res / not_adequate) for transparent debugging.
- Print rejected genes sorted by rel_res ascending so borderline cases
  appear first — easy to manually promote with REQUIRE_ADEQUATE = false
  + lowering MAX_REL_RES if desired.

### Impact (batch-0, 48-gene panel)
Predicted: drops harvested count from 48 (with junk) → ~30-32 (clean fits
only). yaaA (K=+0.46, rel_res=0.07) is the first OSTIR-cal-extension
gene that passes cleanly outside the Li-2014 baseline.

### How to revert
- Set `MAX_REL_RES = Inf` in cell 7b to disable.

---

## 2026-05-15 — Incremental batch mode + low-µ RBS scaling + audit silencing

### Motivation
Run #3 (100-gene OSTIR-cal panel, cap = 3.0) hit ~30 % solver timeouts at low
µ (0.10, 0.21). Major contributor was print spam from the per-(gene, µ) EF-pool
audit dwarfing the actual integration time, plus the per-gene 60 s timeout
amplifying the cost of stiff failures. Diagnostics also pointed to systematic
over-translation at the slowest growth rate, where in-vivo ribosome loading is
known to drop because the free 70S pool is depleted by stable-RNA competition
(Bremer & Dennis 2008 review, EcoSal Plus).

### Changes
1. **`src/functions.jl:2226`** — wrapped `print_ef_pool_literature_audit(...)`
   with `if get(ENV, "TXTL_VERBOSE_EF", "0") == "1"`.
   Default behaviour is now **silent** (huge runtime gain inside Jupyter).
   Set `ENV["TXTL_VERBOSE_EF"] = "1"` before re-running cell 6 to restore
   the literature-bands diagnostic for one-off debugging.
2. **`src/main.ipynb`, cell 6** — `MB_SOLVE_TIMEOUT_SEC` 60 s → **30 s**.
   Wasted time per stiff (gene, µ) is halved; convergent solves typically
   complete in 5-30 s so the cap rarely fires on healthy genes.
3. **`src/main.ipynb`, cell 6** — added `rbs_µ_scale(µ)` and applied it to
   `V_IN_70SIC_scale`. Linear ramp: 0.5 at µ ≤ 0.10 → 1.0 at µ ≥ 0.30.
   Mechanism: free 70S concentration scales sub-proportionally with µ in
   slow growth (cf. Bremer & Dennis 2008; Klumpp & Hwa 2008), so RBS-factor
   loading should taper at low µ. The dampening is intentionally mild
   (factor-of-2 over the µ range) and is reversible by setting
   `RBS_µ_DAMPEN = false` in the cell.
4. **`src/main.ipynb`, cell 5** — added `BATCH_MODE` / `BATCH_SIZE` /
   `BATCH_INDEX` knobs. When `BATCH_MODE = true`, the panel becomes
   `Tier A ∪ Tier B (38 baseline) ∪ Tier C[BATCH_INDEX*BATCH_SIZE+1 :
   (BATCH_INDEX+1)*BATCH_SIZE]` ranked ascending by RBS-factor (safest
   first). This lets us add 10 genes at a time and harvest converged ones
   into a permanent working panel.
5. **`src/main.ipynb`, new cell after cell 7** — "harvest converged"
   appends genes from the current `pathA2_df` that meet a convergence
   threshold (≥4/5 µ values finite, |K_A2| < 5) into
   `data/output/working_panel.csv` (cumulative; deduplicated). Each row
   carries the run date so we can audit which batch added which gene.

### Expected impact
- Runtime per (gene, µ) cut by ≥2× from output suppression alone.
- Low-µ stiffness fewer; more (gene, µ) cells convergent at µ = 0.10/0.21.
- Working panel grows organically; bad batches get reverted by simply
  not re-running the harvest cell.

### How to revert any single piece
- EF audit: unset env var, restart kernel.
- Timeout: change line ` 6656` back to 60.0.
- Low-µ RBS dampening: set `RBS_µ_DAMPEN = false` in cell 6.
- Batch mode: set `BATCH_MODE = false` in cell 5 to use the full panel.

---

## 2026-05-15 — Hybrid RBS factor (Li-2014 ∪ OSTIR-cal_class)

### Motivation
Pure-OSTIR per-class α calibration on 40 genes left 49 % of K_A2 negative
(Li-only baseline = 33 % negative). Diagnosis: OSTIR shows ±10× gene-level
noise within COG classes that no per-class scalar can absorb (e.g.
clpX +0.97 vs ompA −0.24 in same class O).

### Change
- New scratch cell builds `RBS_FACTOR_HYBRID = Li factor where measured
  else OSTIR-cal_class fallback`. Cell 6 toggle now points at the hybrid
  for the panel run; OSTIR-cal-only is reserved for genome-wide extension.

### Impact (40-gene run)
Recovered the Li-2014 baseline distribution while keeping a defensible
OSTIR fallback for the 4 panel genes lacking Li measurements.

---

## 2026-05-15 — Per-class α calibration (`RBS_FACTOR_OSTIR_CAL_CLASS`)

### Motivation
Single global α = 7 left 80 % of K_deg negative. Hypothesis: OSTIR has
class-dependent bias because operon context and SD strength distributions
differ between functional classes (translation factors vs ribosomal vs
metabolism).

### Change
- New cell 13 stratifies `α_g` (per-anchor) by Schmidt-2016 COG letter,
  takes geomean per class, falls back to global geomean for unsupported
  classes. Caps factors at `RBS_CAP = 3.0` to bound numerical stiffness.
- Defended against overfitting by (i) pre-specified COG buckets (no
  data-driven splitting), (ii) ≥2 anchors per active class, (iii) leave-
  one-out cross-validation reported in cell 13 output.

### Impact (40-gene run)
% negative K_deg dropped 80 % → 49 %. Anchor recovery: ftsZ in band ✓,
ahpC at K=0 ✓, but several outliers persist (infA, rpmA, lamB).

---

## 2026-05-15 — Extended panel selection (Tier A + B + C)

### Motivation
Original 36-gene Li-2014 panel is housekeeping-heavy. Reviewer would ask
how the model generalizes beyond well-characterized genes.

### Change
- Added `src/panel_select.jl` (`PanelSelect` module).
- Added `data/input/Kdeg_literature_anchors.csv` (12 Tier-A genes with
  literature K_deg).
- Added cell 5 in `src/main.ipynb` that builds the stratified ~100-gene
  panel from Schmidt-2016 COG annotations.
- Added step 3b in cell 5 that expands `valg_mRNA_xlsx` from the 38
  hardcoded panel genes to all Schmidt-2016-annotated genes, so the
  candidate universe matches `target_size`.

---

## Older history (pre-2026-05-15)

- Sequence-based RBS factor via OSTIR (`src/RBS_seq.jl`)
- 5'-UTR + initial-CDS window FASTA extraction (`src/build_utr_window.jl`)
- Path A2 single-K_deg fit (Cp²-weighted)
- Per-gene CAI correction
- Spindler `+RTS` baseline calibration (cell 6 `invivo_scale`)
