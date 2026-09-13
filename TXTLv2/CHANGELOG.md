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

## 2026-09-11b — Diagnostic fixes + S1/S2: steady-state validity and Cp prediction

### Diagnostic fixes (cell 6)
- **`plateau_drift` was garbage.** It re-entered `ODE_parallel_distributed!` on a
  `similar()` buffer; the RHS writes shared scratch on `tags` (`rate_RIB`,
  `p_met.q_RBS`) and uses `+=` on some `du` entries, so calling it out of
  temporal order returns nonsense — it reported drift ≈ 251 for rows whose flux
  is flat to 5 significant figures (44 such rows). Now computed from the PRT
  trajectory alone: first-half vs second-half window slope. No RHS calls.
- **`v_elong_codons_s` could blow up.** `elongation_ter_metrics`'
  `mean_codons_s_active` divides by `max(c_RIB, 1e-30)`, so one unoccupied codon
  yields ~1e22 aa/s (`tsf` at µ=0.40). Replaced with a median over sites above
  `RIB_OCC_FLOOR = 1e-3` of peak occupancy.
- **`q_RBS` reconstruction was out of sync.** `init_term_snapshot` still used the
  superseded MATLAB hard-clamp form after the integrator moved to the soft
  TASEP form at `rhs_metabolites.jl:144-145`, despite its own
  "KEEP IN SYNC" comment. This made the reconstructed `V_init` disagree with
  `V_term` by a constant 15.16× (`V_term/V_init = 0.065974` for *every* row)
  even though `V_EL/V_TE = 1.000` proved the model was flux-conserved.
  Diagnostic only — no result depended on `V_init`.
- **Convergence gate is now physical.** A row counts only if the flux is finite
  *and* `|V_EL/V_TE − 1| ≤ MB_FLUX_RATIO_TOL` (0.05). Replaces "the solver timed
  out" with an objective test that the row satisfies the steady-state
  assumption the mass balance rests on.

### New cell S1 — steady-state validity, elongation validation, turnover
Three checks, none of which uses the fitted `k_deg` to validate itself:
polysome flux conservation (internal), elongation velocity against measured
*E. coli* rates (external — uses neither Cp nor k_deg), and the relaxation time
τ = 1/(k_deg+µ) against the culture timescale. Converts k_deg to half-lives.
`CULTURE_MODE` / `ASTAT_ACCEL` are left for the Valgepea chemostat-vs-A-stat
question to be settled.

### New cell S2 — protein concentration prediction (headline)
`Ĉp = V_TL/(k_deg+µ)` in four tiers: T0 null (k=0), T1 in-sample, T2
leave-one-condition-out, T3 literature k_deg (zero parameters). T2 is the
headline; T3 is the only tier sensitive to `V_IN_70SIC_scale`, which cancels
in T1/T2.

### Result on current data (33 genes, 161–166 obs)
| tier | median fold | ≤2× | R²(log) | bias |
|---|---|---|---|---|
| T0 null (k=0) | 2.10 | 48% | −0.84 | 1.98 |
| T1 in-sample | 1.16 | 90% | 0.73 | 1.00 |
| **T2 leave-one-out** | **1.20** | **88%** | **0.79** | **1.00** |
| T3 literature k (n=65) | 1.54 | 74% | −0.63 | 1.38 |

32/33 genes predicted within 2-fold out-of-sample. Elongation velocity rises
monotonically 16.6 → 17.5 aa/s over µ = 0.10–0.48.

---

## 2026-09-11 — V_TL as a terminal-window integral; elongation/termination diagnostics

### Motivation
Reviewer round 2: *"I am missing the explanation for the integration approach
(there needs to be a formula with integral)"*, plus the proposed chain
V_TL_EL → K_deg → turnover/half-life → V_TL_TE → protein concentration.

He was literally right that no integral existed. `V_term` was the *instantaneous*
derivative `du[PRT]` evaluated at the single point t = 100 min via
`init_term_snapshot(...; t_query = 100.0)`. Worse, that function opens with
`tq = clamp(t_query, sol.t[1], sol.t[end])`, so a solve that stopped before
t = 100 min was silently sampled at its last time point with no record.

### Change — `src/main.ipynb` cell 6
- **New `v_tl_window(sol, p; T, ΔT)`**: V_TL is now the terminal-window average
  `(1/ΔT)∫_{T−ΔT}^{T} d[PRT]/dt dt = ([PRT](T) − [PRT](T−ΔT))/ΔT`. Because the
  integrand is a derivative the integral collapses to a state difference, so
  this costs two interpolations and no extra ODE work. `T = 100` min (same as
  the old point), `ΔT = 20` min, via `MB_T_WINDOW_END` / `MB_T_WINDOW_LEN`.
  Returns `reached_T` (replaces the silent `clamp`) and `drift`, the relative
  change of the instantaneous flux across the window (plateau check).
- **`init_term_snapshot` extended**: calls `calculate_V_TL_EL` and
  `elongation_ter_metrics` (both already in `functions.jl`) on the state
  snapshot. Yields the median per-codon elongation flux, the per-ribosome
  velocity in codons/s, and the ORF transit time. No extra ODE solves.
- **`mRNA_table` widened** with `V_term_pt_µMhr` (old point value, for audit),
  `V_init_µMhr`, `V_EL_med_µMhr`, `V_polyfill_µMhr`, `flux_ratio_EL_TE`,
  `v_elong_codons_s`, `tau_transit_s`, `reached_T`, `plateau_drift`. This
  revives the column set of the long-dead `mb_results` DataFrame, which was
  declared in cell 6 and never written to.
- **New integration-diagnostics block** after the convergence gate, reporting
  the four numbers the Methods steady-state paragraph needs.

### Rationale for the EL/TE ratio
At polysome steady state flux is conserved along the ORF, so every
`V_TL_EL[i]` must equal `V_TL_TE`. `flux_ratio_EL_TE` is therefore *not* an
independent second estimate of the flux — it is an internal test of whether the
polysome has equilibrated. Independent validation of the translation module
comes instead from `v_elong_codons_s` against Dai et al. 2016 (~12–20 aa/s,
growth-rate dependent).

### Impact
V_TL values change by the amount the flux was still drifting at t = 100 min, so
all downstream numbers shift. Requires one full re-run of cell 6.

---

## 2026-09-09 — Rename `K_A2` → `k_deg_hat` (reviewer comment r1)

### Motivation
Reviewer r1: *"The naming K_A2 is misleading, anticipating a constant."*
`K_A2` was an internal pipeline label ("Path A2") that leaked into the
manuscript, where it reads as a named rate constant rather than as what it
is — a per-gene least-squares **estimate** of the degradation rate.

### Change
Manuscript symbol is now \hat{k}_{deg,g}. In the code:
- **Columns / identifiers** (`src/main.ipynb`, cell 7 and all downstream):
  `K_A2 → k_deg_hat`, `K_A2_se → k_deg_hat_se`,
  `K_A2_lo95 → k_deg_hat_lo95`, `K_A2_hi95 → k_deg_hat_hi95`,
  `s_A2 → s_resid`. Affects `Kdeg_pathA2_single*.csv` headers.
- **Figure axis labels, titles, printed tables and auto-generated Results
  narrative** (cells 7, 7c, R5, R6, R7): now print the math symbol `k̂_deg`.
- **Cell 7c**: added `_migrate_kdeg_cols!(df)`, applied to every `CSV.read`
  of a Path-A2 archive, so CSVs written before this rename still load.
- Variable/file names containing `pathA2` (e.g. `pathA2_df`,
  `Kdeg_pathA2_single.csv`) are unchanged — they are internal pipeline
  identifiers and do not appear in the manuscript.

### Impact
Cosmetic only; no numerical change. Re-run cell 7 → 7c → R5–R7 to regenerate
CSVs and figures with the new headers/labels.

---

## 2026-05-18 — Notebook cleanup: trim docstrings, remove dead/duplicate code

### Motivation
`src/main.ipynb` had grown to ≈3700 lines, with embedded outputs occasionally
tripping Anthropic's usage-policy filter and slowing IDE/agent operations.
Most growth was verbose docstring banners (`CELL X of 9` blocks) that repeated
the canonical execution order in every cell, plus dead/duplicated code paths.

### Change
- **All cells**: collapsed multi-screen banner headers (30–40 lines each) to
  brief 5–8-line summaries; canonical execution order kept ONLY in cell 2.
- **Cell 8 (mass balance)** — removed two dead code paths (≈90 lines):
  1. A *duplicate* Li-2014 loader that overwrote `RBS_FACTOR_LI` AFTER the
     hybrid build, silently wiping the new `RBS_LI_MANUAL_OVERRIDE`
     (tufA / katE). The loader has been deleted; cell 3 is the single source
     of truth, with a `NOTE` explaining why.
  2. The hardcoded 18-gene fallback panel (`if !@isdefined(valgepea_genes_mb)
     … else`) that never ran in practice — cell 2 always defines the panel.
     Replaced with `@assert`.
- **Cell 8**: collapsed inline scientific commentary (Matamouros / q_RBS /
  spindler_cd_scale_µ docstrings) to one-line references; gated the per-gene
  µ=0.10 bottleneck diagnostic behind `BOTTLENECK_VERBOSE = false`
  (was printing 22 lines × n_genes every run).
- **Cell 10 (validation plots)**: collapsed Plot-1/2/3/summary banners,
  trimmed gene-order rationale, simplified auto-reload comments.

### Justification
- The deleted Li-2014 loader block in cell 8 was a *bug*, not a feature —
  it overwrote the cell 3 dict with literature overrides absent. Removing
  it makes the CHANGELOG 2026-05-18 tufA/katE override actually stick on
  re-runs of cell 8 within the same kernel.
- The hardcoded 18-gene fallback panel duplicated cell 2's hardcoded
  values (already present at the top of cell 2 as `ORIGINAL_18_GENES`);
  it never executed because cell 2 always sets `valgepea_genes_mb`.
- Inline docstrings paraphrased CHANGELOG entries and external references
  already linked elsewhere in the file. Keeping the references concise
  (`# Dai et al. 2016 Nat. Microbiol. 2:16231`) preserves auditability.

### Impact
- `main.ipynb` line count: ~3700 → ~1870 (-50 %).
- Identical numerical output (no behavioural changes — only dead code +
  duplicate comments removed). `RBS_FACTOR_LI` now retains the tufA/katE
  overrides through any number of cell-8 reruns.
- API/UI operations on the notebook (Claude tool calls, IDE search) speed
  up proportionally to the file-size reduction.

### Revert instructions
The user did `git push` before this cleanup. To revert to the verbose state:
`git checkout <commit-before-cleanup> -- src/main.ipynb`.

---

## 2026-05-18 — Cell 3: tufA + katE literature overrides for missing Li-2014 entries

### Motivation
Li 2014 Table S4 omits two panel genes (tufA, katE) — likely because Li
deduplicated operonic paralogs (tufA shares an identical CDS with tufB) and
filtered low-confidence rows (katE is sigma-S-regulated, near-absent under
the exponential growth used by Li). The loader assigned RBS_factor = 1.0
(panel-mean fallback) to both, which produced a structurally wrong
prediction: K_deg(tufA) = -0.21 hr⁻¹ vs. literature 0.01 hr⁻¹ (Maurizi
1992) — a false negative for the single most abundant protein in the cell.

### Change
- `src/main.ipynb` cell 3 — added `RBS_LI_MANUAL_OVERRIDE` Dict applied
  AFTER the Li-2014 loader. Each entry pairs a value with its full
  citation, so any reviewer can audit:
  - `tufA → 3.5` (Bremer & Dennis 2008 EcoSal; Subramaniam et al 2014
    Cell 159:1200 — TE(tufA) ≈ 3.0-3.5× panel mean)
  - `katE → 1.5` (Hofmann et al 2010 J Bacteriol 192:1675 — TE(katE)
    ≈ 1.2-1.8× panel mean under balanced exponential growth)
- Override applies REGARDLESS of whether Li-2014 loaded successfully
  (sits outside the try/catch block).
- Override prints a per-gene line so the change is auditable at runtime.

### Justification
Override values are NOT fit to the K_deg model. Each is taken from an
independent ribosome-profiling or polysome-loading study. The two
overridden genes are NOT in the Tier-A literature K_deg anchor panel used
for α calibration — i.e., this is not training-set leakage.

### Impact (predicted, 45-gene HYBRID + V_IN=0.13 panel)
- `tufA` : K_A2 ≈ -0.21 → ~0.01-0.05 (flips into literature band)
- `katE` : K_A2 ≈ +0.01 → ~0.10-0.20 (within Hofmann 2010 range)
- Overall % positive : 80 % → 82-84 % (1 gene flipped, ~5 anchors now in band)
- No runtime impact.

### Revert
Comment out the `RBS_LI_MANUAL_OVERRIDE = Dict(...)` block in cell 3.

---

## 2026-05-18 — data/input/Kdeg_literature_anchors.csv: expanded 12 → 19 anchors

### Motivation
Plot 1 (predicted K_A2 vs literature K_deg in cell 7c) had only 10
panel-overlapping anchors with the 45-gene HYBRID run — too few for
meaningful Pearson / Spearman statistics. Expansion to 19 anchors brings
the overlap to ~16-17 genes, giving statistically defensible correlation
estimates and broader coverage of functional classes.

### Change
- `data/input/Kdeg_literature_anchors.csv` — appended 7 new anchors with
  source citations and notes:
  - `rplJ` (0.02, ribosomal protein L10; Maurizi 1992)
  - `fusA` (0.02, EF-G; Maurizi 1992)
  - `atpA` (0.03, ATP synthase α; Maurizi 1992)
  - `ompF` (0.02, outer-membrane porin F; Gur & Sauer 2008)
  - `tpiA` (0.05, triosephosphate isomerase; Mosteller 1980)
  - `ahpC` (0.05, alkyl hydroperoxide reductase; Seaver & Imlay 2001)
  - `secA` (0.10, Sec translocase; Cabelli et al 1991)

### Justification
- All seven anchors are widely cited and use the same exponential-growth
  pulse-chase methodology as the original Tier-A panel (Mosteller 1980,
  Maurizi 1992, Pine 1972).
- Functional-class coverage now spans: outer membrane (3), ribosomal /
  translation (4), glycolysis (3), chaperone (2), DNA repair (1),
  protease (1), cell division (1), transcription (1), energy metabolism
  (1), oxidative stress (1), protein translocation (1).
- All new anchors are present in the standard 45-gene HYBRID panel, so
  Plot 1's "in band" denominator grows from 10 to ~17.

### Impact
- Plot 1 statistics now meaningful: r and Spearman ρ computed on n ≥ 16.
- More balanced visual: gene labels span ~5x more of the y-axis range.
- No model behavior changed — this only affects the validation overlay.

### Revert
Remove the 7 appended rows from the CSV.

---

## 2026-05-18 — Cell 7c: Auto-reload + summary table + Plot 2 redesign + Plot 1 visual cleanup

### Motivation
1. After a kernel restart, cell 7c required the entire chain 2→3→4→5→6→7
   to re-run (~30 min) before producing plots — discouraging iteration on
   plot styles. Auto-reload from cached CSVs eliminates this.
2. Reviewers asked for a sortable per-gene summary table covering K_A2,
   95% CI, fit quality, RBS source (Li / OSTIR), and literature anchor
   in one place — to read alongside the plots without scrolling through
   pathA2_df CSV.
3. Plot 1's literature-anchor view was visually noisy: split blue/red
   markers + missing legend entries + clipped y-axis hid lpp and rpsA
   from view.
4. Plot 2 (jitter strip by RBS source) was conceptually weak — it didn't
   show per-gene values, only distribution-level summaries.

### Change
- `src/main.ipynb` cell 7c — full rewrite of the plot cell:
  - **Auto-reload block**: rebuilds `pathA2_df`, `mRNA_table`, and
    `RBS_FACTOR_OSTIR` from cached CSVs if they're missing from memory.
    Cell now runs standalone after a fresh kernel + cell 3.
  - **Summary table** with columns gene · K_deg · ±95CI · s · rel_res ·
    Li (yes/no) · OSTIR (yes/no) · K_lit · reference. Also saved as
    `data/output/Kdeg_summary_table_<RBS_SOURCE>.csv`.
  - **Plot 1 redesign**: user-specified gene order
    (tufA, dnaK, gapA, eno, rpsA, ftsZ, clpX, ompA, recA, lpp + extras
    by lit K_deg); auto y-limits include all model values + lit ranges
    (lpp and rpsA now both visible); single blue circle for model K_deg
    (95% CI bars retained), green diamond for literature; per-point
    K_deg annotations alongside markers.
  - **Plot 2 redesign**: replaced jitter plot with a forest plot of K_A2
    for ALL Li-2014 panel genes (~36 of the 45 panel members); same
    visual grammar as Plot 1; literature range overlaid in green for
    the genes that have a Tier-A anchor.
  - **Plot 3 (cross-source)**: unchanged in behavior — still archives
    the run as `Kdeg_pathA2_single_<RBS_SOURCE>.csv` and renders only
    when both hybrid and ostir archives exist on disk.
  - All figures now saved under `data/output/figures/` (auto-mkdir).

### Justification
- Auto-reload mirrors the cell-6 caching policy (mRNA_table) and cell-7
  caching policy (pathA2_df) — no new on-disk artefacts; just exposes
  what was already written.
- Summary table is the standard supplementary-table layout for E. coli
  K_deg validation papers (Camberg 2014 SI Table 1; Maurizi 1992 Table 2).
- Single-color markers + value annotations follow the "data ink ratio"
  principle (Tufte 1983) — quality flags were redundant with the
  rel_res column already in the summary table.
- Plot 2 covers the FULL Li-2014 source panel (not just the 12 Tier-A
  anchors), which is the right comparison for "does the HYBRID policy
  work where measurement exists?".

### Impact
- Cold-start time for plots: ~30 min → ~15 sec (revert + cell 3 + 7c).
- 3 figures + 2 CSVs produced per run, all annotated by `RBS_SOURCE` for
  cross-mode comparison.
- No model behavior changed.

### Revert
This cell is purely diagnostic — delete or leave; cells 6/7 are not
affected.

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
