# Response to reviewer comments of 20–21 Nov 2026 (R. Takors)

Source: `03_arnav_et_al_2026_valgepea_RT_correction1.docx`.
Comments from Sep–Oct (IDs 10, 11, 1070, 1122, 1123) are already resolved and are not repeated here.
Each entry gives the **original comment**, the **text it is attached to**, and a **proposed replacement**.

**Legend.** ✅ text can be written now from the code/notebook. ⚠️ needs a number or fact from you or a re-run. 📚 needs a reference you must verify.

> **Correction to my earlier message.** "CIT" in the draft is a *citation placeholder*, not a model abbreviation. Comments 103 and 115 supply the references for those two placeholders.

---

## Part A — Comments attached to specific text

### A1. General: abbreviations (IDs 13, 14 on "Introduction", 40 on "Translation model") ✅

> **13 / 14 (20 Nov):** "as always, abbreviations MUST be explained the first time they are used – check text"
> **40 (21 Nov):** "explain abbreviations"

**Fix.** Define every abbreviation at first use and add a table of symbols. Terms in the current draft that are not defined:

| Term | Define as |
|---|---|
| TX–TL | transcription–translation |
| ODE / DAE | ordinary / differential-algebraic equation system |
| TASEP | totally asymmetric simple exclusion process: ribosomes step codon by codon in one direction and cannot overtake each other |
| RBS | ribosome-binding site on the mRNA |
| PIC, 70S·IC | 30S pre-initiation complex; 70S initiation complex (30S + 50S + mRNA + initiator tRNA) |
| EF-Tu, EF-G | elongation factors: Tu delivers aminoacyl-tRNA to the ribosome, G drives translocation |
| FBDF | fixed-leading-coefficient backward differentiation formula, a variable-order implicit solver for stiff ODEs (Julia `DifferentialEquations.jl`) |
| A-stat | accelerostat: a chemostat whose dilution rate is increased at constant acceleration |
| µ, D | specific growth rate; dilution rate (equal at steady state in a chemostat) |
| V_TL, V_TC, V_IN | translation, transcription and initiation fluxes |
| C_p | protein concentration |
| k̂_deg,g | fitted protein degradation rate constant of gene g |
| ρ_g | gene-specific RBS factor (see A4) |
| iBAQ | intensity-based absolute quantification (mass-spectrometry proteomics) |
| medfold, bias, R²_log | defined at Eq 26 |

**Table 1 (new): model parameters with symbol, meaning, value, unit and source.** I can generate it from the notebook constants once you confirm the units flagged ⚠️ below.

### A2. Placeholder references (IDs 103, 115) 📚

The two `CIT` placeholders are in the sentence about steady-state growth:
(i) "fast transcriptional response of *E. coli* … within 70 seconds (CIT)"
(ii) "adaption of the protein pools … within 10 hours … about 25 % perturbed (CIT)".

By document order, ID 103 belongs to (i) and ID 115 to (ii). The reviewer pasted these references:

- **(i), ID 103:**
  - Löffler et al. 2016, *Metab Eng* 38:73–85, doi:10.1016/j.ymben.2016.06.008
  - Löffler et al. 2017, *J Biotechnol* 258:2–12, doi:10.1016/j.jbiotec.2017.04.011
  - Simen et al. 2017, *Microb Biotechnol* 10(4):858–872, doi:10.1111/1751-7915.12713
  - Ziegler et al. 2021, *Metab Eng* 67:75–87, doi:10.1016/j.ymben.2021.05.011
- **(ii), ID 115:** Nieß et al. 2017, *Front Microbiol* 8:1195, doi:10.3389/fmicb.2017.01195

Insert as numbered references. Please check which one supports which claim.

### A3. "Translation model" paragraph (ID 139 attached to the A-stat grid paragraph) ⚠️

> **139 (20 Nov), on:** "The two grids differ by at most 0.01 hr⁻¹ … Substituting the proteome grid … 0.0045 hr⁻¹ … mRNA constitutes 5 % of total RNA …"
> "It is hard to understand what you mean – we need to talk about this, too abstract"

**Problem.** One paragraph packs five different statements and relies on Eq 9 before it is introduced.

**Proposed replacement (split into three plain statements):**

> Transcript and protein were not sampled at exactly the same dilution rate: the transcriptome at µ = 0.11, 0.21, 0.31, 0.40 and 0.48 hr⁻¹, the proteome at 0.11, 0.20, 0.30, 0.40 and 0.49 hr⁻¹. The largest difference is 0.01 hr⁻¹, which in the A-stat (µ rises by 0.01 hr⁻¹ per hour) is about one hour of cultivation time. We therefore treated each pair as one condition and used the transcriptome values. To test whether this matters, we repeated the degradation-rate fit (Methods, "Degradation rate") with the proteome values instead; no fitted rate changed by more than 0.0045 hr⁻¹, compared with a median of 0.230 hr⁻¹.
>
> Valgepea et al. obtained absolute mRNA numbers by assuming that mRNA is 5 % of total RNA. If this assumption is wrong, all mRNA values change by one common factor. Because the model flux is proportional to mRNA, the fitted degradation rate absorbs this factor, and the predicted protein concentration is unchanged. [⚠️ please confirm this holds for your pipeline; the old draft said so but I did not re-derive it. Note k̂ = V_TL/C_p − µ is *not* invariant to a scale error in V_TL, so the statement may need to be weakened to "partly absorbed".]

> **Important.** That last bracketed point is a likely objection. A common factor in V_TL shifts k̂ by (factor−1)·V_TL/C_p, not by a constant, so the claim "does not propagate" should be tested (rescale mRNA by ×0.5 and ×2 and re-run) or removed.

### A4. Per-gene initiation: "global initiation flux scale" and "the Li anchors" (IDs 142, 143) ✅

> **142 (21 Nov), on:** "global initiation flux scale" — "What is this?"
> **143 (21 Nov), on:** "the Li anchors" — "Are there more than ftsZ?"

**Answer to 142 (Option A framing).** Initiation is the step in which a 30S pre-initiation complex and a 50S subunit assemble on the RBS to form the 70S initiation complex (`V_IN_70SIC`, base rate `k_IN_70SIC = 0.1 s⁻¹` from Wintermeyer 1983 *in vitro*). A single global multiplier, `V_IN_70SIC_scale = 0.13`, rescales this cell-free rate for the *in vivo* model (the same for all genes and all growth rates). It was introduced after replacing the cell-free hard-clamp ribosome-binding factor `q_RBS` with a soft-saturating form (`rhs_metabolites.jl`), and inherited from an earlier 46-gene calibration. Per-gene differences enter solely through the Li-2014 RBS factor `ρ_g`, so gene *g* initiates at `0.13 · ρ_g` times the cell-free default rate.

**Crucial framing for the paper (Option A):**
- Do **not** claim that the median `k̂_deg,g` (`0.230 hr⁻¹`) independently validates literature bulk protein turnover, because `0.13` sets the overall translation flux scale and `k̂_deg,g` is an *effective* loss rate whose absolute magnitude shifts with `V_IN_70SIC_scale`.
- Instead, show by a `×0.5 / ×2` sensitivity test on `V_TL` that the **headline out-of-sample `Ĉ_p` prediction** (`medfold`, `R²_log`) is invariant to `V_IN_70SIC_scale` (since any global factor on `V_TL` is absorbed into `k̂_deg,g` in `V_TL / (k̂_deg,g + µ)`).
- *(Option B follow-up)*: verify/calibrate `V_IN_70SIC_scale` against an independent *in vivo* observable that uses neither `C_p` nor `k_deg`, such as polysome density (ribosomes per transcript, ~8.1 → 7.4 in the current run).

**Answer to 143.** In the code there is exactly one anchor gene: `anchor_gene = "ftsZ"`. Li et al. (2014) measured a translation efficiency (`TE` = ribosome-footprint density / mRNA abundance) for each gene; `ρ_g = TE_g / TE_ftsZ`, so `ρ_ftsZ = 1` by construction. The text "α-calibrated against the Li anchors" for the OSTIR option refers to a different thing (the set of Li genes used to calibrate the thermodynamic predictor) and is the source of the confusion.

**Proposed replacement:**

> The cell-free model uses an initiation-rate multiplier of 1. In vivo, the original ribosome-binding factor switched initiation off whenever more than one ribosome occupied the start region, so the mass balance failed; it was replaced by a soft-saturating form that only throttles initiation (`rhs_metabolites.jl`). We apply one global multiplier, `V_IN_70SIC_scale = 0.13` (identical for all genes and all growth rates), to rescale the cell-free initiation kinetics to the *in vivo* regime; as shown by our sensitivity check, the out-of-sample protein-concentration predictions are insensitive to this global factor because it is absorbed by `k̂_deg,g`. Gene-specific initiation strength is expressed as a dimensionless factor `ρ_g = TE_g / TE_ftsZ`, where `TE_g` is the translation efficiency of gene *g* from ribosome profiling in minimal medium (Li et al. 2014, *Cell* 157:624) and *ftsZ* is the reference gene (`ρ_ftsZ = 1`). Across the panel `ρ_g` ranges from 0.53 to 2.97 (median 1.55), so gene *g* initiates at `0.13 · ρ_g` times the cell-free baseline.

**Also:** the draft mentions OSTIR and the hybrid source although "results use Li". Move these to the Supplement or delete them; checklist item 19 (`tufA`/`katE` overrides) says the same.

### A5. mRNA balance and growth-rate coupling (IDs 145–148) ⚠️

> **145 on:** "dr/dt = VTC − Vdeg·r, giving the steady state" — "The parameters are neither defined nor explained"
> **146 on:** "combined Cooper–Helmstetter gene-dosage and Klumpp–Hwa per-copy activity, anchored at µref" — "What do you mean by this?"
> **147 on:** (equation block, Eq 3–4) — "How do you get there? No explanation given"
> **148 on:** "with VTC⁰ = 11.0, replication/segregation times C = 40 min, D = 20 min, p = 0.5 … flat … linear …" — "Cannot be understood without explanation"

**Proposed replacement:**

> **mRNA level.** The concentration r of an mRNA (µM) follows dr/dt = V_TC − k_mdeg·r, where V_TC is the transcription flux (µM per time) and k_mdeg the first-order mRNA degradation rate constant (per time). At steady state r = V_TC/k_mdeg (Eq 2). [⚠️ give units and value of k_mdeg from the model.]
>
> **Why V_TC depends on growth.** Faster-growing cells transcribe a gene at a different rate for two separate reasons, which we model as a product (Eq 3):
>
> 1. *Gene dosage (Cooper–Helmstetter).* At fast growth the chromosome is re-replicated before the cell divides, so a gene exists in more copies. A gene at relative chromosomal position p (0 = origin, 1 = terminus) is replicated C(1−p) minutes after initiation of replication and then needs D minutes of segregation before division, with C = 40 min (replication) and D = 20 min (segregation). Its copy number is N_CH(µ) = 2^[(C(1−p)+D)·µ/ (60 ln 2)] (Eq 4), i.e. 2 raised to the ratio of the "time a gene is duplicated" to the doubling time ln2/µ. We took p = 0.5 for all genes (mid-chromosome) as a simplification.
> 2. *Activity per gene copy (Klumpp & Hwa 2008, PNAS 105:20245).* Promoter output per copy either stays constant with growth ("flat", α = 1; typical for housekeeping, stress and TCA-cycle genes) or increases in proportion to µ ("linear", α = µ/µ_ref; typical for ribosomal and other growth-coupled genes).
>
> V_TC(µ) = V_TC⁰ · N_CH(µ)/N_CH(µ_ref) · α(µ), where V_TC⁰ = 11.0 is a dimensionless multiplier of the cell-free maximal transcription rate V_TCmax = k_cat,Pol·C_RNP (µM min⁻¹; default scale = 1) calibrated so that predicted mRNA at the reference growth rate µ_ref = **0.11 hr⁻¹** matches the measured Valgepea mRNA scale. The growth-rate dependence comes from the Cooper–Helmstetter dosage ratio and Klumpp–Hwa promoter factor α(µ), not from V_TC⁰. (Update µ_ref = 0.11 everywhere, including "r = mRNA(0.48)/mRNA(0.11)".)
>
> **How genes were assigned "flat" or "linear".** A gene was set "linear" if its measured mRNA increases by ≥ 2.5-fold between µ = 0.11 and 0.48 hr⁻¹, otherwise "flat". No gene lies between 1.5- and 2.5-fold, so the choice of threshold does not matter. **Three genes (*pgk*, *atpA*, *atpD*) lie just below the threshold and were set "linear" by hand because "flat" gave systematically negative k̂.**

> ⚠️ **Disclose that last sentence in the paper, not just in a code comment.** Choosing a class because it makes k̂ look physical uses the protein data and slightly weakens the "out-of-sample" claim. Either keep it with an explicit caveat and a leave-out sensitivity (re-run with the 3 genes "flat"), or drop the override.
>
> **Note on V_TC⁰ = 11.0:** Because V_TC⁰ calibrates the overall mRNA height at µ_ref, do not claim `bias = 1.00` as an independent validation; the independent tests of the transcription layer are the **growth-rate scaling** across µ = 0.11 → 0.48 hr⁻¹ and the **gene-to-gene correlation** (`r = 0.24`).

### A6. Section heading "… and flux extraction" (ID 149) ✅

> **149 (21 Nov), on:** "and flux extraction" — "What is meant here?"

Rename the heading **"Numerical integration of the model and calculation of the translation rate"**.

### A7. "For each (gene, µ) pair" (ID 151) ✅/⚠️

> **151 on:** "For each (gene, µ) pair" … — "Too abstract"

**Proposed replacement:**

> We simulated every gene separately at every growth rate: 33 genes × 5 growth rates = 165 simulations. Each simulation solves the full set of differential equations for one mRNA (ribosome binding, codon-by-codon elongation, termination, release of finished protein) in a cell containing a fixed pool of ribosomes and elongation factors, starting from [⚠️ initial condition: empty mRNA? pre-loaded ribosomes? The 75 % pre-load is switched **off** in the notebook (`spindler_75pct = false`); state this]. The gene enters through three inputs: its coding sequence (codon-specific elongation rates), its initiation strength (0.13·ρ_g, see above) and its transcription flux V_TC(µ) at that growth rate.
>
> The equations are *stiff*: some reactions (codon steps, seconds) are far faster than others (mRNA turnover, minutes–hours). Stiff problems need implicit solvers; we used the variable-order implicit method FBDF with relative tolerance 10⁻⁷ (error per step ≤ 10⁻⁷ of the state value), absolute tolerance 10⁻⁵ µM (error floor for tiny concentrations), and a limit of 2×10⁶ steps per run, over a simulated time of 0–100 min.
>
> A 30 s wall-clock limit per run was used to abort non-terminating solves; **this limit is a practical safeguard, not a criterion for admitting a gene** (that is the flux-conservation test below).

### A8. "Termination flux" (ID 171) ✅

> **171 on:** "The translation rate was taken as the termination flux, i.e. the rate of release of completed protein" — "What do you mean by this?"

> The translation rate V_TL is the number of finished protein molecules produced per volume and time (µM hr⁻¹). In the model a protein is finished when a ribosome reaches the stop codon and leaves the mRNA, so V_TL equals the rate at which the state variable PRT ("released protein") increases. We call it the *termination flux*. PRT only accumulates in the simulation (no degradation or dilution is simulated), so V_TL is the **slope** of PRT against time.

### A9. Terminal-window average (IDs 177, 269) ✅

> **177 on:** "Rather than sampling the derivative at a single instant, it was extracted as the mean over a terminal window …" — "Explain simpler, less abstract"
> **269 on:** "The window form is preferred to a point derivative because … numerical oscillation … stiff polysome states … second equality … integrated state values" — "What does this mean?"

> V_TL is read from the last 20 minutes of each simulation. We take the amount of protein released between minute 80 and minute 100 and divide by 20 min (Eq 5). In other words, V_TL is the average slope of the PRT curve over this window.
>
> We use the average instead of the slope at minute 100 alone because the solver returns values at irregularly spaced times and the instantaneous slope can jitter slightly from step to step (a "polysome" is the group of ribosomes simultaneously translating one mRNA; its occupancy fluctuates a little in a stiff simulation). A difference of two PRT values does not have this jitter. The two give the same answer here: median difference 0.00 %, maximum 0.40 % [⚠️ recompute on the new grid; I saw V_term and V_term_pt agreeing to ≤ 3×10⁻⁵ relative in the rows you pasted].

### A10. Window length ΔT (ID 272) ✅/⚠️

> **272 on:** "The window length ΔT = 20 min was chosen as the largest value that keeps the whole window on the post-transient plateau … 75.5 s … 80 min …" — "Cannot be understood"

> The "transient" is the initial period in which ribosomes load onto the mRNA and the first proteins are only starting to be released; during it the release rate is not yet constant. After that follows the "plateau" in which the release rate is constant (steady state). The window must lie wholly on the plateau. We took the last 20 min because (i) a ribosome needs at most [⚠️ recompute: max of `tau_transit_s` over all 165 rows; the old 75.5 s was from the previous run, and the rows you pasted have ≤ 34 s] to translate one gene, so 20 min covers many (> 15) complete ribosome passes and averages out any short fluctuations; and (ii) it leaves the first 80 min for the transient to die out. This is checked per run with the drift test (next paragraph).

Also: the draft says ΔT is "the largest value that keeps the window on the plateau" but nothing shows it is the *largest*. Either test ΔT = 10, 20, 40 min (same V_TL ⇒ fine) or change the wording to "a value that."

### A11. Flatness check → convergence (ID 274) ✅

> **274 on:** "Flatness of the window was verified by splitting it at its midpoint … comparing the two half-window rates" — "I think you mean convergence. Why don't you explain accordingly"

**Proposed replacement (introduces "convergence" and why it matters, also answering the open "why 100 min?" note):**

> **Convergence of the simulations.** We call a simulation *converged* when its translation rate no longer changes with simulated time, i.e. PRT grows linearly. This matters because the mass balance used below (Eq 10) assumes that production is constant; a simulation that is still in its transient would give a value of V_TL that depends on when we stop it, and the downstream degradation rates and concentration predictions would depend on that arbitrary choice. We checked convergence in three ways:
>
> 1. **Plateau drift (Eq 6).** The release rate in the first and second half of the window must agree; drift = |v₂ − v₁|/V_TL. In all runs drift < [⚠️ max over the 165 rows; your table shows ≤ 3×10⁻⁵].
> 2. **Flux conservation (Eq 7).** At steady state every ribosome that enters a codon leaves it, so the translocation flux along the mRNA must equal the termination flux; we required |V_EL/V_TE − 1| ≤ 0.05.
> 3. **Integration horizon (T = 100 min).** [see A12]

### A12. "Why 100 min? Why not 50 or 200?" (reviewer note XXX in the draft) ✅

> **Reviewer (draft, "Steady-state and flux-conservation criteria"):** "you need to explain why you have decided to integrate for 100 min – why not for 50 or 200 min"

**Tested in `reviewer_diagnostics.jl` (10 ODE solves to `T = 200 min`: `rpmA`, `ahpC`, `gapA`, `recA`, `lamB` at `µ = 0.11` and `0.48 hr⁻¹`).**

| Gene | µ (hr⁻¹) | V_TL(50) / V_TL(200) | V_TL(100) / V_TL(200) | drift @ 100 min |
|---|---|---|---|---|
| `rpmA` | 0.11 | 1.00000 | 1.00000 | 1.89 × 10⁻⁷ |
| `rpmA` | 0.48 | 1.00000 | 1.00000 | 3.18 × 10⁻⁸ |
| `ahpC` | 0.11 | 1.00003 | 1.00002 | 3.91 × 10⁻⁶ |
| `ahpC` | 0.48 | 1.00000 | 1.00000 | 6.97 × 10⁻⁸ |
| `gapA` | 0.11 | 0.99998 | 1.00000 | 8.34 × 10⁻⁶ |
| `gapA` | 0.48 | 1.00000 | 1.00000 | 5.56 × 10⁻⁸ |
| `recA` | 0.11 | 1.00001 | 1.00000 | 4.37 × 10⁻⁶ |
| `recA` | 0.48 | 1.00000 | 1.00000 | 1.04 × 10⁻⁶ |
| `lamB` | 0.11 | 1.00000 | 1.00000 | 1.28 × 10⁻⁷ |
| `lamB` | 0.48 | 1.00003 | 1.00001 | 2.88 × 10⁻⁶ |

**Proposed Methods text:**

> To verify that `T = 100 min` is sufficient and not arbitrary, we integrated a representative subset spanning short/long ORFs, low/high flux, and a membrane gene (`rpmA`, `ahpC`, `gapA`, `recA`, `lamB` at `µ = 0.11` and `0.48 hr⁻¹`) out to `T = 200 min` and compared the 20 min window flux ending at `T = 50, 100`, and `200 min`. By `T = 50 min`, `V_TL` was already within `0.003 %` of `V_TL(200)` (`V_TL(50)/V_TL(200) = 0.99998–1.00003`); by `T = 100 min` it agreed to within `0.002 %` (`1.00000–1.00002`) with half-window drift `≤ 8.3 × 10⁻⁶`. We retain `T = 100 min` as a conservative 2× safety margin beyond the initial polysome- and mRNA-loading transient without incurring the extra solver cost of `200 min`.

---

## Part B — Further reviewer requests (from your message)

### B1. "Write less abstractly; use field terminology; explain settings"
Apply the style of A3–A11 throughout: one idea per sentence, units on every parameter, field terms (polysome, initiation, elongation, termination, ribosome occupancy, proteolysis, dilution) defined once.

### B2. "Are the degradation rates meaningful? What is known in the literature?" 📚⚠️
**Honest position.** The data cannot support the old claim that fitted rates "agree with bulk turnover". The recomputed median is 0.230 hr⁻¹ and it *rises* to 0.280 on adequate fits. Literature on *bulk* turnover in exponentially growing *E. coli* gives a much lower value (on the order of a few % per hour, i.e. ≈ 0.01–0.05 hr⁻¹; most proteins are metabolically stable and are lost mainly by dilution). Starting points to verify:
- Mosteller, Goldstein & Nishimoto 1980, *J Biol Chem* 255:2524 (turnover of individual proteins)
- Nath & Koch 1970/1971, *J Biol Chem* (rapidly vs slowly decaying components)
- Tobias et al. 1991, *Science* 254:1374 (N-end rule half-lives)
- Maurizi 1992, *Experientia* (proteases in *E. coli*)
- Schmidt et al. 2016, *Nat Biotechnol* 34:104 (absolute proteomics across conditions)

**Suggested framing.**
- Treat k̂_deg,g as an *effective* loss rate: proteolysis **plus** everything the model gets wrong in V_TL (and C_p measurement error). A value of 0.23 hr⁻¹ is much larger than the expected true proteolysis for most cytoplasmic proteins, so it should be presented as a calibrated model parameter, not as a measured degradation rate.
- Support where possible: compare the 9 near-stable genes (k̂ ≤ 0.05) with the literature expectation of stability; check known unstable/regulated proteins in the panel (e.g. proteins with ssrA or N-end-rule degrons) have higher k̂.
- State plainly that no direct measurement of these specific rates is available for this panel.

### B3. "Compare translation rates with degradation rates. What can you learn?" ✅

Tested in `reviewer_diagnostics.jl` on the refreshed `µ = 0.11`-anchored dataset (`n = 31` genes):
- **Correlation:** `Pearson r(V_TL_mean, k̂_deg,g) = 0.460` (`r(log₁₀ V_TL_mean, k̂_deg,g) = 0.344`).
- **Turnover vs dilution:** `15 / 31` genes have `k̂_deg,g > 0.30 hr⁻¹` (roughly matching or exceeding the mid-range dilution rate `µ = 0.31 hr⁻¹`).
- **What this teaches us:** The positive correlation (`r = 0.46`) shows that genes with larger predicted translation flux tend to require larger fitted `k̂_deg,g` to match measured `C_p`. Rather than reflecting faster true proteolysis of abundant proteins, this indicates that `k̂_deg,g` absorbs systematic over-prediction of effective translation output in highly expressed and membrane/secreted transcripts (see B4).

### B4. "Genes that could not be fairly predicted: what do they have in common? Membrane proteins?" ✅

Tested in `reviewer_diagnostics.jl` on the refreshed `µ = 0.11`-anchored dataset:
- **Membrane / secreted (`lamB`, `lpp`, `ompA`, `ompC`, `n = 4`):** median `k̂_deg,g = 2.839 hr⁻¹`, median LOO fold error `= 1.48`.
- **Cytoplasmic (`n = 27`):** median `k̂_deg,g = 0.174 hr⁻¹`, median LOO fold error `= 1.17`.
- **Conclusion:** Membrane and secreted proteins have a **16.3-fold** higher median `k̂_deg,g` and noticeably higher out-of-sample error (`1.48×` vs `1.17×`). Mechanistically, the model represents cytoplasmic translation only and omits co-translational secretion/membrane insertion, compartment-specific proteolysis, and potential under-extraction of membrane proteins in cytoplasmic proteomics lysates.

### B5. Option A invariance & Option B polysome-density check ✅

**Option A (`V_IN_70SIC_scale` invariance, `reviewer_diagnostics.jl`):**
Rescaling `V_TL` by `0.5×`, `1.0×`, and `2.0×` across the panel (`valgepea_mass_balance.csv`):

| Global `V_TL` scale | n (LOO) | median `k̂_deg,g` (hr⁻¹) | medfold | ≤ 2× | bias | R²_log |
|---|---|---|---|---|---|---|
| 0.5× | 146 | −0.051 | 1.264 | 85.6 % | 0.945 | 0.721 |
| 1.0× (current `0.13`) | 161 | 0.196 | 1.204 | 89.4 % | 0.993 | 0.810 |
| 2.0× | 165 | 0.671 | 1.258 | 89.7 % | 1.005 | 0.801 |

Across a 4-fold change in global synthesis scale, `median k̂_deg,g` shifts from `−0.051` to `+0.671 hr⁻¹`, whereas the out-of-sample `Ĉ_p` accuracy stays nearly invariant (`medfold = 1.20–1.26`, `86–90 %` within 2-fold, `R²_log = 0.72–0.81`).

**Option B prep (Polysome density at `V_IN_70SIC_scale = 0.13`):**
Computed via Little's law (`N_rib = V_TL · τ_transit / mRNA_pred`):
- Overall median: **8.19 ribosomes / transcript** (IQR `5.52–10.58`, range `0.54–19.80`).
- By growth rate: `8.20` (`µ = 0.11`), `8.36` (`0.21`), `7.96` (`0.31`), `7.36` (`0.40`), `7.43` (`0.48`).
This sits directly in the physiological *E. coli* polysome range (~4–10 ribosomes per mRNA), providing an independent `C_p`- and `k_deg`-free physical check on `V_IN_70SIC_scale = 0.13`.

---

## Part C — Suggested order of work
1. Restart kernel, clear outputs, re-run 3b with the memory fix; confirm 33 genes / 165 rows and all five µ for *ahpC*.
2. Add the horizon-convergence cell (A12).
3. Add the V_TL-vs-k̂ and outlier-annotation cells (B3, B4).
4. Update Methods text with A1–A11, Results/Discussion with A12 and B2–B4, refresh all numbers.
5. Answer the ⚠️ items I cannot see from the code (units of V_TC, k_mdeg; how 0.13 and V_TC⁰ = 11 were chosen; initial condition; the slowest ODE time scale; the hand-set *pgk*/*atpA*/*atpD*).
