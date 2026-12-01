# Response to reviewer

Eight places where the reviewer asked for something, each with his wording, the
reply, and where the change lands in the manuscript. Revised text is in
`docs/manuscript_revised_sections.md`.

Points **R2**, **R4** and **R8** are the substantive ones. R2 is where he is
mistaken but found a genuine gap in the writing; R4 and R8 are where he is right
and the manuscript was silent.

> ⚠️ Statistics quoted here come from the µ = 0.10-anchored pipeline run.
> `src/main_valgepea.ipynb` has since been corrected to the published A-stat
> grid (µ = 0.11–0.48 hr⁻¹, transcription anchor at 0.11). Re-run steps 3b → 7
> and refresh the numbers before sending; see item 9 under "Additional
> corrections" for the expected magnitude of the shift.

---

## R1 — Symbol `K_A2`

> *"The naming KA2 is misleading, anticipating a constant. Please, replace e.g
> with ksi (Greek symbol) or alike."*

**Agreed; changed.** We have replaced `K_A2` with **k̂_deg,g** throughout. We
chose the circumflex over a bare Greek letter because the circumflex is the
standard notation for an estimator, which addresses the reviewer's concern
directly — it signals that the quantity is estimated from a finite sample rather
than a fixed physical constant — while retaining the explicit link to the
underlying rate k_deg, which ξ would sever. If the reviewer still prefers ξ_g
the substitution is mechanical and we will make it.

**Where:** section heading, Eqs 17–21, Fig. 2b and 3a captions, Results §4 and
§7. The code already uses `k_deg_hat`.

---

## R2 — "Eq 9 is a binomial formula; the numerator of Eq 11 must have a leftover"

> *"I think this is not correct. Eq9 basically represents a binomial formula.
> Hence, to get c_pi x VTL for insertion in (10), there must be a leftover that
> differs from the nominator in (11)."*

**The reviewer is right that expanding Eq 9 produces a leftover term, and right
that our text never accounts for it. He is mistaken that it should appear in the
numerator of Eq 10 or Eq 11. We have added the three missing derivation steps
that make this visible.**

Writing the dilution-corrected flux e_i ≡ V_TL,i − C_p,i µ_i, the objective is
exactly quadratic in k:

> S(k) = Σ(e_i − C_p,i k)² = A k² + B k + C,
> with A = ΣC_p,i², B = −2ΣC_p,i e_i, C = Σe_i²

The leftover the reviewer is looking for is the constant term **C = Σe_i²**. It
carries no dependence on k, so it vanishes on differentiation and cannot enter
the minimiser. It is not lost: it reappears in the residual sum of squares,
S(k̂) = C − B²/(4A), which is precisely the quantity our Eq 20 reports as s. We
have verified numerically that this identity reproduces the directly computed
residual sum for every gene in the panel.

There is a second, more specific point worth making explicit, because we believe
it is the actual source of the confusion. The product C_p,i V_TL,i that the
reviewer is tracing does **not** come from the binomial expansion of the square.
It comes from the chain rule: differentiating [V_TL,i − C_p,i(k + µ_i)]² with
respect to k brings out a factor −C_p,i, and it is that factor which multiplies
V_TL,i in the stationarity condition. Our original text jumped in one line from
the objective to the closed form, so a reader who expands the square by hand —
as the reviewer did — lands exactly where he landed.

On the equivalence of Eqs 10 and 11, which his comment questions: substituting
the per-condition rate k_deg,i = V_TL,i/C_p,i − µ_i into the C_p²-weighted mean
gives

> ΣC_p,i²(V_TL,i/C_p,i − µ_i) = ΣC_p,i V_TL,i − ΣC_p,i² µ_i

which is the numerator of Eq 10 exactly, with no leftover. We have confirmed
this numerically: across all 33 panel genes the largest discrepancy between the
two expressions is 4.4×10⁻¹⁶, i.e. machine precision. We have added the
one-line proof to the Methods so the equivalence is no longer asserted without
justification.

**No numerical result in the manuscript changes.** The implementation always
evaluated the closed form of Eq 17 directly and never used the weighted-mean
form, which appears in the text only as an interpretive identity. The defect was
expositional.

**Where:** new Eqs 14, 15, 16 inserted between the objective and the closed
form, plus the identity sentence after Eq 18, and the explicit note that the
C_p,i V_TL,i product arises from the chain rule.

---

## R3 — "Sell the prediction quality of protein concentrations, not protein degradation"

> *"We should aim to sell the results with respect to the prediction quality of
> protein concentrations, not for protein degradation!"*

**Agreed, and the manuscript has been restructured accordingly.** The previous
draft was framed on degradation from the running title down: the title read
"Protein degradation predication using translation model in E. coli", the
keywords were "protein degradation predication, K deg", and all three Results
sections were about the degradation rate.

In the revision, the degradation rate is presented as what it is — an
intermediate quantity needed to close the mass balance — and the protein
concentration prediction is the headline. Concretely:

- The running title and keywords now refer to protein-concentration prediction.
- A new Results section (§5, "Protein concentrations are predicted out of
  sample") is the central result, with a new Figure 4.
- The single-rate degradation fit is demoted from headline to §4, framed as
  parameter identification.
- The Introduction and Conclusion both state the deliverable as absolute
  concentration prediction.

**New headline result:** across 161 held-out gene × condition predictions
spanning 33 genes and an 836-fold range of measured abundance (0.064–53.7 µM),
the median fold error is **1.20**, with **88 %** of predictions within two-fold
and 95 % within three-fold of measurement (R²_log = 0.79 about the 1:1 line).
The geometric bias is 1.00, so the predictions are centred with no systematic
offset. At gene level, 32 of 33 genes are predicted within two-fold on median.

---

## R4 — "There should be a discussion about the appropriateness of assuming steady state"

> *"There should be a discussion about the appropriateness assuming steady
> state. Here, you should conclude from the characteristic times and process
> conditions whether this is true or not. I conclude: probably yes. (compare
> growth rates, observation windows and degradation rates)."*

**The reviewer is right that this was absent — the Methods said only that fluxes
were "sampled at t = 100 min" — and we have added it as a dedicated Methods
block and Results section. We reach his conclusion, "probably yes", for most of
the panel, and we can now say precisely where it fails.**

Addressing this properly also forced us to correct the description of the
experiment. Our draft called the source data "steady-state chemostat
measurements". It is in fact an **accelerostat**: Valgepea et al. ramp the
dilution rate continuously as D(t) = D₀ + a_D·t with D₀ = 0.10 hr⁻¹ and
a_D = 0.01 hr⁻², so the five sampling points lie at t = 1, 11, 21, 30 and 38 hr
along one 38 hr ramp and the culture is never held at a constant µ. This has
been corrected in the Methods.

The consequence is that the natural comparison — does 3τ fit inside the hold
time? — is not available, because there is no hold time. The correct criterion
is whether µ changes appreciably within one relaxation time. Linearising the
mass balance about the moving steady state, a pool lags its instantaneous
steady-state value by a relative amount ε ≈ a_D·τ² = a_D/(k_deg + µ)², which
for a protein with no degradation reduces to a_D/µ². Comparing the quantities
he asks us to compare:

| µ (hr⁻¹) | median τ (hr) | 3τ (hr) | Δµ over 3τ | Δµ as % of µ | lag ε, median gene | lag ε, stable gene |
|---|---|---|---|---|---|---|
| 0.11 | 3.03 | 9.1 | 0.091 | 91 % | 9 % | 100 % |
| 0.21 | 2.27 | 6.8 | 0.068 | 32 % | 5 % | 23 % |
| 0.31 | 1.85 | 5.6 | 0.056 | 18 % | 3 % | 10 % |
| 0.40 | 1.59 | 4.8 | 0.048 | 12 % | 3 % | 6 % |
| 0.48 | 1.41 | 4.2 | 0.042 | 9 % | 2 % | 4 % |

For a typical gene the lag is between 2 % and 9 %, so the quasi-steady-state
treatment is sound at every condition. But because ε falls as the square of the
total loss rate, it is strongly gene-dependent. Evaluated at the slowest
condition the median lag is 0 % (range 0–3 %) for the 14 genes with
k̂_deg,g > 0.5 hr⁻¹ and 14 % (range 5–28 %) for the 8 genes with
0.05 < k̂_deg,g ≤ 0.5 hr⁻¹, but 145 % for the 9 near-stable genes with
k̂_deg,g ≤ 0.05 hr⁻¹. For that last group the steady-state balance is simply not
valid at µ = 0.11 hr⁻¹, and we now say so, reporting their rates as upper bounds
on stability rather than as estimates.

**This yielded an unexpected result that we think strengthens the paper.** The
lag analysis predicts that the physically impossible outcome — a per-condition
rate that changes sign between growth rates — should be confined to the
near-stable genes. It is, completely: 8 of the 9 near-stable genes change sign,
against 0 of the 22 genes with k̂_deg,g > 0.05 hr⁻¹, and all five genes whose
fitted rate comes out negative (`dnaK`, `rpsB`, `sucC`, `sucA`, `gltA`) lie in
the near-stable class. The negative and sign-changing rates, which we previously
could only describe as model artefacts, now have a specific physical
explanation: the quasi-steady-state approximation breaks down for long-lived
proteins at slow dilution. We are careful to present this as correlational
rather than proven, since stable proteins are also those for which
V_TL/C_p ≈ µ, so a small flux error alone can flip the sign.

Finally, genes whose fitted rate gives k̂_deg + µ ≤ 0 admit no physical steady
state at all; these are now excluded explicitly on that criterion rather than
silently.

**Where:** new Methods block "Appropriateness of the quasi-steady-state
assumption" with Eqs 12–13, corrected "Experimental reference data" block, and
new Results §3.

---

## R5 — "Check first whether the simple degradation model is valid"

> *"We need to check first, whether our simple model about protein degradation
> is valid. Given your results, I would say 'yes' for most of the results."*

**Agreed, and we now make the validity check explicit rather than leaving it
implicit in a residual statistic.** The previous draft reported the adequacy
criterion s/V̄_TL ≤ 0.20 but did not frame it as a validity test of the model
structure. The revision tests the structure at three levels.

*Is the rate growth-rate invariant, as the physics requires?* Solving the
balance independently at each condition returns a different value at every
growth rate — median within-gene spread 0.27 hr⁻¹, median within-gene standard
deviation 0.11 hr⁻¹, and 8 of 33 genes changing sign. Imposing a single rate per
gene collapses five parameters to one and is the structural assumption under
test.

*Does the single-rate structure fit?* It meets the adequacy criterion for 12 of
31 genes (39 %), with a median relative residual of 0.266 across the panel.

*Does it predict?* This is the decisive test and it is now the headline: 88 % of
held-out predictions within two-fold (R3 above). This answers the reviewer's
"yes for most of the results" quantitatively — the simple model is valid for
32 of 33 genes at two-fold accuracy, and fails systematically for one
identifiable class, membrane and secreted proteins (§7).

We also correct an arithmetic error we found in the previous draft while
rechecking this: it stated that restricting to adequate fits the median rate
"fell to 0.210 hr⁻¹" from 0.210 hr⁻¹ — a number cannot fall to itself.
Recomputation gives a panel median of 0.230 hr⁻¹ rising to 0.280 hr⁻¹ among
adequate fits, since the adequacy criterion selects on relative residual rather
than on rate magnitude. The accompanying claim of agreement with a
0.05–0.10 hr⁻¹ bulk-turnover consensus is therefore not supported and has been
removed.

---

## R6 — "Conclude that we get valid protein concentrations"

> *"Finally, for those genes that fulfil our model prediction quality, we
> conclude that the model fits and — most important — that we get valid protein
> concentrations."*

**Agreed; this conclusion was entirely absent — the previous draft contained no
protein-concentration prediction anywhere — and it is now stated explicitly in
both Results §5 and the Conclusion.**

One methodological point we want to flag, because it strengthens the claim the
reviewer is asking for. Predicting C_p from Ĉ_p = V_TL/(k̂_deg + µ) at a
condition that contributed to the fit of k̂_deg is circular, since the measured
C_p at that condition entered the estimator. We therefore report
**leave-one-condition-out** cross-validation: for each gene and each held-out
growth rate, the degradation rate is re-estimated from the other four conditions
only, and the held-out concentration is predicted from the translation flux
alone. The measured value at the held-out point is used only for scoring. The
1.20-fold median error quoted above is this out-of-sample figure, not an
in-sample one.

**Where:** new Methods block with Eqs 22–25, new Results §5, new Figure 4, and
the Conclusion.

---

## R7 — "I am missing the explanation for the integration approach (there needs to be a formula with integral)"

> *"This part is not completely explained in your approach. I am missing the
> explanation for the integration approach (there needs to be a formula with
> integral)."*

**Agreed. Two separate integrals were missing, and both are now written out
explicitly.**

*The flux extraction.* Our Eq 5 previously reported the translation rate as an
instantaneous derivative, d[PRT]/dt|_ss × 60. It is now the time-average of the
protein-release rate over a terminal window,

> V_TL,i = (1/ΔT)∫_{T−ΔT}^{T} d[PRT]/dt dt = ([PRT](T) − [PRT](T−ΔT))/ΔT × 60

with T = 100 min and ΔT = 20 min. This is not merely cosmetic: the second
equality turns the quantity into a difference of two integrated state values
rather than a derivative evaluation, making it insensitive to residual numerical
oscillation in the stiff polysome states. We have added the reasoning for
ΔT = 20 min (long compared with the longest single-ribosome transit time in the
panel, 75.5 s, yet short compared with the 100 min horizon, leaving 80 min for
the filling transient to decay) and a drift diagnostic that splits the window at
its midpoint and compares the two half-window rates. The drift has median 0.0000
and maximum 0.0001 across all 165 integrations, confirming the flux is a genuine
plateau. The window and point values differ by at most 0.40 %.

*The protein accumulation.* The mass balance now appears in integrated as well
as steady-state form. For a pool filled at constant rate V_TL under a
first-order total loss ℓ,

> C_p(t) = ∫₀^t V_TL e^{−ℓ(t−s)} ds = (V_TL/ℓ)(1 − e^{−ℓt})

from which the steady state V_TL/ℓ is the t → ∞ limit. This is the formula used
for the refilling analysis in R8.

**Where:** revised Eq 5 plus the new drift diagnostic Eq 6; new Eqs 26–27.

---

## R8 — The refilling proposal

> *"Let's assume there is no degradation: Then, protein pools need to be
> refilled because of the dilution for growth. To simulate: Take the measured
> concentration of proteins and the measured growth rate, inverse the growth
> rate to get hours and multiply the term by three: This means we get the time
> for 95 % exchange of said protein pool. Now, take this time for integrating
> your vTL rates. What protein concentrations do you get? They should be higher
> than the measured ones. Next, take the term K+μ and do the same as for (a).
> Do you get similar protein concentrations as measured?"*

**We implemented this. Both of the reviewer's predictions are confirmed.** It is
now Results §6 with a new Figure 5.

| Scenario | Loss ℓ | Window 3/ℓ, median (range) | Median fold error | Geometric bias | Points above measurement |
|---|---|---|---|---|---|
| (a) dilution only | µ | 9.7 hr (6.2–30.0) | 2.09 | 2.09 | 81 % |
| (b) dilution + degradation | k̂_deg,g + µ | 4.9 hr (0.6–571) | 1.19 | 0.966 | 42 % |

Both rows are over the 155 gene × condition points (31 genes) for which the
fitted rate admits a physical steady state. The long upper tail of the
scenario-(b) window belongs to the handful of genes whose fitted rate is
near zero or slightly negative, for which k̂_deg + µ → µ and the window
approaches that of scenario (a); restricting to the 26 genes with
k̂_deg,g > 0 gives a (b) window of 0.6–29.9 hr with a median of 3.9 hr.

Scenario (a) over-predicts by a median factor of 2.09, as he expected. The
diagnosis is sharper than the median alone: because the median fold error (2.09)
equals the geometric bias (2.09), the discrepancy is systematic and
one-directional, not scatter. Dilution alone cannot remove protein fast enough
to hold the pools at their measured sizes. Restricting to the 26 genes with
k̂_deg,g > 0 gives a median 2.56-fold over-prediction with 91 % of points above
measurement.

Scenario (b) recovers the measured concentrations, as he expected: median fold
error 1.19 with bias 0.966 and points distributed 42 % above / 58 % below
measurement — centred scatter rather than systematic offset. This is the
contrast between the two columns of bias values, 2.09 versus 0.966, that makes
the argument: the degradation term is required by the data, not merely
accommodated by it.

**Two points of transparency we have put in the manuscript rather than leave for
the reviewer to find.**

First, on the literal recipe. Integrating V_TL over the window — ∫₀^{3τ} V_TL dt
= V_TL·3τ, which is what "take this time for integrating your vTL rates" states
literally — gives the **gross** synthesis, which overshoots the net pool by
exactly 3/(1 − e⁻³) = 3.157 because it ignores the loss occurring during the
window. We confirm this factor in the data to three decimal places. We therefore
report both: the net accumulation from the convolution integral of R7, which is
the quantity comparable with a measured concentration, and the gross integral,
which is itself informative — it says the cell must synthesise 3.05
pool-equivalents of protein over a 95 %-exchange window merely to hold one pool
at steady state, a direct statement of the maintenance cost of the proteome.

Second, on what scenario (b) does and does not demonstrate. Because
C_p^(b) = (V_TL/(k̂_deg + µ))(1 − e⁻³) is the steady-state expression multiplied
by a constant, and k̂_deg was fitted to that same steady-state relation,
scenario (b) is the steady-state algebra evaluated at a finite horizon rather
than an independent test. Its bias of 0.966 decomposes exactly as the in-sample
steady-state median ratio (1.017) times the window factor 1 − e⁻³ = 0.950. We
present it as a consistency demonstration of the loss structure and are explicit
that the out-of-sample cross-validation of R6 remains the predictive result. We
think stating this strengthens rather than weakens the paper, since the two
analyses answer different questions: §6 shows the loss *structure* is right, §5
shows the model *predicts*.

A practical note on implementation: the exchange windows are hours, far beyond
the 100 min ODE horizon, and the state equation for completed protein contains
only the synthesis term, so the integration is performed analytically on the
plateau flux. This is legitimate precisely because the drift diagnostic of R7
establishes that the flux is constant over the window.

---

## Additional corrections made on our own initiative

Independent of the reviewer's comments, rechecking the manuscript against the
current pipeline turned up the following, all now fixed:

1. **Unfilled placeholders** in the transcriptome paragraph have been computed:
   60 % within two-fold, 80 % within three-fold, n = 165, log₁₀ Pearson
   r = 0.244.
2. **Stale panel counts.** The draft reported 36 genes and 180 integrations; the
   current pipeline has 38 candidates, 33 retained genes and 165
   gene × condition rows.
3. **Exclusion rationale.** The draft explained exclusions as a 30 s wall-clock
   cutoff. They are now decided on the physical criterion
   |V_EL/V_TE − 1| ≤ 0.05, i.e. whether the polysome reached a conserved steady
   state. The explanation for `acnB`, `ompF` and `tsf` has been rewritten
   accordingly, and we note separately that `tufA` and `katE` are excluded
   because they are absent from the Li (2014) dataset.
4. **Near-stable count and median** corrected to 9 of 31 genes and
   0.230 hr⁻¹ (from 6 of 33 and 0.210 hr⁻¹); adequacy corrected to 12 of 31
   (from 13 of 33).
5. **Self-contradicting statistic** corrected (see R5).
6. **Cytoplasmic median** corrected to 0.177 hr⁻¹ over 27 genes (from
   0.14 hr⁻¹), against 2.92 hr⁻¹ for the 4 membrane/secreted genes.
7. **Initiation-efficiency overrides.** The Methods stated that `tufA` and
   `katE` received literature-based manual overrides. Since both genes are
   excluded from the panel for lack of Li (2014) data, these overrides are
   inactive for the reported results; the sentence has been removed to avoid
   implying otherwise.
8. **Elongation validation** is now claimed in magnitude only, and reconciled
   with the source paper's central finding. The model gives
   13.50 → 13.98 codons s⁻¹ across µ = 0.11 → 0.48, a rise of 4 %, whereas
   Valgepea et al. report a 2.5-fold increase in translation rate over the same
   range. The two are not in conflict: their rate is the total amino-acid flux
   divided by *total* ribosomal protein, assuming every ribosomal protein chain
   active, so it aggregates elongation velocity with the actively translating
   fraction, whereas our quantity divides flux by occupancy at *occupied* codons
   and so isolates the per-active-ribosome velocity. Decomposing our own flux
   increase confirms the mechanism is ribosome engagement rather than speed:
   engaged ribosomes (V_TL·τ_transit) rise 1.89-fold and velocity 1.04-fold,
   whose product 1.97 recovers the 2.03-fold rise in V_TL. The reconciliation
   is quantitative: independent parameterisations of the available-ribosome
   fraction over this µ range give a 2.24-fold rise (Matamouros et al. 2021) or
   1.80-fold (Dai et al. 2016), which multiplied by our 1.04-fold velocity
   predict 2.33-fold and 1.87-fold respectively — bracketing their 2.5-fold and
   within 7 % on the former. We are explicit that this is an external
   consistency calculation, not a model output, since the reported simulations
   hold the ribosome pool fixed across growth rates.
9. **Cultivation mode and µ grid.** Corrected to A-stat (item R4). The µ values
   are also corrected: the transcriptome was sampled at µ = 0.11, 0.21, 0.31,
   0.40, 0.48 hr⁻¹ and the proteome at µ = 0.11, 0.20, 0.30, 0.40, 0.49 hr⁻¹,
   whereas our pipeline used 0.10 at the slowest condition for both. The effect
   on the fitted rates through the dilution term is negligible
   (≤ 0.0045 hr⁻¹ per gene, against a panel median of 0.230 hr⁻¹), but the
   transcription-scale anchor must move with it, which reduces the model input
   for growth-coupled genes by 9.7 % at the four faster conditions. The pipeline
   is being re-run on the corrected grid and the numbers in this letter will be
   updated if they shift materially.
10. **Data provenance now stated.** Absolute proteome quantification exists at
    µ = 0.11 hr⁻¹ only; the four faster conditions are derived from relative
    expression data scaled by µ-dependent cell counts and total protein content.
    The transcriptome comes from a single A-stat and the proteome from the mean
    of two. The absolute mRNA scale rests on the assumption that mRNA is 5 % of
    total RNA. We now acknowledge these as contributors to the apparent
    µ-dependence of the per-condition rate, alongside model error.
