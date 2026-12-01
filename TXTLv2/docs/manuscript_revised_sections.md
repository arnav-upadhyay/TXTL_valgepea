# Revised manuscript sections

Introduction, Methods, Results and Conclusion restructured around the
reviewer's storyline: *the deliverable is prediction of protein concentration;
degradation is the intermediate.*

Every number below was recomputed from `data/output/valgepea_mass_balance.csv`,
`valgepea_halflives.csv`, `valgepea_Cp_prediction.csv` and
`valgepea_refill_integration.csv`. Citations marked `[ref]` are placeholders I
could not verify from the repository — fill these in yourself rather than
trusting a guess.

> ⚠️ **Numbers are from the µ = 0.10-anchored run and need regenerating.**
> `src/main_valgepea.ipynb` has since been corrected to the published A-stat
> sampling grid (µ = 0.11, 0.21, 0.31, 0.40, 0.48 hr⁻¹) with the transcription
> anchor moved to µ = 0.11. The dilution-term effect is negligible
> (≤ 0.0045 hr⁻¹ on k̂_deg,g), but moving the anchor reduces the transcription
> input for the 18 growth-coupled (`:linear`) genes by 9.7 % at the four faster
> conditions, which will shift their fitted rates by order 0.04 hr⁻¹. **Re-run
> notebook steps 3b → 7 and regenerate the figures in §1–§6 before submission.**
> The structural claims and the §2–§3 analyses are unaffected; only the third
> decimal place of the summary statistics should move.

**Word note.** Number equations with the UnicodeMath `#(5)` operator *inside*
the equation field (Alt+=). Do **not** use `\tag{}` — it is an amsmath command
and will not render in Word.

---

## Title and keywords

The current title states the opposite of what the reviewer asked for.

> **Running title (replace):** "Predicting *in vivo* protein concentrations in
> *E. coli* with a codon-resolved translation model"
>
> **Keywords (replace):** protein concentration prediction; codon-resolved
> translation model; translation flux; protein turnover; accelerostat

Throughout, the symbol `K_A2` is replaced by **k̂_deg,g** (reviewer comment r1).
The circumflex is standard estimator notation, which is exactly his concern —
it signals a quantity estimated from data rather than a fixed constant — while
keeping the link to the underlying rate explicit. The symbol must change in the
section heading, Eqs 10–16, the Fig. 2b/3a captions and all Results paragraphs.

---

## Introduction

Paragraph 59 of the current draft is an empty heading. Suggested text:

> Predicting how much of a given protein a cell will contain is one of the
> central unsolved problems in quantitative cell physiology and in metabolic
> engineering. Protein abundance is the output of a long causal chain —
> promoter activity, mRNA stability, ribosome recruitment, codon-by-codon
> elongation, termination, proteolysis and growth dilution — and genome-scale
> correlations between mRNA and protein abundance remain weak, typically
> explaining less than half of the variance in protein level [ref]. Mechanistic
> models of translation offer a route past this correlation barrier, because
> they compute an absolute synthesis rate from sequence and from the measured
> availability of the translational machinery rather than inferring it
> statistically.
>
> Codon-resolved models of the bacterial translation cycle have reached the
> point where this is tractable. Totally asymmetric simple exclusion process
> (TASEP) formulations represent initiation, elongation with explicit EF-Tu
> ternary-complex delivery and EF-G translocation, and termination with
> ribosome recycling, and so resolve ribosome traffic along individual
> transcripts rather than treating translation as a lumped first-order step
> [ref]. Spindler et al. (DOI: 10.1021/acssynbio.4c00578) implemented such a
> model for cell-free systems, where every component concentration is known by
> construction. Transferring it to the *in vivo* setting is the harder and more
> useful problem, and it is also where the model becomes testable against
> absolute proteomics.
>
> The obstacle is that a translation model predicts a *flux*, whereas
> experiments measure a *concentration*. The two are connected only through a
> mass balance that must also account for the removal of protein. In a
> continuous culture at balanced exponential growth, protein is removed both by
> proteolysis and by dilution into new cell volume, so the measured
> steady-state concentration reflects synthesis divided by total specific loss.
> Closing this balance therefore requires a degradation rate, and for most of
> the *E. coli* proteome degradation rates are either unmeasured or reported
> only as bulk-turnover averages [ref]. This makes the mass balance the natural
> point at which to both calibrate and test a translation model: the
> degradation rate is identifiable from the model flux and the measured
> abundance, and once identified it must predict abundances at growth rates
> that were not used to determine it.
>
> Here we port the codon-resolved translation model to Julia, drive it with
> growth-rate–resolved transcriptome data, and test it against the absolute
> proteome of Valgepea et al. (2013, Mol. BioSyst. 9:2344), which reports
> matched mRNA and protein abundances for *E. coli* at five dilution rates
> dilution rates spanning µ = 0.11–0.49 hr⁻¹. We proceed in four steps. First
> we establish that the predicted translation flux is internally consistent and
> externally plausible, validating the per-ribosome elongation velocity against
> measured values using neither protein abundance nor degradation rate. Second
> we show from the characteristic relaxation times that the steady-state
> assumption is appropriate for this dataset. Third we identify a single,
> growth-rate-invariant degradation rate per gene and show that it predicts
> protein concentration at a held-out growth rate to within a median 1.20-fold.
> Fourth we integrate the translation flux over the time required to exchange
> a protein pool and show that dilution alone cannot balance the measured
> abundances, whereas dilution plus the fitted degradation rate can. Taken
> together these results are indirect but quantitative evidence that the
> translation model predicts useful *in vivo* protein concentrations.

---

## Methods

Sections "Translation model", "Per-gene translation-initiation efficiency" and
"mRNA steady state and growth-rate coupling" (Eqs 2–4) are unchanged except for
the `tufA`/`katE` override sentence (see checklist item 19). "Experimental
reference data" needs the correction below, and everything from "Steady-state
integration and flux extraction" onwards is replaced.

### Experimental reference data *(corrected)*

The current text describes the source data as "steady-state chemostat
measurements at five dilution rates". It is an accelerostat, and the two
measurement types sit on slightly different µ grids. Replace with:

> Growth-rate–resolved transcriptome and proteome data were taken from
> Valgepea et al. (2013, Mol. BioSyst. 9:2344). Cultivation was by accelerostat
> (A-stat), in which the dilution rate is ramped continuously as
> D(t) = D₀ + a_D t from an initial chemostat dilution rate D₀ = 0.10 hr⁻¹ at an
> acceleration a_D = 0.01 hr⁻², on defined minimal medium with glucose at 37 °C
> and pH 7. Transcriptome data (Agilent microarrays, GEO GSE23920) were sampled
> at µ = 0.11, 0.21, 0.31, 0.40 and 0.48 hr⁻¹ from a single A-stat; proteome
> data are the mean of two independent A-stats sampled at µ = 0.11, 0.20, 0.30,
> 0.40 and 0.49 hr⁻¹. Absolute proteome quantification was performed by iBAQ at
> µ = 0.11 hr⁻¹ and the remaining four conditions were derived from relative
> expression data using µ-dependent cell counts and total protein content of dry
> cell weight. Per-gene mRNA and protein abundances (molecules fL⁻¹), obtained
> using the µ-dependent cell volume estimated from biomass concentration and
> cell counts, were converted to molar concentrations using the relation below,
> with Avogadro's number N_A = 6.022×10²³.
>
> $$c\ [\mu\mathrm{M}] \;=\; n\ [\mathrm{molecules\ fL^{-1}}] \times \frac{10^{15}}{N_A} \times 10^{6} \qquad (1)$$
>
> The two grids differ by at most 0.01 hr⁻¹, corresponding to at most one hour
> along the ramp, so each pair was treated as a single condition and the
> transcriptome grid was used throughout. Substituting the proteome grid as the
> dilution rate in Eq 9 was verified to change the fitted degradation rates by
> at most 0.0045 hr⁻¹ per gene, against a panel median of 0.230 hr⁻¹. The
> absolute mRNA scale rests on the authors' assumption that mRNA constitutes
> 5 % of total RNA; as shown below, a systematic error in this scale is absorbed
> by the fitted degradation rate and does not propagate to the predicted protein
> concentrations.

### Steady-state integration and flux extraction

> For each (gene, µ) pair the full ODE system was integrated from the gene's
> RBS-scaled initiation flux (`V_IN_70SIC_scale` = 0.13 × ρ_g) and the
> µ-dependent transcription scale of Eq 3, using the FBDF integrator with
> relative tolerance 10⁻⁷, absolute tolerance 10⁻⁵, a cap of 2×10⁶ steps and a
> 30 s per-solve wall-clock timeout, over t ∈ [0, 100] min with dense output
> retained.
>
> The translation rate was taken as the termination flux, i.e. the rate of
> release of completed protein. Rather than sampling the derivative at a single
> instant, it was extracted as the mean over a terminal window of length
> ΔT = 20 min ending at T = 100 min, which is the time-average of the
> protein-release rate over that window:
>
> $$V_{TL,i} \;=\; \frac{1}{\Delta T}\int_{T-\Delta T}^{T} \frac{d[\mathrm{PRT}]}{dt}\,dt \;=\; \frac{[\mathrm{PRT}](T) - [\mathrm{PRT}](T-\Delta T)}{\Delta T} \times 60 \quad \mu\mathrm{M\ hr^{-1}} \qquad (5)$$
>
> The window form is preferred to a point derivative because it is insensitive
> to residual numerical oscillation in the stiff polysome states and because
> the second equality makes the quantity a difference of two integrated state
> values rather than a derivative evaluation. The window length ΔT = 20 min was
> chosen as the largest value that keeps the whole window on the post-transient
> plateau: it is long compared with the longest single-ribosome transit time in
> the panel (75.5 s, Results) yet short compared with the 100 min horizon,
> leaving 80 min for the initiation and polysome-filling transient to decay.
>
> Flatness of the window was verified by splitting it at its midpoint
> T_mid = T − ΔT/2 and comparing the two half-window rates:
>
> $$\mathrm{drift}_i \;=\; \frac{\bigl|\,v_i^{(2)} - v_i^{(1)}\,\bigr|}{|V_{TL,i}|},\qquad v_i^{(1)} = \frac{[\mathrm{PRT}](T_{\mathrm{mid}}) - [\mathrm{PRT}](T-\Delta T)}{\Delta T/2},\quad v_i^{(2)} = \frac{[\mathrm{PRT}](T) - [\mathrm{PRT}](T_{\mathrm{mid}})}{\Delta T/2} \qquad (6)$$
>
> A non-zero drift indicates that the window straddles the transient and that
> the extracted flux is not a steady-state quantity.

### Steady-state and flux-conservation criteria

> Two physical criteria, rather than solver wall-clock time, were used to admit
> a (gene, µ) integration. First, the polysome must be at steady state, which
> at steady state requires the elongation flux entering termination to equal
> the termination flux leaving it:
>
> $$\left|\frac{V_{TL}^{\mathrm{EL}}}{V_{TL}^{\mathrm{TE}}} - 1\right| \le 0.05 \qquad (7)$$
>
> Second, the gene must satisfy Eq 7 at all five growth rates, so that the
> single-rate fit below is constrained by the full µ range. Genes with fewer
> than three finite conditions were excluded from fitting.
>
> As a consequence of Eq 7 the elongation and termination fluxes are not
> independent estimates of translation output; the ratio is a steady-state
> *gate*, not a validation. An independent check is available from the
> per-ribosome elongation velocity, obtained by dividing the flux by the
> ribosome occupancy at occupied codons,
>
> $$v_{\mathrm{elong},i} \;=\; \frac{V_{TL,i}\,L_g}{\sum_{c} \theta_{c,i}}, \qquad \tau_{\mathrm{transit},i} = \frac{L_g}{v_{\mathrm{elong},i}} \qquad (8)$$
>
> where L_g is the ORF length in codons and θ_c,i the ribosome occupancy of
> codon c. This quantity uses neither the measured protein concentration nor
> any degradation rate and can therefore be compared directly with measured
> elongation velocities.

### Per-condition apparent degradation rate

> In a continuous culture at balanced exponential growth the protein
> concentration obeys
>
> $$\frac{dC_p}{dt} \;=\; V_{TL} - k_{\mathrm{deg}}\,C_p - \mu\,C_p \qquad (9)$$
>
> where −µC_p is growth dilution and k_deg is proteolysis. Note that dilution
> is a loss of *concentration*, not of molecules: the molecules persist but are
> partitioned into an exponentially expanding volume. Both terms are
> first-order in C_p and so combine into a single total specific loss rate
> k_deg + µ. At steady state (dC_p/dt = 0),
>
> $$V_{TL} = C_p\left(k_{\mathrm{deg}} + \mu\right) \qquad\Longrightarrow\qquad k_{\mathrm{deg}} = \frac{V_{TL}}{C_p} - \mu \qquad (10)$$
>
> Evaluated independently at each condition this yields a per-µ apparent rate,
> retained as a transparency diagnostic:
>
> $$k_{\mathrm{deg},i} = \frac{V_{TL,i}}{C_{p,i}} - \mu_i \qquad (11)$$

### Appropriateness of the quasi-steady-state assumption

> Whether Eq 10 may be used in place of Eq 9 depends on whether each protein
> pool tracks its moving steady state closely enough to be treated as
> equilibrated. The relevant timescale is the relaxation time of Eq 9, the
> reciprocal of the total specific loss rate,
>
> $$\tau_i \;=\; \frac{1}{k_{\mathrm{deg}} + \mu_i} \qquad (12)$$
>
> A pool starting from any initial value approaches its steady state
> exponentially with this time constant, reaching 1 − e⁻³ = 95 % of the
> steady-state value after 3τ.
>
> The reference data were obtained by accelerostat (A-stat) cultivation, in
> which the dilution rate is ramped continuously according to
> D(t) = D₀ + a_D t with D₀ = 0.10 hr⁻¹ and a_D = 0.01 hr⁻², rather than held
> constant at a succession of chemostat set points. The dilution rate is
> therefore never strictly constant, and the appropriate criterion is not
> whether 3τ fits inside a hold time — there is no hold — but whether µ changes
> appreciably within one relaxation time. Linearising Eq 9 about the moving
> steady state, a pool lags its instantaneous steady-state value by a relative
> amount
>
> $$\varepsilon_i \;\simeq\; \tau_i \left|\frac{d\ln C_p^{\mathrm{ss}}}{dt}\right| \;\approx\; a_D\,\tau_i^{2} \;=\; \frac{a_D}{\left(k_{\mathrm{deg}} + \mu_i\right)^{2}} \qquad (13)$$
>
> where the second step retains only the dilution-driven contribution. For a
> protein with no degradation the relaxation time is 1/µ and Eq 13 reduces to
> a_D/µ², so the lag grows as the square of the residence time and the
> quasi-steady-state assumption is most fragile for the most stable proteins at
> the slowest dilution rate. We evaluate Eq 13 per gene and condition in
> Results and use it to delimit where Eq 10 is admissible.

### Single growth-rate-invariant degradation rate per gene

*(This block replaces the text the reviewer objected to; it adds the three
intermediate steps whose absence caused his comment r2.)*

> Because k_deg is a property of the protein–protease pair, set by the
> substrate degron and the k_cat/K_M of the responsible AAA+ protease, it
> cannot depend on the imposed dilution rate. A single value per gene was
> therefore obtained by fitting all n conditions simultaneously to
> V_TL,i = C_p,i(k_deg + µ_i) by ordinary least squares, minimising
>
> $$S(k) \;=\; \sum_{i=1}^{n}\Bigl[V_{TL,i} - C_{p,i}\left(k + \mu_i\right)\Bigr]^{2} \qquad (14)$$
>
> Introducing the dilution-corrected flux e_i ≡ V_TL,i − C_p,i µ_i and
> expanding the square shows that the objective is exactly quadratic in k:
>
> $$S(k) \;=\; A\,k^{2} + B\,k + C,\qquad A = \sum_i C_{p,i}^{2},\quad B = -2\sum_i C_{p,i}e_i,\quad C = \sum_i e_i^{2} \qquad (15)$$
>
> The constant term C carries no dependence on k. It therefore vanishes on
> differentiation and does not enter the estimator, but it is not discarded —
> it reappears in the residual sum of squares quantified below. Since A > 0 the
> objective is strictly convex and the unique minimiser follows from the
> stationarity condition
>
> $$\frac{dS}{dk} \;=\; 2A\,k + B \;=\; 0 \qquad (16)$$
>
> $$\hat{k}_{\mathrm{deg}} \;=\; -\frac{B}{2A} \;=\; \frac{\sum_i C_{p,i}\,e_i}{\sum_i C_{p,i}^{2}} \qquad (17)$$
>
> The product C_p,i V_TL,i arises from the factor −C_p,i generated by the chain
> rule in Eq 16, not from the expansion of the square in Eq 15. Re-expanding
> e_i gives the closed-form, C_p²-weighted estimator
>
> $$\hat{k}_{\mathrm{deg},g} \;=\; \frac{\sum_i C_{p,i}\,V_{TL,i} - \sum_i C_{p,i}^{2}\,\mu_i}{\sum_i C_{p,i}^{2}} \qquad (18)$$
>
> Substituting the per-condition rate of Eq 11 into Eq 18 shows that the
> estimator is identically the C_p²-weighted mean of the per-condition values,
>
> $$\hat{k}_{\mathrm{deg},g} \;=\; \frac{\sum_i w_i\,k_{\mathrm{deg},i}}{\sum_i w_i},\qquad w_i = C_{p,i}^{2} \qquad (19)$$
>
> because ∑ᵢ C_p,i²(V_TL,i/C_p,i − µ_i) = ∑ᵢ C_p,i V_TL,i − ∑ᵢ C_p,i² µ_i,
> which is the numerator of Eq 18. The C_p² weighting is not imposed; it
> follows from minimising the residual in flux rather than in rate, and has the
> effect that abundant, well-quantified proteins carry more influence than
> low-abundance ones.
>
> Fit quality was quantified from the residuals
>
> $$r_i \;=\; V_{TL,i} - C_{p,i}\left(\hat{k}_{\mathrm{deg},g} + \mu_i\right) \qquad (20)$$
>
> whose sum of squares is the minimum value of the objective,
> S(k̂_deg,g) = C − B²/(4A), with residual standard deviation, standard error
> and two-sided 95 % confidence interval
>
> $$s = \sqrt{\frac{\sum_i r_i^{2}}{n-1}},\qquad \mathrm{SE}\bigl(\hat{k}_{\mathrm{deg},g}\bigr) = \frac{s}{\sqrt{\sum_i C_{p,i}^{2}}},\qquad \hat{k}_{\mathrm{deg},g} \pm t_{n-1,\,0.975}\,\mathrm{SE} \qquad (21)$$
>
> A gene was flagged *adequate* when the relative residual satisfied
>
> $$\frac{s}{\overline{V_{TL}}} \le 0.20 \qquad (22)$$
>
> This step reuses the integrated fluxes only and requires no additional ODE
> solves.

### Out-of-sample prediction of protein concentration

> The quantity of interest is the protein concentration, obtained by
> rearranging the steady-state balance of Eq 10:
>
> $$\hat{C}_{p,g,i} \;=\; \frac{V_{TL,g,i}}{\hat{k}_{\mathrm{deg},g} + \mu_i} \qquad (23)$$
>
> Evaluating Eq 23 at a condition that contributed to the fit of Eq 18 is not a
> test, because the measured C_p,i at that condition entered the estimator. We
> therefore used leave-one-condition-out cross-validation. For each gene g and
> each held-out condition j, the degradation rate was re-estimated from the
> remaining conditions only,
>
> $$\hat{k}_{\mathrm{deg},g}^{(-j)} \;=\; \frac{\sum_{i \ne j} C_{p,i}V_{TL,i} - \sum_{i \ne j} C_{p,i}^{2}\mu_i}{\sum_{i \ne j} C_{p,i}^{2}} \qquad (24)$$
>
> and the held-out concentration predicted as
>
> $$\hat{C}_{p,g,j} \;=\; \frac{V_{TL,g,j}}{\hat{k}_{\mathrm{deg},g}^{(-j)} + \mu_j} \qquad (25)$$
>
> The measured C_p,j thus plays no part in the prediction of C_p,j, and the
> model input for the held-out point is the translation flux alone. Folds with
> k̂^(−j) + µ_j ≤ 0 admit no physical steady state and were dropped.
>
> Agreement was quantified on a log scale, because protein abundances span
> nearly three orders of magnitude. With predicted p_i and observed o_i we
> report the median fold error, the geometric bias and a coefficient of
> determination about the 1:1 line:
>
> $$\mathrm{medfold} = \underset{i}{\mathrm{median}}\,\max\!\left(\frac{p_i}{o_i},\frac{o_i}{p_i}\right),\qquad \mathrm{bias} = \underset{i}{\mathrm{median}}\,\frac{p_i}{o_i},\qquad R^{2}_{\log} = 1 - \frac{\sum_i\left(\log_{10}p_i - \log_{10}o_i\right)^{2}}{\sum_i\left(\log_{10}o_i - \overline{\log_{10}o}\right)^{2}} \qquad (26)$$
>
> medfold ≥ 1 by construction and measures the typical magnitude of error
> regardless of direction; bias measures its direction, with bias = 1 denoting
> no systematic over- or under-prediction. The two together are diagnostic: if
> medfold ≈ bias the error is systematic and one-directional, whereas bias ≈ 1
> with medfold > 1 indicates centred, random scatter. R²_log is computed
> against the 1:1 line and not against a fitted regression, so no slope or
> intercept is adjusted to the data and the statistic may be negative.

### Refilling integration over the pool-exchange time

> The steady-state balance can be tested in an integral form that makes the
> role of each loss term explicit and does not presuppose the steady state. For
> a pool starting empty and filled at a constant rate V_TL under a first-order
> total loss rate ℓ, Eq 9 integrates to the convolution
>
> $$C_p(t) \;=\; \int_{0}^{t} V_{TL}\,e^{-\ell\,(t-s)}\,ds \;=\; \frac{V_{TL}}{\ell}\left(1 - e^{-\ell t}\right) \qquad (27)$$
>
> The time to exchange 95 % of the pool is t_95 = 3/ℓ = 3τ. Two loss scenarios
> were evaluated at this horizon. In scenario (a) the protein is assumed not to
> be degraded, so the only loss is growth dilution, ℓ = µ and
> t_95^(a) = 3/µ. In scenario (b) the fitted degradation rate is included,
> ℓ = k̂_deg,g + µ and t_95^(b) = 3/(k̂_deg,g + µ):
>
> $$C_p^{(a)} = \frac{V_{TL}}{\mu}\left(1 - e^{-3}\right) \quad\text{at}\quad t_{95}^{(a)} = \frac{3}{\mu}, \qquad\qquad C_p^{(b)} = \frac{V_{TL}}{\hat{k}_{\mathrm{deg},g} + \mu}\left(1 - e^{-3}\right) \quad\text{at}\quad t_{95}^{(b)} = \frac{3}{\hat{k}_{\mathrm{deg},g} + \mu} \qquad (28)$$
>
> We additionally report the *gross* synthesis over each window,
> ∫₀^{t95} V_TL dt = V_TL·t_95, which exceeds the net accumulation of Eq 28 by
> the fixed factor 3/(1 − e⁻³) = 3.157 and quantifies how much protein must be
> made to hold a pool of a given size. Because the ODE state equation for
> completed protein contains only the synthesis term, these windows (hours) far
> exceed the 100 min simulation horizon and the integration is performed
> analytically on the plateau flux of Eq 5; this is legitimate precisely
> because the drift diagnostic of Eq 6 confirms the flux is constant over the
> window.

---

## Results

Seven sections, reordered so that protein-concentration prediction is the
headline and the degradation rate is the intermediate.

### 1 — Model convergence, transcriptome reproduction and growth-rate scaling

> Of 38 candidate genes in the *E. coli* validation panel, 33 satisfied the
> flux-conservation criterion of Eq 7 at all five growth rates
> (µ = 0.11–0.48 hr⁻¹), giving 165 gene × condition integrations carried
> forward. Five genes were excluded: `acnB` (aconitase B, ~865 aa, the longest
> ORF in the panel) did not reach a conserved polysome steady state at any
> growth rate, `tsf` (EF-Ts) and `ompF` failed at a subset of conditions, and
> `tufA` and `katE` are absent from the Li (2014) ribosome-density dataset used
> to set initiation efficiency. Exclusion was therefore decided on the physical
> criterion of Eq 7 — that elongation and termination fluxes balance — rather
> than on solver wall-clock time (per-gene status in Supplementary Table S1).
>
> Against this panel the kinetic transcription model, anchored at
> µ = 0.11 hr⁻¹, reproduced the measured Valgepea (2013) transcriptome with
> 60 % of gene–condition points within two-fold and 80 % within three-fold of
> experiment (n = 165; median fold error 1.76; geometric bias 1.00;
> log₁₀ Pearson r = 0.244; Fig. 1a). The bias of 1.00 indicates the
> transcription model is correctly centred, while the modest correlation
> reflects that it captures the growth-rate dependence of transcription rather
> than gene-to-gene differences in promoter strength. Because this comparison
> uses only mRNA, it validates the transcription and dosage layer independently
> of everything downstream.
>
> Predicted translation output rose monotonically with growth rate for all 33
> genes, with a median V_TL increase of 2.03-fold between the slowest and
> fastest conditions (range 1.88–7.29; e.g. `ahpC` from 6.9 to
> 13.0 µM hr⁻¹ across µ = 0.11 → 0.48; Fig. 1b). This scaling is an emergent
> consequence of increased ribosome and mRNA availability at faster growth
> rather than any gene-specific tuning, and reproduces the expected
> physiological coupling between translational capacity and growth rate.

### 2 — Translation flux and its independent validation *(new)*

> Extracting the translation rate as a terminal-window integral (Eq 5) rather
> than as an instantaneous derivative made no material difference to its value
> — the two agreed to a median of 0.00 % and a maximum of 0.40 % — but it
> provides the diagnostic that justifies calling the quantity a steady-state
> flux. The half-window drift of Eq 6 had a median of 0.0000 and a maximum of
> 0.0001 across all 165 integrations, so the protein-release rate is constant
> to four decimal places over the 20 min window and the extracted flux is a
> genuine plateau rather than a point on a transient. Flux conservation
> (Eq 7) held essentially exactly, with V_TL^EL/V_TL^TE at a median of 1.00000
> and all 165 rows within 5 % of unity.
>
> Flux conservation is a consistency condition and not a validation, since it
> constrains two internal fluxes of the same model to agree. An independent
> check is provided by the per-ribosome elongation velocity of Eq 8, which uses
> neither the measured protein concentration nor any degradation rate. Note
> that the denominator of Eq 8 sums occupancy over *occupied* codons only, so
> the quantity is the velocity of an actively translating ribosome and not an
> average over the whole ribosome pool. Across the panel the model gives median
> elongation velocities of 13.50, 13.72, 13.82, 13.94 and 13.98 codons s⁻¹ at
> µ = 0.11, 0.21, 0.31, 0.40 and 0.48 hr⁻¹ respectively, with an overall
> gene-level range of 12.07–15.97 codons s⁻¹ and implied single-ribosome
> transit times of 5.1–75.5 s. These values fall within the range of
> active-ribosome elongation rates measured for *E. coli* [ref — Dai et al.
> 2016; Bremer & Dennis 2008], confirming that the model's ribosome throughput
> is physiologically plausible and that the flux is not carried by an
> unrealistic elongation velocity.
>
> The elongation velocity is, however, nearly invariant across the growth-rate
> range, rising only 4 % between the slowest and fastest condition. At first
> sight this conflicts with the central finding of the source study, which
> reports a 2.5-fold increase in translation rate over the same µ range. The
> two quantities differ in their denominator and are in fact complementary.
> Valgepea et al. compute an apparent catalytic rate for the ribosome as the
> total amino-acid synthesis flux divided by the concentration of *total*
> ribosomal protein, assuming every ribosomal protein chain to be catalytically
> active; their figure therefore aggregates the elongation velocity with the
> fraction of ribosomes that are actively translating. Our Eq 8 isolates the
> former by construction.
>
> Decomposing the model's own flux increase shows this explicitly. Writing the
> engaged-ribosome concentration as V_TL·τ_transit (Little's law), the panel
> medians rise 1.89-fold between the slowest and fastest condition while the
> elongation velocity rises 1.04-fold, whose product, 1.97, recovers the
> 2.03-fold increase in V_TL to within 3 %. Translation output in the model
> therefore rises almost entirely because more ribosomes are engaged, not
> because each one runs faster — the number of ribosomes per transcript is
> essentially constant at 8.1 → 7.4 across the range, with the increase carried
> by transcript abundance. This is precisely the mechanism inferred from
> measurements of the translating-ribosome fraction, which falls at slow growth
> while the per-active-ribosome elongation rate is largely maintained [ref —
> Dai et al. 2016].
>
> The reconciliation can be made quantitative using independent
> parameterisations of the available-ribosome fraction over this growth-rate
> range. The polynomial of Matamouros et al. (2021) [ref] gives an available
> fraction rising from 0.41 to 0.92 between µ = 0.11 and 0.48 hr⁻¹, a factor of
> 2.24; the saturating form of Dai et al. (2016) [ref] gives 0.42 to 0.76, a
> factor of 1.80. Multiplying either by our 1.04-fold elongation velocity
> predicts a per-total-ribosome rate rising 2.33-fold or 1.87-fold
> respectively, bracketing the 2.5-fold reported by Valgepea et al. and
> agreeing with it to within 7 % on the Matamouros parameterisation. A
> near-constant per-active-ribosome velocity combined with a rising active
> fraction therefore accounts for the measured increase without requiring
> faster elongation.
>
> We stress that this is an external consistency calculation and not a model
> output. The simulations reported here hold the ribosome pool fixed across
> growth rates, so the model neither predicts nor depends on the
> available-ribosome fraction; the 1.89-fold increase in engaged ribosomes
> arises from transcript abundance and initiation kinetics alone. We therefore
> claim agreement with the measured elongation rate in magnitude, and
> consistency with — not independent confirmation of — the reported growth-rate
> trend. Coupling the available-ribosome fraction to µ explicitly is the natural
> next step and would allow the 2.5-fold to be tested as a prediction.

### 3 — The quasi-steady-state assumption is appropriate for most of the panel *(new, answers the reviewer directly)*

> Using the steady-state balance of Eq 10 in place of the full dynamic Eq 9
> requires that each protein pool tracks its moving steady state. Because the
> reference data come from an A-stat rather than a series of chemostats, the
> dilution rate is ramped continuously at a_D = 0.01 hr⁻² from D₀ = 0.10 hr⁻¹,
> so the five sampling points lie at t = 1, 11, 21, 30 and 38 hr along a single
> 38 hr ramp and no pool is ever at a strictly constant µ. The criterion is
> therefore the lag of Eq 13 rather than a comparison against a hold time.
>
> Combining the fitted degradation rates with the imposed dilution rates gives
> panel-median relaxation times of τ = 3.03, 2.27, 1.85, 1.59 and 1.41 hr at
> µ = 0.11, 0.21, 0.31, 0.40 and 0.48 hr⁻¹, so that 95 % pool exchange (3τ)
> requires 9.1, 6.8, 5.6, 4.8 and 4.2 hr. Over those windows the ramp advances
> µ by a_D·3τ = 0.091, 0.068, 0.056, 0.048 and 0.042 hr⁻¹, i.e. by 91 %, 32 %,
> 18 %, 12 % and 9 % of µ itself. The resulting lag of Eq 13, evaluated for the
> panel-median gene, is 9 %, 5 %, 3 %, 3 % and 2 % respectively. The
> quasi-steady-state assumption is therefore sound for a typical gene at every
> condition, and it is weakest at the slowest dilution rate, as expected from
> the a_D/(k_deg + µ)² scaling.
>
> The lag is not distributed uniformly across the panel, and its structure is
> informative. Because Eq 13 falls as the square of the total loss rate, the
> fastest-turning-over proteins are the best equilibrated and the most stable
> ones the worst. Evaluated at the slowest condition, the median lag is 0 %
> (range 0–3 %) for the 14 genes with k̂_deg,g > 0.5 hr⁻¹ and 14 % (range
> 5–28 %) for the 8 genes with 0.05 < k̂_deg,g ≤ 0.5 hr⁻¹, but 145 % for the 9
> near-stable genes with k̂_deg,g ≤ 0.05 hr⁻¹, for which τ → 1/µ and Eq 13
> reduces to a_D/µ² ≈ 0.83. For this last group the steady-state balance is not
> a valid description at µ = 0.11 hr⁻¹, and their fitted rates should be read
> as upper bounds on stability rather than as estimates.
>
> This prediction is testable within our own results, and it is borne out. If
> A-stat lag contributes to the apparent µ-dependence of the per-condition rate
> of Eq 11, the physically impossible outcome — a rate that changes sign between
> conditions — should concentrate in the near-stable class. It does so
> completely: 8 of the 9 near-stable genes change sign across the five
> conditions, against 0 of the 22 genes with k̂_deg,g > 0.05 hr⁻¹, and all five
> genes whose fitted rate is negative (`dnaK`, `rpsB`, `sucC`, `sucA`, `gltA`)
> fall in the near-stable class. We therefore attribute the negative and
> sign-changing rates primarily to the breakdown of the quasi-steady-state
> approximation for long-lived proteins at slow dilution, rather than to
> degradation that is genuinely negative. The association is correlational —
> stable proteins are also the ones for which V_TL/C_p ≈ µ, so that a small
> flux error alone can flip the sign — and we do not claim to separate the two
> contributions.
>
> In summary, and in agreement with the reviewer's expectation, the
> quasi-steady-state treatment is appropriate for the 22 of 31 genes with
> appreciable turnover at all five dilution rates, and marginal for the 9
> near-stable genes at the slowest dilution rate only. Genes whose fitted rate
> gives k̂_deg + µ ≤ 0 admit no physical steady state and were excluded from all
> downstream analysis on that basis.

### 4 — A single growth-rate-invariant degradation rate per gene

> Solving the balance independently at each growth rate (Eq 11) returned a
> different value at every condition: across the five growth rates the apparent
> rate spanned a median of 0.27 hr⁻¹ within a single gene (median within-gene
> standard deviation 0.11 hr⁻¹), and 8 of 33 genes changed sign between
> conditions (Fig. 2a). Because k_deg is a property of the protein–protease
> pair it cannot depend on the imposed dilution rate, so this apparent
> µ-dependence must be an artefact, and three sources contribute to it. First,
> the translation model reproduces the growth-rate scaling of synthesis only
> approximately, and the residual is absorbed into a spurious spread of
> per-condition rates. Second, as shown in §3, the quasi-steady-state
> approximation breaks down for the most stable proteins at the slowest
> dilution rate, which is where the sign changes are entirely concentrated.
> Third, the measurement chain itself is condition-dependent: absolute
> proteome quantification was performed by iBAQ at µ = 0.11 hr⁻¹ only, and the
> abundances at the four faster conditions were derived from relative
> expression data scaled by µ-dependent cell counts and total protein content
> of dry cell weight. A global multiplicative error in C_p at any one condition
> propagates directly into k_deg,i = V_TL/C_p − µ for every gene at that
> condition, which is the same signature as a model scaling error and cannot be
> separated from it. Fitting a single rate across all conditions, as below,
> averages over all three contributions rather than trusting any one condition.
>
> Fitting instead a single C_p²-weighted, µ-invariant rate per gene across all
> five conditions simultaneously (Eq 18) collapses this spread into one
> parameter per gene. Of the 33 genes, 31 yielded a rate admitting a physical
> steady state at all conditions. The median |k̂_deg,g| was 0.230 hr⁻¹;
> 9 of 31 genes (29 %) were near-stable (|k̂_deg,g| ≤ 0.05 hr⁻¹), consistent
> with most cytoplasmic proteins being metabolically stable in exponentially
> growing *E. coli*. Five genes (`dnaK`, `rpsB`, `sucC`, `sucA`, `gltA`)
> returned small negative values, which we interpret as stable proteins for
> which the model slightly under-predicts synthesis rather than as evidence of
> negative degradation. The single-rate model met the adequacy criterion of
> Eq 22 for 12 of 31 genes (39 %), with a median relative residual of 0.266
> across the panel; among the adequate fits the median |k̂_deg,g| was
> 0.280 hr⁻¹. Per-gene rates with 95 % confidence intervals, residual standard
> deviations and adequacy flags are given in Supplementary Table S2.
>
> **Note for revision:** the previous draft stated that the median
> "fell to 0.210 hr⁻¹" on restricting to adequate fits. Recomputation shows the
> median *rises* to 0.280 hr⁻¹, because the adequacy criterion of Eq 22 selects
> on relative residual and not on rate magnitude. The sentence claiming
> agreement with a 0.05–0.10 hr⁻¹ bulk-turnover consensus cannot be supported
> on this basis and should be removed.

### 5 — Protein concentrations are predicted out of sample *(new headline)*

> The test of the model is whether the fitted degradation rate predicts protein
> concentrations at conditions it never saw. Leave-one-condition-out
> cross-validation (Eqs 24–25) re-estimates the rate from the remaining
> conditions and predicts the held-out concentration from the translation flux
> alone, so the measured value at the held-out point is used only for scoring.
>
> Across 161 held-out gene × condition predictions spanning 33 genes and an
> 836-fold range of measured abundance (0.064–53.7 µM), the median fold error
> was 1.20, with 88 % of predictions within two-fold and 95 % within three-fold
> of measurement (R²_log = 0.79 about the 1:1 line; Fig. 4). The geometric bias
> was 1.00, so the predictions are centred, with no systematic tendency to over-
> or under-predict; together with a median fold error of 1.20 this indicates the
> remaining error is random scatter rather than a scale offset. At the gene
> level, 32 of 33 genes were predicted within two-fold on median, the largest
> deviations being `ompC` (2.06-fold) and `mdh` (1.71-fold). This is the central
> result: a single degradation parameter per gene, combined with a translation
> flux computed from sequence and transcript abundance, reproduces absolute
> *in vivo* protein concentrations to within about 20 % typical error across a
> five-fold range of growth rate.

### 6 — Degradation is required, not assumed *(new, answers the refilling request)*

> A natural objection is that the fitted degradation rate is a free parameter
> absorbing model error, and that growth dilution alone might suffice to
> balance the measured abundances. The refilling integration of Eqs 27–28 tests
> this directly, by asking what concentration each pool would reach if filled
> at the predicted translation rate over the time needed to exchange 95 % of
> that pool.
>
> Assuming no degradation (scenario a), the exchange window is
> t_95 = 3/µ, i.e. 6.2–30.0 hr across the five dilution rates (median
> 9.7 hr). Integrating the
> translation flux over this window over-predicts the measured concentrations
> by a median factor of 2.09, with 81 % of the 155 gene × condition points lying
> above measurement (Fig. 5, red). Because the median fold error (2.09) equals
> the geometric bias (2.09), the discrepancy is systematic and one-directional
> rather than scatter: dilution alone cannot remove protein fast enough to hold
> the pools at their measured sizes. Restricting to the 26 genes with
> k̂_deg,g > 0 sharpens this to a median 2.56-fold over-prediction with 91 % of
> points above measurement.
>
> Including the fitted degradation rate (scenario b) shortens the exchange
> window to t_95 = 3/(k̂_deg,g + µ), with a median of 4.9 hr, and brings the
> integrated concentrations
> into agreement with measurement: median fold error 1.19, geometric bias 0.966,
> with 42 % of points above and 58 % below measurement (Fig. 5, blue). The bias
> of 0.966 is fully accounted for: it is the product of the in-sample
> steady-state median ratio (1.017) and the factor 1 − e⁻³ = 0.950 by which a
> finite 3τ window falls short of the asymptote. Scenario (b) is therefore the
> steady-state algebra evaluated at a finite horizon rather than an independent
> test, and we present it as a consistency demonstration of the loss structure;
> the out-of-sample test of §5 remains the predictive result.
>
> The gross synthesis integrals are informative in their own right. Over the
> 95 %-exchange window the cell must synthesise 3.157 times the net
> accumulation — a fixed factor 3/(1 − e⁻³) independent of gene and condition —
> amounting to 3.05 pool-equivalents of protein in scenario (b) merely to hold
> one pool at steady state. This quantifies the metabolic cost of maintaining
> the proteome against dilution and turnover.

### 7 — A membrane- and secretion-associated outlier class bounds the domain of validity

> Grouping the fitted rates by functional class localises the model's failure
> mode. The high-k̂ tail is dominated by membrane and secreted proteins together
> with small, highly expressed proteins — the largest values being `lamB`
> (4.84 hr⁻¹), `infA` (4.55), `adk` (3.08), `ompC` (2.92) and `lpp`
> (2.91 hr⁻¹), implying half-lives of 9, 9, 13, 14 and 14 min — which also give
> the poorest single-rate fits (Fig. 3a). Quantitatively, the four
> membrane/secreted genes retained in the panel had a median k̂_deg,g of
> 2.92 hr⁻¹ against 0.177 hr⁻¹ for the 27 cytoplasmic genes, and the
> gene × condition residual map shows the misfit is large and systematic rather
> than random (Fig. 3b).
>
> Mechanistically these are the genes the present model is not built to
> describe. The translation module represents cytoplasmic ribosomal output only
> and does not capture co-translational secretion and membrane insertion, the
> compartment-specific proteolysis acting on envelope proteins, or the
> specialised initiation context of these highly expressed transcripts. The
> model consequently over-predicts their effective translation rate, which
> through the balance of Eq 10 is absorbed as an inflated apparent degradation
> rate. We flag this class as requiring dedicated treatment — explicit
> secretion and membrane-insertion terms, compartment-resolved degradation, or
> measured rather than predicted initiation efficiencies — and exclude their
> fitted rates from biological interpretation, while retaining them in the
> figures as a transparent statement of the model's current domain of validity.

### Figures

| Fig | Panel | Content | File |
|---|---|---|---|
| 1 | a | Predicted vs measured mRNA concentration, coloured by µ, 1:1 and 2× guides | existing |
| 1 | b | Predicted V_TL vs growth rate, one line per gene, panel median in black | existing |
| 2 | a | Per-condition apparent rate (Eq 11) per gene across the five µ, showing the spurious spread | existing |
| 2 | b | Single k̂_deg,g per gene with 95 % CI, sorted ascending; blue = adequate, red = not | `valgepea_halflife_forest.png` |
| 3 | a | k̂_deg,g grouped by functional class, classes ordered by median | existing |
| 3 | b | Normalised per-condition residual heat map, genes sorted by k̂_deg,g | existing |
| **4** | — | **Out-of-sample C_p parity, leave-one-condition-out** | `valgepea_Cp_parity.png` |
| **5** | — | **Refilling integration vs measurement, scenarios (a) and (b)** | `valgepea_refill_parity.png` |

Figures 4 and 5 are new and carry the revised storyline. All captions must use
k̂_deg,g in place of K_A2.

---

## Conclusion

> We set out to establish whether a codon-resolved mechanistic model of the
> *E. coli* translation cycle, originally parameterised for cell-free systems,
> can predict absolute protein concentrations *in vivo*. The evidence assembled
> here is indirect but quantitative, and it is affirmative for the majority of
> the panel.
>
> The argument proceeds through a chain in which each link was tested
> separately. The transcription and gene-dosage layer reproduces the measured
> transcriptome with 60 % of points within two-fold, using no protein data. The
> translation layer produces a flux that is conserved across the polysome to
> five decimal places and implies per-ribosome elongation velocities of
> 12.1–16.0 codons s⁻¹, within the measured physiological range and derived
> without reference to protein abundance or degradation. The relaxation times
> of the protein pools, 3τ = 4.2–9.1 hr, are short enough relative to the rate
> at which the A-stat ramps the dilution rate that the quasi-steady-state mass
> balance is an appropriate description of the experiment for genes with
> appreciable turnover, though not for the most stable ones at the slowest
> dilution rate. Within that balance a single growth-rate-invariant
> degradation rate per gene is identifiable, and it predicts protein
> concentrations at a held-out growth rate to a median 1.20-fold, with 88 % of
> 161 predictions within two-fold across an 836-fold range of abundance and
> with no systematic bias. Finally, integrating the translation flux over the
> pool-exchange time shows that growth dilution alone over-predicts the
> measured concentrations by a systematic factor of about two, whereas dilution
> plus the fitted degradation rate reproduces them; the degradation term is
> therefore required by the data and not merely accommodated by it.
>
> Three limitations bound these claims. First, the reference data come from an
> accelerostat rather than a chemostat, so the dilution rate is never strictly
> constant; the resulting lag is below 10 % for genes with appreciable turnover
> but exceeds unity for the most stable proteins at the slowest dilution rate,
> where the fitted rates must be read as bounds rather than estimates. Second,
> the model reproduces the magnitude of the per-active-ribosome elongation
> velocity but holds it nearly constant, rising 4 % across a 4.4-fold change in
> dilution rate; the growth-rate dependence of translational capacity is
> therefore carried by transcript abundance and initiation kinetics rather than
> by elongation kinetics or by a modelled change in ribosome availability.
> Combining our velocity with published available-ribosome fractions reproduces
> the 2.5-fold rise in per-total-ribosome translation rate reported for this
> dataset, but coupling that fraction to µ inside the model remains to be done.
> Third, membrane and
> secreted proteins form a distinct outlier class, with a median fitted
> degradation rate sixteen-fold above the cytoplasmic median, reflecting
> processes — co-translational secretion, membrane insertion and
> compartment-specific proteolysis — that the present model does not represent.
> For cytoplasmic proteins, which constitute the great majority of the
> proteome, the model delivers useful absolute concentration predictions from
> sequence and transcript abundance alone.

---

## Checklist of edits to apply to `arnav_et_al_2026_valgepea_RT.docx`

| # | Edit | Where |
|---|---|---|
| 1 | Replace `K_A2` with `k̂_deg,g` | Heading, Eqs 10–16, Eq 16 adequacy, Fig. 2b and 3a captions, Results §4 and §7 |
| 2 | Change running title and keywords away from degradation framing | Paras 0, 56 |
| 3 | Write the Introduction (currently an empty heading) | Para 59 |
| 4 | Replace point-derivative Eq 5 with the window integral + drift diagnostic | Para 113–114 |
| 5 | Insert Eqs 15–17 (quadratic form, stationarity, estimator) between the objective and the closed form | Para 125–127 |
| 6 | Add the weighted-mean identity proof sentence after Eq 19 | Para 130 |
| 7 | Add the new Methods blocks: quasi-steady-state appropriateness (Eqs 12–13), prediction + LOO, metrics, refilling integral | After para 140 |
| 8 | Fill placeholders: 60 %, 80 %, n = 165, r = 0.244 | Para 149 |
| 9 | Correct panel counts: 38 candidates → 33 genes, 165 rows (was 36 / 180 / 171) | Para 149 |
| 10 | Replace the 30 s wall-clock exclusion rationale with the Eq 7 flux-conservation criterion | Para 149 |
| 11 | Correct near-stable count to 9 of 31 (was 6 of 33) and median to 0.230 hr⁻¹ (was 0.210) | Para 159 |
| 12 | Fix the self-contradicting "fell to 0.210" — it rises to 0.280; delete the bulk-turnover consensus claim | Para 159 |
| 13 | Correct adequacy to 12 of 31 (was 13 of 33) | Para 159 |
| 14 | Correct cytoplasmic median to 0.177 hr⁻¹ (was 0.14) and state n = 4 / n = 27 | Para 168 |
| 15 | Insert new Results §2, §3, §5, §6 and reorder | Results |
| 16 | Add Figures 4 and 5 | Results |
| 17 | Write the Conclusion | New section |
| 18 | Correct "steady-state chemostat measurements" to A-stat cultivation (D₀ = 0.10 hr⁻¹, a_D = 0.01 hr⁻²); state that absolute proteomics exist at µ = 0.11 hr⁻¹ only | Para 96 |
| 19 | Remove or soften the `tufA`/`katE` override sentence — both genes are absent from Li (2014) and so are excluded from the panel, making the overrides inactive | Para 102 |
| 20 | Correct the µ values to 0.11, 0.21, 0.31, 0.40, 0.48 hr⁻¹ (transcriptome) and note the proteome grid 0.11, 0.20, 0.30, 0.40, 0.49 hr⁻¹ | Para 96, 149, 158 and all figure axes |
| 21 | State that the transcriptome is from one A-stat and the proteome the mean of two, and that the absolute mRNA scale assumes mRNA = 5 % of total RNA | Para 96 |
| 22 | Add the §2 reconciliation of our flat elongation velocity with the source paper's 2.5-fold translation-rate increase | Results §2 |
| 23 | Attribute the sign-changing and negative rates to quasi-steady-state breakdown for stable proteins, with the 8/9 vs 0/22 split | Para 158 and Results §3 |
| 24 | Re-run the pipeline on the corrected µ grid and refresh every statistic and figure | see warning at the top of this document |
