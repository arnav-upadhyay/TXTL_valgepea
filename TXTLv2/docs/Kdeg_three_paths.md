# Three Ways to Get **One K_deg per Gene**

> **Audience:** Anyone — reviewer, lab-mate, your future self.
> **Goal:** Understand exactly what each of the three K_deg cells in `src/main.ipynb` does, what equation it solves, what its number actually *means*, and when to trust it.

The reviewer asked one simple thing:

> *"For each gene, give me **one** K_deg that is consistent across **all** growth rates."*

That sentence has at least three honest interpretations. We implement all three, plot them side-by-side, and let the data tell us which one to trust.

---

## 1.  Common notation (used by all three paths)

For each gene `g` we have measurements at `n_µ = 5` chemostat growth rates `µ_i` (i = 1 … 5; A-stat data of Valgepea 2013):

| Symbol            | Meaning                                              | Units    |
|-------------------|------------------------------------------------------|----------|
| `µ_i`             | imposed growth rate at condition *i*                 | hr⁻¹     |
| `Cp,i`            | measured protein concentration                       | µM       |
| `mRNA_i`          | measured mRNA concentration                          | µM       |
| `V_TL,i`          | translation rate (model output: `V_TL_TE = du[PRT]`) | µM · hr⁻¹|
| `K_deg`           | the **single** µ-invariant degradation rate we want  | hr⁻¹     |

The bedrock equation is the **steady-state mass balance** for total protein in a chemostat
(production − degradation − dilution = 0):

$$
\boxed{\;\dfrac{d C_p}{dt} = V_{TL} \;-\; K_{deg}\,C_p \;-\; \mu\,C_p \;=\; 0\;}
\;\;\Longrightarrow\;\;
V_{TL,i} \;=\; C_{p,i}\,\bigl(K_{deg} + \mu_i\bigr)
\quad\text{for every } i.
$$

If the reviewer's hypothesis ("one K_deg explains all 5 conditions") were exactly true, the **per-condition empirical rate**

$$
K_{deg}^{\,emp,i} \;\equiv\; \dfrac{V_{TL,i}}{C_{p,i}} - \mu_i
$$

would give the *same* number for all `i`. In real data it doesn't — so we need a least-squares answer. The three paths differ in *how* they take that least-squares answer.

---

## 2.  Path A2 — Cp²-weighted single K_deg  (statistical, fast)

**Cell:** *Path A2 — Cp²-weighted single K_deg per gene* (notebook cell 4)
**Outputs:** `data/output/Kdeg_pathA2_single.csv`, `Kdeg_pathA2_forest.png`, Julia variable `pathA2_df`

### 2.1 Equation

We minimise the sum of *squared mass-balance residuals*:

$$
K_{A2}\;=\;\arg\min_{K}\;\sum_{i=1}^{n_\mu}\Bigl[\,V_{TL,i} \;-\; C_{p,i}\,(K + \mu_i)\Bigr]^{2}.
$$

This is a 1-parameter least-squares problem with a closed-form solution:

$$
\boxed{\;K_{A2}\;=\;\dfrac{\displaystyle\sum_i C_{p,i}\,V_{TL,i} \;-\; \sum_i C_{p,i}^{\,2}\,\mu_i}{\displaystyle\sum_i C_{p,i}^{\,2}}\;}
$$

### 2.2 Plain English

`K_A2` is just a **Cp²-weighted mean** of the per-condition empirical rates `K_deg^{emp,i}`. Conditions where the protein concentration `Cp` is high get more weight (those have the best signal-to-noise). It is the **literal least-squares answer to the reviewer's question** when we don't touch the model.

### 2.3 Standard error & 95 % CI

With one fitted parameter and `n_µ = 5` observations we have `n_µ − 1 = 4` degrees of freedom. Let `r_i = V_TL,i − Cp,i (K_A2 + µ_i)` be the residuals. Then

$$
s_{A2}^{2} \;=\; \dfrac{1}{n_\mu - 1}\sum_i r_i^{\,2},
\quad
\mathrm{SE}(K_{A2}) \;=\; \dfrac{s_{A2}}{\sqrt{\sum_i C_{p,i}^{\,2}}},
\quad
\text{95 \% CI:}\;\; K_{A2} \pm t_{4,\,0.975}\,\mathrm{SE}(K_{A2})
\;\;\bigl(t_{4,\,0.975}=2.776\bigr).
$$

### 2.4 Adequacy check

Row-level flag: **adequate** ⇔ `s_A2 / mean|V_TL| ≤ 0.20`. If the RMS mass-balance residual is more than 20 % of the typical translation rate, a single `K_deg` is structurally inadequate (the residuals will then carry a clear µ-trend — see Path A3).

### 2.5 Strengths & limits

| ✓ Strengths                                                      | ✗ Limits                                                              |
|-------------------------------------------------------------------|-----------------------------------------------------------------------|
| Closed-form, no ODE solves, < 1 s for the whole panel             | Cannot tell **why** the fit is bad — only that it is                  |
| Uses the model's `V_TL` *as-is* (no fudge factors per gene)       | Mixes "true K_deg variation" and "model bias" into one number         |
| Honest 95 % CI, only 1 parameter                                  | If `Cp` is dominated by one condition, becomes that condition's value |

---

## 3.  Path A3 — Linear K_deg(µ) = a + b·µ  (statistical, decomposing)

**Cell:** *Path A3 — Linear K_deg(µ) = a_g + b_g · µ per gene* (notebook cell 5)
**Outputs:** `data/output/Kdeg_pathA3_linear.csv`, `Kdeg_pathA3_forest.png`, Julia variable `pathA3_df`

### 3.1 Equation

We compute the per-condition empirical rate

$$
y_i \;\equiv\; K_{deg}^{\,emp,i} \;=\; \dfrac{V_{TL,i}}{C_{p,i}} - \mu_i
$$

and fit it as an **ordinary least squares** linear function of µ:

$$
\boxed{\;y_i \;=\; a_g \;+\; b_g\,\mu_i \;+\; \varepsilon_i\;}
\qquad
(\text{2-parameter OLS, } n_\mu - 2 = 3 \text{ dof}).
$$

The closed-form OLS coefficients are

$$
b_g = \dfrac{\mathrm{Cov}(\mu, y)}{\mathrm{Var}(\mu)},
\qquad
a_g = \overline{y} - b_g\,\overline{\mu}.
$$

### 3.2 Plain English

We split the apparent K_deg into **two pieces**:
* `a_g` = the part that does **not** depend on growth rate — the µ→0 extrapolation.  This is the "single K_deg" the reviewer wants.
* `b_g · µ` = the part that **does** systematically depend on growth rate — i.e., **how much your number changes** when µ changes.

If a single K_deg is the right model, `b_g` should be statistically zero. If it isn't, A3 cleanly **separates** the constant signal (`a_g`) from the systematic bias (`b_g · µ`) instead of letting the bias contaminate the constant (which is what A2 does).

### 3.3 Standard error & 95 % CI

Let `S_xx = Σ (µ_i − μ̄)²` and `s = sqrt( Σ (y_i − ŷ_i)² / (n_µ − 2) )`. Then

$$
\mathrm{SE}(a_g) = s\,\sqrt{\dfrac{1}{n_\mu} + \dfrac{\overline{\mu}^{\,2}}{S_{xx}}},
\quad
\mathrm{SE}(b_g) = \dfrac{s}{\sqrt{S_{xx}}},
\quad
\text{95 \% CI on } a_g:\;\; a_g \pm t_{3,\,0.975}\,\mathrm{SE}(a_g)
\;\;\bigl(t_{3,\,0.975}=3.182\bigr).
$$

### 3.4 µ-bias flag

We flag a gene as **"µ-biased"** when `|b_g| > 3 · SE(b_g)` (≈ 99 % significance). This is the most honest diagnostic in the whole notebook: it answers the question *"does my data actually obey a single K_deg, or is something growth-coupled hiding in V_TL or Cp?"* Possible biological causes: ppGpp-modulated initiation, growth-rate-dependent ribosome-stalling near rare codons, sRNA regulation that switches on at fast growth, etc.

### 3.5 Strengths & limits

| ✓ Strengths                                                            | ✗ Limits                                                                |
|-------------------------------------------------------------------------|-------------------------------------------------------------------------|
| Cleanly separates "true K_deg" (`a_g`) from "growth-coupled bias" (`b_g`) | Still purely statistical — does not improve `V_TL` itself                |
| Closed-form, no ODE solves, < 1 s for the whole panel                  | Loses 1 dof vs. A2 (3 vs. 4) → wider 95 % CIs                            |
| `b_g` flag tells the reviewer *whether* a single K_deg is adequate     | Extrapolation to µ = 0: the intercept can be noisy if data is far from 0 |

---

## 4.  Path B — Joint mechanistic fit (K_deg, φ_g)  (model-based)

**Cell:** *Path B — Joint per-gene fit of (K_deg_g, φ_g)* (notebook cell 6)
**Outputs:** `data/output/Kdeg_joint_fit.csv`, `Kdeg_joint_forest.png`, `Kdeg_joint_residuals_heatmap.png`, `phi_fit_vs_Li2014.png`, Julia variable `joint_df`

### 4.1 The motivation in one paragraph

Paths A2 and A3 cannot **fix** the model's `V_TL`; they can only *summarise* whatever it produces. Path B says: *"if a single K_deg doesn't fit, maybe it's because one mechanistic knob in the model — the per-gene initiation efficiency — is mis-set. Let me re-fit it from the same 5 measurements."*

That single mechanistic knob is the **per-gene initiation factor** `φ_g`. Physically it is whatever a fixed Li-2014 ribosome-profiling prior **misses**: 5′-UTR / RBS / start-codon strength specific to a gene. We multiply `V_IN_70SIC_scale` by `φ_g`, so

$$
V_{TL,i}^{\,\text{model}}\bigl(\mu_i,\,\phi_g\bigr) \;\approx\; \phi_g \cdot V_{TL,i}^{\,\text{baseline}}\bigl(\mu_i\bigr).
$$

Now we have **5 equations and 2 unknowns** (`K_deg_g, φ_g`) → 3 dof for goodness-of-fit.

### 4.2 Joint OLS objective

$$
\boxed{\;\bigl(K_g^{\,*},\,\phi_g^{\,*}\bigr) \;=\; \arg\min_{K,\phi}\;\sum_{i=1}^{n_\mu}\Bigl[\,V_{TL,i}(\phi) \;-\; C_{p,i}\,(K + \mu_i)\Bigr]^{2}\;}
$$

We solve it as a **nested 1-D problem**:
* **Inner (closed form)** — at any fixed `φ`, the optimal `K(φ)` is exactly Path A2 (the same Cp²-weighted formula!):
$$
K^{*}(\phi) \;=\; \dfrac{\sum_i C_{p,i}\,V_{TL,i}(\phi) \;-\; \sum_i C_{p,i}^{\,2}\,\mu_i}{\sum_i C_{p,i}^{\,2}}.
$$
* **Outer (Brent)** — minimise the residual variance
$$
s^{2}(\phi) \;=\; \dfrac{1}{n_\mu - 2}\sum_i\Bigl[V_{TL,i}(\phi) - C_{p,i}\bigl(K^{*}(\phi) + \mu_i\bigr)\Bigr]^{2}
$$
over `φ ∈ [0.5, 2.0] × φ_prior`, where `φ_prior` is the Li-2014 prior. We use Brent's method with `rel_tol = 1e-3`, `≤ 12` iterations.

### 4.3 Goodness of fit

For each gene we report the **reduced chi-squared** with 3 dof:

$$
\chi^{2}_{\nu} \;=\; \dfrac{1}{n_\mu - 2}\sum_i \dfrac{\bigl[V_{TL,i}(\phi^{*}) - C_{p,i}\,(K^{*} + \mu_i)\bigr]^{2}}{\sigma_i^{\,2}},
\qquad
\sigma_i \;\equiv\; 0.20\,\bigl|V_{TL,i}\bigr|.
$$

We flag **"single K_deg adequate"** ⇔ `χ²_ν ≤ 1.5`. (`σ_i = 20 %` is a deliberate, conservative envelope on translation-rate measurement noise + Valgepea Cp uncertainty; 1.5 is the customary "OK" cutoff for χ²_ν.)

### 4.4 Where the cost goes

- **Per gene:** Brent issues ≤ 12 outer evaluations × 5 µ-conditions = **≤ 60 ODE solves**.
- **Per ODE solve:** capped at `SOLVE_TIMEOUT_SEC = 20 s` wall-clock with looser tolerances (`reltol=1e-6`, `abstol=1e-4`, `maxiters=200_000`). Genes that exceed the cap fail gracefully with `K_deg = NaN`.
- **Per panel:** ~10 minutes for the curated 10-gene panel on a laptop.

### 4.5 Strengths & limits

| ✓ Strengths                                                                       | ✗ Limits                                                                  |
|------------------------------------------------------------------------------------|---------------------------------------------------------------------------|
| Mechanistic — `φ_g` has a biological interpretation (RBS / 5′-UTR strength)        | Slow (~1 min/gene), needs the full TXTL ODE                               |
| `χ²_ν` directly tests whether a single K_deg is consistent with the data           | If `φ_g` deviates wildly from Li-2014 prior → you're hiding model bias    |
| `phi_g_fit / phi_g_prior` is an anti-circularity check vs Li-2014                  | Interacts with all the other model knobs (V_TC_scale, KM_mRNA_scale, …)   |

---

## 5.  How the three paths relate

* **Path A2 = Path B's inner step** (literally the same closed-form formula). Path B just adds an outer Brent loop over `φ_g` that *changes* `V_TL`.
* **Path A3 ≡ Path A2 with the µ-trend stripped out.** If `b_g ≈ 0`, then `a_g ≈ K_A2` and the data really does obey a single K_deg.
* **All three reduce to the same number** when the data is internally consistent. Their disagreement *is* the diagnostic signal.

| Comparison           | What it tells you                                                                |
|----------------------|----------------------------------------------------------------------------------|
| `K_A2 ≈ a_g ≈ K_B`   | The single-K_deg hypothesis holds for this gene. Trust any of the three.         |
| `K_A2 ≠ a_g` (large `b_g`) | The mass balance has a systematic µ-trend ⇒ some growth-coupled mechanism missing |
| `a_g ≠ K_B`          | Re-fitting `φ_g` *changes* the answer ⇒ your `V_TL` (not K_deg) was the issue   |
| `χ²_ν ≫ 1.5` in B    | Even with `φ_g` free, residuals are too large ⇒ deeper model gap (e.g. sRNAs)   |

---

## 6.  Reading the comparative plot

The cell **COMPARATIVE — Path A2 vs A3 vs B** (notebook cell 7) saves a single side-by-side forest plot:

* **Orange diamonds** — Path A2 (`K_A2`)
* **Purple triangles** — Path A3 (`a_g`)
* **Blue circles** — Path B (`K*_g`)
* Genes are sorted ascending by Path B's `K*_g`.
* Reference lines: `K_deg = 0` (stable proteins) and the green `[0.15, 0.30] hr⁻¹` band (ftsZ literature, Camberg 2009).

For each gene the three markers should ideally **stack on top of each other inside the green band** (or near 0 for stable proteins). When they spread out vertically, that **vertical spread is exactly the model uncertainty** the reviewer is worried about — and now we've quantified it.

The Julia variable `cmp_df` (saved to `data/output/Kdeg_comparison_3paths.csv`) holds one row per gene with columns
`gene, K_A2, K_A2_se, adequate_A2, K_A3, K_A3_se, flag_A3, K_B, K_B_se, chi2_red_B, adequate_B`,
ready for any downstream pivot table.

---

## 7.  TL;DR for the reviewer

> *"We provide three answers to your question — one closed-form weighted average (A2), one linear extrapolation that also reports the µ-bias (A3), and one mechanistic joint fit that also re-fits the per-gene initiation factor (B). All three are in `data/output/Kdeg_comparison_3paths.csv`. Where they agree (within ±0.05 hr⁻¹), the data is consistent with a single µ-invariant K_deg. Where they disagree, A3's `b_g` and B's `χ²_ν` quantify exactly which assumption breaks."*
