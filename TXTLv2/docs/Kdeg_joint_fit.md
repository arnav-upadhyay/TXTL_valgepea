# One $K_{\text{deg}}$ per Gene — Mathematical Specification and Implementation Plan

**Project:** TXTL Julia model — *E. coli* validation against Valgepea et al. (2013)
**Panel:** 38 genes × 5 chemostat growth rates ($\mu \in \{0.10, 0.21, 0.31, 0.40, 0.48\}$ hr⁻¹)
**Date:** 2026-05-09
**Author:** Arnav K. Upadhyay

---

## 1. Background — why we need this fit

### 1.1 Reviewer's critique

The protein degradation rate $K_{\text{deg}}$ is a property of the **protein–protease pair**: it is set by the substrate's degron sequence and the $k_{\text{cat}}/K_M$ of the responsible AAA+ protease (ClpXP, FtsH, Lon, …). The protease machine does not "know" how fast the cell is growing. Therefore, for any given gene, $K_{\text{deg}}$ must be a **single biological constant** across all chemostat conditions.

In our current implementation, however, we report **five different $K_{\text{deg}}$ values per gene** (one per µ), computed by back-solving the steady-state equation at each condition independently. The reviewer correctly objects: this µ-dependence is a model artefact, not biology. There must be **one** $K_{\text{deg}}$ per gene that satisfies the chemostat mass balance at all five growth rates simultaneously.

### 1.2 Why the µ-residual exists

The chemostat steady-state equation (derived in §2) is

$$
V_{TL}(\mu) = C_p(\mu)\,(K_{\text{deg}} + \mu).
$$

Across five conditions this is a system of **5 equations in 1 unknown** ($K_{\text{deg}}$). It admits an exact solution only if $V_{TL,\text{model}}(\mu_i)$ scales correctly with $\mu_i$ — i.e., only if the model is biologically perfect. Real models are not perfect: there are mechanisms (per-gene RBS strength, codon usage, regulatory layers) that the model captures only approximately. The result is a residual that gets absorbed into a *spurious* µ-dependence of $K_{\text{deg}}$.

### 1.3 What we propose

We add **one mechanistic free parameter per gene** — a per-gene initiation factor $\phi_g$ that scales the model's translation rate. With two parameters $(K_{\text{deg},g}, \phi_g)$ and five equations, we have **3 residual degrees of freedom** for goodness-of-fit, and we can:

1. Report **one** $K_{\text{deg},g}$ per gene (the reviewer's request).
2. Quantify how well that single constant fits all five µ via the residual standard deviation $s_g$ and a reduced-$\chi^2$ adequacy test.
3. Identify genes where even $\phi_g$ cannot reconcile the data — these are real biological outliers (regulation, codon bias, mRNA half-life heterogeneity) flagged for separate explanation.

The new parameter $\phi_g$ is **physically meaningful**: it is the per-gene translation initiation efficiency, with an independent prior from Li *et al.* (2014) ribosome-profiling data (anchored to ftsZ = 1.0). It is **not a free fudge factor** — it has units, biological interpretation, and a literature prior.

---

## 2. ODE for protein concentration in a chemostat

### 2.1 Setup and assumptions

A chemostat holds an *E. coli* culture in **balanced exponential growth** at imposed dilution rate $D = \mu$ (the medium feed rate equals the culture overflow rate). At steady state every intensive property (concentrations, volume per cell, division-cycle phase distribution) is time-invariant and the population doubles every $\ln 2 / \mu$ hours.

Two physical quantities must be tracked **separately**:

| Symbol | Definition | Units |
|---|---|---|
| $n_p(t)$ | protein **molecules per cell** | molecules |
| $V_{\text{cell}}(t)$ | cell volume | µm³ (or L) |
| $C_p(t) = n_p / V_{\text{cell}}$ | protein **concentration** | µM |

The distinction matters because translation produces *molecules*, but proteomics measures *concentration*. The two are coupled by the cell-volume dynamics.

### 2.2 Per-cell molecule balance

Two processes change $n_p$:

$$
\frac{dn_p}{dt} = \underbrace{V_{TL}\,V_{\text{cell}}}_{\text{translation source}} \;-\; \underbrace{K_{\text{deg}}\,n_p}_{\text{proteolysis}}
$$

- **Translation source:** $V_{TL}$ is a flux density (molecules per unit volume per unit time), so the molecule-flux per cell is $V_{TL} \cdot V_{\text{cell}}$.
- **Proteolysis:** first-order in $n_p$; ATP-dependent proteases see a substrate concentration, but the molecule-removal rate per cell is $K_{\text{deg}} \cdot n_p$.

### 2.3 Cell-volume balance

Exponential growth means each cell expands its volume at rate $\mu$ until binary fission halves it. Averaged over the population (the "growing cell" representation),

$$
\frac{dV_{\text{cell}}}{dt} = \mu\,V_{\text{cell}}.
$$

This is the central insight: even with $K_{\text{deg}} = 0$ and $V_{TL} = 0$, the *concentration* $C_p$ falls because the *denominator* $V_{\text{cell}}$ is growing.

### 2.4 Concentration ODE — quotient rule

Apply $d/dt$ to $C_p = n_p / V_{\text{cell}}$:

$$
\frac{dC_p}{dt} = \frac{1}{V_{\text{cell}}}\frac{dn_p}{dt} \;-\; \frac{n_p}{V_{\text{cell}}^{\,2}}\frac{dV_{\text{cell}}}{dt}.
$$

Substitute the two balances:

$$
\frac{dC_p}{dt} = \frac{1}{V_{\text{cell}}}\bigl[V_{TL}V_{\text{cell}} - K_{\text{deg}}n_p\bigr] - \frac{n_p}{V_{\text{cell}}^{\,2}}\,\mu V_{\text{cell}}
$$

$$
\frac{dC_p}{dt} = V_{TL} - K_{\text{deg}}\frac{n_p}{V_{\text{cell}}} - \mu\,\frac{n_p}{V_{\text{cell}}}
$$

$$
\boxed{\;\frac{dC_p}{dt} = V_{TL} - K_{\text{deg}}\,C_p - \mu\,C_p\;}
$$

### 2.5 Physical interpretation of each term

| Term | Origin | Sign | Order in $C_p$ |
|---|---|---|---|
| $+V_{TL}$ | ribosomes translate mRNA → new protein molecules | source | 0 |
| $-K_{\text{deg}}\,C_p$ | ATP-dependent proteases (ClpXP, FtsH, Lon) chew folded protein | sink | 1 |
| $-\mu\,C_p$ | binary fission halves $C_p$ each generation; equivalent to volume-growth dilution | sink | 1 |

The dilution term and the proteolysis term have the **same first-order form** in $C_p$ but **completely different physical origins**. Crucially, $\mu$ is **not** a property of the protein — it is the *imposed condition*. $K_{\text{deg}}$ **is** a property of the protein.

### 2.6 Steady state

At chemostat steady state $dC_p/dt = 0$:

$$
\boxed{\;V_{TL} = C_p\,(K_{\text{deg}} + \mu)\;}
$$

The combination $K_{\text{deg}} + \mu$ is the **effective per-molecule loss rate** at that growth condition. Solving for $K_{\text{deg}}$:

$$
K_{\text{deg}} = \frac{V_{TL}}{C_p} - \mu.
$$

This is the form the current code already uses — the dilution correction $-\mu$ is essential. Without it we would attribute every bit of growth-driven dilution to proteolysis, and even a perfectly stable protein ($K_{\text{deg}} = 0$) would appear to have an apparent "$K_{\text{deg}}$" equal to $\mu$.

### 2.7 Sanity check — stable protein

For a perfectly stable cytoplasmic protein ($K_{\text{deg}} = 0$, e.g. GAPDH; Mosteller 1980) the steady state must give $V_{TL}/C_p = \mu$ at every µ. Substituting back:

$$
K_{\text{deg}} = \mu - \mu = 0 \quad \text{at every µ.} \;\checkmark
$$

This is exactly the **single µ-invariant value** the reviewer is asking us to recover.

---

## 3. The over-determined chemostat system

For one gene $g$ across $n = 5$ conditions:

$$
\begin{cases}
V_{TL,1} = C_{p,1}\,(K_{\text{deg},g} + \mu_1) \\
V_{TL,2} = C_{p,2}\,(K_{\text{deg},g} + \mu_2) \\
V_{TL,3} = C_{p,3}\,(K_{\text{deg},g} + \mu_3) \\
V_{TL,4} = C_{p,4}\,(K_{\text{deg},g} + \mu_4) \\
V_{TL,5} = C_{p,5}\,(K_{\text{deg},g} + \mu_5)
\end{cases}
$$

| Symbol | Type | Constant across $i$? |
|---|---|---|
| $\mu_i$ | imposed (chemostat dilution rate) | no |
| $C_{p,i}$ | measured (Valgepea proteomics) | no |
| $V_{TL,i}$ | computed by model | no |
| $K_{\text{deg},g}$ | unknown (the biological constant) | **yes** |

5 equations, 1 unknown ⇒ over-determined ⇒ no exact solution generically.

---

## 4. Path B — joint fit of $(K_{\text{deg},g}, \phi_g)$

### 4.1 Add one mechanistic knob

Introduce a per-gene scalar $\phi_g$ multiplying the model's translation rate (physically: gene-specific RBS / 5′-UTR / start-codon initiation efficiency):

$$
V_{TL,\text{model}}(\mu_i;\,\phi_g) \approx \phi_g \cdot V_{TL,\text{baseline}}(\mu_i).
$$

The prior $\phi_g^{\text{prior}}$ comes from Li *et al.* (2014) ribosome-profiling, anchored at ftsZ = 1.0. The fit is regularised by bounding $\phi_g \in [0.1, 10] \cdot \phi_g^{\text{prior}}$.

Now we have 5 equations and **2 unknowns** $(K_{\text{deg},g}, \phi_g)$ ⇒ 3 dof for goodness-of-fit.

### 4.2 Joint least-squares objective

$$
(K_g^{*},\,\phi_g^{*}) = \arg\!\min_{K,\,\phi}\;\sum_{i=1}^{5}\Bigl[V_{TL,\text{model}}(\mu_i;\phi) - C_{p,i}\,(K + \mu_i)\Bigr]^{2}.
$$

### 4.3 Closed-form inner solution (for fixed $\phi$)

Setting $\partial/\partial K\,(\cdot) = 0$ gives:

$$
K^{*}(\phi) = \frac{\sum_{i} C_{p,i}\,V_{TL,i}(\phi) \;-\; \sum_{i} C_{p,i}^{\,2}\,\mu_i}{\sum_{i} C_{p,i}^{\,2}}.
$$

Equivalently (interpretation):

$$
K^{*}(\phi) = \frac{\sum_i w_i\,K_i^{\text{emp}}(\phi)}{\sum_i w_i},\quad
w_i = C_{p,i}^{\,2},\quad
K_i^{\text{emp}}(\phi) = \frac{V_{TL,i}(\phi)}{C_{p,i}} - \mu_i.
$$

This is a $C_p^{\,2}$-weighted average of the per-µ empirical $K_{\text{deg}}$ at this $\phi$.

### 4.4 1-D outer optimisation over $\phi$

$$
\phi_g^{*} = \arg\!\min_{\phi}\,s_g^{\,2}(\phi),\quad
s_g^{\,2}(\phi) = \frac{1}{n-2}\sum_i\bigl[V_{TL,i}(\phi) - C_{p,i}(K^{*}(\phi)+\mu_i)\bigr]^{2}.
$$

Solve with **Brent's method** (≈10–15 evaluations per gene; each evaluation = 5 ODE solves, one per µ).

### 4.5 Per-gene output

| Quantity | Formula | Meaning |
|---|---|---|
| $K_g^{*}$ | $K^{*}(\phi_g^{*})$ | **single µ-invariant $K_{\text{deg}}$** per gene |
| $\phi_g^{*}$ | Brent argmin | fitted per-gene initiation factor |
| $s_g$ | $\sqrt{\sum r_i^{\,2}/(n-2)}$ | residual SD across 5 µ (µM/hr) |
| $\mathrm{SE}(K_g^{*})$ | $s_g / \sqrt{\sum C_{p,i}^{\,2}}$ | standard error of $K_g^{*}$ |
| 95 % CI on $K_g^{*}$ | $K_g^{*} \pm t_{3,0.975}\,\mathrm{SE}$ | $t_{3,0.975} = 3.182$ |
| reduced $\chi_g^{\,2}$ | $\frac{1}{n-2}\sum r_i^{\,2}/\sigma_i^{\,2}$ | adequacy: $\chi^2_{\nu} \lesssim 1.5$ ⇒ single-K_deg accepted |

### 4.6 Why this directly answers the reviewer

After Path B you can state:

1. **One $K_{\text{deg},g}$ per gene** — column `K_deg_g` in the output table.
2. **It satisfies all 5 µ equations within fit residuals**, quantified by $s_g$ and reduced $\chi^2_\nu$.
3. **Where it doesn't ($\chi^2_\nu > 1.5$)**, the genes are flagged as biological outliers requiring separate explanation (regulation, codon usage, mRNA half-life), not as a free $K_{\text{deg}}$ per condition.

---

## 5. Implementation in the code

### 5.1 Files to change

| File | Action | Why |
|---|---|---|
| `src/RBS.jl` | no change | provides $\phi_g^{\text{prior}}$ from Li 2014 |
| `src/rhs_metabolites.jl` | no change | already accepts `tags.scale.V_IN_70SIC_scale` |
| `src/rhs_sequence.jl` | no change | transcription unaffected |
| `src/main.ipynb` linear-fit cell | **add** $C_p^2$-weighted single-K_deg column (Path A2) | sanity baseline, no new sims |
| `src/main.ipynb` **NEW cell at end** | **add** the joint-fit loop (eqs. 4.2–4.4) and outputs | the actual change |

### 5.2 Algorithm — pseudocode

```julia
# Eq. (4.3): closed-form OLS K_deg given V_TL, Cp, µ at fixed φ
function inner_kdeg(V::Vector{Float64}, C::Vector{Float64}, µ::Vector{Float64})
    Sxx = sum(C .^ 2)
    Sxy = sum(C .* V) - sum(C .^ 2 .* µ)
    K   = Sxy / Sxx
    r   = V .- C .* (K .+ µ)
    s   = sqrt(sum(r .^ 2) / max(length(V) - 2, 1))
    se  = s / sqrt(Sxx)
    return (K = K, s = s, se = se, residuals = r)
end

# Eq. (4.4): 1-D Brent on residual SD (manually implemented, no Optim dep.)
function fit_gene_joint(gene::String, µ_vec::Vector{Float64},
                        Cp_vec::Vector{Float64}, φ_prior::Float64;
                        φ_lo = 0.1*φ_prior, φ_hi = 10.0*φ_prior)

    objective(φ) = inner_kdeg(
        [simulate_gene_at(gene, µ, φ) for µ in µ_vec],
        Cp_vec, µ_vec
    ).s

    φ_g = brent_minimize(objective, φ_lo, φ_hi; rel_tol = 1e-3)
    V_g = [simulate_gene_at(gene, µ, φ_g) for µ in µ_vec]
    fit = inner_kdeg(V_g, Cp_vec, µ_vec)

    return (gene = gene, K_deg = fit.K, K_se = fit.se,
            φ = φ_g, φ_prior = φ_prior, s = fit.s,
            V_TL = V_g, residuals = fit.residuals)
end

# Outer loop over the 38-gene panel (parallel)
results = Vector{NamedTuple}(undef, length(PANEL_GENES))
@threads for i in eachindex(PANEL_GENES)
    g = PANEL_GENES[i]
    results[i] = fit_gene_joint(g, µ_GRID, Cp_exp_dict[g],
                                get(RBS_FACTOR_LI, g, 1.0))
end

CSV.write(joinpath(out_dir, "Kdeg_joint_fit.csv"), DataFrame(results))
```

### 5.3 Computational cost

- 38 genes × ~12 Brent evaluations × 5 µ = **~2,300 ODE solves**
- Sequential ≈ 3 hr · 8-thread `@threads` ≈ **~25 min**
- Compatible with one overnight run

### 5.4 Output table — `data/output/Kdeg_joint_fit.csv`

| Column | Source |
|---|---|
| `gene` | input |
| `K_deg_g` | eq. (4.3) at $\phi^{*}$ |
| `K_deg_g_se`, `lo95`, `hi95` | $t_{3} \cdot \mathrm{SE}$ |
| `phi_g_fit` | eq. (4.4) |
| `phi_g_prior` | Li 2014 prior |
| `phi_ratio` | $\phi^{*}/\phi^{\text{prior}}$ |
| `residual_SD` | $s_g$ |
| `chi2_red` | reduced $\chi^2_{\nu}$ adequacy test |
| `model_adequate` | $\chi^2_{\nu} \le 1.5$ (boolean) |
| `n_iter` | Brent iterations to convergence |

### 5.5 New plots

| File | Purpose |
|---|---|
| `Kdeg_joint_forest.png` | $K_g^{*} \pm$ 95 % CI per gene; ftsZ literature band shaded; non-adequate genes flagged |
| `Kdeg_joint_residuals_heatmap.png` | residuals over (38 genes × 5 µ) — visual proof of µ-bias removal |
| `phi_fit_vs_Li2014.png` | scatter $\phi^{*}$ vs $\phi^{\text{prior}}$ with 1:1 line — anti-circularity diagnostic |

### 5.6 Acceptance criteria

| Test | Pass criterion | Reference |
|---|---|---|
| ftsZ in literature band | $0.15 \le K_{\text{deg}}(\text{ftsZ}) \le 0.50$ hr⁻¹ | Camberg, Hoskins, Wickner 2009 *PNAS* 106:10614 |
| Stable cytoplasmic proteins near 0 | $|K_g^{*}| < 0.10$ for ahpC, gapA, eno, mdh, dnaK, … | Mosteller, Goldschmidt, Saletan 1980 *J. Bacteriol.* 143:1129 |
| µ-bias removed | residual heatmap ≈ uniform noise, no µ-trend | Path B objective |
| Adequacy pass-rate | ≥ 60 % of genes with $\chi^2_\nu \le 1.5$ | model-quality target |
| Anti-circularity | $\lvert\log_{10}(\phi^{*}/\phi^{\text{prior}})\rvert \le 1$ for ≥ 50 % of genes | $\phi$ stays near independent Li 2014 measurement |

### 5.7 What does NOT change

- ODE physics (`rhs_metabolites.jl`, `rhs_sequence.jl`)
- Spindler $V_{TC}$ anchor (11.0)
- Klumpp–Hwa per-gene mode (`KH_MODE_PER_GENE`)
- Li 2014 RBS loader (`RBS.jl`)
- Data inputs (Valgepea XLSX, Li 2014 XLSX)
- The current `K_deg = V_term/Cp_exp − µ` per-µ residual diagnostic (kept as a transparency column)

The change is **purely an outer calibration layer** wrapping existing physics. No biology added or removed; the model becomes self-consistent in the only way it physically can — by absorbing per-gene model error into a per-gene initiation factor while reporting one biological $K_{\text{deg}}$ per gene.

---

## 6. References

1. **Camberg, J. L., Hoskins, J. R., Wickner, S.** (2009). ClpXP protease degrades the cytoskeletal protein, FtsZ, and modulates FtsZ polymer dynamics. *PNAS* **106**, 10614–10619.
2. **Cooper, S., Helmstetter, C. E.** (1968). Chromosome replication and the division cycle of *Escherichia coli* B/r. *J. Mol. Biol.* **31**, 519–540.
3. **Klumpp, S., Hwa, T.** (2008). Growth-rate-dependent partitioning of RNA polymerases in bacteria. *PNAS* **105**, 20245–20250.
4. **Li, G.-W., Burkhardt, D., Gross, C., Weissman, J. S.** (2014). Quantifying absolute protein synthesis rates reveals principles underlying allocation of cellular resources. *Cell* **157**, 624–635.
5. **Mosteller, R. D., Goldschmidt, R. V., Saletan, N.** (1980). Metabolism of individual proteins in exponentially growing *Escherichia coli*. *J. Bacteriol.* **143**, 1129–1138.
6. **Sauer, R. T., Baker, T. A.** (2011). AAA+ proteases: ATP-fueled machines of protein destruction. *Annu. Rev. Biochem.* **80**, 587–612.
7. **Valgepea, K., Adamberg, K., Seiman, A., Vilu, R.** (2013). *Escherichia coli* achieves faster growth by increasing catalytic and translation rates of proteins. *Mol. BioSyst.* **9**, 2344–2358.
