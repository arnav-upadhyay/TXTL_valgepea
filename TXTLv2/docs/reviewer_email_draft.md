# Draft email to reviewer

**Subject:** Protein concentration prediction — restructured results and your refilling test

---

Dear Professor [NAME],

Thank you for the guidance. We have restructured the analysis around the
prediction quality of protein concentrations, and we have also carried out the
refilling test you proposed. Below is the short version; the manuscript sections
follow the same order.

## 1. The chain

**Elongation → k_deg → C_p**

**(i) Elongation.** For each gene at each growth rate we integrate the full TX–TL
model and read the translation flux as a time-averaged integral over a terminal
window, rather than as a point derivative:

    V_TL = (1/ΔT) ∫[T−ΔT → T] d[PRT]/dt dt = ( [PRT](T) − [PRT](T−ΔT) ) / ΔT

with **T = 100 min** (end of integration) and **ΔT = 20 min**. Since the
integrand is a derivative, the integral collapses to a difference of the protein
state.

Before using this flux we validate the elongation module on data that involve
neither protein concentration nor degradation: the per-ribosome elongation
velocity comes out at **13.5 → 14.0 aa/s** across the growth range (panel range
12.1–16.0 aa/s), inside measured *E. coli* values. Flux conservation along the
ORF, V_EL/V_TE, has a median of **1.00000**, confirming the polysome is at steady
state where the flux is read.

**(ii) k_deg.** At steady state the protein balance is

    V_TL = C_p · (k_deg + µ)

We fit **one growth-rate-invariant k_deg per gene** across the five growth rates
by minimising the C_p²-weighted squared residual, which has the closed form

    k̂_deg = ( Σ C_p,i·V_TL,i − Σ C_p,i²·µ_i ) / Σ C_p,i²

Median k̂_deg = 0.23 hr⁻¹, and **9 of 31 genes are effectively stable**
(k̂_deg ≤ 0.05 hr⁻¹, i.e. diluted but not degraded).

**(iii) C_p.** Rearranging gives the prediction

    Ĉ_p = V_TL / (k_deg + µ)

## 2. Main assumptions

- The culture is at steady state. Checked, not assumed: the protein relaxation
  time τ = 1/(k_deg+µ) has a panel median of 3.0 hr at µ = 0.10 and 1.4 hr at
  µ = 0.48, so steady state is reached in 3τ ≈ 4–9 hr, short compared with the
  duration of the experiment.
- k_deg does not depend on growth rate — one parameter per gene, not per
  condition.
- Protein loss is first order (degradation plus dilution by growth).
- Per-gene initiation strength is taken from Li et al. 2014 ribosome profiling,
  which is independent of the protein data being predicted. The panel is the
  intersection of Valgepea and Li-2014: **33 genes × 5 growth rates = 165
  conditions**.

## 3. Result — out-of-sample prediction

**[Figure 1: valgepea_Cp_parity.png]**

Every condition is predicted with a k̂_deg refitted on the *other* conditions of
that gene (leave-one-condition-out), so no measurement contributes to its own
prediction.

| median fold-error | within 2× | within 3× | R² (log₁₀) | bias |
|---|---|---|---|---|
| **1.20** | **88%** | 95% | 0.79 | **1.00** |

**32 of 33 genes are predicted within 2-fold**, the single exception being ompC
at 2.06. The bias of 1.00 indicates no systematic offset over three decades of
abundance.

## 4. Your refilling test

We implemented it as you described. Integrating the balance from an empty pool,

    C_p(t) = ∫[0 → t] V_TL·e^(−loss·(t−s)) ds = (V_TL/loss)·(1 − e^(−loss·t))

and evaluating at t = 3τ, where the pool has exchanged 1 − e⁻³ = 95%:

| scenario | loss term | window 3τ | result vs measured |
|---|---|---|---|
| (a) dilution only | µ | 6.2–30.0 hr | **2.09× higher** |
| (b) dilution + k_deg | k_deg + µ | gene-specific | **0.97×** |

**[Figure 2: valgepea_refill_parity.png]**

Both of your expectations are confirmed: without degradation the model
over-predicts the pool by about a factor of two, and adding one degradation rate
per gene brings it onto the measurement.

Two points worth adding:

**The per-gene spread is more informative than the median.** Scenario (a) divided
by measurement equals (k̂_deg+µ)/µ, and ranges from 0.5× to 109× with a median of
2.09. For the nine stable genes it is close to 1, meaning those proteins are
genuinely dilution-only; for fast-turnover genes such as lamB it reaches 109×.
So scenario (a) works as a diagnostic that separates degraded from
dilution-limited proteins.

**On the integration window.** Taking the bare integral ∫V_TL dt over 3τ gives
exactly 3/(1−e⁻³) = 3.157 times the values above, because it counts total
synthesis without removing what is diluted away during the window. Read that
way the factor is informative rather than an error: the cell synthesises roughly
three pool-equivalents over a 95%-exchange window in order to hold one pool
steady. We report the net accumulation in the table, and state the gross figure
in the text.

We should also note that scenario (b) is algebraically the steady-state
prediction multiplied by 0.95, so the two agree by construction to within 5%.
We therefore present the refilling calculation as the dynamic justification of
the steady-state assumption and as the counterfactual showing that the
degradation term is required, rather than as an independent test.

We would be glad to hear whether this addresses the point, and are happy to
adjust the emphasis.

With best regards,
[NAME]

---

## Attachments

| file | what it shows |
|---|---|
| `data/output/valgepea_Cp_parity.png` | Figure 1 — out-of-sample prediction, 161 points |
| `data/output/valgepea_refill_parity.png` | Figure 2 — refilling integration, both scenarios |

Optional, if the time-course figure is repaired first:
`data/output/valgepea_refill_timecourse.png` — C_p(t) for three representative
genes, showing the dilution-only curve overshooting the measured level while the
curve with degradation lands on it.
