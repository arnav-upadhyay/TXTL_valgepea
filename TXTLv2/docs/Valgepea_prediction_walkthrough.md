# Predicting protein concentrations from the TX–TL model — walkthrough

Plain-language companion to `src/main_valgepea.ipynb`. It records, in order, what
each step does, the equation it rests on, the assumption it makes, and the number
we chose. Steps 1–5 are **common**. From step 6 the notebook runs **two tracks**
that ask the same question in two different ways.

Validated against Valgepea et al. (2013) *Mol. BioSyst.* **9**, 2344 — *E. coli*
in continuous culture at five growth rates, with mRNA and absolute protein
concentrations measured for every gene at every growth rate.

---

## The one equation everything rests on

A protein pool gains molecules by translation and loses them two ways: it is
actively degraded, and it is diluted as the cell grows and divides.

$$\frac{dC_p}{dt} \;=\; \underbrace{V_{TL}}_{\text{made}} \;-\; \underbrace{k_{\text{deg}}C_p}_{\text{degraded}} \;-\; \underbrace{\mu C_p}_{\text{diluted}}$$

* $C_p$ — protein concentration (µM)
* $V_{TL}$ — translation flux, i.e. rate of finished protein (µM hr⁻¹)
* $k_{\text{deg}}$ — degradation rate constant (hr⁻¹), one per gene
* $\mu$ — growth rate (hr⁻¹), set by the experimenter

In a culture held at constant conditions the pool stops changing, so
$dC_p/dt = 0$ and

$$\boxed{\;V_{TL} \;=\; C_p\,(k_{\text{deg}} + \mu)\;}\qquad\Longrightarrow\qquad \hat{C}_p \;=\; \frac{V_{TL}}{k_{\text{deg}} + \mu}$$

Our model computes $V_{TL}$ from sequence and machinery. The experiment gives
$\mu$. So if we can pin down $k_{\text{deg}}$, we can predict $C_p$ and check it
against measurement. That is the whole project.

---

# Part 1 — Common steps

## Step 1 · Get the measurements

**What.** Read Table S2 of Valgepea 2013: mRNA and protein concentrations
(mol/fL) for each gene at µ = 0.10, 0.21, 0.31, 0.40, 0.48 hr⁻¹. Convert to µM
with $10^{15}/(6.022\times10^{23})\times10^{6}$.

**Which genes.** The panel is the **intersection** of Valgepea with the Li-2014
ribosome-profiling set: 33 genes kept out of 38 candidates.

**Why the intersection.** Every kept gene has a translation efficiency measured
independently of the protein data. If we instead tuned initiation strength to
make protein come out right, the later prediction would be circular.

## Step 2 · Per-gene initiation strength

**What.** Take ribosome-profiling translation efficiency from Li et al. 2014
(*Cell* **157**, 624, Table S4) and express it **relative to `ftsZ` = 1.0**. That
dimensionless factor multiplies the initiation rate for that gene.

**Two exceptions.** `tufA` and `katE` are missing from Table S4. Left at the
default of 1.0 they come out badly under-translated, so they carry explicit
literature overrides (`tufA` 3.5, `katE` 1.5) with sources recorded in the code.

## Step 3 · Run the model to get $V_{TL}$

**What.** One full ODE solve per gene × growth rate — 165 solves. The flux is
read out as a **time-averaged integral** over a window at the end of the run,
not as a single-point derivative:

$$V_{TL} \;=\; \frac{1}{\Delta T}\int_{T-\Delta T}^{T}\frac{d[PRT]}{dt}\,dt \;=\; \frac{[PRT](T)-[PRT](T-\Delta T)}{\Delta T}$$

with $T$ = 100 min (the end of the integration) and $\Delta T$ = 20 min.

**Why a window.** The integrand is a derivative, so the integral collapses to a
difference of the protein state — two interpolations of the stored solution, no
extra ODE work. Averaging also removes sensitivity to solver output spacing that
a single-point read has.

**Why $\Delta T$ = 20 min.** It is the last fifth of the run: long compared with
the ribosome transit time through the ORF (5–76 s, column `tau_transit_s`) and
short enough to stay clear of the early transient. The `plateau_drift` diagnostic
compares the first and second half of the window and comes out at a median of
0.000, and the window average agrees with the instantaneous flux to within 0.4% —
so the answer does not depend on the exact value.

## Step 4 · Check that "steady state" is allowed

Two checks, ordered by how independent they are of what we want to predict.

**Check 1 — flux conservation (internal).** At polysome steady state the
translocation flux through every codon equals the termination flux, so
$V_{EL}/V_{TE}$ must be 1. Measured median: **1.00000**. Rows further than 5%
from unity are not at steady state and are dropped, because the balance in
step 0 simply does not apply to them. This is a *physical* criterion, not "did
the solver finish".

**Check 2 — elongation velocity (external).** Flux ÷ ribosome occupancy gives
the per-ribosome velocity in aa s⁻¹, which uses **neither** $C_p$ **nor**
$k_{\text{deg}}$. Result: median **13.50 → 13.98 aa/s** rising monotonically
across the growth range, whole-panel range 12.07–15.97. This is the step that
earns the right to use $V_{TL}$ to predict protein.

## Step 5 · One degradation rate per gene

**What.** Rearranging gives a condition-by-condition rate
$k_i = V_{TL,i}/C_{p,i} - \mu_i$, but the model claims a *single*
growth-rate-invariant $k_{\text{deg}}$ per gene. Minimising the $C_p^2$-weighted
squared residual over conditions has a closed form:

$$\hat{k}_{\text{deg}} \;=\; \frac{\sum_i C_{p,i}V_{TL,i} \;-\; \sum_i C_{p,i}^2\mu_i}{\sum_i C_{p,i}^2}$$

**Why weight by $C_p^2$.** It stops low-abundance, noisy proteins from
outvoting abundant, well-measured ones.

**What comes out.** 31 of 33 genes get a usable rate (two are dropped because
$\hat k + \mu$ goes negative at the slowest growth rate, which has no physical
steady state). Median $\hat k_{\text{deg}}$ = 0.230 hr⁻¹ and **9 of 31 genes are
effectively stable** ($\hat k \le 0.05$ hr⁻¹, i.e. diluted but not degraded).

**Timescales — is steady state reasonable?** The pool relaxes with
$\tau = 1/(\hat k_{\text{deg}}+\mu)$ and settles within 5% after $3\tau$:

| growth rate | median $\tau$ | $3\tau$ |
|---|---|---|
| µ = 0.10 hr⁻¹ | 3.03 hr | 9.1 hr |
| µ = 0.48 hr⁻¹ | 1.41 hr | 4.2 hr |

Both are short compared with a continuous culture held five volume changes
(50 hr at µ = 0.10), so assuming steady state is appropriate — least comfortably
at the slowest growth rate.

---

# Part 2 — Two tracks

Steps 1–5 are shared. From here the notebook answers the same question twice.

|  | **Track A — steady-state prediction** | **Track B — refilling integration** |
|---|---|---|
| notebook step | 6 | 7 |
| asks | can we predict a *withheld* measurement? | how much protein accumulates while the pool turns over once? |
| form | algebraic, $\hat C_p = V_{TL}/(\hat k+\mu)$ | dynamic, integrate from an empty pool |
| $\hat k$ used | refitted **without** the predicted point | fitted on all conditions |
| purpose | quantify predictive accuracy | show *why* degradation is needed |
| origin | our headline test | requested by the reviewer |

## Track A · Step 6 — Leave-one-condition-out prediction

**What.** For each growth rate in turn, hide that measurement, refit
$\hat k_{\text{deg}}$ on the gene's **other** conditions, then predict the hidden
one:

$$\hat{C}_{p,i} = \frac{V_{TL,i}}{\hat{k}_{\text{deg}}^{(-i)} + \mu_i}$$

**Why.** $\hat k_{\text{deg}}$ is fitted from data, so predicting the same
conditions it was fitted on would be describing, not predicting. Hiding a
condition breaks that. $V_{TL}$ at the hidden condition still comes from the ODE
model, not from the protein data, so nothing is smuggled in.

**Requirement.** A gene needs 4 steady-state conditions to take part, since 3
must remain to fit from.

**Scoring.** On a log scale, because $C_p$ spans three decades: median
fold-error, fraction within 2× and 3×, $R^2$ on $\log_{10}$, and bias (median
predicted/observed; 1.0 = no systematic offset).

**Result — 33 genes, 161 predictions**

| median fold-error | ≤ 2× | ≤ 3× | $R^2(\log_{10})$ | bias |
|---|---|---|---|---|
| **1.20** | **88%** | 95% | 0.79 | **1.00** |

**32 of 33 genes within 2-fold**; the only miss is `ompC` at 2.06, i.e. right at
the boundary.

## Track B · Step 7 — Refilling integration

**The reviewer's idea.** Forget the algebra. A growing cell dilutes its protein,
so the pool has to be continuously refilled. Over a window of $3\tau$ the pool
turns over $1-e^{-3} = 95\%$. So: integrate the synthesis flux over that window
and see what concentration you get, first with **dilution only**, then with
**dilution plus degradation**.

**The integral.** Integrating the balance from an empty pool:

$$C_p(t) \;=\; \int_0^{t} V_{TL}\,e^{-\text{loss}\,(t-s)}\,ds \;=\; \frac{V_{TL}}{\text{loss}}\Bigl(1-e^{-\text{loss}\cdot t}\Bigr) \;\xrightarrow{\;t=3\tau\;}\; 0.95\,\frac{V_{TL}}{\text{loss}}$$

Two scenarios, each over **its own** 95%-exchange window:

| scenario | loss term | window $3\tau$ |
|---|---|---|
| **(a)** no degradation | $\mu$ | $3/\mu$ = 6.2–30.0 hr |
| **(b)** with degradation | $\hat k_{\text{deg}}+\mu$ | $3/(\hat k_{\text{deg}}+\mu)$ |

**Prediction.** If degradation is real, (a) must **overshoot** — growth alone
cannot remove everything the model makes — and (b) should land on the
measurement.

**Result — 31 genes, 155 observations**

| scenario | median fold-error | ≤ 2× | bias |
|---|---|---|---|
| (a) dilution only — net accumulation | 2.09 | 49% | **2.09** |
| (b) dilution + $k_{\text{deg}}$ — net accumulation | **1.19** | 88% | **0.97** |
| (a) gross $\int V_{TL}dt$ | 6.61 | 3% | 6.61 |
| (b) gross $\int V_{TL}dt$ | 3.05 | 9% | 3.05 |

Both expectations confirmed. Dilution alone over-predicts by **2.1×**; adding
one degradation rate per gene brings it to **0.97×** of measurement.

**The per-gene spread is the real story.** Scenario (a) divided by measurement
equals $(\hat k_{\text{deg}}+\mu)/\mu$, so it is *not* uniformly high. It ranges
from **0.50× to 109×** with a median of 2.09. For the 9 effectively stable genes
it sits near 1.0 — those proteins really are dilution-only. For fast-turnover
genes it explodes: `lamB` at µ = 0.48 overshoots 109-fold. A single panel median
hides this; the per-gene ratio is the persuasive number.

**Why "gross" is reported too.** The literal reading of "integrate the flux over
this time" is $\int V_{TL}dt = V_{TL}\cdot3\tau$, which is exactly
$3/(1-e^{-3}) = 3.157$ times the net accumulation — verified at 3.157 in the
data. That is not a model failure: it is the difference between **total
synthesis** and **net accumulation**. The cell makes roughly three
pool-equivalents over a 95%-exchange window in order to hold one pool steady,
because two-thirds of what it makes is diluted away inside the window. Reporting
both makes the factor of 3 an explanation rather than a discrepancy.

**How the two tracks relate.** Track B scenario (b) is Track A's algebra times
0.95, and scenario (a) is the same with $k_{\text{deg}}$ set to zero. So Track B
is not independent evidence — it is the same result in the time domain. Its
value is that it makes the physics visible and supplies the explicit integral
formula, and the 5% gap between the two confirms that the steady-state shortcut
is accurate.

---

## Assumptions, and how each is checked

| # | assumption | how it is tested | status |
|---|---|---|---|
| 1 | The culture is at steady state | flux conservation $V_{EL}/V_{TE}$; relaxation $3\tau$ vs hold time | median 1.00000; $3\tau$ = 4–9 hr ≪ 50 hr — **holds** |
| 2 | $k_{\text{deg}}$ does not depend on growth rate | one rate fitted across 5 conditions, scored out of sample | 1.20 fold, bias 1.00 — **holds for 32/33 genes** |
| 3 | The model's translation flux is right | elongation velocity vs measured *E. coli* rates | 13.5–14.0 aa/s, in range — **holds, weakly** (see open items) |
| 4 | Li-2014 TE is a valid proxy for initiation strength | none directly; chosen for independence from $C_p$ | **assumed** |
| 5 | Protein loss is first-order | implicit in every equation above | **assumed** (standard) |
| 6 | Valgepea's protein numbers are unbiased | — | **known caveat**: SILAC on cytoplasmic lysate under-quantifies membrane-anchored proteins (`Model_Reliability.md` §B.CI3) |

---

## Constants and where they come from

| constant | value | basis |
|---|---|---|
| growth rates µ | 0.10, 0.21, 0.31, 0.40, 0.48 hr⁻¹ | Valgepea 2013 experimental setpoints |
| `V_IN_70SIC_scale` | 0.13 | recalibrated for the soft-saturating RBS occupancy term (CHANGELOG 2026-05-16) |
| RBS anchor | `ftsZ` = 1.0 | Li 2014 Table S4, relative scale |
| RBS overrides | `tufA` 3.5, `katE` 1.5 | Bremer & Dennis 2008; Hofmann 2010 — absent from Li Table S4 |
| `VTC_ANCHOR` | 11.0 at µ = 0.10 | transcription scale anchor |
| Cooper–Helmstetter | C = 40 min, D = 20 min, position 0.5 | Bremer & Dennis 2008 gene dosage |
| Klumpp–Hwa regime | `:linear` for 18 genes, else `:flat` | measured mRNA ratio $r = $ mRNA(0.48)/mRNA(0.10); $r \ge 2.5 \Rightarrow$ linear |
| $T$, $\Delta T$ | 100 min, 20 min | end of integration; last fifth of the run |
| flux tolerance | 0.05 | steady-state criterion on $V_{EL}/V_{TE}$ |
| min conditions | 3 to fit, 4 for leave-one-out | 3 points minimum for the estimator |
| `RIB_OCC_FLOOR` | 1e-3 × peak | avoids dividing flux by ~0 occupancy |
| stability cutoff | $k_{\text{deg}} \le 0.05$ hr⁻¹ | $t_{1/2} \ge 14$ hr, longer than any doubling time here |
| elongation reference | 12–20 aa/s | textbook band — **placeholder, see open items** |
| $N_\tau$ | 3 | $1-e^{-3} = 95\%$ pool exchange |
| solver | FBDF, rtol 1e-7, atol 1e-5, 30 s timeout | per-(gene, µ) settings |

---

## Outputs

| file | contents |
|---|---|
| `valgepea_mass_balance.csv` | per gene × µ: $V_{TL}$, flux ratio, elongation velocity, transit time, drift |
| `valgepea_halflives.csv` | per gene: $\hat k_{\text{deg}}$, half-life, $\tau$ range, literature anchor |
| `valgepea_Cp_prediction.csv` | Track A: observed vs leave-one-out prediction |
| `valgepea_refill_integration.csv` | Track B: both scenarios, gross and net, per row |
| `valgepea_elongation_validation.png` | elongation velocity vs measured band |
| `valgepea_halflife_forest.png` | half-lives vs literature |
| `valgepea_Cp_parity.png` | Track A parity plot |
| `valgepea_refill_timecourse.png` | Track B time courses for three representative genes |
| `valgepea_refill_parity.png` | Track B parity, both scenarios |

---

## Open items

1. **Elongation reference band is a placeholder.** 12–20 aa/s is too wide to
   fail: every row lands in 12.07–15.97, nothing approaches the ceiling, and the
   floor is grazed at slow growth. Replace with a digitised growth-rate-resolved
   curve. Note the model's µ-dependence is only +3.6% across a 4.8× change in µ,
   whereas the measured dependence is much steeper — so claim the **magnitude**
   agrees, not the trend. Compare against the **active-ribosome** rate, since
   ours is flux ÷ occupancy at occupied sites. Bremer & Dennis 2008 may suit this
   slow-growth range better than Dai et al. 2016.
2. **Chemostat or accelerostat?** `Kdeg_three_paths.md` says A-stat, other docs
   say chemostat. It matters for Track B: scenario (a) uses windows up to 30 hr,
   over which a ramped µ would not be constant. Confirm from the paper and set
   `ASTAT_ACCEL`.
3. **The global initiation scale is untested here.** Because $\hat k$ is refitted
   per gene, a systematic error $\lambda$ in $V_{TL}$ cancels:
   $\lambda V/(\lambda V/C) = C$. Track A and Track B (b) are therefore blind to
   `V_IN_70SIC_scale`. Only a tier using *literature* $k_{\text{deg}}$ probes it —
   that tier lives in `src/main.ipynb` (T3) and shows an outer-membrane vs
   cytoplasmic split worth reporting separately.
4. **Two genes have no physical steady state** ($\hat k + \mu < 0$ at the slowest
   growth rate), meaning the model under-predicts their translation. They are
   excluded from step 5 onward rather than explained.
