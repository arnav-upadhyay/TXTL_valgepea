# Second batch of reviewer diagnostics. CSV/XLSX only — no ODE solves.
# Run from the notebook kernel:   include("reviewer_diagnostics2.jl")

using CSV, DataFrames, Statistics, Printf, XLSX

const OUT_DIR_R2 = joinpath(@__DIR__, "..", "data", "output")
const IN_DIR_R2  = joinpath(@__DIR__, "..", "data", "input")
const MUS_R2     = [0.11, 0.21, 0.31, 0.40, 0.48]

# ── 1. mRNA degradation constant and machinery pools vs µ ──────────────────
# Translation_machinery sheet, rows B2:D14 → c(µ) = c0 + a·µ/(b + µ).
# Row 1 = 30S, row 2 = 50S, row 10 = C_RNP (RNA polymerase), row 11 = C_RNE (RNase E).
fc_path = joinpath(IN_DIR_R2, "FitCoefficients_eco_V9.xlsx")
if isfile(fc_path)
    M = Float64.(XLSX.readxlsx(fc_path)["Translation_machinery"]["B2:D14"])
    c(row, µ) = M[row, 3] + M[row, 1] * µ / (M[row, 2] + µ)
    k_cat_E, K_M_deg = 11.2, 0.56              # 1/min, µM  (parameters.jl)
    println("=== 1. mRNA degradation (spindler_tx = true, Michaelis–Menten) ===")
    println("  V_deg = k_cat_E·C_RNE·r / (K_M_deg + C_RNE + r);  r ≪ K_M_deg + C_RNE ⇒ first-order")
    for µ in MUS_R2
        C_RNE = c(11, µ)
        k_m   = k_cat_E * C_RNE / (K_M_deg + C_RNE)          # 1/min
        @printf("  µ=%.2f : C_RNE=%.3f µM  k_mdeg,eff=%.2f min⁻¹  mRNA t½=%.1f s   30S=%.2f µM  50S=%.2f µM  C_RNP=%.3f µM\n",
                µ, C_RNE, k_m, 60 * log(2) / k_m, c(1, µ), c(2, µ), c(10, µ))
    end
else
    println("FitCoefficients_eco_V9.xlsx not found at $fc_path — set the path and rerun section 1.")
end

# ── 2. Sensitivity: LOO without the three hand-assigned Klumpp–Hwa genes ───
mb2 = CSV.read(joinpath(OUT_DIR_R2, "valgepea_mass_balance.csv"), DataFrame)
ok2 = filter(r -> isfinite(r.V_term_µMhr) && isfinite(r.Cp_exp_μM) && r.Cp_exp_μM > 0 && r.ss_ok, mb2)
function _loo2(df)
    obs = Float64[]; pred = Float64[]
    for g in groupby(df, :gene)
        nrow(g) < 3 && continue
        Cp, V, µ = g.Cp_exp_μM, g.V_term_µMhr, g.growth_rate
        for j in 1:nrow(g)
            i = setdiff(1:nrow(g), j)
            k = (sum(Cp[i] .* V[i]) - sum(Cp[i] .^ 2 .* µ[i])) / sum(Cp[i] .^ 2)
            k + µ[j] <= 0 && continue
            push!(obs, Cp[j]); push!(pred, V[j] / (k + µ[j]))
        end
    end
    f = max.(pred ./ obs, obs ./ pred)
    lo, lp = log10.(obs), log10.(pred)
    (n=length(obs), medfold=median(f), within2=100mean(f .<= 2), bias=median(pred ./ obs),
     r2=1 - sum((lp .- lo) .^ 2) / sum((lo .- mean(lo)) .^ 2))
end
println("\n=== 2. LOO with / without hand-assigned linear genes (pgk, atpA, atpD) ===")
for (lbl, d) in (("all genes      ", ok2), ("without 3 genes", filter(r -> !(r.gene in ("pgk", "atpA", "atpD")), ok2)))
    r = _loo2(d)
    @printf("  %s : n=%3d  medfold=%.3f  ≤2×=%5.1f%%  bias=%.3f  R²_log=%.3f\n", lbl, r.n, r.medfold, r.within2, r.bias, r.r2)
end

# ── 3. Fitted k̂_deg,g vs literature per-gene rates (rank agreement) ─────────
hl2 = CSV.read(joinpath(OUT_DIR_R2, "valgepea_halflives.csv"), DataFrame)
lit = filter(r -> !ismissing(r.Kdeg_lit_hr) && isfinite(r.Kdeg_lit_hr) && isfinite(r.k_deg_hat), hl2)
_rank(x) = (p = sortperm(x); r = similar(x, Float64); r[p] = 1:length(x); r)
println("\n=== 3. k̂_deg,g vs literature per-gene degradation rates ===")
if nrow(lit) >= 4
    ρ = cor(_rank(Float64.(lit.k_deg_hat)), _rank(Float64.(lit.Kdeg_lit_hr)))
    @printf("  n=%d genes with a literature value   Spearman ρ = %.3f\n", nrow(lit), ρ)
    @printf("  median k̂ = %.3f hr⁻¹   median literature = %.3f hr⁻¹\n",
            median(lit.k_deg_hat), median(lit.Kdeg_lit_hr))
    show(select(sort(lit, :k_deg_hat), :gene, :k_deg_hat, :Kdeg_lit_hr, :functional_class); allrows = true)
    println()
else
    println("  fewer than 4 genes with literature values — skipped")
end
