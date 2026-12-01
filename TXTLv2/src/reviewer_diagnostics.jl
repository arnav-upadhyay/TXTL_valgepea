# Step 7 (CSV diagnostics) + Step 8 (T = 50, 100, 200 min convergence check)
# Run inside the warm main_valgepea.ipynb Julia kernel via:
#   include("reviewer_diagnostics.jl")

using CSV, DataFrames, Statistics, Printf

const OUT_DIR_R = joinpath(@__DIR__, "..", "data", "output")
mb_r  = CSV.read(joinpath(OUT_DIR_R, "valgepea_mass_balance.csv"), DataFrame)
hl_r  = CSV.read(joinpath(OUT_DIR_R, "valgepea_halflives.csv"), DataFrame)
cp_r  = CSV.read(joinpath(OUT_DIR_R, "valgepea_Cp_prediction.csv"), DataFrame)

ok_mb = filter(r -> isfinite(r.V_term_µMhr) && isfinite(r.Cp_exp_μM) && r.Cp_exp_μM > 0 && r.ss_ok, mb_r)

# ── 1. Option A: sensitivity of k̂_deg,g and LOO Ĉ_p to global V_TL scaling ──
function _loo_sensitivity(df, scale_f::Float64)
    k_hats = Float64[]; obs = Float64[]; pred = Float64[]
    for gdf in groupby(df, :gene)
        nrow(gdf) < 3 && continue
        Cp = gdf.Cp_exp_μM; V = gdf.V_term_µMhr .* scale_f; µ = gdf.growth_rate
        push!(k_hats, (sum(Cp .* V) - sum((Cp .^ 2) .* µ)) / sum(Cp .^ 2))
        for j in 1:nrow(gdf)
            idx = [i for i in 1:nrow(gdf) if i != j]
            k_j = (sum(Cp[idx] .* V[idx]) - sum((Cp[idx] .^ 2) .* µ[idx])) / sum(Cp[idx] .^ 2)
            k_j + µ[j] <= 0 && continue
            p_j = V[j] / (k_j + µ[j])
            (isfinite(p_j) && p_j > 0) || continue
            push!(obs, Cp[j]); push!(pred, p_j)
        end
    end
    fold = max.(pred ./ obs, obs ./ pred)
    l10p = log10.(pred); l10o = log10.(obs)
    r2   = 1.0 - sum((l10p .- l10o) .^ 2) / sum((l10o .- mean(l10o)) .^ 2)
    (n=length(obs), med_k=median(k_hats), medfold=median(fold),
     within2=100*mean(fold .<= 2.0), bias=median(pred ./ obs), r2=r2)
end

println("=== 1. Option A: Global V_TL scaling sensitivity (V_IN_70SIC_scale invariance) ===")
for f in (0.5, 1.0, 2.0)
    r = _loo_sensitivity(ok_mb, f)
    @printf("  scale=%.1fx : n=%3d  median_k̂=%6.3f hr⁻¹  medfold=%.3f  ≤2×=%5.1f%%  bias=%.3f  R²_log=%.3f\n",
            f, r.n, r.med_k, r.medfold, r.within2, r.bias, r.r2)
end

# ── 2. Option B prep: Ribosomes per transcript (Little's law) ───────────────
ok_rib = filter(r -> isfinite(r.tau_transit_s) && isfinite(r.mRNA_pred_μM) && r.mRNA_pred_μM > 0, ok_mb)
rib_per_mrna = (ok_rib.V_term_µMhr ./ 3600.0) .* ok_rib.tau_transit_s ./ ok_rib.mRNA_pred_μM
println("\n=== 2. Option B prep: Polysome density (ribosomes / transcript) at V_IN=0.13 ===")
@printf("  overall : median %.2f  IQR [%.2f, %.2f]  range [%.2f, %.2f]\n",
        median(rib_per_mrna), quantile(rib_per_mrna, 0.25), quantile(rib_per_mrna, 0.75),
        minimum(rib_per_mrna), maximum(rib_per_mrna))
for µ in sort(unique(ok_rib.growth_rate))
    idx = ok_rib.growth_rate .== µ
    @printf("  µ=%.2f : median %.2f rib/mRNA\n", µ, median(rib_per_mrna[idx]))
end

# ── 3. Translation flux vs degradation rate (Reviewer B3) ───────────────────
v_mean = combine(groupby(ok_mb, :gene), :V_term_µMhr => mean => :V_TL_mean)
jv = innerjoin(hl_r, v_mean; on = :gene)
_r_lin = cor(jv.V_TL_mean, jv.k_deg_hat)
_r_log = cor(log10.(max.(jv.V_TL_mean, 1e-6)), jv.k_deg_hat)
println("\n=== 3. Translation flux vs k̂_deg,g (Reviewer B3) ===")
@printf("  Pearson r(V_TL_mean, k̂_deg) = %.3f   r(log10 V_TL_mean, k̂_deg) = %.3f  (n=%d)\n",
        _r_lin, _r_log, nrow(jv))
@printf("  Turnover-dominated (k̂_deg > 0.30 hr⁻¹): %d / %d genes\n",
        count(>(0.30), jv.k_deg_hat), nrow(jv))

# ── 4. Membrane/secreted vs cytoplasmic outliers (Reviewer B4) ──────────────
const MEMB_SEC_R = Set(["lamB", "lpp", "ompA", "ompC", "ompF"])
cp_ok = filter(r -> isfinite(r.Cp_obs) && isfinite(r.Cp_pred) && r.Cp_obs > 0 && r.Cp_pred > 0, cp_r)
cp_ok.fold = max.(cp_ok.Cp_pred ./ cp_ok.Cp_obs, cp_ok.Cp_obs ./ cp_ok.Cp_pred)
gene_fold = combine(groupby(cp_ok, :gene), :fold => median => :medfold)
jo = innerjoin(hl_r, gene_fold; on = :gene)
jo.is_memb = [g in MEMB_SEC_R for g in jo.gene]
println("\n=== 4. Membrane/secreted vs cytoplasmic (Reviewer B4) ===")
for (lbl, sub) in (("membrane/secreted", filter(:is_memb => identity, jo)),
                   ("cytoplasmic      ", filter(:is_memb => !, jo)))
    @printf("  %s (n=%2d): median k̂_deg = %.3f hr⁻¹   median LOO fold = %.2f\n",
            lbl, nrow(sub), median(sub.k_deg_hat), median(sub.medfold))
end

# ── 5. Integration horizon convergence check (T = 50, 100, 200 min) ─────────
if @isdefined(call_model) && @isdefined(valg_mRNA) && @isdefined(v_tl_window)
    println("\n=== 5. Integration horizon convergence (T = 50, 100, 200 min) ===")
    conv_genes = ["rpmA", "ahpC", "gapA", "recA", "lamB"]
    conv_mus   = [0.11, 0.48]
    conv_Ts    = [50.0, 100.0, 200.0]
    for g in conv_genes, µ in conv_mus
        j = findfirst(==(µ), growth_rates_mb)
        mRNA_exp = valg_mRNA[g][j] * MOL_FL_TO_µM
        scale_µ = txtl_types.make_scale(
            V_IN_70SIC_scale = invivo_scale.V_IN_70SIC_scale * get(RBS_FACTOR, g, 1.0),
            V_IN_IF2D_scale  = invivo_scale.V_IN_IF2D_scale,
            ARS_scale        = invivo_scale.ARS_scale,
            Rib_scale        = 1,
            V_TC_scale       = V_TC_scale_µ(µ; kh = kh_mode(g)),
            KM_mRNA_scale    = 1.0,
        )
        res = with_timeout(60.0) do
            call_model(MB_SEQ_FILE, [g], 0;
                       custom_scale = scale_µ, growth_rate = µ, het_mRNA_conc = mRNA_exp,
                       return_details = true, return_sol = true, static_EFs = true,
                       ode_reltol = MB_RELTOL, ode_abstol = MB_ABSTOL,
                       ode_maxiters = MB_MAXITERS,
                       spindler_tx = true, spindler_75pct = false, t_end = 200.0)
        end
        if res !== nothing
            vals = Dict(T_h => v_tl_window(res.sol, res.p; T = T_h, ΔT = MB_T_WINDOW_LEN) for T_h in conv_Ts)
            v50, v100, v200 = vals[50.0].V_TL_min * 60, vals[100.0].V_TL_min * 60, vals[200.0].V_TL_min * 60
            @printf("  %-5s µ=%.2f : V50/V200=%.5f  V100/V200=%.5f  drift@100=%.2e\n",
                    g, µ, v50/v200, v100/v200, vals[100.0].drift)
        else
            @printf("  %-5s µ=%.2f : TIMEOUT\n", g, µ)
        end
        res = nothing; GC.gc()
    end
else
    println("\n(Skipping Step 5 horizon check: call_model not in scope — run Steps 1-3a first.)")
end
