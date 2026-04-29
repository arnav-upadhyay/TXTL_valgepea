# Simple RHS prints for ODE_parallel_distributed! — largest |du| components (convergence / stiffness hints).
#
# Manual: print_problematic_rhs(sol.u[end], sol.prob.p, sol.t[end]; top_k=20)

"""
	print_convergence_root_hint(u, p)

Uses the same EF-Tu / EFG formulas as `rhs_metabolites.jl` (metabolite block only) and prints
a short interpretation: negative EFT/EGD, tiny Michaelis denominator for d(EFT)/dt, etc.
Called automatically from `print_problematic_rhs` (and thus from `call_model` on solver failure).
"""
function print_convergence_root_hint(u, p)
	tags = p.local_tags_list[1]
	idx = tags.idx
	n_metab = p.vectors.n_metab
	@views um = u[1:n_metab]
	EFG = um[idx.EFG]
	EFD = um[idx.EFD]
	EGT = um[idx.EGT]
	EGD = um[idx.EGD]
	EFT = um[idx.EFT]

	@unpack k_EFGGDP_Diss, k_EFG_GDP_Ass, k_EFG_GTP_Ass, k_EFGGTP_Diss,
		k_EFTsf, k_EFTsr, Keq_EFTu, KM_GTP, KM_GDP, KM_EFTuGDP, KM_EFTuGTP, Ki_EFTuGDP, Ki_EFTuGTP = tags.p_met.EF
	cv = tags.init_c.constant_vars
	GTP = cv[2]
	GDP = cv[6]
	Est = cv[14]

	println()
	println("========== Convergence root hint (elongation-factor pool) ==========")
	println("  EFG=", EFG, "  EFD=", EFD, "  EGT=", EGT, "  EGD=", EGD, "  EFT=", EFT)
	println("  (names as in rhs_metabolites.jl / Tag; du[EFD] comment = EF-Tu·GDP mass balance)")

	neg = String[]
	for (nm, v) in (("EFG", EFG), ("EFD", EFD), ("EGT", EGT), ("EGD", EGD), ("EFT", EFT))
		v < 0 && push!(neg, nm)
	end
	if !isempty(neg)
		println("  >>> ISSUE: negative pool(s): ", join(neg, ", "), " — concentrations should stay ≥ 0.")
		println("      EFT<0: d(EFT)/dt uses a Michaelis-like denom with several terms ∝ EFT (rhs_metabolites.jl);")
		println("              negative EFT shrinks the denominator → huge synthesis contribution to du[EFT].")
		println("      EGD<0: d(EGD) includes -k_Diss*EGD → large positive spike in du[EGD].")
	else
		println("  EF pools are nonnegative at this u (if failure persists, check tiny denominator below).")
	end

	r_egt = k_EFG_GTP_Ass * EFG * GTP - k_EFGGTP_Diss * EGT
	r_egd = -(k_EFGGDP_Diss * EGD - k_EFG_GDP_Ass * EFG * GDP)
	println("  Metabolite-only piece of d(EGT) ≈ ", r_egt)
	println("  Metabolite-only piece of d(EGD) ≈ ", r_egd)

	if abs(Est) < 1e-24
		println("  (skip EF-Tu rational flux: Est ≈ 0)")
	else
		numer = (k_EFTsf * Est) * (EFD * GTP - (GDP * EFT / Keq_EFTu))
		den = (KM_GTP * EFD + KM_EFTuGDP * GTP
			+ (k_EFTsf * Est * KM_EFTuGTP * GDP) / (k_EFTsr * Est * Keq_EFTu)
			+ (k_EFTsf * Est * KM_GDP * EFT) / (k_EFTsr * Est * Keq_EFTu) + EFD * GTP
			+ (k_EFTsf * Est * KM_EFTuGTP * EFD * GDP) / (k_EFTsr * Est * Keq_EFTu * Ki_EFTuGDP)
			+ (k_EFTsf * Est * GDP * EFT) / (k_EFTsr * Est * Keq_EFTu)
			+ (KM_EFTuGDP * GTP * EFT) / Ki_EFTuGTP)
		println("  EF-Tu synthesis: numer=", numer, "  denom=", den)
		if !isfinite(den) || abs(den) < 1e-6
			println("  >>> ISSUE: denominator tiny or non-finite → Michaelis-like d(EFT) term blows up.")
		elseif den < 0
			println("  >>> ISSUE: negative denominator → sign conflict in d(EFT)/dt rational form.")
		else
			println("  synthesis numer/denom ≈ ", numer / den, "  (before subtracting T3 consumption in full RHS)")
		end
	end

	println("  Note: rhs_sequence.jl also adds elongation/recycling terms to d(EGT), d(EGD); full du sums threads.")
	println("========== end convergence hint ==========")
	println()
	return nothing
end

function build_ode_state_labels(p)
	@unpack y_codons_lengths, offsets, n_metab, n_seq = p.vectors
	lt = p.local_tags_list
	tag_full = lt[1].species_and_sequences.Tag
	(length(tag_full) - 4 == n_metab) ||
		error("build_ode_state_labels: n_metab mismatch with Tag length")
	names_metab = String.(tag_full[1:end-4])
	ntot = n_metab + sum(y_codons_lengths)
	labels = Vector{String}(undef, ntot)
	labels[1:n_metab] .= names_metab
	for i in 1:n_seq
		gene = lt[i].sequence_name
		base = n_metab + offsets[i]
		len = y_codons_lengths[i]
		labels[base + 1] = gene * "|S70"
		labels[base + 2] = gene * "|rna"
		labels[base + 3] = gene * "|PRT"
		labels[base + 4] = gene * "|PTC"
		for j in 1:(len - 4)
			labels[base + 4 + j] = gene * "|codon_" * string(j)
		end
	end
	return labels
end

function _seq_block_sublabel(j_within_block::Int)
	j_within_block == 1 && return "S70"
	j_within_block == 2 && return "rna"
	j_within_block == 3 && return "PRT"
	j_within_block == 4 && return "PTC"
	return "codon_" * string(j_within_block - 4)
end

function print_problematic_rhs(u, p, t; top_k::Int = 20)
	du = similar(u)
	fill!(du, 0.0)
	ODE_parallel_distributed!(du, u, p, t)
	labels = build_ode_state_labels(p)

	nfu = 0
	nfd = 0
	@inbounds for i in eachindex(u)
		isfinite(u[i]) || (nfu += 1)
	end
	@inbounds for i in eachindex(du)
		isfinite(du[i]) || (nfd += 1)
	end

	println()
	println("========== Problematic RHS (largest |du|)  t = ", t, " ==========")
	println("nonfinite count: u = ", nfu, "   du = ", nfd)

	absdu = abs.(du)
	perm = sortperm(absdu; rev = true)
	k = min(top_k, length(u))
	println("top ", k, " components by |du|:")
	for r in 1:k
		i = perm[r]
		println("  ", r, "  idx=", i, "  |du|=", absdu[i], "  du=", du[i], "  u=", u[i], "  :: ", labels[i])
	end

	@unpack y_codons_lengths, offsets, n_metab, n_seq = p.vectors
	println("per-gene max |du|:")
	for si in 1:n_seq
		base = n_metab + offsets[si]
		len = y_codons_lengths[si]
		mx = 0.0
		jm = 1
		@inbounds for j in 1:len
			v = abs(du[base + j])
			if v > mx
				mx = v
				jm = j
			end
		end
		g = p.local_tags_list[si].sequence_name
		println("  ", g, "  max|du|=", mx, "  at ", _seq_block_sublabel(jm))
	end

	print_convergence_root_hint(u, p)

	println("========== end RHS report ==========")
	println()
	return nothing
end

"""
	print_ef_pool_literature_audit(y_state, initial_concentrations, p_met, idx)

After `EF_balance!`, print `Eut`, `Est`, `S50`, `c_EFG_t`, and simple ratios for comparison
to fast-growing *E. coli* (Tu/Rib ~5–9×, Ts/Rib ~1×, Tu/Ts ~5–9×, EF-G/Rib ~1.5–2.5×).
"""
function print_ef_pool_literature_audit(y_state, initial_concentrations, p_met, idx)
	cv = initial_concentrations.constant_vars
	Eut = cv[13]
	Est = cv[14]
	S50 = Float64(y_state[idx.S50])
	cG = p_met.EF.c_EFG_t
	s_efg = Float64(y_state[idx.EFG] + y_state[idx.EGT] + y_state[idx.EGD])

	println()
	println("========== EF pool audit (literature bands: Tu/Rib ~5–9×, Ts/Rib ~1×, Tu/Ts ~5–9×, EF-G/Rib ~1.5–2.5×) ==========")
	println("  Eut (total EF-Tu, constant_vars[13])     = ", Eut, " µM")
	println("  Est (EF-Ts, constant_vars[14])          = ", Est, " µM")
	println("  S50 (50S subunit, state after balance)  = ", S50, " µM")
	println("  c_EFG_t (DAE total EF-G, parameters.jl) = ", cG, " µM")
	println("  EFG+EGT+EGD (state after EF_balance!)   = ", s_efg, " µM  (should ≈ c_EFG_t)")
	if S50 > 1e-12
		println("  Eut/S50      = ", Eut / S50, "   [~5–9]")
		println("  Est/S50      = ", Est / S50, "   [~~1]")
		println("  Eut/Est      = ", abs(Est) > 1e-24 ? Eut / Est : NaN, "   [~5–9]")
		println("  c_EFG_t/S50  = ", cG / S50, "   [~1.5–2.5]")
	else
		println("  (S50 ≈ 0 — ratios skipped)")
	end
	println("========== end EF pool audit ==========")
	println()
	return nothing
end
