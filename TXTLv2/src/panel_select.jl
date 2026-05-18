# ═════════════════════════════════════════════════════════════════════════════
#  panel_select.jl — Build an extended (~100-gene) Valgepea panel for the
#                    OSTIR-anchored mass-balance / Path-A2 pipeline.
#
#  THREE-TIER PANEL DESIGN
#  ───────────────────────
#    Tier A  ── Literature anchor set (~12 genes)
#                Genes with independently measured K_deg from the protein-
#                degradation literature.  Used to FIT the OSTIR factor's
#                global multiplier α (panel-wide scale calibration).
#                Source: data/input/Kdeg_literature_anchors.csv
#
#    Tier B  ── Cross-validation set (~35 genes, the current Li-2014 panel)
#                Same as before — backward compatibility + sanity check that
#                α calibration doesn't break what already worked.
#
#    Tier C  ── Coverage / generalizability extension (~55 new genes)
#                Stratified random sample from Valgepea ∩ OSTIR space across:
#                (i)  Cp abundance quartile,
#                (ii) functional category (Schmidt-2016 COG class),
#                (iii) OSTIR factor strength (log-binned).
#                Tests that calibration is not specific to housekeeping genes.
#
#  REVIEWER DEFENCE (the methods sentence this enables)
#  ────────────────────────────────────────────────────
#  "The 100-gene panel comprises 12 literature-anchor genes (Tier A) used for
#   single-scalar calibration of the sequence-based RBS factor; 35 genes from
#   our previous Li-2014 cross-validation set (Tier B); and 55 genes drawn by
#   stratified random sampling across abundance quartiles and Schmidt-2016
#   COG functional classes (Tier C) to demonstrate that performance generalises
#   beyond the housekeeping subset."
#
#  USAGE
#  ─────
#      include("panel_select.jl"); using .PanelSelect
#      anchors = load_kdeg_anchors()                 # Tier A table
#      cog_df  = load_schmidt2016_cog()              # COG annotations
#      panel   = build_extended_panel(
#                   tier_b_seed   = vcat(ORIGINAL_18_GENES, NEW20_GENES),
#                   valg_mRNA     = valg_mRNA_xlsx,
#                   valg_Cp       = valg_Cp_xlsx,
#                   ostir_factors = RBS_FACTOR_OSTIR,
#                   target_size   = 100,
#                   rng_seed      = 1234)
#      # → DataFrame(gene, tier, cp_quartile, kh_mode, cog_class, ostir_bin, …)
# ═════════════════════════════════════════════════════════════════════════════

module PanelSelect

using XLSX, DataFrames, CSV, Statistics, Random, Printf

export load_schmidt2016_cog,
       load_kdeg_anchors,
       autoclassify_kh_mode,
       build_extended_panel,
       SCHMIDT2016_DEFAULT_PATH,
       KDEG_ANCHORS_DEFAULT_PATH

const SCHMIDT2016_DEFAULT_PATH    = joinpath(@__DIR__, "..", "data", "input",
                                             "Schmidt2016_proteome.xlsx")
const SCHMIDT2016_DEFAULT_SHEET   = "Table S6"
const KDEG_ANCHORS_DEFAULT_PATH   = joinpath(@__DIR__, "..", "data", "input",
                                             "Kdeg_literature_anchors.csv")

# ─────────────────────────────────────────────────────────────────────────────
#  PUBLIC API
# ─────────────────────────────────────────────────────────────────────────────

"""
    load_schmidt2016_cog(path = SCHMIDT2016_DEFAULT_PATH;
        sheet           = "Table S6",
        gene_col        = nothing,
        cog_class_col   = nothing,
        cog_letter_col  = nothing,
        verbose         = true) -> DataFrame

Read Schmidt et al. 2016 *Nat Biotech* 34:104 supplement Table S6
("Combined global absolute abundance estimations …including functional
annotations using cluster of orthologues groups (COG)") and return:

    gene · bnumber · cog_letter · cog_class · description

Auto-detects header row + columns by looking for headers containing
'gene', 'name', 'symbol' (gene); 'cog' + 'class' (cog class); 'cog' +
'group/letter/category' (cog letter); 'b-number' (bnumber); 'description'.
Pass any keyword explicitly to override.

If the file is missing the function logs a warning and returns an EMPTY
DataFrame so downstream stratified sampling can fall back to a single
'unknown' COG class instead of failing.
"""
function load_schmidt2016_cog(path::AbstractString = SCHMIDT2016_DEFAULT_PATH;
        sheet::AbstractString                  = SCHMIDT2016_DEFAULT_SHEET,
        gene_col::Union{Nothing,Int}           = nothing,
        cog_class_col::Union{Nothing,Int}      = nothing,
        cog_letter_col::Union{Nothing,Int}     = nothing,
        bnumber_col::Union{Nothing,Int}        = nothing,
        description_col::Union{Nothing,Int}    = nothing,
        verbose::Bool                          = true)

    if !isfile(path)
        @warn "Schmidt 2016 supplement not found at $path — COG annotations " *
              "will be 'unknown' for all genes."
        return DataFrame(gene = String[], bnumber = String[],
                         cog_letter = String[], cog_class = String[],
                         description = String[])
    end

    xf = XLSX.readxlsx(path)
    sheets = XLSX.sheetnames(xf)
    if !(sheet in sheets)
        # Try fuzzy: 'S6' anywhere in name
        candidates = filter(s -> occursin("S6", s) || occursin("s6", s), sheets)
        sheet_use  = isempty(candidates) ? sheets[1] : candidates[1]
        verbose && @warn "Sheet '$sheet' not found; using '$sheet_use'." *
                         "  Available: $sheets"
        sheet = sheet_use
    end

    sh = xf[sheet][:]
    nr, nc = size(sh)
    verbose && @printf("📂 Schmidt 2016 sheet '%s'  shape: %d × %d\n", sheet, nr, nc)

    hdr_row = _detect_header_row(sh)
    verbose && @printf("   header row inferred: %d\n", hdr_row)

    g_col = something(gene_col,
                      _autodetect_col(sh, hdr_row, [r"\bgene", r"\bname", r"symbol"]))
    g_col > 0 || error("Could not auto-detect gene column. " *
                       "Pass `gene_col = <Int>` explicitly.")

    cc_col = something(cog_class_col,
                       _autodetect_col(sh, hdr_row, [r"cog.*class", r"class.*cog"]))
    cl_col = something(cog_letter_col,
                       _autodetect_col(sh, hdr_row, [r"cog.*group", r"cog.*letter",
                                                     r"cog.*category", r"\bcog\b"]))
    b_col  = something(bnumber_col,
                       _autodetect_col(sh, hdr_row, [r"b-?number", r"\bb#", r"\bbnum"]))
    d_col  = something(description_col,
                       _autodetect_col(sh, hdr_row, [r"description", r"annotation",
                                                     r"function"]))

    verbose && @printf("   gene col      = %d  (%s)\n", g_col, _cell_to_text(sh[hdr_row, g_col]))
    verbose && @printf("   cog_class col = %d  (%s)\n", cc_col, cc_col > 0 ? _cell_to_text(sh[hdr_row, cc_col]) : "—")
    verbose && @printf("   cog_letter col= %d  (%s)\n", cl_col, cl_col > 0 ? _cell_to_text(sh[hdr_row, cl_col]) : "—")
    verbose && @printf("   bnumber col   = %d  (%s)\n", b_col,  b_col  > 0 ? _cell_to_text(sh[hdr_row, b_col])  : "—")
    verbose && @printf("   description col= %d  (%s)\n", d_col, d_col > 0 ? _cell_to_text(sh[hdr_row, d_col])  : "—")

    out = DataFrame(gene = String[], bnumber = String[],
                    cog_letter = String[], cog_class = String[],
                    description = String[])
    n_skip = 0
    for r in (hdr_row+1):nr
        gname = _normalise_gene_name(sh[r, g_col])
        isempty(gname) && (n_skip += 1; continue)
        push!(out, (gname,
                    b_col  > 0 ? _cell_to_text(sh[r, b_col])  : "",
                    cl_col > 0 ? _cell_to_text(sh[r, cl_col]) : "",
                    cc_col > 0 ? _cell_to_text(sh[r, cc_col]) : "",
                    d_col  > 0 ? _cell_to_text(sh[r, d_col])  : ""))
    end
    # collapse duplicates: keep first occurrence
    unique!(out, :gene)
    verbose && @printf("   ✓ Loaded %d unique genes (skipped %d empty rows)\n",
                       nrow(out), n_skip)
    return out
end


"""
    load_kdeg_anchors(path = KDEG_ANCHORS_DEFAULT_PATH; verbose = true) -> DataFrame

Read the literature K_deg anchor table:

    gene · Kdeg_lit_hr · Kdeg_low_hr · Kdeg_high_hr · functional_class · source · notes

This is the Tier-A panel used to fit α (the global OSTIR scaling constant).
"""
function load_kdeg_anchors(path::AbstractString = KDEG_ANCHORS_DEFAULT_PATH;
        verbose::Bool = true)
    isfile(path) || error("K_deg anchor CSV not found: $path")
    df = CSV.read(path, DataFrame)
    verbose && @printf("📂 K_deg literature anchors: %d genes (range %.2f – %.2f hr⁻¹)\n",
                       nrow(df), minimum(df.Kdeg_lit_hr), maximum(df.Kdeg_lit_hr))
    return df
end


"""
    autoclassify_kh_mode(mrna_at_µ::Vector{<:Real}, µ_grid;
                         flat_cv_threshold = 0.20,
                         flat_fold_threshold = 0.30) -> Symbol

Classify a gene's mRNA(µ) trajectory as `:flat` (housekeeping / growth-rate-
independent) or `:spindler_kinetic` (growth-rate-coupled) from its Valgepea
profile. Uses **two** criteria — both must hold for a `:flat` call:
  • CV(mRNA) ≤ flat_cv_threshold (default 20 %)
  • |fold-change| ≤ flat_fold_threshold across the µ range (default 30 %).

Returns `:spindler_kinetic` when either condition fails or when the input
contains NaNs.
"""
function autoclassify_kh_mode(mrna_at_µ::AbstractVector{<:Real}, µ_grid;
        flat_cv_threshold::Real    = 0.20,
        flat_fold_threshold::Real  = 0.30)
    any(isnan, mrna_at_µ) && return :spindler_kinetic
    m̄  = mean(mrna_at_µ)
    m̄ > 0 || return :spindler_kinetic
    cv = std(mrna_at_µ) / m̄
    fold = abs(mrna_at_µ[end] - mrna_at_µ[1]) / max(mrna_at_µ[1], 1e-12)
    return (cv ≤ flat_cv_threshold && fold ≤ flat_fold_threshold) ?
           :flat : :spindler_kinetic
end


"""
    build_extended_panel(;
        tier_b_seed::AbstractVector,
        valg_mRNA::AbstractDict,
        valg_Cp::AbstractDict,
        ostir_factors::AbstractDict,
        kdeg_anchors::AbstractDataFrame   = load_kdeg_anchors(),
        cog_df::AbstractDataFrame         = load_schmidt2016_cog(),
        target_size::Int                  = 100,
        n_cp_quartiles::Int               = 4,
        n_ostir_bins::Int                 = 3,
        per_class_floor::Int              = 4,
        µ_grid::AbstractVector            = [0.11, 0.21, 0.31, 0.40, 0.48],
        rng_seed::Int                     = 1234,
        verbose::Bool                     = true) -> DataFrame

Build a stratified `target_size`-gene panel from the Valgepea-and-OSTIR
universe.  Returns a DataFrame:

    gene · tier · cp_quartile · cog_class · cog_letter · ostir_bin ·
    kh_mode_auto · mean_Cp_µM · ostir_factor · in_kdeg_anchor

Selection rules:
  1. **Force-include** every gene from `kdeg_anchors.gene` (Tier A) that
     has Valgepea + OSTIR data — these CANNOT be dropped.
  2. **Force-include** every gene from `tier_b_seed` (Tier B) that has
     Valgepea + OSTIR data — for backward compatibility with the
     existing 35-gene panel.
  3. Fill the remaining slots (`target_size − len(A∪B)`) by stratified
     random sampling across (Cp quartile × COG class × OSTIR bin),
     ensuring `≥ per_class_floor` genes per COG class when feasible.

`tier_b_seed` is typically `vcat(ORIGINAL_18_GENES, NEW20_GENES)` from
your existing main.ipynb cell 2.
"""
function build_extended_panel(;
        tier_b_seed::AbstractVector,
        valg_mRNA::AbstractDict,
        valg_Cp::AbstractDict,
        ostir_factors::AbstractDict,
        kdeg_anchors::AbstractDataFrame   = load_kdeg_anchors(verbose=false),
        cog_df::AbstractDataFrame         = load_schmidt2016_cog(verbose=false),
        target_size::Int                  = 100,
        n_cp_quartiles::Int               = 4,
        n_ostir_bins::Int                 = 3,
        per_class_floor::Int              = 4,
        µ_grid::AbstractVector            = [0.11, 0.21, 0.31, 0.40, 0.48],
        rng_seed::Int                     = 1234,
        verbose::Bool                     = true)

    rng = MersenneTwister(rng_seed)

    # ── (a) full candidate universe ──────────────────────────────────────
    cog_lookup = isempty(cog_df) ? Dict{String,NamedTuple}() :
                 Dict(row.gene => (cog_letter = row.cog_letter,
                                   cog_class  = row.cog_class)
                      for row in eachrow(cog_df))

    cands = String[]
    cp_means = Float64[]
    ostir_vals = Float64[]
    cog_letters = String[]
    cog_classes = String[]
    kh_modes    = Symbol[]

    for (g, mr) in valg_mRNA
        haskey(valg_Cp, g)            || continue
        any(isnan, mr)                && continue
        any(isnan, valg_Cp[g])        && continue
        haskey(ostir_factors, g)      || continue
        of = ostir_factors[g]
        (isfinite(of) && of > 0)      || continue
        push!(cands, g)
        push!(cp_means, mean(valg_Cp[g]))
        push!(ostir_vals, of)
        cog = get(cog_lookup, g, (cog_letter = "?", cog_class = "unknown"))
        push!(cog_letters, isempty(String(cog.cog_letter)) ? "?"       : String(cog.cog_letter))
        push!(cog_classes, isempty(String(cog.cog_class))  ? "unknown" : String(cog.cog_class))
        push!(kh_modes,    autoclassify_kh_mode(mr, µ_grid))
    end

    cand_df = DataFrame(
        gene         = cands,
        mean_Cp_µM   = cp_means,
        ostir_factor = ostir_vals,
        cog_letter   = cog_letters,
        cog_class    = cog_classes,
        kh_mode_auto = kh_modes,
    )

    verbose && @printf("📊 Candidate universe (Valgepea ∩ OSTIR, no NaN): %d genes\n",
                       nrow(cand_df))

    # ── (b) bin candidates ──────────────────────────────────────────────
    cand_df.cp_quartile = _quantile_bin(cand_df.mean_Cp_µM, n_cp_quartiles)
    cand_df.ostir_bin   = _logspace_bin(cand_df.ostir_factor, n_ostir_bins)

    # ── (c) FORCE-INCLUDE Tier A and Tier B ─────────────────────────────
    in_kdeg_anchor = Set(String.(kdeg_anchors.gene))
    in_seed_b      = Set(String.(tier_b_seed))

    forced_genes = Set{String}()
    tier_map     = Dict{String,String}()

    for g in cand_df.gene
        if g in in_kdeg_anchor
            push!(forced_genes, g)
            tier_map[g] = "A"
        elseif g in in_seed_b
            push!(forced_genes, g)
            tier_map[g] = "B"
        end
    end

    n_a = count(==("A"), values(tier_map))
    n_b = count(==("B"), values(tier_map))
    verbose && @printf("   Tier A (literature anchors) : %d genes (of %d in CSV)\n",
                       n_a, length(in_kdeg_anchor))
    verbose && @printf("   Tier B (seed cross-val)     : %d genes (of %d requested)\n",
                       n_b, length(in_seed_b))

    n_remaining = max(target_size - length(forced_genes), 0)
    verbose && @printf("   Tier C (stratified fill)    : %d slots remaining\n", n_remaining)

    # ── (d) Stratified sample for Tier C ────────────────────────────────
    rest_df = cand_df[.!in.(cand_df.gene, Ref(forced_genes)), :]

    if n_remaining > 0 && nrow(rest_df) > 0
        # Group by (cp_quartile, cog_class, ostir_bin) → desired samples per bin
        groups   = collect(groupby(rest_df, [:cp_quartile, :cog_class, :ostir_bin]))
        n_groups = length(groups)
        per_bin  = max(1, div(n_remaining, n_groups))
        verbose && @printf("   stratification grid: %d bins (%d × %d × %d slots) → ~%d/bin\n",
                           n_groups, n_cp_quartiles,
                           length(unique(rest_df.cog_class)),
                           n_ostir_bins, per_bin)

        picked = String[]
        # First pass: per_bin draws per non-empty bin
        for grp in shuffle(rng, groups)
            length(picked) >= n_remaining && break
            nb = min(per_bin, nrow(grp), n_remaining - length(picked))
            push!(picked, sample(rng, grp.gene, nb; replace=false)...)
        end
        # Second pass: fill any remaining with random pull from leftover
        if length(picked) < n_remaining
            leftover = setdiff(rest_df.gene, picked)
            extra    = sample(rng, leftover,
                              min(n_remaining - length(picked), length(leftover));
                              replace=false)
            append!(picked, extra)
        end

        # COG-class floor: ensure each non-trivial class has ≥ per_class_floor
        cls_count = Dict{String,Int}()
        for g in vcat(collect(forced_genes), picked)
            cls = cand_df.cog_class[findfirst(==(g), cand_df.gene)]
            cls_count[cls] = get(cls_count, cls, 0) + 1
        end
        for (cls, n_have) in cls_count
            cls in ("unknown", "?") && continue
            n_need = per_class_floor - n_have
            n_need <= 0 && continue
            pool = setdiff(rest_df[rest_df.cog_class .== cls, :gene], picked)
            isempty(pool) && continue
            extra = sample(rng, pool, min(n_need, length(pool)); replace=false)
            append!(picked, extra)
            verbose && @printf("   • topped up COG '%s' by %d (now ≥ %d total)\n",
                               cls, length(extra), per_class_floor)
        end

        for g in picked
            tier_map[g] = "C"
        end
    end

    final_genes = collect(keys(tier_map))
    panel = cand_df[in.(cand_df.gene, Ref(Set(final_genes))), :]
    panel.tier            = [tier_map[g] for g in panel.gene]
    panel.in_kdeg_anchor  = [g in in_kdeg_anchor for g in panel.gene]
    sort!(panel, [:tier, :cog_class, :gene])

    verbose && println()
    verbose && @printf("✓ Final panel size: %d genes  (target = %d)\n",
                       nrow(panel), target_size)
    verbose && println("  Tier breakdown   : ", join(["$k=$(count(==(k), panel.tier))"
                                                       for k in ["A","B","C"]], "  "))
    verbose && println("  COG class spread :")
    for (cls, n) in sort(collect(_count_dict(panel.cog_class)), by=x->-x[2])
        @printf("    %-30s  %d\n", cls, n)
    end

    return panel
end


# ─────────────────────────────────────────────────────────────────────────────
#  INTERNAL HELPERS
# ─────────────────────────────────────────────────────────────────────────────

_cell_to_text(::Missing) = ""
_cell_to_text(::Nothing) = ""
_cell_to_text(x)         = strip(string(x))

function _normalise_gene_name(x)
    s = strip(string(x))
    isempty(s) && return ""
    s = first(split(s, [' ', ',', ';', '(', '\t']))
    return String(s)
end

function _detect_header_row(data)
    nrows, ncols = size(data)
    score(r) = count(c -> begin
                         v = data[r, c]
                         v isa AbstractString && length(strip(string(v))) > 0
                       end, 1:min(ncols, 30))
    s1 = score(1)
    s2 = nrows ≥ 2 ? score(2) : 0
    s3 = nrows ≥ 3 ? score(3) : 0
    return argmax([s1, s2, s3])      # row index 1, 2, or 3
end

function _autodetect_col(data, hdr_row, patterns)
    nrows, ncols = size(data)
    for c in 1:ncols
        h = lowercase(_cell_to_text(data[hdr_row, c]))
        isempty(h) && continue
        for p in patterns
            if occursin(p, h)
                return c
            end
        end
    end
    return -1     # not found — caller must handle
end

function _quantile_bin(x::AbstractVector{<:Real}, n::Int)
    edges = quantile(skipmissing(x), range(0, 1, length=n+1))
    return [searchsortedfirst(edges[2:end-1], xi) for xi in x]
end

function _logspace_bin(x::AbstractVector{<:Real}, n::Int)
    lx = log10.(max.(x, 1e-12))
    edges = range(minimum(lx), maximum(lx) + 1e-9, length=n+1)
    return [searchsortedfirst(edges[2:end-1], xi) for xi in lx]
end

function _count_dict(v)
    d = Dict{eltype(v),Int}()
    for x in v
        d[x] = get(d, x, 0) + 1
    end
    return d
end

# ────────── lightweight `sample` to avoid pulling in StatsBase here ──────────
function sample(rng::AbstractRNG, v::AbstractVector, k::Int; replace::Bool = false)
    k <= 0 && return eltype(v)[]
    if replace
        return [v[rand(rng, 1:length(v))] for _ in 1:k]
    else
        n = length(v)
        k > n && (k = n)
        return shuffle(rng, collect(v))[1:k]
    end
end

end # module PanelSelect
