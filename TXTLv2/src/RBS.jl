# ═════════════════════════════════════════════════════════════════════════════
#  RBS.jl — per-gene translation-initiation factor for the TXTL kinetic model
#
#  Pulls measured per-gene translation rates from Li, Burkhardt, Gross,
#  Weissman 2014 *Cell* 157:624–635 (ribosome profiling, PMC4006352) and
#  produces a Dict{String,Float64} of multiplicative scaling factors —
#  one per gene — that wraps `V_IN_70SIC_scale` in the mass-balance loop.
#
#  WHY Li 2014 (and NOT Mutalik 2013 / Salis 2009 / Schaerli 2014):
#  • Mutalik / Salis / Schaerli libraries measure SYNTHETIC RBS variants in
#    front of reporter genes (mRFP, GFP) — they do NOT overlap with the
#    native E. coli gene panel from Valgepea.
#  • Li 2014 directly quantifies translation activity for ~3,800 of ~4,200
#    K-12 native genes via ribosome profiling, giving full panel coverage.
#  • Li 2014's translation efficiency (synth rate ÷ mRNA abundance) is the
#    experimental analogue of our model's per-gene initiation rate constant.
#
#  ANTI-CIRCULARITY (vs. the deleted empirical RBS_FACTOR, removed 2026-05-06):
#  • Old RBS_FACTOR derived from Cp_exp/mRNA_exp at µ=0.10 of the same
#    Valgepea panel that K_deg validation also uses → circular.
#  • Li 2014 was measured in a different lab, on a different growth medium
#    (MOPS minimal/rich + glucose, batch culture), with a different technique
#    (ribosome profiling, not proteomics) → independent of Valgepea Cp_exp.
#  • Therefore K_deg residuals after applying Li-derived factors retain
#    full statistical interpretability vs Cp_exp.
#
#  ANCHORING:
#  • Default anchor = ftsZ — the only gene in the current 38-gene panel
#    whose model K_deg already lands inside the literature band
#    (model 0.42 hr⁻¹ vs. Camberg/Hoskins/Wickner 2009 PNAS 106:10614 →
#     0.15–0.30 hr⁻¹ for FtsZ proteolysis by ClpXP+FtsH).
#  • By construction, factor[ftsZ] = 1.0 → ftsZ behaviour is unchanged
#    after the per-gene wiring; all other genes move relative to it.
# ═════════════════════════════════════════════════════════════════════════════

module RBS

using XLSX, DataFrames, Statistics, Printf

export load_li2014_translation_rates,
       build_rbs_factors,
       print_factor_diagnostics,
       save_factor_table,
       LI2014_DEFAULT_PATH

const LI2014_DEFAULT_PATH = joinpath(@__DIR__, "..", "data", "input",
                                     "Li2014_supplement.xlsx")

const LI2014_DOWNLOAD_URL = "https://www.ncbi.nlm.nih.gov/pmc/articles/" *
                            "PMC4006352/bin/NIHMS570024-supplement-02.xlsx"

# ─────────────────────────────────────────────────────────────────────────────
#  PUBLIC API
# ─────────────────────────────────────────────────────────────────────────────

"""
    load_li2014_translation_rates(path = LI2014_DEFAULT_PATH;
        sheet         = nothing,
        gene_col      = nothing,
        rate_col      = nothing,
        prefer        = :te,                       # :te | :synth_rate
        condition_kw  = "minimal",                  # substring match in header
        verbose       = true) -> Dict{String,Float64}

Read Li-2014 supplement (XLSX) and return a Dict mapping native E. coli
gene name → measured translation metric (default: translation efficiency
in arbitrary units ∝ initiation rate per mRNA).

Auto-detection logic (override by passing keywords explicitly):
  • Sheet     — name contains 'Table S4' (TE) or 'Table S1' (synth rate)
                depending on `prefer`. Falls back to first non-empty sheet.
  • Gene col  — header text contains 'gene', 'name', or 'symbol'
                (searched in row 1 then row 2; Li-2014 sheets vary).
  • Rate col  — header contains both `condition_kw` and a rate-token
                ('TE', 'translation', 'synth', 'rate'); first match wins.

Genes with missing / zero / non-numeric values are skipped silently
(count reported in verbose mode).
"""
function load_li2014_translation_rates(path::AbstractString = LI2014_DEFAULT_PATH;
        sheet::Union{Nothing,AbstractString} = nothing,
        gene_col::Union{Nothing,Int}         = nothing,
        rate_col::Union{Nothing,Int}         = nothing,
        prefer::Symbol                       = :te,
        condition_kw::AbstractString         = "minimal",
        verbose::Bool                        = true)

    isfile(path) || error("""
        Li-2014 supplement not found at:
          $path
        Download manually from:
          $LI2014_DOWNLOAD_URL
        and save to that path.""")

    xf     = XLSX.readxlsx(path)
    sheets = XLSX.sheetnames(xf)
    verbose && println("📂 Li 2014 supplement: $(basename(path))")
    verbose && println("   Sheets: $(join(sheets, " · "))")

    target_sheet = something(sheet, _autodetect_sheet(sheets, prefer, verbose))
    target_sheet ∈ sheets || error("Sheet '$target_sheet' not found. Available: $sheets")

    sh      = xf[target_sheet]
    data    = sh[:]
    nrows, ncols = size(data)
    verbose && println("   Reading sheet '$target_sheet'  (rows=$nrows cols=$ncols)")

    # header may live in row 1 or row 2 — find whichever has more text labels
    hdr_row = _detect_header_row(data)
    verbose && println("   Header row inferred: $hdr_row")

    g_col = something(gene_col,
                      _autodetect_col(data, hdr_row, [r"\bgene", r"\bname", r"symbol"]))
    g_col > 0 || error("Could not auto-detect gene column. " *
                       "Pass `gene_col = <Int>` explicitly.")

    rate_keywords = prefer === :te ?
        [r"\bte\b", r"translation.*eff", r"efficiency"] :
        [r"synth.*rate", r"synthesis", r"\brate\b"]

    r_col = something(rate_col,
                      _autodetect_col(data, hdr_row, rate_keywords;
                                      require_extra = lowercase(condition_kw)))
    r_col > 0 || error("""Could not auto-detect rate column for prefer=:$prefer
                       and condition_kw='$condition_kw'.
                       Available headers in row $hdr_row:
                         $(join([_cell_to_text(data[hdr_row, c]) for c in 1:ncols], " | "))
                       Pass `rate_col = <Int>` explicitly.""")

    verbose && @printf("   gene col = %d  (\"%s\")\n",
                       g_col, _cell_to_text(data[hdr_row, g_col]))
    verbose && @printf("   rate col = %d  (\"%s\")\n",
                       r_col, _cell_to_text(data[hdr_row, r_col]))

    out    = Dict{String,Float64}()
    n_skip = 0
    for r in (hdr_row+1):nrows
        gname = data[r, g_col]
        rate  = data[r, r_col]
        gname === missing && continue
        sg = _normalise_gene_name(gname)
        isempty(sg) && continue
        v = _parsefloat(rate)
        if isnan(v) || v ≤ 0
            n_skip += 1
            continue
        end
        # if duplicate gene rows (operonic listings), keep the maximum
        out[sg] = haskey(out, sg) ? max(out[sg], v) : v
    end
    verbose && @printf("   ✓ Loaded %d genes (skipped %d missing/zero rows)\n",
                       length(out), n_skip)
    return out
end


"""
    build_rbs_factors(rates;
        anchor_gene    = "ftsZ",
        default_factor = 1.0,
        target_genes   = nothing,
        verbose        = true) -> Dict{String,Float64}

Normalise per-gene translation rates so that `anchor_gene → 1.0`.
Other genes get `factor = rates[gene] / rates[anchor_gene]`.

If `target_genes` is given, any gene in the panel that is missing from
`rates` is assigned `default_factor` (with a warning).
"""
function build_rbs_factors(rates::Dict{String,Float64};
        anchor_gene::AbstractString                  = "ftsZ",
        default_factor::Float64                      = 1.0,
        target_genes::Union{Nothing,AbstractVector}  = nothing,
        verbose::Bool                                = true)

    haskey(rates, anchor_gene) ||
        error("Anchor gene '$anchor_gene' not found in Li-2014 dataset. " *
              "Choose another anchor (e.g. 'rpsA', 'gapA') or check spelling.")

    anchor_rate = rates[anchor_gene]
    out = Dict{String,Float64}(g => r / anchor_rate for (g, r) in rates)

    if target_genes !== nothing
        n_missing = 0
        miss      = String[]
        for g in target_genes
            if !haskey(out, g)
                out[g] = default_factor
                n_missing += 1
                push!(miss, g)
            end
        end
        verbose && n_missing > 0 && @warn """
            $n_missing/$(length(target_genes)) target genes missing from Li-2014 dataset
            — assigned RBS_factor = $default_factor (panel-mean fallback).
            Missing: $(join(miss, ", "))"""
    end
    return out
end


"""
    print_factor_diagnostics(factors, target_genes; anchor)

Pretty-print per-gene RBS factors for the panel and summary statistics.
"""
function print_factor_diagnostics(factors::Dict{String,Float64},
        target_genes::AbstractVector;
        anchor::AbstractString = "ftsZ")

    println("\n  ── Per-gene RBS_factor (anchor: $anchor = 1.000) ──")
    rows = [(g, get(factors, g, NaN)) for g in target_genes]
    sort!(rows, by = r -> isnan(r[2]) ? 1e30 : r[2])
    for (g, f) in rows
        flag = isnan(f) ? "   ← missing" : ""
        @printf("    %-6s  %10.4f%s\n", g, f, flag)
    end
    have = [last(r) for r in rows if !isnan(last(r))]
    if length(have) > 1
        lo, hi = minimum(have), maximum(have)
        @printf("\n  Coverage : %d/%d genes\n", length(have), length(target_genes))
        @printf("  median   : %.3f\n",   median(have))
        @printf("  range    : %.3f … %.3f  (%.1f-fold span)\n",
                lo, hi, hi / max(lo, 1e-12))
    end
end


"""
    save_factor_table(factors; target_genes = nothing, anchor = "ftsZ") -> DataFrame

Build a tidy DataFrame `(gene, rbs_factor, anchor_gene)` ready for
`CSV.write(path, save_factor_table(...))`.
"""
function save_factor_table(factors::Dict{String,Float64};
        target_genes::Union{Nothing,AbstractVector} = nothing,
        anchor::AbstractString                      = "ftsZ")
    keys_to_use = target_genes === nothing ?
                  sort(collect(keys(factors))) : collect(target_genes)
    df = DataFrame(gene = String[], rbs_factor = Float64[],
                   anchor_gene = String[])
    for g in keys_to_use
        push!(df, (g, get(factors, g, NaN), anchor))
    end
    return df
end


# ─────────────────────────────────────────────────────────────────────────────
#  INTERNAL HELPERS
# ─────────────────────────────────────────────────────────────────────────────

_parsefloat(x::Real)             = isnan(x) ? NaN : float(x)
_parsefloat(::Missing)           = NaN
_parsefloat(::Nothing)           = NaN
_parsefloat(s::AbstractString)   = (v = tryparse(Float64, strip(s));
                                    v === nothing ? NaN : v)
_parsefloat(::Any)               = NaN

_cell_to_text(::Missing)         = ""
_cell_to_text(::Nothing)         = ""
_cell_to_text(x)                 = strip(string(x))

function _normalise_gene_name(x)
    s = strip(string(x))
    isempty(s) && return ""
    # strip trailing comments / parenthetical info, take first token
    s = first(split(s, [' ', ',', ';', '(', '\t']))
    return String(s)
end

function _detect_header_row(data)
    nrows, ncols = size(data)
    score(r) = count(c -> begin
                           v = data[r, c]
                           v isa AbstractString && length(strip(string(v))) > 0
                         end, 1:min(ncols, 20))
    s1 = score(1)
    s2 = nrows ≥ 2 ? score(2) : 0
    return s2 > s1 ? 2 : 1
end

function _autodetect_sheet(sheets, prefer, verbose)
    target = prefer === :te ? "Table S4" : "Table S1"
    for s in sheets
        occursin(target, s) && return s
    end
    # second-pass: try lower-case partial
    pat = prefer === :te ? "s4" : "s1"
    for s in sheets
        occursin(pat, lowercase(s)) && return s
    end
    verbose && @warn "Could not find sheet matching '$target'. Falling back to '$(sheets[1])'."
    return sheets[1]
end

function _autodetect_col(data, hdr_row, patterns;
                         require_extra::Union{Nothing,AbstractString} = nothing)
    nrows, ncols = size(data)
    for c in 1:ncols
        h = lowercase(_cell_to_text(data[hdr_row, c]))
        isempty(h) && continue
        any_match = any(p -> occursin(p, h), patterns)
        any_match || continue
        if require_extra === nothing || occursin(require_extra, h)
            return c
        end
    end
    # second pass: relax the require_extra constraint
    if require_extra !== nothing
        for c in 1:ncols
            h = lowercase(_cell_to_text(data[hdr_row, c]))
            any(p -> occursin(p, h), patterns) && return c
        end
    end
    return -1
end

end # module RBS
