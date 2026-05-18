# ═════════════════════════════════════════════════════════════════════════════
#  RBS_seq.jl — sequence-based per-gene RBS factor (OSTIR / ViennaRNA pipeline)
#
#  COMPANION to src/RBS.jl (Li-2014 ribosome-profiling factors).  This module
#  computes per-gene translation initiation rate (TIR) directly from the
#  5'-UTR + start-codon-context sequence using OSTIR (an open-source
#  re-implementation of the Salis Lab RBS Calculator thermodynamic model)
#  via PythonCall.  Output factors are normalised to an anchor gene
#  (default = ftsZ) so they're a drop-in replacement for RBS_FACTOR_LI in
#  the V_IN_70SIC_scale = invivo_scale.V_IN_70SIC_scale * factor[gene] line.
#
#  WHY add this on top of Li-2014:
#    • Li-2014 supplement only quantifies ~3,800 native genes — for any
#      Valgepea gene NOT in Li, the kinetic model currently uses factor = 1.0
#      (uniform fallback). OSTIR can provide a factor for any gene whose
#      genomic 5'-UTR + start-codon context is known (i.e. all 4290
#      protein-coding genes in MG1655).
#    • Li-2014 measures TE in MOPS minimal+glucose batch culture; OSTIR
#      gives a context-free, sequence-only initiation rate. The two are
#      independent and complementary: agreement on the overlap = the model
#      is capturing the right physics; disagreement on a gene = a candidate
#      for biological interpretation (sRNA repression, riboswitch, …).
#    • Sequence-based factors are NOT circular vs. K_deg validation
#      (same independence argument as Li-2014).
#
#  TYPICAL USE
#  ───────────
#  1. Generate the UTR FASTA (one-time, ~10 s):
#         julia --project=. src/build_utr_window.jl
#  2. Generate the OSTIR factor CSV for the whole genome (one-time, ~10 min):
#         julia --project=. src/RBS_seq.jl
#     This produces  data/output/rbs_factors_ostir.csv
#     (4290 rows; for each gene: TIR, dG terms, RBS_factor normalised to ftsZ).
#  3. In main.ipynb, load and use:
#         include("RBS_seq.jl"); using .RBSSeq
#         ostir_df = load_ostir_factors()
#         RBS_FACTOR_OSTIR = Dict(zip(ostir_df.gene, ostir_df.RBS_factor))
#  4. To use OSTIR factors instead of Li-2014 in the mass-balance loop:
#         scale_µ = txtl_types.make_scale(
#             V_IN_70SIC_scale = invivo_scale.V_IN_70SIC_scale *
#                                get(RBS_FACTOR_OSTIR, gene, 1.0),
#             ...)
#
#  DEPENDENCIES (Python side, installed via CondaPkg.toml in this project):
#    ostir      (PyPI, pip-only)
#    viennarna  (PyPI; provides the `RNA` Python module — Salis Δ G_mRNA term)
#  See top of repository's CondaPkg.toml for the exact pin set used.
# ═════════════════════════════════════════════════════════════════════════════

module RBSSeq

using FASTX, DataFrames, CSV, Printf, Statistics, PythonCall

export compute_ostir_factors,
       load_ostir_factors,
       compare_to_li2014,
       summarise_comparison,
       OSTIR_DEFAULT_FASTA, OSTIR_DEFAULT_OUT,
       OSTIR_DEFAULT_START_LOC, OSTIR_DEFAULT_ANCHOR

const OSTIR_DEFAULT_FASTA     = joinpath(@__DIR__, "..", "data", "sequences",
                                         "Ecoli_MG1655_UTR_window.fa")
const OSTIR_DEFAULT_OUT       = joinpath(@__DIR__, "..", "data", "output",
                                         "rbs_factors_ostir.csv")
const OSTIR_LI2014_DEFAULT    = joinpath(@__DIR__, "..", "data", "output",
                                         "rbs_factors_li2014.csv")
const OSTIR_DEFAULT_START_LOC = 36          # AUG position from build_utr_window.jl
const OSTIR_DEFAULT_ANCHOR    = "ftsZ"      # matches RBS.jl convention

# ─────────────────────────────────────────────────────────────────────────────
#  PUBLIC API
# ─────────────────────────────────────────────────────────────────────────────

"""
    compute_ostir_factors(fasta_path = OSTIR_DEFAULT_FASTA;
        out_csv     = OSTIR_DEFAULT_OUT,
        start_loc   = OSTIR_DEFAULT_START_LOC,
        anchor_gene = OSTIR_DEFAULT_ANCHOR,
        threads     = 4,
        gene_subset = nothing,
        progress_every = 200,
        verbose     = true) -> DataFrame

For every record in `fasta_path` (output of `build_utr_window.jl`), call
`ostir.run_ostir(seq, start = start_loc, threads = threads)` and pick the
candidate start site whose `start_position == start_loc` (the annotated
AUG); fall back to the highest-`expression` candidate if none match.

Returns a tidy DataFrame with columns:

    gene · start_codon · start_position · TIR · dG_total · dG_rRNA_mRNA ·
    dG_mRNA · dG_spacing · dG_standby · dG_start_codon · RBS_distance_bp ·
    ostir_matched_annot · RBS_factor

`RBS_factor[g] = TIR[g] / TIR[anchor_gene]`  → anchor_gene maps to 1.0,
matching the Li-2014 normalisation in `src/RBS.jl`.

If `out_csv` is non-`nothing`, the DataFrame is written to that path.
Pass `gene_subset = ["ftsZ", "mdh", ...]` to limit the run (useful for
quick smoke-tests). Pass `verbose = false` to silence per-row warnings.

`suppress_ostir_vienna_warning` (default `true`) disables OSTIR's noisy
UserWarning (`"RBS Calculator Vienna is missing dependency ViennaRNA!"`).
That warning fires even when ViennaRNA folding works via the pip `RNA`
module; disabling it avoids thousands of duplicates on a full genome run.
"""
function compute_ostir_factors(fasta_path::AbstractString = OSTIR_DEFAULT_FASTA;
        out_csv::Union{Nothing,AbstractString} = OSTIR_DEFAULT_OUT,
        start_loc::Int                         = OSTIR_DEFAULT_START_LOC,
        anchor_gene::AbstractString            = OSTIR_DEFAULT_ANCHOR,
        threads::Int                           = 4,
        gene_subset::Union{Nothing,AbstractVector} = nothing,
        progress_every::Int                    = 200,
        verbose::Bool                          = true,
        suppress_ostir_vienna_warning::Bool    = true)

    isfile(fasta_path) || error(
        "FASTA not found: $fasta_path\n" *
        "Run  `julia --project=. src/build_utr_window.jl`  first.")

    ostir = pyimport("ostir")
    if suppress_ostir_vienna_warning
        w = pyimport("warnings")
        # Python `message=` is matched as a regex; escape special chars only if added.
        w.filterwarnings("ignore";
            message = "RBS Calculator Vienna is missing dependency ViennaRNA!")
    end

    records = _read_utr_fasta(fasta_path; gene_subset = gene_subset)
    @printf("📂 Loaded %d UTR-window records from %s\n",
            length(records), basename(fasta_path))
    @printf("   start_loc = %d  (AUG position in window)\n", start_loc)
    @printf("   threads   = %d  (passed to ostir.run_ostir)\n", threads)
    @printf("   anchor    = %s\n", anchor_gene)

    n_records  = length(records)
    rows       = Vector{NamedTuple}(undef, n_records)
    n_failed   = 0
    n_matched  = 0
    t0         = time()

    for (i, (gene, seq)) in enumerate(records)
        row, ok, matched = _run_one(ostir, gene, seq, start_loc, threads, verbose)
        rows[i] = row
        ok || (n_failed += 1)
        matched && (n_matched += 1)
        if progress_every > 0 && (i == 1 || i % progress_every == 0 || i == n_records)
            elapsed = time() - t0
            rate    = i / max(elapsed, 1e-3)
            eta     = (n_records - i) / max(rate, 1e-3)
            @printf("   [%5d / %5d] %.1f%%  rate=%.1f rec/s  ETA=%5.1fs\n",
                    i, n_records, 100*i/n_records, rate, eta)
        end
    end

    df = DataFrame(rows)

    # Normalise to anchor gene
    anchor_idx = findfirst(==(anchor_gene), df.gene)
    if anchor_idx === nothing
        @warn "Anchor gene '$anchor_gene' not found in FASTA records. " *
              "RBS_factor column will be NaN."
        df.RBS_factor = fill(NaN, nrow(df))
    elseif !isfinite(df.TIR[anchor_idx]) || df.TIR[anchor_idx] ≤ 0
        @warn "Anchor '$anchor_gene' returned invalid TIR ($(df.TIR[anchor_idx])). " *
              "RBS_factor column will be NaN."
        df.RBS_factor = fill(NaN, nrow(df))
    else
        anchor_tir = df.TIR[anchor_idx]
        df.RBS_factor = df.TIR ./ anchor_tir
    end

    n_ok = count(isfinite, df.TIR)
    println()
    @printf("📊 OSTIR run summary  (elapsed %.1f s)\n", time() - t0)
    @printf("   total records      : %d\n", nrow(df))
    @printf("   successful TIR     : %d  (%.1f %%)\n", n_ok,        100*n_ok/nrow(df))
    @printf("   matched annot AUG  : %d  (%.1f %%)\n", n_matched,   100*n_matched/nrow(df))
    @printf("   failed / empty     : %d\n", n_failed)
    if anchor_idx !== nothing && isfinite(df.TIR[anchor_idx])
        @printf("   anchor (%s)       : TIR = %.2f  →  RBS_factor = 1.000\n",
                anchor_gene, df.TIR[anchor_idx])
    end

    if out_csv !== nothing
        isdir(dirname(out_csv)) || mkpath(dirname(out_csv))
        CSV.write(out_csv, df)
        @printf("✓ Saved → %s\n", out_csv)
    end
    return df
end


"""
    load_ostir_factors(csv_path = OSTIR_DEFAULT_OUT) -> DataFrame

Read the CSV produced by `compute_ostir_factors`. Throws a helpful error
if the file is missing.
"""
function load_ostir_factors(csv_path::AbstractString = OSTIR_DEFAULT_OUT)
    isfile(csv_path) || error(
        "OSTIR factor CSV not found: $csv_path\n" *
        "Generate it with:\n" *
        "    julia --project=. src/RBS_seq.jl   (one-time, ~10 min)\n" *
        "or programmatically:\n" *
        "    include(\"RBS_seq.jl\"); using .RBSSeq\n" *
        "    compute_ostir_factors()")
    return CSV.read(csv_path, DataFrame)
end


"""
    compare_to_li2014(ostir_df, li_csv = "data/output/rbs_factors_li2014.csv";
                      panel_genes = nothing,
                      drop_li_fallback = true) -> DataFrame

Inner-join `ostir_df` (output of `compute_ostir_factors`) with the
Li-2014 RBS factor CSV (output of the existing RBS.jl pipeline) on
gene name. Result columns:

    gene · RBS_factor_ostir · RBS_factor_li · TIR_ostir · dG_total ·
    start_position · ostir_matched_annot

Filters:
  • `panel_genes`: if non-`nothing`, restrict to those gene IDs
  • `drop_li_fallback`: if true (default), drop rows where the
    Li-2014 factor is exactly 1.0 (heuristic for the "gene missing
    from Li-2014 → assigned 1.0 fallback" case, EXCEPT for the
    anchor gene itself).
  • Drops any row where either factor is non-finite or ≤ 0.
"""
function compare_to_li2014(ostir_df::DataFrame,
        li_csv::AbstractString = OSTIR_LI2014_DEFAULT;
        panel_genes::Union{Nothing,AbstractVector} = nothing,
        anchor_gene::AbstractString = OSTIR_DEFAULT_ANCHOR,
        drop_li_fallback::Bool      = true)

    isfile(li_csv) || error(
        "Li-2014 RBS factor CSV not found: $li_csv\n" *
        "Run the cell-2/cell-3 RBS block in main.ipynb first to generate it.")

    li_df = CSV.read(li_csv, DataFrame)
    rename!(li_df, :rbs_factor => :RBS_factor_li)

    cmp = innerjoin(
        select(ostir_df,
               :gene,
               :RBS_factor      => :RBS_factor_ostir,
               :TIR             => :TIR_ostir,
               :dG_total,
               :start_position,
               :ostir_matched_annot),
        select(li_df, :gene, :RBS_factor_li),
        on = :gene)

    panel_genes !== nothing &&
        (cmp = cmp[in.(cmp.gene, Ref(Set(String.(panel_genes)))), :])

    cmp = cmp[isfinite.(cmp.RBS_factor_ostir) .&
              isfinite.(cmp.RBS_factor_li) .&
              (cmp.RBS_factor_ostir .> 0)   .&
              (cmp.RBS_factor_li    .> 0), :]

    if drop_li_fallback
        before = nrow(cmp)
        cmp = cmp[(cmp.RBS_factor_li .!= 1.0) .|
                  (cmp.gene .== anchor_gene), :]
        dropped = before - nrow(cmp)
        dropped > 0 &&
            @info "Dropped $dropped panel genes whose Li-2014 RBS_factor == 1.0 " *
                  "(likely Li-2014 fallback, not real measurement). " *
                  "Pass drop_li_fallback=false to keep them."
    end

    return cmp
end


"""
    summarise_comparison(cmp_df; verbose = true) -> NamedTuple

Print Spearman / Pearson correlation, log10-fold-difference stats, and
worst outliers. Returns the stats as a NamedTuple for downstream use.
"""
function summarise_comparison(cmp_df::DataFrame; verbose::Bool = true)
    n  = nrow(cmp_df)
    n ≥ 3 || begin
        @warn "Only $n rows after filtering — correlation undefined."
        return (; n, spearman = NaN, pearson_log = NaN,
                  median_log_ratio = NaN, mad_log_ratio = NaN)
    end

    o  = Float64.(cmp_df.RBS_factor_ostir)
    l  = Float64.(cmp_df.RBS_factor_li)

    # Spearman (rank correlation)
    ro = _ranks(o); rl = _ranks(l)
    spear = cor(ro, rl)

    # Pearson on log10 (the natural scale for fold-changes)
    pe_log = cor(log10.(o), log10.(l))

    # Distribution of log-ratio (fold disagreement)
    lr     = log10.(o ./ l)
    med_lr = median(lr)
    mad_lr = median(abs.(lr .- med_lr))

    # Worst outliers (top 5 by |log-ratio|)
    perm = sortperm(abs.(lr); rev = true)
    worst_n = min(5, n)

    if verbose
        println("\n  ── OSTIR vs Li-2014  (n = $n shared genes) ──")
        @printf("    Spearman ρ            : %+.3f\n", spear)
        @printf("    Pearson r (log10)     : %+.3f\n", pe_log)
        @printf("    median log10(O/L)     : %+.2f   (10^this = %.2fx)\n",
                med_lr, 10^med_lr)
        @printf("    MAD log10(O/L)        :  %.2f   (typical fold scatter ≈ %.1fx)\n",
                mad_lr, 10^mad_lr)
        @printf("\n    Top %d disagreements |log10(O/L)|:\n", worst_n)
        @printf("    %-8s %12s %12s %10s %10s\n",
                "gene", "OSTIR", "Li-2014", "log10(O/L)", "fold")
        for i in perm[1:worst_n]
            @printf("    %-8s %12.3f %12.3f %+10.2f %9.1fx\n",
                    cmp_df.gene[i], o[i], l[i], lr[i], 10^abs(lr[i]))
        end
    end

    return (; n,
              spearman           = spear,
              pearson_log        = pe_log,
              median_log_ratio   = med_lr,
              mad_log_ratio      = mad_lr,
              worst_idx          = perm[1:worst_n])
end


# ─────────────────────────────────────────────────────────────────────────────
#  INTERNAL HELPERS
# ─────────────────────────────────────────────────────────────────────────────

function _read_utr_fasta(fasta_path::AbstractString;
        gene_subset::Union{Nothing,AbstractVector} = nothing)
    keep = gene_subset === nothing ? nothing : Set(String.(gene_subset))
    out  = Tuple{String,String}[]
    rdr  = open(FASTA.Reader, fasta_path)
    for rec in rdr
        g = String(identifier(rec))
        (keep === nothing || g in keep) || continue
        push!(out, (g, String(sequence(rec))))
    end
    close(rdr)
    return out
end

function _run_one(ostir, gene::AbstractString, seq::AbstractString,
                  start_loc::Int, threads::Int, verbose::Bool)
    try
        res = ostir.run_ostir(seq; start = start_loc, threads = threads)
        n   = pyconvert(Int, pylen(res))

        if n == 0
            verbose && @warn "OSTIR returned zero candidates for $gene"
            return _nan_row(gene), false, false
        end

        # Pick result whose start_position == start_loc
        pick_idx = -1
        for i in 0:(n-1)
            if pyconvert(Int, res[i]["start_position"]) == start_loc
                pick_idx = i
                break
            end
        end
        matched = pick_idx >= 0
        if !matched
            best_v = -Inf
            for i in 0:(n-1)
                v = pyconvert(Float64, res[i]["expression"])
                if isfinite(v) && v > best_v
                    best_v   = v
                    pick_idx = i
                end
            end
        end

        r = res[pick_idx]
        return (gene                = String(gene),
                start_codon         = pyconvert(String,  r["start_codon"]),
                start_position      = pyconvert(Int,     r["start_position"]),
                TIR                 = pyconvert(Float64, r["expression"]),
                dG_total            = pyconvert(Float64, r["dG_total"]),
                dG_rRNA_mRNA        = pyconvert(Float64, r["dG_rRNA:mRNA"]),
                dG_mRNA             = pyconvert(Float64, r["dG_mRNA"]),
                dG_spacing          = pyconvert(Float64, r["dG_spacing"]),
                dG_standby          = pyconvert(Float64, r["dG_standby"]),
                dG_start_codon      = pyconvert(Float64, r["dG_start_codon"]),
                RBS_distance_bp     = pyconvert(Int,     r["RBS_distance_bp"]),
                ostir_matched_annot = matched), true, matched
    catch e
        verbose && @warn "OSTIR failed for $gene  ($(sprint(showerror, e)))"
        return _nan_row(gene), false, false
    end
end

_nan_row(gene::AbstractString) = (
    gene                = String(gene),
    start_codon         = "",
    start_position      = -1,
    TIR                 = NaN,
    dG_total            = NaN,
    dG_rRNA_mRNA        = NaN,
    dG_mRNA             = NaN,
    dG_spacing          = NaN,
    dG_standby          = NaN,
    dG_start_codon      = NaN,
    RBS_distance_bp     = -1,
    ostir_matched_annot = false,
)

# Average-rank Spearman (no Statistics dependency for this small piece)
function _ranks(x::AbstractVector)
    n  = length(x)
    p  = sortperm(x)
    r  = Vector{Float64}(undef, n)
    i  = 1
    while i ≤ n
        j = i
        while j < n && x[p[j+1]] == x[p[i]]
            j += 1
        end
        avg = (i + j) / 2
        for k in i:j
            r[p[k]] = avg
        end
        i = j + 1
    end
    return r
end

end # module RBSSeq

# ─────────────────────────────────────────────────────────────────────────────
#  Auto-run as script:  julia --project=. src/RBS_seq.jl
#    Generates rbs_factors_ostir.csv for the entire UTR FASTA.
# ─────────────────────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == (@__FILE__)
    using .RBSSeq
    df = RBSSeq.compute_ostir_factors()
    println("\nFirst 5 rows:")
    show(first(df, 5); allrows = true, allcols = true)
    println()
end
