# ═══════════════════════════════════════════════════════════════════════════
#  build_utr_window.jl  —  Build 5'-UTR + start-codon-context FASTA
#                          for E. coli MG1655 from NCBI RefSeq genome + GFF3.
#
#  Window per gene:   [AUG - UTR_LEN : AUG + CDS_LEN - 1]
#  Default          :  35 nt UTR  +  35 nt CDS  →  70-nt window
#                       AUG at position UTR_LEN+1  (=36)  in every record
#
#  Outputs:  data/sequences/Ecoli_MG1655_UTR_window.fa
#            (FASTA record IDs = gene symbols, e.g. ftsZ, mdh, gapA)
# ═══════════════════════════════════════════════════════════════════════════

using FASTX, Printf

const GENOME_FASTA = joinpath(@__DIR__, "..", "data", "sequences",
                              "Ecoli_MG1655_genome")
const GFF_FILE     = joinpath(@__DIR__, "..", "data", "sequences",
                              "Ecoli_MG1655_genome_gff")
const OUT_FASTA    = joinpath(@__DIR__, "..", "data", "sequences",
                              "Ecoli_MG1655_UTR_window.fa")

const UTR_LEN = 35    # nt upstream of AUG  (5'-UTR side)
const CDS_LEN = 35    # nt from AUG onward  (CDS side, AUG inclusive)

# ── helpers ────────────────────────────────────────────────────────────────
const _COMP = Dict('A'=>'T','T'=>'A','G'=>'C','C'=>'G','N'=>'N',
                   'a'=>'t','t'=>'a','g'=>'c','c'=>'g','n'=>'n')

revcomp(s::AbstractString) = String([_COMP[c] for c in reverse(s)])

"Parse a GFF3 attribute column ('key=value;key=value;...') into a Dict."
function parse_attrs(s::AbstractString)
    d = Dict{String,String}()
    for kv in split(s, ';')
        ix = findfirst('=', kv)
        ix === nothing && continue
        d[String(strip(kv[1:ix-1]))] = String(strip(kv[ix+1:end]))
    end
    return d
end

"Read a single-record FASTA and return one uppercase string."
function load_genome(path::String)
    rdr = open(FASTA.Reader, path)
    rec = first(rdr)
    close(rdr)
    return uppercase(String(sequence(rec)))
end

# ── main extractor ─────────────────────────────────────────────────────────
function build_utr_fasta(; utr_len::Int = UTR_LEN, cds_len::Int = CDS_LEN,
                          genome::String = GENOME_FASTA,
                          gff::String    = GFF_FILE,
                          out::String    = OUT_FASTA,
                          biotype::String = "protein_coding")

    @printf("Loading genome: %s\n", genome)
    chrom = load_genome(genome)
    @printf("  chromosome length: %d nt\n", length(chrom))

    @printf("Walking GFF:   %s\n", gff)
    n_total = n_kept = n_clipped = n_dup = 0
    seen = Set{String}()
    writer = open(FASTA.Writer, out)

    for line in eachline(gff)
        startswith(line, '#') && continue
        cols = split(line, '\t')
        length(cols) >= 9 || continue
        cols[3] == "gene" || continue

        attrs = parse_attrs(cols[9])
        get(attrs, "gene_biotype", "") == biotype || continue
        haskey(attrs, "gene") || continue
        gene_name = attrs["gene"]

        n_total += 1
        gstart = parse(Int, cols[4])
        gend   = parse(Int, cols[5])
        strand = cols[7]

        if strand == "+"
            lo = gstart - utr_len
            hi = gstart + cds_len - 1
        elseif strand == "-"
            lo = gend - cds_len + 1
            hi = gend + utr_len
        else
            continue
        end

        # Clip at chromosome ends (E. coli is circular but we don't wrap)
        if lo < 1 || hi > length(chrom)
            n_clipped += 1
            lo = max(lo, 1)
            hi = min(hi, length(chrom))
        end

        seq = chrom[lo:hi]
        strand == "-" && (seq = revcomp(seq))

        if gene_name in seen     # GFF can list a name twice (rare)
            n_dup += 1
            continue
        end
        push!(seen, gene_name)

        write(writer, FASTA.Record(gene_name, seq))
        n_kept += 1
    end
    close(writer)

    @printf("\n  GFF protein-coding gene records : %d\n", n_total)
    @printf("  Written to FASTA                : %d\n", n_kept)
    @printf("  Clipped at chromosome ends      : %d\n", n_clipped)
    @printf("  Duplicate gene names skipped    : %d\n", n_dup)
    @printf("\n✓ Wrote: %s\n", out)
    return out
end

# Run if executed as a script:  julia --project=. src/build_utr_window.jl
abspath(PROGRAM_FILE) == (@__FILE__) && build_utr_fasta()