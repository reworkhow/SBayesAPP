using LinearAlgebra: qr!, rank, svdvals!, triu!

# Rank is invariant to row permutations. Treat the input blocks as a vertical
# stack for validation only, without building a second genome-wide matrix.
# Both the sampled row indices and the contiguous QR ranges are sorted.
function annotation_design_rows!(dest, blocks, ends, rows)
    dest[:, 1] .= 1.0
    i = 1
    while i <= length(rows)
        b = searchsortedfirst(ends, rows[i])
        stop = searchsortedlast(rows, ends[b])
        offset = b == 1 ? 0 : ends[b - 1]
        local_rows = rows[i:stop] .- offset
        dest[i:stop, 2:end] .= view(blocks[b].anno_matrix, local_rows, :)
        i = stop + 1
    end
    return dest
end

# As in JWAS, reduce a tall design by QR in a balanced tree. Only the
# triangular factors of the two children are needed for the parent.
function annotation_qr!(work, blocks, ends, rows, blocksize)
    p = size(work, 2)
    if length(rows) <= blocksize
        chunk = view(work, 1:length(rows), :)
        annotation_design_rows!(chunk, blocks, ends, rows)
    else
        mid = (first(rows) + last(rows)) ÷ 2
        annotation_qr!(work, blocks, ends, first(rows):mid, blocksize)
        annotation_qr!(view(work, p+1:size(work, 1), :), blocks, ends, mid+1:last(rows), blocksize)
        chunk = view(work, 1:2p, :)
    end
    qr!(chunk)
    return triu!(view(work, 1:p, :))
end

function annotation_full_rank(blocks, ends, p)
    n = last(ends)
    blocksize = max(128, 2p)
    depth = ceil(Int, log2(cld(n, blocksize)))
    work = Matrix{Float64}(undef, min(n, blocksize + p * depth), p)
    R = annotation_qr!(work, blocks, ends, 1:n, blocksize)
    # Keep the sample's safety factor for the QR reduction. Otherwise
    # rounding can make exactly complementary indicators appear independent
    # on some LAPACK versions, especially for tall designs with few columns.
    return rank(R; rtol=4p * eps(Float64)) == p
end

function validate_annotation_rank(blocks, ends, stats)
    n = last(ends)
    p = length(stats.lo) + 1
    p == 1 && return nothing
    constants = findall(stats.lo .== stats.hi)
    isempty(constants) || error(
        "Annotations contain constant column(s) $constants across the included LD blocks. " *
        "Remove constant columns, including any supplied intercept. SBayesAPP adds its own intercept.",
    )

    if n >= p
        # Include extrema so even very rare annotations can be represented.
        rows = round.(Int, range(1, stop=n, length=min(2p, n)))
        append!(rows, stats.imin)
        append!(rows, stats.imax)
        unique!(sort!(rows))
        sample = Matrix{Float64}(undef, length(rows), p)
        annotation_design_rows!(sample, blocks, ends, rows)
        s = svdvals!(sample)
        if length(rows) == n
            last(s) > p * eps(Float64) * first(s) && return nothing
        else
            # Adding rows cannot decrease the smallest singular value.
            # Bound the largest by the full Frobenius norm, as in JWAS.
            bound = 1.0  # intercept
            for j in eachindex(stats.lo)
                bound = hypot(bound, max(abs(stats.lo[j]), abs(stats.hi[j])))
            end
            last(s) > 4p * eps(Float64) * sqrt(n) * bound && return nothing
            # An inconclusive sample must never reject a valid full design.
            annotation_full_rank(blocks, ends, p) && return nothing
        end
    end
    error(
        "Annotations are collinear after adding the intercept across the included LD blocks " *
        "($n SNPs, $p columns including the intercept). Remove redundant columns. " *
        "For mutually exclusive categories covering every SNP, omit one reference category.",
    )
end
