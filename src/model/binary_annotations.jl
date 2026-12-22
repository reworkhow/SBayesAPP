# Binary annotations have implicit unit values. The intercept is logical column 1
# of the design but has no stored entries in either index.
struct BinaryAnnotationColumns{I<:Integer}
    nrows::Int
    offsets::Vector{I}
    markers::Vector{I}
end

struct BinaryAnnotationDesign{I<:Integer,J<:Integer} <: AbstractMatrix{Float64}
    row_offsets::Vector{I}
    annotations::Vector{J}
    columns::BinaryAnnotationColumns{I}
end

Base.size(a::BinaryAnnotationColumns) = (a.nrows, length(a.offsets))
Base.size(a::BinaryAnnotationDesign) = size(a.columns)

@inline entry_range(offsets, i) = Int(offsets[i]):(Int(offsets[i + 1]) - 1)

function Base.getindex(a::BinaryAnnotationDesign, row::Int, col::Int)
    @boundscheck checkbounds(a, row, col)
    col == 1 && return 1.0
    return Float64((col - 1) in view(a.annotations, entry_range(a.row_offsets, row)))
end

# Later regressions use a changing subset of markers. Number their column
# entries in the same order as the latent residuals, without copying rows.
function binary_columns(row_offsets::Vector{I}, annotations, nfeatures, active) where I
    offsets = zeros(I, nfeatures + 1)
    for row in active
        for k in entry_range(row_offsets, row)
            offsets[Int(annotations[k]) + 1] += 1
        end
    end
    offsets[1] = 1
    cumsum!(offsets, offsets)
    next = copy(offsets)
    markers = Vector{I}(undef, offsets[end] - 1)
    for (local_row, row) in enumerate(active)
        for k in entry_range(row_offsets, row)
            j = annotations[k]
            markers[next[j]] = local_row
            next[j] += 1
        end
    end
    return BinaryAnnotationColumns(length(active), offsets, markers)
end

function BinaryAnnotationDesign(mask::AbstractMatrix{Bool})
    n, p = size(mask)
    memberships = count(mask)
    # One-based pointers must accommodate the sentinel after the last entry.
    I = max(n, memberships) < typemax(Int32) ? Int32 : Int
    J = p <= typemax(UInt8) ? UInt8 : Int
    return binary_annotation_design(mask, memberships, I, J)
end

function binary_annotation_design(mask, memberships, ::Type{I}, ::Type{J}) where {I,J}
    n, p = size(mask)
    row_offsets = Vector{I}(undef, n + 1)
    annotations = Vector{J}(undef, memberships)
    pos = 1
    for i in 1:n
        row_offsets[i] = pos
        for j in 1:p
            if mask[i, j]
                annotations[pos] = j
                pos += 1
            end
        end
    end
    row_offsets[end] = pos
    columns = binary_columns(row_offsets, annotations, p, Base.OneTo(n))
    return BinaryAnnotationDesign(row_offsets, annotations, columns)
end

active_annotation_design(a::AbstractMatrix, active) = a[active, :]

function active_annotation_design(a::BinaryAnnotationDesign, active)
    if active isa Base.OneTo && length(active) == size(a, 1)
        return a.columns
    end
    return binary_columns(a.row_offsets, a.annotations, size(a, 2) - 1, active)
end

# For a binary column x, x'x is the membership count and x'r is the sum
# over its members. Empty columns still receive a draw from their prior.
function annotation_sums(a::BinaryAnnotationColumns, feature, residual)
    entries = entry_range(a.offsets, feature - 1)
    rhs = 0.0
    @inbounds @simd for k in entries
        rhs += residual[a.markers[k]]
    end
    return Float64(length(entries)), rhs
end

function adjust_annotation_residual!(residual, a::BinaryAnnotationColumns, feature, change)
    @inbounds for k in entry_range(a.offsets, feature - 1)
        residual[a.markers[k]] += change
    end
    return nothing
end

# Evaluate all three (C) or seven (R) predictors in one pass over SNPs.
@inline add_annotation(values::NTuple{K,Float64}, coefficients, j) where K =
    ntuple(k -> values[k] + coefficients[j, k], Val(K))

function predict_annotations!(mu, a::BinaryAnnotationDesign, coefficients, ::Val{K}) where K
    size(mu) == (size(a, 1), K) && size(coefficients) == (size(a, 2), K) ||
        throw(DimensionMismatch("Inconsistent annotation predictor dimensions"))
    intercept = ntuple(k -> coefficients[1, k], Val(K))
    @inbounds for i in axes(a, 1)
        values = intercept
        for pos in entry_range(a.row_offsets, i)
            values = add_annotation(values, coefficients, Int(a.annotations[pos]) + 1)
        end
        for k in 1:K
            mu[i, k] = values[k]
        end
    end
    return nothing
end
