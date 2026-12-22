using LinearAlgebra: mul!
using SparseArrays: SparseMatrixCSC, nzrange, nonzeros, rowvals

# locations[j] maps annotation j in the input file to a group and a local
# column. BinaryAnnotationColumns includes an implicit intercept at position 1.
struct HybridAnnotationColumns{B<:Union{Nothing,BinaryAnnotationColumns}}
    binary::B
    sparse::SparseMatrixCSC{Float64,Int}
    dense::Matrix{Float64}
    locations::Vector{Tuple{Symbol,Int}}
end

# The full design also needs the binary row index for prediction and subsets.
# Each feature list indexes the original coefficient matrix, including the
# intercept in the binary group. No permutation of the coefficients is needed.
struct HybridAnnotationDesign{B<:Union{Nothing,BinaryAnnotationDesign},C<:HybridAnnotationColumns} <: AbstractMatrix{Float64}
    binary::B
    columns::C
    binary_features::Vector{Int}
    sparse_features::Vector{Int}
    dense_features::Vector{Int}
end

const PackedAnnotationDesign = Union{BinaryAnnotationDesign,HybridAnnotationDesign}

Base.size(c::HybridAnnotationColumns) = (size(c.dense, 1), length(c.locations) + 1)
Base.size(a::HybridAnnotationDesign) = size(a.columns)

function Base.getindex(a::HybridAnnotationDesign, row::Int, col::Int)
    @boundscheck checkbounds(a, row, col)
    col == 1 && return 1.0
    group, j = a.columns.locations[col - 1]
    group === :binary && return a.binary[row, j]
    group === :sparse && return a.columns.sparse[row, j]
    return a.columns.dense[row, j]
end

# Count nonzeros and collect global extrema in the same pass as storage
# classification. A column can be constant or binary in just one LD block.
function scan_annotation_block!(stats, values, offset)
    for j in axes(values, 2)
        lo, hi = stats.lo[j], stats.hi[j]
        binary, count = stats.binary[j], stats.counts[j]
        for i in axes(values, 1)
            x = Float64(values[i, j])
            isfinite(x) || error("Annotations must contain only finite values (column $j).")
            if x < lo
                lo, stats.imin[j] = x, offset + i
            end
            if x > hi
                hi, stats.imax[j] = x, offset + i
            end
            binary &= iszero(x) || isone(x)
            count += !iszero(x)
        end
        stats.lo[j], stats.hi[j] = lo, hi
        stats.binary[j], stats.counts[j] = binary, count
    end
end

function annotation_groups(blocks, n, p)
    stats = (binary=trues(p), counts=zeros(Int, p), lo=fill(Inf, p), hi=fill(-Inf, p),
             imin=zeros(Int, p), imax=zeros(Int, p))
    ends = Int[]
    offset = 0
    for block in blocks
        values = block.anno_matrix
        size(values) == (length(block.snp_indices), p) ||
            throw(DimensionMismatch("Inconsistent marker annotation block"))
        scan_annotation_block!(stats, values, offset)
        offset += size(values, 1)
        push!(ends, offset)
    end
    validate_annotation_rank(blocks, ends, stats)
    # At <= 25% density, even 64-bit (index, value) pairs use at most
    # half the element storage of a dense Float64 column.
    binary = stats.binary
    weighted_sparse = .!binary .& (stats.counts .<= n ÷ 4)
    return findall(binary), findall(weighted_sparse), findall(.!binary .& .!weighted_sparse)
end

function gather_annotation_columns!(dest, blocks, indices)
    for block in blocks
        dest[block.snp_indices, :] .= view(block.anno_matrix, :, indices)
    end
    return dest
end

# Build sorted CSC entries even when LD blocks and their SNPs arrive out of
# order. Only one weighted column is materialized at a time during setup.
function sparse_annotation_matrix(blocks, n, indices)
    offsets = Int[1]
    rows = Int[]
    values = Float64[]
    buffer = zeros(Float64, isempty(indices) ? 0 : n)
    for j in indices
        for block in blocks
            buffer[block.snp_indices] .= view(block.anno_matrix, :, j)
        end
        for row in eachindex(buffer)
            x = buffer[row]
            if !iszero(x)
                push!(rows, row)
                push!(values, x)
            end
        end
        push!(offsets, length(rows) + 1)
    end
    return SparseMatrixCSC(n, length(indices), offsets, rows, values)
end

function build_marker_annotation_design(blocks)
    n = sum(length(block.snp_indices) for block in blocks)
    p = size(first(blocks).anno_matrix, 2)
    binary, weighted, dense = annotation_groups(blocks, n, p)
    length(dense) == p && p > 0 && return build_global_annotation_design(blocks)

    binary_design = if !isempty(binary) || p == 0
        mask = gather_annotation_columns!(falses(n, length(binary)), blocks, binary)
        BinaryAnnotationDesign(mask)
    end
    length(binary) == p && return binary_design

    locations = Vector{Tuple{Symbol,Int}}(undef, p)
    for (group, indices) in ((:binary, binary), (:sparse, weighted), (:dense, dense))
        for (local_index, j) in enumerate(indices)
            locations[j] = (group, local_index + (group === :binary))
        end
    end
    columns = HybridAnnotationColumns(
        isnothing(binary_design) ? nothing : binary_design.columns,
        sparse_annotation_matrix(blocks, n, weighted),
        gather_annotation_columns!(zeros(n, length(dense)), blocks, dense),
        locations,
    )
    return HybridAnnotationDesign(binary_design, columns, [1; binary .+ 1], weighted .+ 1, dense .+ 1)
end

function active_annotation_design(a::HybridAnnotationDesign, active)
    c = a.columns
    active isa Base.OneTo && length(active) == size(a, 1) && return c
    binary = isnothing(a.binary) ? nothing : active_annotation_design(a.binary, active)
    return HybridAnnotationColumns(binary, c.sparse[active, :], c.dense[active, :], c.locations)
end

function annotation_sums(c::HybridAnnotationColumns, feature, residual)
    group, j = c.locations[feature - 1]
    group === :binary && return annotation_sums(c.binary, j, residual)
    group === :dense && return annotation_sums(c.dense, j, residual)
    rows, weights = rowvals(c.sparse), nonzeros(c.sparse)
    lhs = rhs = 0.0
    @inbounds @simd for k in nzrange(c.sparse, j)
        x = weights[k]
        lhs += x * x
        rhs += x * residual[rows[k]]
    end
    return lhs, rhs
end

function adjust_annotation_residual!(residual, c::HybridAnnotationColumns, feature, change)
    group, j = c.locations[feature - 1]
    group === :binary && return adjust_annotation_residual!(residual, c.binary, j, change)
    group === :dense && return adjust_annotation_residual!(residual, c.dense, j, change)
    rows, weights = rowvals(c.sparse), nonzeros(c.sparse)
    @inbounds for k in nzrange(c.sparse, j)
        residual[rows[k]] += change * weights[k]
    end
    return nothing
end

function predict_annotations!(mu, a::HybridAnnotationDesign, coefficients, steps::Val{K}) where K
    size(mu) == (size(a, 1), K) && size(coefficients) == (size(a, 2), K) ||
        throw(DimensionMismatch("Inconsistent annotation predictor dimensions"))
    if isnothing(a.binary)
        mu .= view(coefficients, 1:1, :)
    else
        predict_annotations!(mu, a.binary, coefficients[a.binary_features, :], steps)
    end
    # Gather only small coefficient matrices, never the full SNP-by-feature array.
    if !isempty(a.sparse_features)
        mul!(mu, a.columns.sparse, coefficients[a.sparse_features, :], 1.0, 1.0)
    end
    if !isempty(a.dense_features)
        mul!(mu, a.columns.dense, coefficients[a.dense_features, :], 1.0, 1.0)
    end
    return nothing
end
