using Random

@testset "Binary annotation storage" begin
    function block(id, rows, annotations)
        n = length(rows)
        SBayesAPP.NonMPIBlockData(
            id, ones(2, n), [zeros(2), zeros(2)], rows, [100.0, 100.0], annotations,
            nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
        )
    end

    # Out-of-order global SNPs, overlapping annotations, empty row and an interaction.
    blocks = [
        block(1, [3, 1], [1.0 1.0 1.0; 0.0 0.0 0.0]),
        block(2, [2, 4], [1.0 0.0 0.0; 0.0 1.0 0.0]),
    ]
    dense = SBayesAPP.build_global_annotation_design(blocks)
    design = SBayesAPP.prepare_marker_probit_tree_block_state!(blocks)
    @test design isa SBayesAPP.BinaryAnnotationDesign
    @test Matrix(design) == dense
    @test all(b -> isempty(b.anno_matrix), blocks)
    @test SBayesAPP.active_annotation_design(design, Base.OneTo(4)) === design.columns
    @test eltype(design.annotations) == UInt8
    @test eltype(design.columns.markers) == Int32

    for width in (0, 155, 255, 256)
        mask = falses(3, width)
        width > 0 && (mask[2, end] = true)
        a = SBayesAPP.BinaryAnnotationDesign(mask)
        @test Matrix(a) == hcat(ones(3), mask)
    end

    bad = [block(1, [1], ones(1, 1)), block(2, [2], ones(1, 2))]
    @test_throws DimensionMismatch SBayesAPP.prepare_marker_probit_tree_block_state!(bad)
    @test all(b -> !isempty(b.anno_matrix), bad)

    for value in (-1.0, 0.25)
        mixed = [block(1, [1], ones(1, 1)), block(2, [2], fill(value, 1, 1))]
        weighted = SBayesAPP.prepare_marker_probit_tree_block_state!(mixed)
        @test weighted isa Matrix{Float64}
        @test weighted == [1.0 1.0; 1.0 value]
        @test all(b -> !isempty(b.anno_matrix), mixed)
    end
end

@testset "Dense and sparse single-site Gibbs agree" begin
    start_pi = Dict((0., 0.) => 0.7, (1., 1.) => 0.1, (1., 0.) => 0.1, (0., 1.) => 0.1)
    rng = MersenneTwister(155)
    mask = rand(rng, 64, 156) .< 0.06
    mask[:, 1] .= false
    mask[:, end] .= .!vec(any(mask[:, 1:end-1], dims=2))
    design = SBayesAPP.BinaryAnnotationDesign(mask)
    dense = hcat(ones(64), mask)
    @test Base.summarysize(design) < Base.summarysize(dense) ÷ 10

    # Compact row indices must track the active residual order.
    active = [53, 3, 19, 2]
    beta = randn(rng, 157)
    residual = randn(rng, length(active))
    sparse_beta, sparse_residual = copy(beta), copy(residual)
    Random.seed!(33)
    SBayesAPP.update_marker_probit_tree_coefficients!(beta, dense[active, :], residual, 0.7)
    next_draw = rand()
    Random.seed!(33)
    columns = SBayesAPP.active_annotation_design(design, active)
    SBayesAPP.update_marker_probit_tree_coefficients!(sparse_beta, columns, sparse_residual, 0.7)
    @test rand() == next_draw
    @test sparse_beta ≈ beta
    @test sparse_residual ≈ residual
    @test_throws DimensionMismatch SBayesAPP.update_marker_probit_tree_coefficients!(
        sparse_beta, columns, zeros(3), 0.7,
    )

    for model in (:marker_probit_tree, :marker_probit_tree_bayesr)
        ref = SBayesAPP.initialize_marker_probit_tree_state(dense, start_pi; prior_model=model)
        test = SBayesAPP.initialize_marker_probit_tree_state(design, start_pi; prior_model=model)
        @test test.design_matrix === design
        classes = model == :marker_probit_tree ? (0:1) : (1:4)
        for sweep in 1:3
            # In the middle sweep only the first regression has active rows.
            delta = sweep == 2 ? [fill(first(classes), 64) for _ in 1:2] :
                                 [rand(rng, classes, 64) for _ in 1:2]
            Random.seed!(400 + sweep)
            SBayesAPP.update_marker_probit_tree_priors!(ref, delta)
            next_draw = rand()
            Random.seed!(400 + sweep)
            SBayesAPP.update_marker_probit_tree_priors!(test, delta)
            @test rand() == next_draw
            @test test.coefficients ≈ ref.coefficients
            @test test.variance ≈ ref.variance
            @test test.mu ≈ ref.mu
            @test test.snp_pi ≈ ref.snp_pi
        end
    end
end
