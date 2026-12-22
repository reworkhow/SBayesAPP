using Random

@testset "Hybrid annotations preserve SNP and feature order" begin
    rng = MersenneTwister(155)
    n = 64
    features = zeros(n, 6)
    features[1:3:n, 1] .= 1
    features[:, 2] .= randn(rng, n)
    # The first block alone looks binary for this column.
    features[[3, 7, 14, 56], 3] .= [1.0, 1.0, -0.75, 0.25]
    features[2:4:n, 4] .= 1
    features[[1, 4, 12, 33], 5] .= [0.25, -1.5, 0.5, 2.0]
    features[:, 6] .= randn(rng, n)
    function make_block(id, rows)
        SBayesAPP.NonMPIBlockData(
            id, ones(2, length(rows)), [zeros(2), zeros(2)], rows, [100.0, 100.0],
            features[rows, :], nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
        )
    end
    blocks = [make_block(1, collect(63:-2:1)), make_block(2, collect(2:2:n))]
    dense = hcat(ones(n), features)
    design = SBayesAPP.prepare_marker_probit_tree_block_state!(blocks)
    @test design isa SBayesAPP.HybridAnnotationDesign
    @test Matrix(design) == dense

    # Independent reference: restore the old contribution before each draw.
    # The intercept is unpenalized and sampled before any permutation.
    function reference_sweep!(beta, X, residual, prior_var, order)
        residual .+= beta[1]
        beta[1] = sum(residual) / length(residual) + randn() / sqrt(length(residual))
        residual .-= beta[1]
        for j in (isnothing(order) ? (2:length(beta)) : shuffle!(order))
            column = X[:, j]
            residual .+= column .* beta[j]
            precision = sum(abs2, column) + inv(prior_var)
            beta[j] = sum(column .* residual) / precision + randn() / sqrt(precision)
            residual .-= column .* beta[j]
        end
    end

    for active in (Base.OneTo(n), [56, 3, 14, 7, 2, 33, 4]), shuffled in (false, true)
        columns = SBayesAPP.active_annotation_design(design, active)
        beta, residual = randn(rng, size(dense, 2)), randn(rng, length(active))
        order = shuffled ? collect(2:length(beta)) : nothing
        expected_beta, expected_residual = copy(beta), copy(residual)
        expected_order = shuffled ? copy(order) : nothing
        for seed in (33, 34)
            Random.seed!(seed)
            reference_sweep!(expected_beta, dense[active, :], expected_residual, 0.7, expected_order)
            next_draw = rand()
            Random.seed!(seed)
            SBayesAPP.update_marker_probit_tree_coefficients!(beta, columns, residual, 0.7, order)
            @test rand() == next_draw
            @test order == expected_order
            @test beta ≈ expected_beta
            @test residual ≈ expected_residual
        end
    end

    start_pi = Dict((0., 0.) => 0.7, (1., 1.) => 0.1, (1., 0.) => 0.1, (0., 1.) => 0.1)
    for model in (:marker_probit_tree, :marker_probit_tree_bayesr)
        classes = model == :marker_probit_tree ? (0:1) : (1:4)
        delta = [rand(rng, classes, n) for _ in 1:2]
        function run_sweeps(X; kwargs...)
            Random.seed!(412)
            state = SBayesAPP.initialize_marker_probit_tree_state(X, start_pi; prior_model=model, kwargs...)
            for _ in 1:2
                SBayesAPP.update_marker_probit_tree_priors!(state, delta)
            end
            return state
        end
        fixed = run_sweeps(design; shuffle_annotations=false)
        shuffled = run_sweeps(design)
        @test isnothing(fixed.annotation_order)
        @test sort(shuffled.annotation_order) == collect(2:size(dense, 2))
        @test fixed.design_matrix === design
        @test fixed.coefficients != shuffled.coefficients
        @test shuffled.coefficients == run_sweeps(design; shuffle_annotations=true).coefficients
        for (state, flag) in ((fixed, false), (shuffled, true))
            ref = run_sweeps(dense; shuffle_annotations=flag)
            @test state.coefficients ≈ ref.coefficients
            @test state.variance ≈ ref.variance
            @test state.mu ≈ dense * state.coefficients
            @test state.snp_pi ≈ ref.snp_pi
        end
    end
end

@testset "Per-column selection and missing storage groups" begin
    # At the boundary 2/8 values are nonzero. One additional value selects dense.
    weighted = [0.5, -2.0, 0, 0, 0, 0, 0, 0]
    binary = [0., 0., 1., 0., 0., 1., 1., 0.]
    dense = [0., 0., 0., 0., 0., 0.25, 2., 1.]
    for (columns, groups) in (
        ([weighted], [:sparse]),
        ([dense, weighted], [:dense, :sparse]),
        ([binary, dense], [:binary, :dense]),
        ([weighted, binary], [:sparse, :binary]),
    )
        x = hcat(columns...)
        ref = hcat(ones(8), x)
        design = SBayesAPP.build_marker_annotation_design([(snp_indices=1:8, anno_matrix=x)])
        @test first.(design.columns.locations) == groups
        @test Matrix(design) == ref
        @test_throws BoundsError design[9, 1]
        @test_throws BoundsError design[1, 0]
        @test SBayesAPP.active_annotation_design(design, Base.OneTo(8)) === design.columns
        for active in ([8, 6, 3], [1], Int[])
            selected = SBayesAPP.active_annotation_design(design, active)
            @test size(selected) == (length(active), size(ref, 2))
            for j in 2:size(ref, 2)
                xj = ref[active, j]
                r = ones(length(active))
                @test SBayesAPP.annotation_sums(selected, j, r) == (sum(abs2, xj), sum(xj))
                SBayesAPP.adjust_annotation_residual!(r, selected, j, 0.5)
                @test r == 1 .+ 0.5 .* xj
            end
        end
        for k in (3, 7)
            beta = reshape(Float64.(1:(k * size(ref, 2))), :, k)
            mu = fill(NaN, 8, k)
            SBayesAPP.predict_annotations!(mu, design, beta, Val(k))
            @test mu == ref * beta
        end
    end
end
