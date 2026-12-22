@testset "Validate the fine-mapping design across LD blocks" begin
    function design(A, ranges)
        blocks = [(snp_indices=rows, anno_matrix=A[rows, :]) for rows in ranges]
        SBayesAPP.build_marker_annotation_design(blocks)
    end

    # The first feature is constant within each block. Neither block has
    # full rank alone, and the input SNPs are out of order.
    rows = [[3, 1, 2], [6, 4, 5]]
    x = [0., 0., 0., 1., 1., 1.]
    y = [1., 0., 0., 0., 0., 1.]
    rest = (x .+ y) .== 0
    @test Matrix(design([x y rest], rows)) == [ones(6) x y rest]
    @test Matrix(design(zeros(6, 0), rows)) == ones(6, 1)
    correlated = hcat(x, x .+ 1e-6 .* y)
    @test Matrix(design(correlated, rows)) == hcat(ones(6), correlated)

    for value in (0., 1., -2.5)
        @test_throws r"constant column.*2.*intercept" design([x fill(value, 6)], rows)
    end
    for value in (NaN, Inf, -Inf)
        z = copy(y)
        z[5] = value
        @test_throws r"finite values.*column 2" design([x z], rows)
    end
    for X in ([x x], [x 1 .- x], [x y x .+ y], [y 3 .* y .- 1])
        @test_throws r"collinear.*intercept" design(X, rows)
    end
    @test_throws r"collinear" design([1. 0.; 0. 1.], [1:1, 2:2])

    # All columns have identical extrema. The sample misses the two interior
    # weights, so only the full QR check can distinguish these cases.
    tall = zeros(4600, 3)
    tall[1500, :] .= 1
    tall[3333, 2] = tall[4000, 3] = 0.5
    ranges = [1:12, 13:1800, 1801:3400, 3401:4600]
    @test Matrix(design(tall, ranges)) == hcat(ones(4600), tall)
    tall[3333, 2] = 0
    @test_throws r"collinear" design(tall, ranges)

    # Tall, narrow designs expose roundoff in the blockwise reduction.
    indicator = Float64.(isodd.(1:15199))
    split_rows = [1:853, 854:12000, 12001:15199]
    @test_throws r"collinear" design([indicator indicator], split_rows)
    @test_throws r"collinear" design([indicator 1 .- indicator], split_rows)
    near = hcat(indicator, 1 .- indicator)
    near[8764, 2] -= 1e-6
    @test Matrix(design(near, split_rows)) == hcat(ones(15199), near)
end

# The bundled group-Dirichlet example has two complementary indicators.
# Test its rejection, then use category2 as the reference for fine mapping.
function fine_mapping_example_config(tmpdir, model)
    root = SBayesAPP.repo_root()
    source = joinpath(root, "example", "SBayesAPP_input_first10blks")
    output = joinpath(tmpdir, string(model, "_output"))
    function config(dir)
        SBayesAPP.NonMPIConfig(
            dir * "/", output * "/", 2, 42, "annotation_df.txt", "anno_matrix_dict",
            "XXX", "XXX", joinpath(root, "example", "ST_res") * "/", 1, 300000, 300000, false;
            burnin=0, annotation_prior_model=model,
            report_pleiotropic_qtl_effect_matrix=false,
            output_mcmc_delta=model == :marker_probit_tree_bayesr,
        )
    end
    @test_throws r"collinear.*intercept" SBayesAPP.run_nonmpi(config(source))
    @test !ispath(output)

    symlink(source, joinpath(tmpdir, "combined_dict"); dir_target=true)
    table = CSV.read(joinpath(source, "annotation_df.txt"), DataFrame)
    CSV.write(joinpath(tmpdir, "annotation_df.txt"), table[:, [:SNP, :category1]]; delim='\t')
    matrices = JLD2.load(joinpath(source, "anno_matrix_dict.jld2"), "my_anno_matrix_dict")
    jldopen(joinpath(tmpdir, "anno_matrix_dict.jld2"), "w") do file
        file["my_anno_matrix_dict"] = Dict(b => A[:, 1:1] for (b, A) in matrices)
    end
    return config(tmpdir), output
end
