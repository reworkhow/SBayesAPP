@testset "Annotation sweep configuration" begin
    function cli_args(config)
        cmd = SBayesAPP.build_nonmpi_cmd(config)
        return cmd.exec[findfirst(==("--data_path"), cmd.exec):end]
    end

    args = ("data/", "analysis/", 10, 1234, "annot.txt", "annot_dict", "XXX",
            "XXX", "st/", 1, 100, 100, false)
    group = SBayesAPP.NonMPIConfig(args...)
    @test !group.shuffle_annotations
    @test "--shuffle_annotations" ∉ cli_args(group)
    @test !SBayesAPP.parse_nonmpi_args(cli_args(group)).shuffle_annotations
    @test_throws ErrorException SBayesAPP.parse_nonmpi_args([cli_args(group); "--shuffle_annotations"; "true"])
    @test_throws ErrorException SBayesAPP.NonMPIConfig(args...; shuffle_annotations=true)
    old_fields = ntuple(i -> getfield(group, i), 27)
    @test SBayesAPP.NonMPIConfig(old_fields...) == group

    for model in (:marker_probit_tree, :marker_probit_tree_bayesr)
        config = SBayesAPP.NonMPIConfig(args...; annotation_prior_model=model)
        @test config.shuffle_annotations
        @test SBayesAPP.NonMPIConfig(ntuple(i -> getfield(config, i), 27)...) == config
        fixed = SBayesAPP.NonMPIConfig(args...; annotation_prior_model=model, shuffle_annotations=false)
        @test !fixed.shuffle_annotations

        # Exercise the CLI default separately from an explicit dry-run setting.
        base = cli_args(config)
        option = findfirst(==("--shuffle_annotations"), base)
        @test base[option+1] == "true"
        deleteat!(base, option:option+1)
        @test SBayesAPP.parse_nonmpi_args(base) == config
        @test SBayesAPP.parse_nonmpi_args([base; "--shuffle-annotations=true"]) == config
        @test SBayesAPP.parse_nonmpi_args([base; "--shuffle_annotations"; "false"]) == fixed
        @test SBayesAPP.parse_nonmpi_args([base; "--shuffle-annotations=false"]) == fixed
        @test_throws ErrorException SBayesAPP.parse_nonmpi_args([base; "--shuffle_annotations"; "yes"])
        for run in (config, fixed)
            @test SBayesAPP.parse_nonmpi_args(cli_args(run)) == run
            settings = SBayesAPP.build_nonmpi_sampler_settings(run)
            @test settings.shuffle_annotations == run.shuffle_annotations
            mktempdir() do dir
                SBayesAPP.write_nonmpi_run_config(dir, (; config=run, settings))
                lines = readlines(joinpath(dir, "run_config.toml"))
                @test "shuffle_annotations = $(run.shuffle_annotations)" in lines
            end
        end
    end
end
