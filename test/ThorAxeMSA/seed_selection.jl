@testset "Optional EPLI and absence metadata" begin
    score = Iduna.EPLIScore(-2)
    seed_kwargs = (; pid = 10, stockholm_path = "seed.sto", summary_path = "summary.csv")
    for (epli, reason) in ((score, nothing), (nothing, nothing),
        (nothing, :sampling_disabled), (nothing, :not_recorded), (nothing, :ineligible))
        seed = Iduna.SeedSelection(; seed_kwargs..., epli, epli_reason = reason)
        @test seed.epli === epli
        @test seed.epli_reason === reason
        if epli === nothing
            @test_throws ArgumentError Iduna.epli_value(seed)
        else
            @test Iduna.epli_value(seed) === -2.0
        end
        @test !hasproperty(seed, :score)
        relative = Iduna.Utils._relative_seed_paths(seed, pwd())
        @test relative.epli === epli
        @test relative.epli_reason === reason
        summary = Iduna.Utils._seed_summary(seed)
        data = Iduna.Utils.JSON.parse(Iduna.Utils.JSON.json(summary))
        loaded = Iduna._load_result_seed_record(data, pwd())
        @test loaded.epli === epli
        @test loaded.epli_reason === reason
    end
    @test Iduna.SeedSelection(; seed_kwargs..., epli = missing).epli === nothing
    @test Iduna.epli_value(Iduna.SeedSelection(; seed_kwargs..., epli = 150)) === 150.0
    @test_throws ArgumentError Iduna.SeedSelection(; seed_kwargs...,
        epli = nothing, epli_reason = :unknown)
    @test_throws ArgumentError Iduna.SeedSelection(; seed_kwargs...,
        epli = score, epli_reason = :sampling_disabled)
    legacy = Dict("pid" => 10, "stockholm_path" => "seed.sto", "summary_path" => "s.csv")
    unavailable = Iduna._load_result_seed_record(legacy, pwd())
    @test unavailable.epli === nothing
    @test unavailable.epli_reason === :not_recorded
    @test Iduna._load_result_seed_record(merge(legacy, Dict("epli" => 150)), pwd()).epli.value ==
          150
    for data in (Dict("epli" => NaN), Dict("epli" => Inf),
        Dict("epli" => 2, "epli_reason" => "sampling_disabled"),
        Dict("epli" => nothing, "epli_reason" => "unknown"))
        @test_throws ArgumentError Iduna._load_result_seed_record(merge(legacy, data), pwd())
    end
end

@testset "Positional SeedSelection compatibility" begin
    fields = ("seed.sto", "seed.fa", "blocks.tsv", "summary.csv", true, "work")
    for epli in (missing, 12.5)
        seed = Iduna.SeedSelection(10.0, epli, fields...)
        @test seed === Iduna.SeedSelection(; pid = 10.0, epli,
            stockholm_path = "seed.sto", fasta_path = "seed.fa",
            s_exon_blocks_tsv = "blocks.tsv", summary_path = "summary.csv",
            used_fallback_dir = true, workdir = "work")
    end
    @test_throws ArgumentError Iduna.SeedSelection(10.0, Inf, fields...)
end

@testset "Sampled selection requires scores" begin
    T = Iduna.ThorAxeMSA
    mktempdir() do tmp
        path = joinpath(tmp, "candidates.csv")
        header = "pid,pid_order,eligible,selected,epli,stockholm_path,fasta_path,selection_mode,pid_sample_count,epli_reason\n"
        valid = "10,1,true,true,75,s10.sto,s10.fa,sampled_selection,2,\n"
        # A single malformed cell must not be inferred as a valid number.
        for token in ("false", "true", "1e-500", "2.5", "9223372036854775808")
            write(path, header * "10,1,true,true,,s10.sto,s10.fa,,$token,\n")
            @test_throws T.CSV.Error T._selected_candidate_seeds(path)
        end
        write(path, header * replace(valid, "10,1," => "true,1,"))
        @test_throws T.CSV.Error T.select_best_seed(path)
        for bad in (
            "20,2,true,false,,s20.sto,s20.fa,sampled_selection,2,sampling_disabled\n",
            "20,2,true,false,,s20.sto,s20.fa,all_candidates,2,sampling_disabled\n",
            "20,2,true,false,1,s20.sto,s20.fa,unknown,2,\n",
            "20,2,true,false,1,s20.sto,s20.fa,sampled_selection,-1,\n",
            "20,2,true,false,invalid,s20.sto,s20.fa,sampled_selection,2,\n",
            "20,2,true,false,1,s20.sto,s20.fa,sampled_selection,2,sampling_disabled\n",
            "20,2,true,false,,s20.sto,s20.fa,all_candidates,0,ineligible\n")
            write(path, header * valid * bad)
            @test_throws ArgumentError T.select_best_seed(path)
            @test_throws ArgumentError T._selected_candidate_seeds(path)
        end
        # Absence reasons are optional when sampling metadata establishes absence.
        for reason in ("sampling_disabled", "")
            write(path, header *
                        "10,1,true,true,,s10.sto,s10.fa,all_candidates,0,$reason\n")
            absent = only(T._selected_candidate_seeds(path))
            @test absent.epli === nothing
            @test absent.epli_reason === :sampling_disabled
            @test_throws ArgumentError T.select_best_seed(path)
        end
        write(path, header * replace(valid, "true,true" => "false,true"))
        @test_throws ArgumentError T._selected_candidate_seeds(path)
        write(path, header * replace(valid, "true,true" => "true,false"))
        @test isempty(T._selected_candidate_seeds(path))

        # Filtering and ordering must keep each parsed score attached to its PID.
        write(path,
            header *
            "30,3,true,false,-2,s30.sto,s30.fa,sampled_selection,2,\n" * valid *
            "20,2,false,false,NaN,s20.sto,s20.fa,sampled_selection,2,\n" *
            "40,4,true,true,150,s40.sto,s40.fa,sampled_selection,2,\n")
        best = T.select_best_seed(path)
        @test (best.pid, best.epli.value) == (40, 150)
        @test [(s.pid, s.epli.value) for s in T._selected_candidate_seeds(path)] ==
              [(10, 75), (40, 150)]
        @test [(s.pid, s.epli.value) for s in T._eligible_candidate_seeds(path)] ==
              [(10, 75), (30, -2), (40, 150)]
        # Without eligibility metadata, every candidate must be valid before cache reuse.
        write(path,
            "pid,selected,epli,stockholm_path,fasta_path\n" *
            "10,true,75,s10.sto,s10.fa\n20,false,NaN,s20.sto,s20.fa\n")
        @test_throws ArgumentError T._selected_candidate_seeds(path)
        # Zero remains eligible; ties still use MSA size and then PID order.
        write(path,
            "pid,pid_order,eligible,epli,n_sequences_msa0,stockholm_path,fasta_path\n" *
            "10,2,true,0,2,s10.sto,s10.fa\n20,1,true,0,3,s20.sto,s20.fa\n")
        @test T.select_best_seed(path).pid == 20
        # Signed zeros are the same scientific score. Both MSA size and PID order
        # must break their ties, while the selected seed retains its original sign.
        for (first_score, second_score) in (("-0.0", "0.0"), ("0.0", "-0.0"))
            for (first_size, second_size) in ((5, 2), (3, 3))
                write(path,
                    "pid,pid_order,eligible,epli,n_sequences_msa0,stockholm_path,fasta_path\n" *
                    "10,1,true,$first_score,$first_size,s10.sto,s10.fa\n" *
                    "20,2,true,$second_score,$second_size,s20.sto,s20.fa\n")
                best = T.select_best_seed(path)
                @test best.pid == 10
                @test best.epli.value === parse(Float64, first_score)
            end
        end
        # Rank the validated Float64 values. These integer inputs become the same
        # score, so the larger MSA must win the tie.
        write(path,
            "pid,pid_order,eligible,epli,n_sequences_msa0,stockholm_path,fasta_path\n" *
            "10,2,true,9007199254740992,5,s10.sto,s10.fa\n" *
            "20,1,true,9007199254740993,2,s20.sto,s20.fa\n")
        best = T.select_best_seed(path)
        @test best.pid == 10
        @test best.epli.value == 9007199254740992.0
        @test T._sampling_disabled((; pid_sample_count = 0))
        @test !T._sampling_disabled((; selection_mode = "sampled_selection"))
        @test T._sampling_disabled((; selection_mode = "all_candidates"))
    end
end

@testset "Only eligible CSV scores affect selection" begin
    T = Iduna.ThorAxeMSA
    mktempdir() do tmp
        path = joinpath(tmp, "candidates.csv")
        header = "pid,pid_order,eligible,selected,epli,stockholm_path,fasta_path\n"
        valid = "10,1,true,true,7.5e1,s10.sto,s10.fa\n"
        for token in ("NA", "invalid", "false")
            write(path, header * valid * "20,2,false,false,$token,s20.sto,s20.fa\n")
            @test Iduna.epli_value(T.select_best_seed(path)) === 75.0
            @test Iduna.epli_value(only(T._selected_candidate_seeds(path))) === 75.0
            @test Iduna.epli_value(only(T._eligible_candidate_seeds(path))) === 75.0

            write(path, header * valid * "20,2,true,false,$token,s20.sto,s20.fa\n")
            for select in (T.select_best_seed, T._selected_candidate_seeds,
                T._eligible_candidate_seeds)
                @test_throws "PID 20" select(path)
            end
        end
        # CSV booleans must not become numbers when every cell looks boolean.
        write(path, header * "10,1,true,true,true,s10.sto,s10.fa\n")
        @test_throws ArgumentError T.select_best_seed(path)
    end
end

@testset "Finite seed-selection scores" begin
    mktempdir() do tmp
        summary = joinpath(tmp, "candidate_summary.csv")
        header = "pid,pid_order,eligible,selected,epli,stockholm_path,fasta_path\n"
        for value in ("NaN", "Inf", "-Inf", "1e1000")
            write(summary,
                header *
                "10,1,true,false,90,pid10.sto,pid10.fa\n" *
                "20,2,true,true,$(value),pid20.sto,pid20.fa\n")
            @test_throws ArgumentError Iduna.ThorAxeMSA.select_best_seed(summary)
            @test_throws ArgumentError Iduna.ThorAxeMSA._selected_candidate_seeds(summary)
            @test_throws ArgumentError Iduna.ThorAxeMSA._eligible_candidate_seeds(summary)
        end
        write(summary,
            header *
            "10,1,true,true,90,pid10.sto,pid10.fa\n" *
            "20,2,true,false,NaN,pid20.sto,pid20.fa\n")
        @test_throws ArgumentError Iduna.ThorAxeMSA._selected_candidate_seeds(summary)

        write(summary,
            header *
            "10,1,true,true,90,pid10.sto,pid10.fa\n" *
            "20,2,true,false,-Inf,pid20.sto,pid20.fa\n")
        @test_throws ArgumentError Iduna.ThorAxeMSA.select_best_seed(summary)

        write(summary,
            "pid,pid_order,selected,epli,stockholm_path,fasta_path\n" *
            "10,1,true,NaN,pid10.sto,pid10.fa\n")
        @test_throws ArgumentError Iduna.ThorAxeMSA._selected_candidate_seeds(summary)

        write(summary,
            "pid,pid_order,eligible,selected,stockholm_path,fasta_path\n" *
            "10,1,true,true,pid10.sto,pid10.fa\n")
        @test isnothing(only(Iduna.ThorAxeMSA._eligible_candidate_seeds(summary)).epli)
        @test_throws ArgumentError Iduna.ThorAxeMSA._selected_candidate_seeds(summary)

        write(summary,
            chomp(header) * ",selection_mode,pid_sample_count\n" *
            "10,1,true,true,,pid10.sto,pid10.fa,all_candidates,0\n" *
            "20,2,true,true,,pid20.sto,pid20.fa,all_candidates,0\n")
        @test all(isnothing(seed.epli)
        for seed in Iduna.ThorAxeMSA._eligible_candidate_seeds(summary))
        @test all(isnothing(seed.epli)
        for seed in Iduna.ThorAxeMSA._selected_candidate_seeds(summary))

        write(summary,
            header *
            "10,1,true,false,-2,pid10.sto,pid10.fa\n" *
            "20,2,true,true,150,pid20.sto,pid20.fa\n" *
            "30,3,false,false,NaN,pid30.sto,pid30.fa\n")
        @test Iduna.ThorAxeMSA.select_best_seed(summary).epli.value == 150.0
        @test only(Iduna.ThorAxeMSA._selected_candidate_seeds(summary)).epli.value == 150.0
        @test [seed.epli.value
               for seed in Iduna.ThorAxeMSA._eligible_candidate_seeds(summary)] ==
              [-2.0, 150.0]
    end
end
