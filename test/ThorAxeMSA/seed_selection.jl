@testset "Optional EPLI and absence metadata" begin
    score = Iduna.EPLIScore(-2)
    seed_kwargs = (; pid = 10, stockholm_path = "seed.sto", summary_path = "summary.csv")
    for (epli, reason) in ((score, nothing), (nothing, nothing),
        (nothing, :sampling_disabled), (nothing, :not_recorded), (nothing, :ineligible))
        seed = Iduna.SeedSelection(; seed_kwargs..., epli, missing_epli_reason = reason)
        @test seed.epli === epli
        @test seed.missing_epli_reason === reason
        if epli === nothing
            @test_throws ArgumentError Iduna.epli_value(seed)
        else
            @test Iduna.epli_value(seed) === -2.0
        end
        @test !hasproperty(seed, :score)
        relative = Iduna.Utils._relative_seed_paths(seed, pwd())
        @test relative.epli === epli
        @test relative.missing_epli_reason === reason
        summary = Iduna.Utils._seed_summary(seed)
        data = Iduna.Utils.JSON.parse(Iduna.Utils.JSON.json(summary))
        @test data["missing_epli_reason"] == (reason === nothing ? nothing : String(reason))
        loaded = Iduna._load_result_seed_record(data, pwd())
        @test loaded.epli === epli
        @test loaded.missing_epli_reason === reason
    end
    @test Iduna.SeedSelection(; seed_kwargs..., epli = missing).epli === nothing
    @test Iduna.epli_value(Iduna.SeedSelection(; seed_kwargs..., epli = 150)) === 150.0
    @test_throws ArgumentError Iduna.SeedSelection(; seed_kwargs...,
        epli = nothing, missing_epli_reason = :unknown)
    @test_throws ArgumentError Iduna.SeedSelection(; seed_kwargs...,
        epli = score, missing_epli_reason = :sampling_disabled)
    legacy = Dict("pid" => 10, "stockholm_path" => "seed.sto", "summary_path" => "s.csv")
    unavailable = Iduna._load_result_seed_record(legacy, pwd())
    @test unavailable.epli === nothing
    @test unavailable.missing_epli_reason === :not_recorded
    @test Iduna._load_result_seed_record(merge(legacy, Dict("epli" => 150)), pwd()).epli.value ==
          150
    for data in (Dict("epli" => NaN), Dict("epli" => Inf),
        Dict("epli" => 2, "missing_epli_reason" => "sampling_disabled"),
        Dict("epli" => nothing, "missing_epli_reason" => "unknown"))
        @test_throws ArgumentError Iduna._load_result_seed_record(merge(legacy, data), pwd())
    end
end

# Keep the original text of malformed fields and signed zeros.
write_seed_csv(path, lines...) = write(path, join(lines, "\n") * "\n")

@testset "Sampled selection requires scores" begin
    T = Iduna.ThorAxeMSA
    mktempdir() do tmp
        path = joinpath(tmp, "candidates.csv")
        header = "pid,pid_order,eligible,selected,epli,stockholm_path,fasta_path," *
                 "selection_mode,pid_sample_count,missing_epli_reason"
        valid = "10,1,true,true,75,s10.sto,s10.fa,sampled_selection,2,"
        # A single malformed cell must not be inferred as a valid number.
        for token in ("false", "true", "1e-500", "2.5", "9223372036854775808")
            write_seed_csv(path, header, "10,1,true,true,,s10.sto,s10.fa,,$token,")
            @test_throws T.CSV.Error T._selected_candidate_seeds(path)
        end
        write_seed_csv(path, header, replace(valid, "10,1," => "true,1,"))
        @test_throws T.CSV.Error T.select_best_seed(path)
        for (value, mode, count, reason) in (
            ("", "sampled_selection", 2, "sampling_disabled"),
            ("", "all_candidates", 2, "sampling_disabled"),
            ("1", "unknown", 2, ""),
            ("1", "sampled_selection", -1, ""),
            ("invalid", "sampled_selection", 2, ""),
            ("1", "sampled_selection", 2, "sampling_disabled"),
            ("", "all_candidates", 0, "ineligible"))
            bad = "20,2,true,false,$value,s20.sto,s20.fa,$mode,$count,$reason"
            write_seed_csv(path, header, valid, bad)
            @test_throws ArgumentError T.select_best_seed(path)
            @test_throws ArgumentError T._selected_candidate_seeds(path)
        end
        # Absence reasons are optional when sampling metadata establishes absence.
        for reason in ("sampling_disabled", "")
            write_seed_csv(path, header, "10,1,true,true,,s10.sto,s10.fa,all_candidates,0,$reason")
            absent = only(T._selected_candidate_seeds(path))
            @test absent.epli === nothing
            @test absent.missing_epli_reason === :sampling_disabled
            @test_throws ArgumentError T.select_best_seed(path)
        end
        write_seed_csv(path, header, replace(valid, "true,true" => "false,true"))
        @test_throws ArgumentError T._selected_candidate_seeds(path)
        write_seed_csv(path, header, replace(valid, "true,true" => "true,false"))
        @test isempty(T._selected_candidate_seeds(path))

        # Filtering and ordering must keep each parsed score attached to its PID.
        write_seed_csv(path, header,
            "30,3,true,false,-2,s30.sto,s30.fa,sampled_selection,2,", valid,
            "20,2,false,false,NaN,s20.sto,s20.fa,sampled_selection,2,",
            "40,4,true,true,150,s40.sto,s40.fa,sampled_selection,2,")
        best = T.select_best_seed(path)
        @test (best.pid, best.epli.value) == (40, 150)
        @test [(s.pid, s.epli.value) for s in T._selected_candidate_seeds(path)] ==
              [(10, 75), (40, 150)]
        @test [(s.pid, s.epli.value) for s in T._eligible_candidate_seeds(path)] ==
              [(10, 75), (30, -2), (40, 150)]
        # Without eligibility metadata, every candidate must be valid before cache reuse.
        write_seed_csv(path, "pid,selected,epli,stockholm_path,fasta_path",
            "10,true,75,s10.sto,s10.fa", "20,false,NaN,s20.sto,s20.fa")
        @test_throws ArgumentError T._selected_candidate_seeds(path)
        # Zero remains eligible; ties still use MSA size and then PID order.
        size_header = "pid,pid_order,eligible,epli,n_sequences_msa0,stockholm_path,fasta_path"
        write_seed_csv(path, size_header, "10,2,true,0,2,s10.sto,s10.fa",
            "20,1,true,0,3,s20.sto,s20.fa")
        @test T.select_best_seed(path).pid == 20
        # Signed zeros are the same scientific score. Both MSA size and PID order
        # must break their ties, while the selected seed retains its original sign.
        for (first_score, second_score) in (("-0.0", "0.0"), ("0.0", "-0.0"))
            for (first_size, second_size) in ((5, 2), (3, 3))
                write_seed_csv(path, size_header,
                    "10,1,true,$first_score,$first_size,s10.sto,s10.fa",
                    "20,2,true,$second_score,$second_size,s20.sto,s20.fa")
                best = T.select_best_seed(path)
                @test best.pid == 10
                @test best.epli.value === parse(Float64, first_score)
            end
        end
        # Rank the validated Float64 values. These integer inputs become the same
        # score, so the larger MSA must win the tie.
        write_seed_csv(path, size_header,
            "10,2,true,9007199254740992,5,s10.sto,s10.fa",
            "20,1,true,9007199254740993,2,s20.sto,s20.fa")
        best = T.select_best_seed(path)
        @test best.pid == 10
        @test best.epli.value == 9007199254740992.0
        @test T._sampling_disabled((; pid_sample_count = 0))
        @test !T._sampling_disabled((; selection_mode = "sampled_selection"))
        @test T._sampling_disabled((; selection_mode = "all_candidates"))
    end
end

@testset "Candidate CSV values and missing fields" begin
    T = Iduna.ThorAxeMSA
    readers = (T.select_best_seed, T._selected_candidate_seeds, T._eligible_candidate_seeds)
    mktempdir() do tmp
        path = joinpath(tmp, "candidate_summary.csv")
        header = "pid,pid_order,eligible,selected,epli,stockholm_path,fasta_path"
        valid = "10,1,true,true,7.5e1,s10.sto,s10.fa"
        # A leading 1 followed by true can make CSV infer strings and hide the first row.
        for (a, b) in (("1", "true"), ("true", "1"))
            first_row = "10,1,$a,$a,75,s10.sto,s10.fa"
            second_row = "20,2,$b,$b,50,s20.sto,s20.fa"
            write_seed_csv(path, header, first_row, second_row)
            @test [s.pid for s in T._selected_candidate_seeds(path)] == [10, 20]
            write_seed_csv(path, header, replace(first_row, "75" => "NaN"), second_row)
            for reader in readers
                @test_throws ArgumentError reader(path)
            end
        end
        for flags in ("invalid,false", "true,invalid")
            write_seed_csv(path, header, valid, "20,2,$flags,50,s20.sto,s20.fa")
            @test_throws T.CSV.Error T._selected_candidate_seeds(path)
        end

        # Only eligible rows need a valid numeric field.
        for token in ("NA", "invalid", "false")
            write_seed_csv(path, header, valid, "20,2,false,false,$token,s20.sto,s20.fa")
            @test Iduna.epli_value(T.select_best_seed(path)) === 75.0
            @test Iduna.epli_value(only(T._selected_candidate_seeds(path))) === 75.0
            @test Iduna.epli_value(only(T._eligible_candidate_seeds(path))) === 75.0

            write_seed_csv(path, header, valid, "20,2,true,false,$token,s20.sto,s20.fa")
            for reader in readers
                @test_throws "PID 20" reader(path)
            end
        end
        # CSV booleans must not become numbers when every cell looks boolean.
        write_seed_csv(path, header, "10,1,true,true,true,s10.sto,s10.fa")
        @test_throws ArgumentError T.select_best_seed(path)

        for value in ("NaN", "Inf", "-Inf", "1e1000")
            write_seed_csv(path, header, "10,1,true,false,90,pid10.sto,pid10.fa",
                "20,2,true,true,$value,pid20.sto,pid20.fa")
            for reader in readers
                @test_throws ArgumentError reader(path)
            end
        end
        for (value, reader) in (
            ("NaN", T._selected_candidate_seeds), ("-Inf", T.select_best_seed))
            write_seed_csv(path, header, "10,1,true,true,90,pid10.sto,pid10.fa",
                "20,2,true,false,$value,pid20.sto,pid20.fa")
            @test_throws ArgumentError reader(path)
        end

        # Older summaries can lack eligibility or score columns.
        write_seed_csv(path, "pid,pid_order,selected,epli,stockholm_path,fasta_path",
            "10,1,true,NaN,pid10.sto,pid10.fa")
        @test_throws ArgumentError T._selected_candidate_seeds(path)
        write_seed_csv(path, "pid,pid_order,eligible,selected,stockholm_path,fasta_path",
            "10,1,true,true,pid10.sto,pid10.fa")
        @test isnothing(only(T._eligible_candidate_seeds(path)).epli)
        @test_throws ArgumentError T._selected_candidate_seeds(path)

        write_seed_csv(path, header * ",selection_mode,pid_sample_count",
            "10,1,true,true,,pid10.sto,pid10.fa,all_candidates,0",
            "20,2,true,true,,pid20.sto,pid20.fa,all_candidates,0")
        for reader in (T._eligible_candidate_seeds, T._selected_candidate_seeds)
            @test all(seed -> isnothing(seed.epli), reader(path))
        end

        write_seed_csv(path, header, "10,1,true,false,-2,pid10.sto,pid10.fa",
            "20,2,true,true,150,pid20.sto,pid20.fa", "30,3,false,false,NaN,pid30.sto,pid30.fa")
        @test T.select_best_seed(path).epli.value == 150.0
        @test only(T._selected_candidate_seeds(path)).epli.value == 150.0
        @test [seed.epli.value for seed in T._eligible_candidate_seeds(path)] ==
              [-2.0, 150.0]
    end
end
