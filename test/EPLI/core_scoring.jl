using MIToS.MSA: AnnotatedSequence

alignment_test_provenance = Iduna.EPLI._aligner_provenance("test-copy-aligner-v1";
    implementation_fn = () -> (; source_sha256 = "fixed-test-source"))

@testset "Explicit EPLI alignment provenance" begin
    @test_logs (:info, "EPLI alignment reuse disabled: no aligner_cache_id was supplied.") begin
        @test Iduna.EPLI._aligner_provenance(nothing;
            implementation_fn = () -> error("must not inspect untrusted callbacks")) ===
              nothing
    end
    unknown = Iduna.EPLI._aligner_provenance("callback-v1";
        implementation_fn = () -> nothing)
    @test unknown === nothing
    mktempdir() do tmp
        input = joinpath(tmp, "input.fasta")
        write(input, ">a\nACD\n>b\nACE\n>c\nACF\n")
        workdir = joinpath(tmp, "work")
        calls = Ref(0)
        padding = Ref("")
        aligner = function (source, destination; kwargs...)
            calls[] += 1
            open(destination, "w") do io
                for line in eachline(source)
                    println(io, startswith(line, '>') ? line : line * padding[])
                end
            end
            return destination
        end
        score_fn = (reference, sample; kwargs...) -> Iduna.EPLI.RawScore(5)
        run_epli = (;
            aligner_cache_id = nothing, sample_seed = 12) -> Iduna.EPLI.epli_score(
            input, workdir, aligner; aligner_cache_id, score_fn,
            normalization = :none, sample_count = 1,
            sample_fraction = 0.5, sample_seed, progress_enabled = false)
        for invalid in ("", " \t\n")
            @test_throws ArgumentError run_epli(; aligner_cache_id = invalid)
            @test !isdir(workdir)
            @test calls[] == 0
        end
        first_result = @test_logs (
            :info, "EPLI alignment reuse disabled: no aligner_cache_id was supplied.") run_epli()
        subset_path = joinpath(workdir, "samples", "sequence_subset_001_sequences.fasta")
        subset = read(subset_path, String)
        padding[] = "-"
        second_result = @test_logs (
            :info, "EPLI alignment reuse disabled: no aligner_cache_id was supplied.") run_epli()
        @test calls[] == 4
        @test Iduna.epli_value(first_result) == Iduna.epli_value(second_result) == 5.0
        @test read(subset_path, String) == subset
        @test occursin("ACD-", read(second_result.reference_msa_fasta, String))
        marker = Iduna.EPLI._alignment_cache_path(second_result.reference_msa_fasta)
        sample_marker = Iduna.EPLI._alignment_cache_path(
            joinpath(workdir, "samples", "sequence_subset_001_msa.fasta"))
        @test !isfile(marker)
        @test !isfile(sample_marker)

        run_epli(; aligner_cache_id = "callback-v1")
        @test calls[] == 6
        state = Iduna.EPLI._read_alignment_cache(second_result.reference_msa_fasta)
        @test state["aligner_cache_id"] == "callback-v1"
        @test state["implementation"]["source_sha256"] isa String
        @test !haskey(state, "aligner")
        run_epli(; aligner_cache_id = "callback-v1")
        @test calls[] == 6
        run_epli(; aligner_cache_id = "callback-v2")
        @test calls[] == 8
        @test_logs (
            :info, "EPLI alignment reuse disabled: no aligner_cache_id was supplied.") run_epli()
        @test calls[] == 10
        @test !isfile(marker)
        @test !isfile(sample_marker)

        generated = run_epli(; aligner_cache_id = "callback-v2", sample_seed = nothing)
        generated_subset = read(subset_path, String)
        before_replay = calls[]
        replayed = run_epli(; aligner_cache_id = "callback-v2",
            sample_seed = generated.sample_seed)
        @test calls[] == before_replay
        @test replayed.sample_seed == generated.sample_seed
        @test read(subset_path, String) == generated_subset

        output = joinpath(tmp, "standalone.fasta")
        run_alignment = provenance -> Iduna.EPLI._run_aligner(aligner, input, output;
            logs_dir = nothing, run_label = "source-change", overwrite = false,
            aligner_args = Cmd(String[]), aligner_provenance = provenance)
        source_root = mkpath(joinpath(tmp, "implementation"))
        write(joinpath(source_root, "Project.toml"), "name = \"Fixture\"\n")
        source_file = joinpath(mkpath(joinpath(source_root, "src")), "Fixture.jl")
        write(source_file, "const setting = 1\n")
        implementation_fn = () -> (;
            source_sha256 = Iduna.Utils._source_fingerprint(source_root))
        provenance = Iduna.EPLI._aligner_provenance("callback-v1"; implementation_fn)
        before = calls[]
        @test run_alignment(provenance) == output
        @test run_alignment(provenance) == output
        @test calls[] == before + 1
        write(source_file, "const setting = 2\n")
        changed = Iduna.EPLI._aligner_provenance("callback-v1"; implementation_fn)
        @test changed != provenance
        @test run_alignment(changed) == output
        @test calls[] == before + 2
        @test run_alignment(unknown) == output
        @test run_alignment(unknown) == output
        @test calls[] == before + 4
        @test !isfile(Iduna.EPLI._alignment_cache_path(output))

        run_alignment(provenance)
        failing_aligner = (source, destination; kwargs...) -> error("callback failed")
        @test_throws ErrorException Iduna.EPLI._run_aligner(failing_aligner, input, output;
            logs_dir = nothing, run_label = "source-change", overwrite = false,
            aligner_args = Cmd(String[]))
        @test !isfile(Iduna.EPLI._alignment_cache_path(output))
    end
end

@testset "Raw scores and counts as callback results" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        result = run_score_test(input, joinpath(tmp, "raw");
            score_fn = constant_score_callback(0.75f0), normalization = :none)
        @test Iduna.epli_value(result) === 0.75
        @test result.reference_score === nothing
        @test only(result.rows).raw_score === 0.75
        @test ismissing(only(result.rows).normalization_score)
        @test ismissing(only(result.rows).no_comparable_positions)

        counts = E.IdentityCounts(3, 4; metadata = (; e_value = 0.01))
        counted = (args...; kwargs...) -> counts
        result = run_score_test(input, joinpath(tmp, "counts"); score_fn = counted)
        row = only(E.CSV.File(result.scores_path))
        @test (row.raw_score, row.normalized_score, row.normalization_score) == (3, 75, 4)
        @test (row.matched_positions, row.comparable_positions) == (3, 4)
        @test row.e_value == 0.01

        function as_fraction(value; reference_score)
            @test value === counts
            @test reference_score === nothing
            return E.NormalizedScore(3 // 4)
        end
        result = run_score_test(input, joinpath(tmp, "fraction");
            score_fn = counted, normalization = as_fraction)
        @test only(result.rows).normalized_score === 0.75
        @test ismissing(only(result.rows).normalization_score)

        function raw_score_fn(args...; label, kwargs...)
            return E.RawScore(label == "reference_self" ? 4 : 3)
        end
        result = run_score_test(input, joinpath(tmp, "reference");
            score_fn = raw_score_fn, normalization = :self_reference)
        @test result.reference_score === E.RawScore(4)
        @test Iduna.epli_value(result) === 75.0
    end
end

@testset "Normalization keyword" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        reference_calls = Ref(0)
        function score_fn(args...; label, kwargs...)
            if label == "reference_self"
                reference_calls[] += 1
                return E.RawScore(2)
            end
            return E.IdentityCounts(3, 4)
        end
        function run_sample(name; kwargs...)
            reference_calls[] = 0
            return run_score_test(input, joinpath(tmp, name); score_fn, sample_count = 2,
                kwargs...)
        end
        default = run_sample("default")
        @test Iduna.epli_value(default) === 75.0
        @test default.normalization_function == "comparable_positions"
        for (method, expected, divisor) in (
            (:comparable_positions, 75.0, 4.0),
            (:self_reference, 150.0, 2.0),
            (:none, 3.0, missing))
            result = run_sample(string(method); normalization = method)
            @test reference_calls[] == (method === :self_reference ? 1 : 0)
            @test Iduna.epli_value(result) === expected
            @test all(row -> isequal(row.normalization_score, divisor), result.rows)
            @test result.normalization_function == string(method)
            summary = only(E.CSV.File(result.summary_path))
            @test summary.normalization_function == string(method)
        end

        custom = run_sample("custom"; normalization = TypedTestNormalizer(),
            compute_reference_self_score = true)
        @test reference_calls[] == 1
        @test Iduna.epli_value(custom) === 150.0
        @test all(row -> row.normalization_score === 2.0, custom.rows)
        @test custom.normalization_function == string(TypedTestNormalizer())
        @test_throws ErrorException run_score_test(input, joinpath(tmp, "disabled");
            score_fn, normalization = :self_reference, compute_reference_self_score = false)

        for invalid in (:unknown, "none", nothing)
            @test_throws ArgumentError run_sample("invalid"; normalization = invalid)
            @test !ispath(joinpath(tmp, "invalid"))
        end
        @test_throws MethodError run_sample("old_keyword"; normalization_fn = :none)
    end
end

@testset "Score constructors convert each input only once" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        reads = Ref(0)
        result = run_score_test(input, joinpath(tmp, "raw");
            score_fn = constant_score_callback(CountedReal(reads)), normalization = :none)
        @test reads[] == 1
        row = only(result.rows)
        @test row.raw_score === row.normalized_score === row.epli_component === -0.0
        @test ismissing(row.normalization_score)
        @test ismissing(only(E.CSV.File(result.scores_path)).normalization_score)

        reads[] = 0
        function normalize(score; kwargs...)
            return E.NormalizedScore(CountedReal(reads); divisor = CountedReal(reads))
        end
        result = run_score_test(input, joinpath(tmp, "normalized");
            score_fn = constant_score_callback(1), normalization = normalize)
        @test reads[] == 2
        row = only(result.rows)
        @test row.normalized_score === row.normalization_score === -0.0
    end
end

@testset "Scores with custom metadata" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        metadata = TestMetadata(Inf, :preserved)
        for (matched, comparable) in ((3, 4), (0, 0))
            score = E.IdentityCounts(matched, comparable; metadata)
            result = run_score_test(input, joinpath(tmp, "counts_$comparable");
                score_fn = (args...; kwargs...) -> score)
            row = only(result.rows)
            @test Iduna.epli_value(result) == (comparable == 0 ? 0.0 : 75.0)
            @test row.raw_score === Float64(matched)
            @test row.matched_positions == matched
            @test row.comparable_positions == comparable
            @test row.no_comparable_positions == iszero(comparable)
            @test row.e_value === Inf
        end

        function read_metadata(value; reference_score)
            @test value.metadata === metadata
            @test reference_score.metadata === metadata
            @test value.metadata.note === :preserved
            return E.NormalizedScore(E.raw_score(value))
        end
        result = run_score_test(input, joinpath(tmp, "metadata");
            score_fn = (args...; kwargs...) -> E.RawScore(-2; metadata),
            normalization = read_metadata, compute_reference_self_score = true)
        @test Iduna.epli_value(result) === -2.0
    end
end

@testset "Scoring failures do not produce results" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        function check_failure(name, expected; kwargs...)
            workdir = joinpath(tmp, name)
            @testset "$name" begin
                @test_throws expected run_score_test(input, workdir; kwargs...)
                @test !isfile(joinpath(workdir, "scores.csv"))
                @test !isfile(joinpath(workdir, "summary.csv"))
            end
        end

        valid = constant_score_callback(10)
        check_failure("incompatible", MethodError; score_fn = valid)
        for (name, value) in (("missing", missing), ("number", 0.75),
            ("tuple", (; normalized_score = 1)), ("raw", E.RawScore(1)))
            check_failure("normalization_$name", TypeError;
                score_fn = valid, normalization = (score; kwargs...) -> value)
        end
        check_failure("nonfinite", ArgumentError; score_fn = valid,
            normalization = (score; kwargs...) -> E.NormalizedScore(NaN))
        check_failure("infinite_divisor", ArgumentError; score_fn = valid,
            normalization = (score; kwargs...) -> E.NormalizedScore(1; divisor = Inf))

        # A bad sample or reference must fail even when the normalizer ignores it.
        normalization_calls = Ref(0)
        function normalization(score; kwargs...)
            normalization_calls[] += 1
            return E.NormalizedScore(90)
        end
        function check_bad_score(name, expected, make_score)
            for (stage, reference) in (("sample", false), ("reference", true))
                function score_fn(args...; label, kwargs...)
                    if reference && label != "reference_self"
                        return E.RawScore(10)
                    end
                    return make_score()
                end
                check_failure("$(stage)_$name", expected; score_fn, normalization,
                    compute_reference_self_score = reference)
            end
        end
        check_bad_score("constructor", ArgumentError, () -> E.RawScore(NaN))
        for (name, value) in (
            ("tuple", (; raw_score = 10)), ("integer", 1), ("float", 0.5),
            ("nan", NaN), ("inf", Inf), ("negative_inf", -Inf), ("overflow", big"1e1000"),
            ("nonnumeric", "bad"), ("missing", missing),
            ("metadata_only", TestMetadata(0, :extra)))
            check_bad_score(name, TypeError, () -> value)
        end
        @test normalization_calls[] == 0

        function mixed_score(args...; label, kwargs...)
            return E.RawScore(endswith(label, "001") ? NaN : 90)
        end
        error_type = Threads.threadpoolsize() > 1 ? CompositeException : ArgumentError
        check_failure("mixed_samples", error_type;
            score_fn = mixed_score, normalization = :none, sample_count = 2)

        result = run_score_test(input, joinpath(tmp, "extreme_finite");
            score_fn = constant_score_callback(floatmax(Float64)),
            normalization = :none, sample_count = 2)
        @test result.epli.value == floatmax(Float64)
        @test isfile(result.scores_path)
        @test isfile(result.summary_path)
    end
end

@testset "Optional score metadata at callback boundaries" begin
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        score = Iduna.EPLI.RawScore(Float32(-2);
            metadata = (;
                hhalign_score = NaN, probability = missing, e_value = Inf,
                matched_positions = 12, comparable_positions = 0,
                custom_metadata = :preserved))
        score_fn = (reference, sample; kwargs...) -> score
        normalization = (value; kwargs...) -> begin
            @test value.metadata.custom_metadata === :preserved
            @test value.metadata.matched_positions == 12
            return Iduna.EPLI.NormalizedScore(150)
        end
        result = run_score_test(input, joinpath(tmp, "run"); score_fn, normalization)
        row = only(result.rows)
        @test row.raw_score === -2.0
        @test row.normalized_score === 150.0
        @test ismissing(row.normalization_score)
        @test ismissing(row.matched_positions)
        @test ismissing(row.comparable_positions)
        @test isnan(row.hhalign_score)
        @test ismissing(row.probability)
        @test row.e_value === Inf
    end
end

mktempdir() do tmp
    input = joinpath(tmp, "sequences.fasta")
    write(input,
        ">ref\nAAAA\n" *
        ">seq2\nAAAT\n" *
        ">seq3\nAATT\n" *
        ">seq4\nTTTT\n")
    calls = String[]
    calls_lock = ReentrantLock()
    score_fn = (reference_msa,
        sample_msa;
        logs_dir = nothing,
        label = "sample") -> begin
        lock(calls_lock) do
            push!(calls, String(label))
        end
        n_sample = Iduna.EPLI.nsequences(
            Iduna.EPLI.read_file(sample_msa, Iduna.EPLI.FASTA))
        return Iduna.EPLI.IdentityCounts(10 * n_sample, 100)
    end
    normalization = (score; reference_score = nothing) -> Iduna.EPLI.NormalizedScore(
        Iduna.EPLI.raw_score(score) + 1; divisor = -1)

    result = Iduna.EPLI.epli_score(input, joinpath(tmp, "run"), copy_aligner;
        score_fn,
        normalization,
        sample_count = 3,
        sample_fraction = 0.5,
        sample_seed = 7,
        aligner_args = `--example-arg`,
        progress_enabled = false)

    @test Iduna.epli_value(result) === 31.0
    @test result.n_samples == 3
    @test result.sample_seed == UInt64(7)
    @test result.input_source == "fasta"
    @test result.input_fasta == input
    @test result.aligner_args == string(`--example-arg`)
    @test sort(calls) == ["sequence_subset_001", "sequence_subset_002",
        "sequence_subset_003"]
    @test isfile(result.scores_path)
    @test isfile(result.summary_path)

    scores = Iduna.EPLI.DataFrame(Iduna.EPLI.CSV.File(result.scores_path))
    @test scores.epli_component == fill(31.0, 3)
    @test scores.normalization_score == fill(-1.0, 3)
    summary = Iduna.EPLI.DataFrame(Iduna.EPLI.CSV.File(result.summary_path))
    @test only(summary.input_source) == "fasta"
    @test only(summary.input_fasta) == input
    @test only(summary.aligner_args) == string(`--example-arg`)

    sample_fasta = joinpath(tmp, "run", "samples", "sequence_subset_001_sequences.fasta")
    @test startswith(read(sample_fasta, String), ">ref\n")

    repeat_result = Iduna.EPLI.epli_score(input, joinpath(tmp, "repeat"), copy_aligner;
        score_fn,
        normalization,
        sample_count = 3,
        sample_fraction = 0.5,
        sample_seed = 7,
        progress_enabled = false)
    for idx in 1:3
        label = "sequence_subset_$(lpad(string(idx), 3, '0'))"
        @test read(joinpath(tmp, "run", "samples", "$(label)_sequences.fasta"), String) ==
              read(joinpath(tmp, "repeat", "samples", "$(label)_sequences.fasta"),
            String)
    end
    @test repeat_result.epli.value == result.epli.value
end

mktempdir() do tmp
    sequences = [
        AnnotatedSequence("ref", "AA--AA"),
        AnnotatedSequence("seq2", "A.AA"),
        AnnotatedSequence("seq3", "AAAT")
    ]
    workdir = joinpath(tmp, "mitos_sequences")
    score_fn = sample_size_score

    result = Iduna.EPLI.epli_score(sequences, workdir, padded_aligner;
        score_fn,
        normalization = :none,
        sample_count = 2,
        sample_fraction = 0.5,
        sample_seed = 23,
        reference_sequence = "seq2",
        progress_enabled = false)

    @test result.epli.value == 2.0
    @test result.input_source == "mitos_sequences"
    @test ismissing(result.input_fasta)
    full_input = read(joinpath(workdir, "input", "full_sequences.fasta"),
        String)
    @test occursin(">ref\nAAAA\n", full_input)
    @test occursin(">seq2\nAAA\n", full_input)
    @test !occursin('-', full_input)
    @test !occursin('.', full_input)
    sample_input = read(
        joinpath(workdir, "samples", "sequence_subset_001_sequences.fasta"),
        String)
    @test startswith(sample_input, ">seq2\n")
    @test !occursin('-', sample_input)
    @test !occursin('.', sample_input)

    summary = Iduna.EPLI.DataFrame(Iduna.EPLI.CSV.File(result.summary_path))
    @test only(summary.input_source) == "mitos_sequences"
    @test ismissing(only(summary.input_fasta))

    single_result = Iduna.EPLI.epli_score(sequences[1], joinpath(tmp, "single"),
        padded_aligner;
        score_fn,
        normalization = :none,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 23,
        progress_enabled = false)
    @test single_result.input_source == "mitos_sequence"
    @test ismissing(single_result.input_fasta)
    @test occursin(">ref\nAAAA\n",
        read(joinpath(tmp, "single", "input", "full_sequences.fasta"), String))

    @test_throws ErrorException Iduna.EPLI._sequence_records(AnnotatedSequence[])
end

mktempdir() do tmp
    input = joinpath(tmp, "sequences.fasta")
    write(input, ">ref\nAAAA\n>seq2\nAAAT\n")
    seen_labels = String[]
    seen_args = String[]
    strict_aligner = (input_fasta, output_fasta; logs_dir = nothing,
        run_label::AbstractString, aligner_args::Cmd) -> begin
        push!(seen_labels, String(run_label))
        push!(seen_args, string(aligner_args))
        return copy_aligner(input_fasta, output_fasta;
            logs_dir, run_label, aligner_args)
    end
    score_fn = constant_score_callback(1.0)

    result = Iduna.EPLI.epli_score(input, joinpath(tmp, "strict"),
        strict_aligner;
        score_fn,
        normalization = :none,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 17,
        progress_enabled = false)

    @test result.aligner_args == string(Cmd(String[]))
    @test seen_labels == ["full", "sequence_subset_001"]
    @test seen_args == fill(string(Cmd(String[])), 2)
end

mktempdir() do tmp
    input = joinpath(tmp, "unaligned.fasta")
    workdir = joinpath(tmp, "unaligned")
    write(input,
        ">ref\nAA--AA\n" *
        ">seq2\nA\n" *
        ">seq3\nA.A\n")
    score_fn = constant_score_callback(5.0)

    result = Iduna.EPLI.epli_score(input, workdir, padded_aligner;
        score_fn,
        normalization = :none,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 13,
        progress_enabled = false)

    @test result.epli.value == 5.0
    full_input = read(joinpath(workdir, "input", "full_sequences.fasta"), String)
    sample_input = read(
        joinpath(workdir, "samples",
            "sequence_subset_001_sequences.fasta"), String)
    @test occursin(">ref\nAAAA\n", full_input)
    @test !occursin('-', full_input)
    @test !occursin('.', full_input)
    @test !occursin('-', sample_input)
    @test !occursin('.', sample_input)
end

mktempdir() do tmp
    aligned_input = joinpath(tmp, "aligned.fasta")
    unaligned_input = joinpath(tmp, "unaligned.fasta")
    write(aligned_input,
        ">ref\nAA--AA\n" *
        ">seq2\nA---AA\n" *
        ">seq3\nA.A-AA\n")
    write(unaligned_input,
        ">ref\nAAAA\n" *
        ">seq2\nAAA\n" *
        ">seq3\nAAAA\n")
    msa = Iduna.EPLI.read_file(aligned_input, Iduna.EPLI.FASTA)
    score_fn = sample_size_score

    msa_result = Iduna.EPLI.epli_score(msa, joinpath(tmp, "msa"),
        padded_aligner;
        score_fn,
        normalization = :none,
        sample_count = 2,
        sample_fraction = 0.5,
        sample_seed = 19,
        reference_sequence = "seq2",
        progress_enabled = false)
    fasta_result = Iduna.EPLI.epli_score(unaligned_input, joinpath(tmp, "fasta"),
        padded_aligner;
        score_fn,
        normalization = :none,
        sample_count = 2,
        sample_fraction = 0.5,
        sample_seed = 19,
        reference_sequence = "seq2",
        progress_enabled = false)

    @test msa_result.epli.value == fasta_result.epli.value
    @test msa_result.input_source == "mitos_msa"
    @test ismissing(msa_result.input_fasta)
    full_input = read(joinpath(tmp, "msa", "input", "full_sequences.fasta"),
        String)
    @test full_input == read(
        joinpath(tmp, "fasta", "input", "full_sequences.fasta"), String)
    @test occursin(">ref\nAAAA\n", full_input)
    @test occursin(">seq2\nAAA\n", full_input)
    @test !occursin('-', full_input)
    @test !occursin('.', full_input)
    sample_input = read(
        joinpath(tmp, "msa", "samples", "sequence_subset_001_sequences.fasta"),
        String)
    @test startswith(sample_input, ">seq2\n")
    @test !occursin('-', sample_input)
    @test !occursin('.', sample_input)

    summary = Iduna.EPLI.DataFrame(Iduna.EPLI.CSV.File(msa_result.summary_path))
    @test only(summary.input_source) == "mitos_msa"
    @test ismissing(only(summary.input_fasta))
end

mktempdir() do tmp
    input = joinpath(tmp, "sequences.fasta")
    write(input,
        ">ref\nAAAA\n" *
        ">seq2\nAAAT\n" *
        ">seq3\nAATT\n")
    score_fn = constant_score_callback(7.0)
    namedtuple_aligner = (input_fasta, output_fasta; logs_dir = nothing,
        run_label = "run", aligner_args = Cmd(String[])) -> begin
        mkpath(dirname(output_fasta))
        cp(input_fasta, output_fasta; force = true)
        return (; fasta_path = output_fasta)
    end

    result = Iduna.EPLI.epli_score(input, joinpath(tmp, "named"),
        namedtuple_aligner;
        score_fn,
        normalization = :none,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 11,
        reference_sequence = "seq2",
        progress_enabled = false)
    @test result.epli.value == 7.0
    sample_fasta = joinpath(tmp, "named", "samples",
        "sequence_subset_001_sequences.fasta")
    @test startswith(read(sample_fasta, String), ">seq2\n")

    bad_aligner = (input_fasta, output_fasta; logs_dir = nothing,
        run_label = "run", aligner_args = Cmd(String[])) -> 42
    @test_throws ErrorException Iduna.EPLI.epli_score(input, joinpath(tmp, "bad"),
        bad_aligner;
        score_fn,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 11,
        progress_enabled = false)
    @test_throws ErrorException Iduna.EPLI.epli_score(input,
        joinpath(tmp, "missing_reference"), copy_aligner;
        score_fn,
        sample_count = 1,
        sample_fraction = 1.0,
        sample_seed = 11,
        reference_sequence = "missing",
        progress_enabled = false)
end

mktempdir() do tmp
    input = joinpath(tmp, "sequences.fasta")
    workdir = joinpath(tmp, "cached")
    write(input, ">ref\nAAAA\n>seq2\nAAAT\n>seq3\nAATT\n>seq4\nTTTT\n")
    calls = String[]
    cached_aligner = (input_fasta, output_fasta; logs_dir = nothing,
        run_label = "run", aligner_args = Cmd(String[])) -> begin
        push!(calls, String(run_label))
        return copy_aligner(input_fasta, output_fasta;
            logs_dir, run_label, aligner_args)
    end
    score_fn = constant_score_callback(1.0)
    function run_cached(; aligner_fn = cached_aligner, sample_fraction = 1.0, kwargs...)
        Iduna.EPLI.epli_score(input, workdir, aligner_fn;
            aligner_cache_id = "copy-aligner-v1",
            score_fn, normalization = :none, sample_count = 1, sample_seed = 3,
            sample_fraction, progress_enabled = false, kwargs...)
    end
    run_cached()
    @test calls == ["full", "sequence_subset_001"]

    cached = run_cached()
    @test cached.epli.value == 1.0
    @test calls == ["full", "sequence_subset_001"]

    run_cached(sample_fraction = 0.5)
    @test calls == ["full", "sequence_subset_001", "sequence_subset_001"]

    arg_result = run_cached(sample_fraction = 0.5, aligner_args = `--alpha`)
    @test arg_result.aligner_args == string(`--alpha`)
    @test calls == ["full", "sequence_subset_001", "sequence_subset_001",
        "full", "sequence_subset_001"]

    run_cached(sample_fraction = 0.5, aligner_args = `--alpha`)
    @test calls == ["full", "sequence_subset_001", "sequence_subset_001",
        "full", "sequence_subset_001"]

    run_cached(sample_fraction = 0.5, aligner_args = `--beta`)
    @test calls == ["full", "sequence_subset_001", "sequence_subset_001",
        "full", "sequence_subset_001", "full", "sequence_subset_001"]

    changed_calls = String[]
    changed_aligner = (input_fasta, output_fasta; logs_dir = nothing,
        run_label = "run", aligner_args = Cmd(String[])) -> begin
        push!(changed_calls, String(run_label))
        return copy_aligner(input_fasta, output_fasta;
            logs_dir, run_label, aligner_args)
    end
    run_cached(aligner_fn = changed_aligner, aligner_cache_id = "changed-aligner-v2",
        sample_fraction = 0.5)
    @test changed_calls == ["full", "sequence_subset_001"]

    bad_cache_output = joinpath(workdir, "samples", "bad_cache_msa.fasta")
    write(Iduna.EPLI._alignment_cache_path(bad_cache_output), "{")
    @test Iduna.EPLI._read_alignment_cache(bad_cache_output) === nothing
end

mktempdir() do tmp
    input = joinpath(tmp, "sequences.fasta")
    write(input, ">ref\nAAAA\n>seq2\nAAAT\n")
    labels = String[]
    labels_lock = ReentrantLock()
    score_fn = (reference_msa, sample_msa; logs_dir = nothing,
        label = "sample") -> begin
        lock(labels_lock) do
            push!(labels, String(label))
        end
        raw = label == "reference_self" ? 20.0 : 10.0
        return Iduna.EPLI.RawScore(raw)
    end

    result = Iduna.EPLI.epli_score(input, joinpath(tmp, "self"), copy_aligner;
        score_fn,
        normalization = :self_reference,
        sample_count = 2,
        sample_fraction = 1.0,
        sample_seed = 9,
        progress_enabled = false)

    @test labels[1] == "reference_self"
    @test sort(labels[2:end]) == ["sequence_subset_001", "sequence_subset_002"]
    @test result.epli.value == 50.0
    scores = Iduna.EPLI.DataFrame(Iduna.EPLI.CSV.File(result.scores_path))
    @test scores.normalization_score == fill(20.0, 2)
end

@testset "Alignment output integrity" begin
    mktempdir() do tmp
        input = joinpath(tmp, "input.fasta")
        output = joinpath(tmp, "alignment.fasta")
        write(input, ">ref full description\nACD\n>other\nAE\n")
        expected = ">other\nA-E\n>ref full description\nACD\n"
        calls = Ref(0)
        fail_after_write = Ref(false)
        aligner = function (source, destination; kwargs...)
            calls[] += 1
            write(destination, fail_after_write[] ? ">other\nA-" : expected)
            fail_after_write[] && error("interrupted alignment")
            return destination
        end
        run_cached = (; overwrite = false) -> Iduna.EPLI._run_aligner(
            aligner, input, output; logs_dir = nothing, run_label = "integrity",
            overwrite, aligner_args = Cmd(String[]),
            aligner_provenance = alignment_test_provenance)
        @test run_cached() == output
        @test run_cached() == output
        @test calls[] == 1

        # Same-length sequence changes are invisible to existence/size checks.
        for corrupted in (replace(expected, "A-E" => "A-F"), "")
            write(output, corrupted)
            before = calls[]
            @test run_cached() == output
            @test calls[] == before + 1
            @test read(output, String) == expected
        end
        rm(output)
        @test run_cached() == output

        cache_path = Iduna.EPLI._alignment_cache_path(output)
        schema = Iduna.EPLI._ALIGNMENT_CACHE_SCHEMA_VERSION
        for change in (
            state -> delete!(state, "schema_version"),
            state -> (state["schema_version"] = Float64(schema)),
            state -> (state["schema_version"] = schema - 1),
            state -> (state["implementation"] = nothing),
            state -> (state["implementation"] = "unknown"),
            state -> delete!(state, "aligner_cache_id"),
            state -> delete!(state, "output_sha256"),
            state -> (state["output_sha256"] = [1, 2]),
            state -> (state["alignment_path"] = "missing.fasta"),
            state -> (state["alignment_path"] = nothing),
            state -> (state["alignment_path"] = "bad\0path"),
            state -> (state["output_fasta"] = "different.fasta"))
            state = Iduna.EPLI._read_alignment_cache(output)
            change(state)
            Iduna.Utils.write_json(cache_path, state)
            before = calls[]
            @test run_cached() == output
            @test calls[] == before + 1
        end
        for malformed in ("{", "[]", "null", "1")
            write(cache_path, malformed)
            before = calls[]
            @test run_cached() == output
            @test calls[] == before + 1
        end

        fail_after_write[] = true
        @test_throws ErrorException run_cached(; overwrite = true)
        @test !isfile(cache_path)
        fail_after_write[] = false
        before = calls[]
        @test run_cached() == output
        @test calls[] == before + 1
        @test read(output, String) == expected
        @test run_cached() == output
        @test calls[] == before + 1
        @test !isfile(string(cache_path, ".tmp"))
    end

    mktempdir() do tmp
        input = joinpath(tmp, "input.fasta")
        output = joinpath(tmp, "alignment.fasta")
        write(input, ">a\nACD\n>b\nAE\n")
        for bad_output in (
            ">a\nACD\n>b\nAE\n", # unequal original row lengths
            ">a\nACD\n>b\nA-F\n", # substituted residue
            ">a\nACD\n>wrong\nA-E\n", # changed ID
            ">a\nACD\n", # missing record
            ">a\nACD\n>a\nA-E\n", # duplicate ID
            ">a\n\n>b\n\n", # zero-column alignment
            ">\nACD\n", # empty ID
            "ACD\n>a\nACD\n", # sequence before first header
            "", ">a")
            aligner = (source, destination; kwargs...) -> write(destination, bad_output)
            returning_aligner = function (source, destination; kwargs...)
                aligner(source, destination; kwargs...)
                return nothing
            end
            @test_throws ErrorException Iduna.EPLI._run_aligner(
                returning_aligner, input, output; logs_dir = nothing,
                run_label = "invalid", overwrite = true, aligner_args = Cmd(String[]))
            @test !isfile(Iduna.EPLI._alignment_cache_path(output))
        end
        missing_aligner = (source, destination; kwargs...) -> nothing
        rm(output; force = true)
        @test_throws ErrorException Iduna.EPLI._run_aligner(
            missing_aligner, input, output; logs_dir = nothing,
            run_label = "missing", overwrite = false, aligner_args = Cmd(String[]))

        alternate = joinpath(tmp, "alternate.fasta")
        calls = Ref(0)
        alternate_aligner = function (source, destination; kwargs...)
            calls[] += 1
            write(alternate, ">b\na.e\n>a\na\ncd\n")
            return (; fasta_path = alternate)
        end
        for _ in 1:2
            @test Iduna.EPLI._run_aligner(alternate_aligner, input, output;
                logs_dir = nothing, run_label = "alternate", overwrite = false,
                aligner_args = Cmd(String[]),
                aligner_provenance = alignment_test_provenance) == alternate
        end
        @test calls[] == 1
        @test !isfile(output)

        # Compare raw letters before an MSA reader can map unknown residues to X.
        write(input, ">a\nUOX\n>b\nABZ\n")
        replacing_aligner = function (source, destination; kwargs...)
            write(destination, ">a\nXXX\n>b\nABZ\n")
            return destination
        end
        @test_throws ErrorException Iduna.EPLI._run_aligner(
            replacing_aligner, input, output; logs_dir = nothing,
            run_label = "raw_residues", overwrite = true, aligner_args = Cmd(String[]))
        @test !isfile(Iduna.EPLI._alignment_cache_path(output))
    end

    mktempdir() do tmp
        workdir = mkpath(joinpath(tmp, "before"))
        input = joinpath(workdir, "input.fasta")
        output = joinpath(workdir, "alignment.fasta")
        write(input, ">a\nACD\n>b\nACE\n")
        calls = Ref(0)
        aligner = function (source, destination; kwargs...)
            calls[] += 1
            cp(source, destination; force = true)
            return destination
        end
        Iduna.EPLI._run_aligner(aligner, input, output; logs_dir = nothing,
            run_label = "movable", overwrite = false, aligner_args = Cmd(String[]),
            aligner_provenance = alignment_test_provenance)
        moved = joinpath(tmp, "after")
        mv(workdir, moved)
        moved_output = joinpath(moved, "alignment.fasta")
        @test Iduna.EPLI._run_aligner(
            aligner, joinpath(moved, "input.fasta"), moved_output;
            logs_dir = nothing, run_label = "movable", overwrite = false,
            aligner_args = Cmd(String[]),
            aligner_provenance = alignment_test_provenance) == moved_output
        @test calls[] == 1
    end
end

@testset "Unreadable cached alignment" begin
    @test_throws ArgumentError Iduna.EPLI._alignment_output_matches("bad\0path", "")
    if !Sys.isunix() || ccall(:geteuid, Cuint, ()) == 0
        @test_skip false # chmod cannot deny reads reliably on these platforms/users.
    else
        mktempdir() do tmp
            input = joinpath(tmp, "input.fasta")
            output = joinpath(tmp, "alignment.fasta")
            cache_path = Iduna.EPLI._alignment_cache_path(output)
            write(input, ">a\nACD\n>b\nACE\n")
            calls = Ref(0)
            fail_rebuild = Ref(false)
            marker_visible = Ref{Union{Nothing, Bool}}(nothing)
            aligner = function (source, destination; kwargs...)
                calls[] += 1
                if fail_rebuild[]
                    marker_visible[] = isfile(cache_path)
                    error("rebuild callback attempted")
                end
                cp(source, destination; force = true)
                return destination
            end
            run_cached = () -> Iduna.EPLI._run_aligner(aligner, input, output;
                logs_dir = nothing, run_label = "unreadable", overwrite = false,
                aligner_args = Cmd(String[]),
                aligner_provenance = alignment_test_provenance)
            @test run_cached() == output
            @test calls[] == 1
            original_mode = stat(output).mode & 0o777
            chmod(output, 0o000)
            try
                fail_rebuild[] = true
                @test_throws ErrorException run_cached()
                @test calls[] == 2
                @test marker_visible[] === false
                @test !isfile(cache_path)
            finally
                chmod(output, original_mode)
            end
            fail_rebuild[] = false
            @test run_cached() == output
            @test run_cached() == output
            @test calls[] == 3
        end
    end
end
