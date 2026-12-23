@testset "Score constructors" begin
    E = Iduna.EPLI
    # Fieldwise constructors would bypass the checks in the inner constructors.
    @test_throws MethodError E.IdentityCounts(3, 2, nothing)
    @test_throws MethodError E.IdentityCounts{Nothing}(3, 2, nothing)
    @test_throws MethodError E.RawScore(NaN, nothing)
    @test_throws MethodError E.RawScore{Nothing}(NaN, nothing)
    @test_throws MethodError E.RawScore(1; counts = E.IdentityCounts(3, 4))
    @test_throws MethodError E.NormalizedScore(NaN, missing)
    @test_throws TypeError E.NormalizedScore(1; divisor = "bad")
    @test_throws MethodError E.raw_score(1)

    normalized = E.NormalizedScore(3 // 4; divisor = 100)
    @test normalized.value === 0.75
    @test normalized.divisor === 100.0
    @test ismissing(E.NormalizedScore(1).divisor)
    @test !ismutable(normalized)

    limit = typemax(Int)
    counts = E.IdentityCounts(big(limit), UInt(limit))
    @test counts.matched_positions === counts.comparable_positions === limit
    @test_throws ArgumentError E.IdentityCounts(0, UInt(limit) + UInt(1))
    @test_throws ArgumentError E.IdentityCounts(0, 3 // 2)
    @test_throws ArgumentError E.IdentityCounts(2, 1; metadata = TestMetadata(0, :ok))
    if Sys.WORD_SIZE == 64
        # Both integers would look equal if converted to Float64 before comparison.
        @test_throws ArgumentError E.IdentityCounts(2^53 + 1, 2.0^53)
        @test_throws ArgumentError E.IdentityCounts(0, Float64(limit))
    end

    metadata = TestMetadata(Inf, :extra)
    score = E.RawScore(-0.0f0; metadata)
    @test !hasproperty(score, :counts)
    @test score.metadata === metadata
    @test E.raw_score(score) === -0.0
    @test_throws ArgumentError E.RawScore(Inf; metadata)
end

@testset "Scientific score invariants" begin
    E = Iduna.EPLI
    for invalid in (NaN, Inf, -Inf, big"1e1000")
        @test_throws ArgumentError E.RawScore(invalid)
        @test_throws ArgumentError E.NormalizedScore(invalid)
        @test_throws ArgumentError E.NormalizedScore(1; divisor = invalid)
        @test_throws ArgumentError Iduna.EPLIScore(invalid)
        @test_throws ArgumentError Iduna.SeedSelection(pid = 10, epli = invalid,
            stockholm_path = "seed.sto", summary_path = "summary.csv")
    end
    for pair in ((-1, 2), (3, 2), (1, 0), (0.5, 2), (0, Inf), (NaN, 2),
        (0, big(typemax(Int)) + 1))
        @test_throws ArgumentError E.IdentityCounts(pair...)
    end
    counts = E.IdentityCounts(3.0, 4; metadata = (; probability = missing))
    @test E.raw_score(counts) === 3.0
    @test counts.matched_positions === 3
    @test counts.comparable_positions === 4
    @test ismissing(counts.metadata.probability)
    @test E._comparable_positions_normalization(counts).value == 75
    if Sys.WORD_SIZE == 64
        # The intermediate product 100 * n rounds up for this count.
        n = 422_212_465_065_987
        perfect = E._comparable_positions_normalization(E.IdentityCounts(n, n))
        @test perfect.value === 100.0
        @test perfect.divisor === Float64(n)
    end
    @test !applicable(E._comparable_positions_normalization, E.RawScore(1))
    zero = E._comparable_positions_normalization(E.IdentityCounts(0, 0))
    @test zero isa E.NormalizedScore
    @test zero.value === 0.0
    @test zero.divisor === 0.0
    @test E._comparable_positions_normalization(E.IdentityCounts(0, 4)).divisor == 4
    for value in (0.0, -0.0), denominator in (0.0, -0.0)

        result = E.NormalizedScore(value; divisor = denominator)
        @test result.value === value
        @test result.divisor === denominator
    end
    @test E.raw_score(E.RawScore(-2)) === -2.0
    for value in (0.69, -0.69, floatmax(Float64), typemax(Int), floatmax(Float32), 3 // 4)
        score = E.RawScore(value)
        equal = E._self_reference_normalization(score; reference_score = score)
        @test equal.value === 100.0
        @test equal.divisor === Float64(value)
    end
    @test E._self_reference_normalization(E.RawScore(15);
        reference_score = E.RawScore(10)).value === 150.0
    @test E._self_reference_normalization(E.RawScore(15);
        reference_score = E.RawScore(-10)).value === -150.0
    @test E.raw_score(E.RawScore(3 // 4)) === 0.75
    metadata = Dict(:value => NaN)
    raw = E.RawScore(2; metadata)
    metadata[:value] = Inf
    @test E.raw_score(raw) == 2 # Mutable metadata cannot alter the score invariant.
    @test !ismutable(raw)
    @test !ismutable(counts)
end

@testset "Typed callbacks and zero-comparison metadata" begin
    E = Iduna.EPLI
    mktempdir() do tmp
        input = write_epli_test_input(tmp)
        result = run_score_test(input, joinpath(tmp, "typed");
            score_fn = TypedTestScore(), normalization = TypedTestNormalizer(),
            compute_reference_self_score = true, sample_count = 2)
        @test result.epli isa Iduna.EPLIScore
        @test result.epli.value == -20
        @test E.raw_score(result.reference_score) == 10
        @test result.no_comparable_samples == 0
        @test result.samples_without_identity_counts == 2
        @test all(row -> ismissing(row.no_comparable_positions), result.rows)
        for normalization in (:comparable_positions, :none, :self_reference,
            (score; kwargs...) -> E.NormalizedScore(0))
            score_fn = (args...; label, kwargs...) -> label == "reference_self" ?
                                                      E.IdentityCounts(2, 2) :
                                                      E.IdentityCounts(0, 0)
            result = run_score_test(input, joinpath(tmp, string(normalization));
                score_fn, normalization, sample_count = 2)
            @test result.epli.value === 0.0
            @test result.no_comparable_samples == 2
            @test result.samples_without_identity_counts == 0
            @test all(row -> row.no_comparable_positions, E.CSV.File(result.scores_path))
            @test only(E.CSV.File(result.summary_path)).no_comparable_samples == 2
        end
        # Distinguish zero comparisons, zero matches and unavailable counts.
        scores = [E.IdentityCounts(0, 0), E.IdentityCounts(0, 4), E.RawScore(-2)]
        score_fn = (args...; label, kwargs...) -> scores[parse(Int, last(split(label, '_')))]
        result = run_score_test(input, joinpath(tmp, "mixed_counts");
            score_fn, normalization = :none, sample_count = 3)
        @test isequal([row.no_comparable_positions for row in result.rows], [
            true, false, missing])
        @test result.epli.value == 0
        @test result.rows[3].normalized_score == -2
        @test result.no_comparable_samples == 1
        @test result.samples_without_identity_counts == 1
        @test only(E.CSV.File(result.summary_path)).samples_without_identity_counts == 1
        T = Iduna.ThorAxeMSA
        @test_throws ArgumentError T._candidate_summary_row(
            Iduna.ResolvedTarget(input_id = "x", input_kind = :uniprot,
                ensembl_gene_id = "g", transcript_id = "t"), nothing, 10, 1,
            (; eligible = true); sample_count = 2, sample_fraction = 1,
            sample_seed = UInt64(1), metadata = nothing)
    end
end
