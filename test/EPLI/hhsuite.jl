@testset "Recognized HHsuite evidence" begin
    E = Iduna.EPLI
    block = "Probab=99\nQ query 1 A-C 2\n          | |\nT query 1 ABC 3\nConfidence\n"
    @test E._parse_hhsuite_sequence_row("Q A 1 A 1").cols == 7:7
    positions, codes = E._get_codes(block)
    @test E._identity_counts_from_codes(positions, codes) == E.IdentityCounts(2, 2)
    @test E._get_codes(replace(block, "Confidence\n" => "")) == (positions, codes)
    @test E._get_codes(replace(block, "| |" => "| |  ")) == (positions, codes)
    @test E._hhsuite_residue_indices("A.~", 1, 2) == [1, 0, 2]
    @test E._hhsuite_residue_indices("--.", 1, 0) == [0, 0, 0]
    @test_throws ArgumentError E._hhsuite_residue_indices("A", 0, 0)
    @test_throws ArgumentError E._hhsuite_residue_indices("A", -1, -1)
    @test_throws ArgumentError E._hhsuite_residue_indices("AA", 1, 1)
    annotated = replace(block, "Q query" => "Q ss_pred   HHH\nQ query")
    @test E._get_codes(annotated) == (positions, codes)
    # HHsuite accepts annotation names with these prefixes, including suffixes.
    for annotation in ("ss_pred", "ss_conf", "ss_dssp", "sa_dssp", "ss_pred_extra")
        symbols = annotation in ("ss_conf", "sa_dssp") ? "999" : "HHH"
        annotated = replace(block, "Q query" => "Q $annotation   $symbols\nQ query",
            "Confidence" => "T $annotation   $symbols\nConfidence")
        @test E._get_codes(annotated) == (positions, codes)
    end
    # Use the first displayed query sequence for position counts, as before; the
    # comparison row is after the consensus row, whose insert columns may differ.
    consensus = "Probab=99\nQ query 1 Aac 3\nQ Conse 1 A.. 1\n          |  \nT query 1 ABC 3\nConfidence\n"
    @test E._identity_counts_from_codes(E._get_codes(consensus)...) ==
          E.IdentityCounts(1, 3)
    # Validate all displayed sequences. A truncated first row must not fall back
    # to consensus counts; a damaged later row must not be silently ignored.
    for malformed in (
        replace(consensus, "Q query 1 Aac 3" => "Q query 1 Aac"),
        replace(consensus, "Q Conse 1 A.. 1" => "Q Conse 1 A.."),
        replace(consensus, "Q Conse 1 A.. 1" => "Q Conse 1 A. 1"),
        replace(consensus, "T query 1 ABC 3" => "T query 1 ABC\nT Conse 1 ABC 3"),
        replace(consensus, "T query 1 ABC 3" => "T query 1 ABC 3\nT other 1 ABC"),
        replace(consensus, "T query 1 ABC 3" => "T query 1 ABC 3\nT other 1 AB 2"),
        replace(consensus, "Q query 1 Aac 3" => "Q ss_pred 1 Aac"))
        @test_throws ArgumentError E._get_codes(malformed)
    end
    @test E._identity_counts_from_codes(E._get_codes(block * "\n" * block)...) ==
          E.IdentityCounts(2, 2)
    no_matches = replace(block, "| |" => "   ")
    @test E._identity_counts_from_codes(E._get_codes(no_matches)...).comparable_positions ==
          2
    @test E._identity_counts_from_codes(E._get_codes(no_matches)...).matched_positions == 0
    no_positions = replace(block, "A-C 2" => "--- 0", "| |" => "   ")
    @test E._identity_counts_from_codes(E._get_codes(no_positions)...) ==
          E.IdentityCounts(0, 0)
    empty_counts = E._identity_counts_from_codes(E._get_codes(no_positions)...)
    @test E._comparable_positions_normalization(empty_counts).normalized_score === 0.0
    for malformed in ("", "unrecognized output", "Probab=99\n",
        replace(block, "Q query" => "query"), replace(block, "T query" => "target"),
        replace(block, "          | |\n" => ""),
        replace(block, "ABC 3" => "AB 2"), replace(block, "          | |" => " |"),
        replace(block, "| |" => "???"), block * "Q query 3 AA 4\n",
        replace(block, "| |" => " | |"),
        replace(block, " | |" => "| | "),
        replace(block, "| |" => "| |\n          | |"),
        replace(block, "| |" => "||ñ"),
        replace(block, "ABC" => "ABñ"),
        replace(block, "1 ABC 3" => "$(typemax(Int)) ABC $(typemin(Int) + 1)"),
        replace(block, "Confidence\n" => "") * block,
        replace(block, "Q query 1 A-C 2" => "Q query 0 A-C 1"),
        replace(block, "T query 1 ABC 3" => "T query 0 ABC 2"),
        replace(block, "Q query 1 A-C 2" => "Q query -1 A-C 0"),
        replace(block, "Q query 1 A-C 2" => "Q ss_pred   HHH"),
        replace(block, "T query 1 ABC 3" => "T ss_pred   HHH"))
        @test_throws ArgumentError E._get_codes(malformed)
    end
    @test_throws ArgumentError E._identity_counts_from_codes([1], Char[])
    @test_throws ArgumentError E._identity_counts_from_codes([-1], ['|'])
end

@testset "HHsuite long residue coordinates" begin
    E = Iduna.EPLI
    # Match HHsuite 3.3 FullAlignment::PrintHHR: names occupy 14 columns,
    # coordinates at least four, and comparison symbols have a fixed 22-space prefix.
    sequence_row(side, start) = "$(side) $(rpad("query", 14)) $(lpad(start, 4)) AC $(start + 1) (10001)\n"
    for (query_start, target_start) in ((9999, 1), (10000, 1), (1, 10000), (10000, 10000))
        for symbols in ("|+", "  ")
            output = "Probab=99\n" * sequence_row("Q", query_start) *
                     "                      $(symbols)\n" * sequence_row("T", target_start)
            positions, codes = E._get_codes(output)
            @test positions == [query_start, query_start + 1]
            @test codes == collect(symbols)
            @test E._identity_counts_from_codes(positions, codes) ==
                  E.IdentityCounts(symbols == "|+" ? 1 : 0, 2)
            truncated = replace(output,
                "                      $(symbols)\n" => "                      $(first(symbols))\n")
            @test_throws ArgumentError E._get_codes(truncated)
        end
    end
end

@testset "Complete HHsuite hit sections" begin
    E = Iduna.EPLI
    # PrintHHR uses No/name/Probab headers for each alternative hit; a hit can
    # contain several alignment blocks. Keep the native sequence-column layout.
    output = """
    No 1
    >query
    Probab=99.00  E-value=1e-10  Score=20.00

    Q query             1 AC    2 (4)
    Q Consensus         1 ac    2 (4)
                          |+
    T Consensus         1 ac    2 (4)
    T query             1 AC    2 (4)
    Confidence            99


    Q query             3 DE    4 (4)
    Q Consensus         3 de    4 (4)
                          .|
    T Consensus         3 de    4 (4)
    T query             3 DE    4 (4)
    Confidence            99


    No 2
    >query
    Probab=98.00  E-value=1e-9  Score=18.00

    Q query             1 AC    2 (4)
    Q Consensus         1 ac    2 (4)
                          ||
    T Consensus         3 ac    4 (4)
    T query             3 AC    4 (4)
    Confidence            99

    """
    positions, codes = E._get_codes(output)
    @test positions == [1, 2, 3, 4, 1, 2]
    @test E._identity_counts_from_codes(positions, codes) == E.IdentityCounts(3, 4)
    plain = replace(output, "Confidence            99\n" => "")
    @test E._get_codes(plain) == (positions, codes)
    @test E._get_codes(replace(plain, "\n" => "\r\n")) == (positions, codes)
    @test_throws ArgumentError E._get_codes(replace(output * "No 3\n", "\n" => "\r\n"))
    first_hit, second_hit = split(output, "No 2\n"; limit = 2)
    second_header = first(split(second_hit, "Q query"; limit = 2))
    for incomplete in (
        "Probab=99\n\n" * output,
        first_hit * "Probab=99\n\nNo 2\n" * second_hit,
        first_hit * "No 2\n" * second_header,
        output * "No 3\n>query\nProbab=99\n\n",
        "No 0\n>query\n" * output,
        first_hit * "No 0\n>query\nNo 2\n" * second_hit,
        first_hit * "No 2\n",
        first_hit * "No 2\n>query\n",
        first_hit * "No 2\n>query\nProbab",
        replace(output, "Probab=99.00  E-value=1e-10  Score=20.00\n" => ""),
        replace(output, "Probab=98.00  E-value=1e-9  Score=18.00\n" => ""))
        @test_throws ArgumentError E._get_codes(incomplete)
    end
end

@testset "HHsuite numeric fields" begin
    E = Iduna.EPLI
    summary = E._hhalign_summary("Probab=99.00  E-value=1.2e-30  Score=-3.50")
    @test summary == (; probability = 99.0, e_value = 1.2e-30, hhalign_score = -3.5)
    @test E._parse_hhalign_float("OtherScore=10 Score=2", "Score") == 2.0
    @test ismissing(E._parse_hhalign_float("OtherScore=10", "Score"))
    for token in ("1e+", "1.2garbage", "1e999", "")
        @test ismissing(E._parse_hhalign_float("Score=$(token)", "Score"))
        diagnostics = E._hhalign_summary("Probab=99 E-value=$(token) Score=10")
        @test ismissing(diagnostics.e_value)
        @test E.raw_score(E.IdentityCounts(1, 2; diagnostics)) == 1.0
        @test E.raw_score(E.RawScore(diagnostics.hhalign_score; diagnostics)) == 10.0
    end
    for (token, value) in (("nan", NaN), ("-nan", NaN), ("inf", Inf),
        ("+inf", Inf), ("-inf", -Inf))
        diagnostics = E._hhalign_summary("Probab=99 E-value=$(token) Score=$(token)")
        @test isequal(diagnostics.e_value, value)
        @test isequal(diagnostics.hhalign_score, value)
        @test E.raw_score(E.IdentityCounts(1, 2; diagnostics)) == 1.0
        @test_throws ArgumentError E.RawScore(diagnostics.hhalign_score)
    end
end
