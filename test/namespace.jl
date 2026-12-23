@testset "Namespace boundary" begin
    @test isdefined(Iduna, :iduna)
    @test isdefined(Iduna, :load_result)
    @test isdefined(Iduna, :load_seed_msa)
    @test isdefined(Iduna, :load_expanded_msa)
    for namespace in (Iduna, Iduna.Utils)
        @test :epli_value in names(namespace)
        @test !isdefined(namespace, :require_epli)
        @test !(:_require_epli in names(namespace))
    end
    @test isdefined(Iduna, :_pipeline_status)
    @test !isdefined(Iduna, :pipeline_status)
    @test !isdefined(Iduna, :normalize_primary_input)
    @test !isdefined(Iduna, :parse_app_args)

    @test isdefined(Iduna.Utils, :DEFAULT_PID_THRESHOLDS)
    @test isdefined(Iduna.Utils, :_PROTEIN_ALIGNMENT_SCORE_MODEL)
    @test !isdefined(Iduna.Utils, :PROTEIN_ALIGNMENT_SCORE_MODEL)
    @test !isdefined(Iduna.Utils, :wrap_sequence)

    @test isdefined(Iduna.IDMapping, :resolve_target)
    @test isdefined(Iduna.IDMapping, :_parse_transcript_lookup)
    @test !isdefined(Iduna.IDMapping, :parse_transcript_lookup)
    @test !isdefined(Iduna.IDMapping, :UNIPROT_BASE)

    @test isdefined(Iduna, :EPLI)
    @test isdefined(Iduna.EPLI, :epli_score)
    @test isdefined(Iduna.EPLI, :hhsuite_identity_score)
    for name in (:IdentityCounts, :RawScore, :raw_score)
        @test Base.isexported(Iduna.EPLI, name)
    end
    for name in (:ScoreResult, :identity_counts, :score_diagnostics)
        @test !isdefined(Iduna.EPLI, name)
    end
    for name in (:_identity_counts, :_score_diagnostics)
        @test !Base.ispublic(Iduna.EPLI, name)
    end
    for name in (:comparable_positions_normalization, :self_reference_normalization,
        :no_normalization, :_comparable_positions_normalization, :_self_reference_normalization)
        @test !Base.ispublic(Iduna.EPLI, name)
    end
    @test isdefined(Iduna.EPLI, :mafft_aligner)
    @test isdefined(Iduna.EPLI, :clustalo_aligner)
    @test isdefined(Iduna.EPLI, :famsa_aligner)
    @test isdefined(Iduna.EPLI, :kalign_aligner)
    @test isdefined(Iduna.EPLI, :muscle_aligner)
    @test isdefined(Iduna.EPLI, :prographmsa_aligner)
    @test !(:mafft_aligner in names(Iduna.EPLI))
    @test !(:clustalo_aligner in names(Iduna.EPLI))
    @test !(:famsa_aligner in names(Iduna.EPLI))
    @test !(:kalign_aligner in names(Iduna.EPLI))
    @test !(:muscle_aligner in names(Iduna.EPLI))
    @test !(:prographmsa_aligner in names(Iduna.EPLI))

    @test isdefined(Iduna.ThorAxeMSA, :build_thoraxe_msa)
    @test !isdefined(Iduna.ThorAxeMSA, :REQUIRED_ENSEMBL_FILES)

    @test isdefined(Iduna.MSAExpansion, :expand_msa)
    @test isdefined(Iduna.MSAExpansion, :_collect_hits)
    @test !isdefined(Iduna.MSAExpansion, :collect_hits)

    @test isdefined(Iduna.ResultsValidation, :alignment_stats)
    @test isdefined(Iduna.ResultsValidation, :_resolve_query_name)
    @test !isdefined(Iduna.ResultsValidation, :resolve_query_name)
end
