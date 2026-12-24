@testset "Require fresh callback output on rebuild" begin
    mktempdir() do root
        input = joinpath(root, "test.fasta")
        write(input, ">one\nAA\n>two\nAB\n")
        workdir = joinpath(root, "run")
        mode = Ref(:write)
        calls = Ref(0)
        callback = function (source, destination; run_label, kwargs...)
            calls[] += 1
            if mode[] === :write || (mode[] === :skip_sample && run_label == "full")
                cp(source, destination; force = true)
            elseif mode[] === :alternate
                return (; fasta_path = cp(source, destination * ".tmp"))
            elseif mode[] === :symlink
                cp(source, destination * ".tmp")
                symlink(basename(destination) * ".tmp", destination)
            elseif mode[] === :partial
                write(destination, "unfinished")
                error("test interruption")
            elseif mode[] === :old_path
                return joinpath(workdir, "msa", "reference_msa.fasta")
            elseif mode[] === :return_path
                return destination
            elseif mode[] === :return_tuple
                return (; fasta_path = destination)
            end
            return nothing
        end
        score_fn = (args...; kwargs...) -> Iduna.EPLI.RawScore(5)
        id = Ref("first")
        score = (; overwrite = false) -> Iduna.EPLI.epli_score(input, workdir, callback;
            score_fn, normalization = :none, overwrite,
            aligner_cache_id = id[], sample_count = 1, sample_seed = 42, progress_enabled = false)
        result = score()
        output = result.reference_msa_fasta
        sample = only(result.rows).sample_msa_fasta
        marker = Iduna.EPLI._alignment_cache_path(output)
        before = read(output)
        @test calls[] == 2
        @test isfile(marker)
        @test score().reference_msa_fasta == output
        @test calls[] == 2

        for failure in (:skip, :return_path, :return_tuple, :old_path, :partial, :symlink)
            mode[] = failure
            @test_throws ErrorException score(; overwrite = true)
            @test !isfile(marker)
            @test read(output) == before
            @test readdir(dirname(output)) == [basename(output)]
            # A retry without overwrite must also invoke the callback.
            @test_throws ErrorException score()
            @test !isfile(marker)
            mode[] = :write
            @test score().reference_msa_fasta == output
            @test isfile(marker)
        end
        # A new producer must never certify a previous producer's file.
        id[] = "second"
        mode[] = :skip
        @test_throws ErrorException score()
        @test !isfile(marker)
        @test read(output) == before
        mode[] = :write
        @test score().reference_msa_fasta == output
        @test Iduna.EPLI._read_alignment_cache(output)["aligner_cache_id"] == "second"

        mode[] = :alternate
        @test score(; overwrite = true).reference_msa_fasta == output
        @test read(output) == before
        @test only(score().rows).sample_msa_fasta == sample
        @test readdir(dirname(output)) == sort([basename(output), basename(marker)])

        mode[] = :skip_sample
        @test_throws ErrorException score(; overwrite = true)
        @test isfile(marker)
        @test !isfile(Iduna.EPLI._alignment_cache_path(sample))
        mode[] = :write
        @test only(score().rows).sample_msa_fasta == sample
        @test isfile(Iduna.EPLI._alignment_cache_path(sample))
    end
end
