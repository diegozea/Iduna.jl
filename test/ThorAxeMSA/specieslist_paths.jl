@testset "Species list paths follow the caller across working directories" begin
    msa = Iduna.ThorAxeMSA
    target = Iduna.ResolvedTarget(;
        input_id = "T1", input_kind = :ensembl_transcript,
        ensembl_gene_id = "G1", transcript_id = "T1")
    provenance = (; implementation = "fixture", python = "mock", aligner = "mock")
    mktempdir() do tmp
        cd(tmp) do
            path = "options file.txt"
            write(path, "one\ntwo\n")
            absolute = abspath(path)
            workdir = joinpath(pwd(), "query")
            seen = String[]
            runner = command -> begin
                index = findfirst(==("--specieslist"), command.exec)
                arg = command.exec[index + 1]
                @test arg == absolute
                push!(seen, isfile(arg) ? read(arg, String) : "unavailable")
                write_test_ensembl_bundle(joinpath(pwd(), last(command.exec)))
                nothing
            end
            ensure(list) = msa._ensure_transcript_query(target, workdir;
                specieslist = list, max_retries = 1, transcript_query_runner = runner,
                _implementation = provenance.implementation, _tool_identity = provenance.python)
            ensure(path)
            @test seen == ["one\ntwo\n"]
            ensure(absolute)
            @test length(seen) == 1
            write(path, "three\nfour\n")
            ensure(path)
            @test seen == ["one\ntwo\n", "three\nfour\n"]
            state = Iduna.Utils._read_stage_state(msa._thoraxe_input_stage_dir(workdir))
            @test state["identity"]["specieslist"] == absolute
            @test state["identity"]["specieslist_fingerprint"] ==
                  msa._specieslist_identity_hash(absolute)

            # Cached input bypasses the query. The public stage must still receive
            # the same resolved option and fingerprint as the query runner.
            source = write_test_ensembl_bundle(joinpath(pwd(), "copied"))
            capture = (args...; kwargs...) -> (args[6], args[7])
            option, metadata = msa.build_thoraxe_msa(target, "stage";
                cached_thoraxe_input_dir = source, specieslist = path,
                pid_sample_count = 0, _provenance = provenance, _stage_runner = capture)
            @test option == metadata.effective_specieslist == absolute
            @test metadata.specieslist_fingerprint ==
                  state["identity"]["specieslist_fingerprint"]

            # A direct invocation must resolve a relative option before changing directory.
            dir = mkpath("runner")
            write(joinpath(dir, path), "other\n")
            msa._run_transcript_query_once("G1", dir, "label", path, "out", "err";
                runner)
            @test last(seen) == "three\nfour\n"

            # Comma-separated values remain lists even when a file shares their name.
            before = msa._specieslist_identity_hash("one,two")
            write("one,two", "other\n")
            @test msa._normalized_specieslist("one,two") == "one,two"
            @test msa._specieslist_identity_hash("one,two") == before
            @test msa._normalized_specieslist("  ") === nothing
            cd(mkpath("parent,folder")) do
                write(path, "one\ntwo\n")
                @test msa._parse_specieslist(path) == ["one", "two"]
            end
        end
    end
end
