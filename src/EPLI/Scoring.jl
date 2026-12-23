_function_label(fn) = string(fn)

# Sample Scoring
# --------------

function _optional_score_field(diagnostics, name::Symbol)
    hasproperty(diagnostics, name) || return missing
    return getproperty(diagnostics, name)
end

function _score_sample(spec,
        reference_msa_fasta::AbstractString,
        reference_score;
        score_fn,
        normalization_fn,
        logs_dir::Union{Nothing, AbstractString},
        overwrite::Bool)
    build_sample_msa = spec.build_sample_msa
    sample_msa_fasta = build_sample_msa(spec; overwrite)
    isfile(sample_msa_fasta) ||
        error("Sample MSA FASTA is missing: $(sample_msa_fasta).")
    score = score_fn(reference_msa_fasta, sample_msa_fasta;
        logs_dir = logs_dir === nothing ? nothing : joinpath(logs_dir, "hhalign"),
        label = spec.sample_label)::_Score
    raw, counts = _validated_score_values(score)
    result = normalization_fn(score; reference_score)::Union{Real, NamedTuple}
    normalized = _normalization_result(result)
    diagnostics = score_diagnostics(score)
    n_reference = spec.n_sequences_reference
    n_sample = spec.n_sequences_sample === nothing ?
               nsequences(read_file(sample_msa_fasta, FASTA)) :
               spec.n_sequences_sample
    return (;
        sample = spec.sample,
        sample_label = spec.sample_label,
        raw_score = raw,
        normalization_score = normalized.normalization_score,
        normalized_score = normalized.normalized_score,
        epli_component = normalized.normalized_score,
        # Unknown counts are distinct from a measured absence of comparable positions.
        no_comparable_positions = counts === nothing ? missing :
                                  iszero(counts.comparable_positions),
        n_sequences_reference = n_reference,
        n_sequences_sample = n_sample,
        reference_msa_fasta,
        sample_msa_fasta,
        matched_positions = counts === nothing ? missing : counts.matched_positions,
        comparable_positions = counts === nothing ? missing : counts.comparable_positions,
        hhalign_score = _optional_score_field(diagnostics, :hhalign_score),
        probability = _optional_score_field(diagnostics, :probability),
        e_value = _optional_score_field(diagnostics, :e_value))
end

function _reference_self_score(reference_msa_fasta::AbstractString,
        compute_reference_self_score::Bool;
        score_fn,
        logs_dir::Union{Nothing, AbstractString})
    compute_reference_self_score || return nothing
    score = score_fn(reference_msa_fasta, reference_msa_fasta;
        logs_dir = logs_dir === nothing ? nothing : joinpath(logs_dir, "hhalign"),
        label = "reference_self")::_Score
    _validated_score_values(score)
    return score
end

function _score_sample_specs!(rows::AbstractVector,
        sample_specs::AbstractVector,
        reference_msa_fasta::AbstractString,
        reference_score;
        score_fn,
        normalization_fn,
        logs_dir::Union{Nothing, AbstractString},
        overwrite::Bool,
        parallel::Bool,
        progress_desc::AbstractString,
        progress_output::IO,
        progress_enabled::Bool)
    run_in_parallel = parallel && length(sample_specs) > 1 && Threads.threadpoolsize() > 1
    progress = ProgressMeter.Progress(length(sample_specs);
        desc = progress_desc,
        output = progress_output,
        enabled = progress_enabled)
    ProgressMeter.update!(progress, 0; force = true)
    progress_lock = ReentrantLock()
    function advance_progress!()
        lock(progress_lock) do
            ProgressMeter.next!(progress)
        end
        return nothing
    end
    if run_in_parallel
        # Each thread fills a different row; only the progress display is shared.
        Threads.@threads :greedy for idx in eachindex(sample_specs)
            rows[idx] = _score_sample(sample_specs[idx], reference_msa_fasta,
                reference_score; score_fn, normalization_fn, logs_dir, overwrite)
            advance_progress!()
        end
    else
        for idx in eachindex(sample_specs)
            rows[idx] = _score_sample(sample_specs[idx], reference_msa_fasta,
                reference_score; score_fn, normalization_fn, logs_dir, overwrite)
            advance_progress!()
        end
    end
    return rows
end

# Alignment Sample Summaries
# --------------------------

function _score_alignment_samples(reference_msa_fasta::AbstractString,
        sample_specs::AbstractVector;
        score_fn = hhsuite_identity_score,
        normalization_fn = comparable_positions_normalization,
        scores_path::Union{Nothing, AbstractString} = nothing,
        logs_dir::Union{Nothing, AbstractString} = nothing,
        overwrite::Bool = false,
        compute_reference_self_score::Bool = normalization_fn ===
                                             self_reference_normalization,
        progress_desc::AbstractString = "Scoring EPLI samples: ",
        progress_output::IO = stderr,
        progress_enabled::Bool = _terminal_progress_enabled(progress_output),
        parallel::Bool = true)
    isempty(sample_specs) && error("At least one sample is required to compute EPLI.")
    reference_score = _reference_self_score(
        reference_msa_fasta, compute_reference_self_score;
        score_fn, logs_dir)
    rows = Vector{Union{Nothing, NamedTuple}}(nothing, length(sample_specs))
    _score_sample_specs!(rows, sample_specs, reference_msa_fasta, reference_score;
        score_fn,
        normalization_fn,
        logs_dir,
        overwrite,
        parallel,
        progress_desc,
        progress_output,
        progress_enabled)
    score_rows = [row for row in rows if row !== nothing]
    isempty(score_rows) && error("No sample scores were computed.")
    epli = EPLIScore(median([row.epli_component for row in score_rows]))
    if scores_path !== nothing
        mkpath(dirname(scores_path))
        CSV.write(scores_path, DataFrame(score_rows))
    end
    return (;
        rows = score_rows,
        no_comparable_samples = count(row -> row.no_comparable_positions === true, score_rows),
        samples_without_identity_counts = count(
            row -> ismissing(row.no_comparable_positions), score_rows),
        epli,
        reference_score,
        scores_path)
end

# Public EPLI API
# ---------------

"""
    epli_score(input, workdir, aligner_fn; aligner_args=Cmd(String[]))

Compute EPLI for an aligner over sequence-row subsamples.

# Arguments

- `input`: unaligned FASTA path, MIToS sequence collection, MIToS sequence, or
  MIToS MSA used as a source of sequences. MIToS inputs are ungapped before EPLI
  samples rows and runs the aligner.
- `workdir::AbstractString`: output directory for inputs, MSAs, logs, and tables.
- `aligner_fn::Function`: callable that writes an aligned FASTA from an input FASTA.
  It must accept `logs_dir`, `run_label`, and `aligner_args` keywords.

# Keywords

- `score_fn = hhsuite_identity_score`: pairwise profile score function.
- `normalization`: choose how each score enters the median. Use
  `:comparable_positions` (default) for the percentage of matches,
  `:self_reference` for a percentage of the reference self score, or `:none`
  to keep the raw value. A custom callable is also accepted. Existing calls
  with `normalization_fn` still work. Supply only one of these keywords.
- `compute_reference_self_score`: compare the reference alignment with itself once
  and pass the result to the normalizer. Defaults to `true` for `:self_reference`
  and `false` otherwise.
- `aligner_args::Cmd = Cmd(String[])`: extra command arguments passed to `aligner_fn`.
- `sample_count::Integer = 45`: number of sequence-row samples.
- `sample_fraction::Real = 0.8`: fraction of non-reference rows per sample.
- `sample_seed = nothing`: random seed; `nothing` records a generated seed.
- `reference_sequence = nothing`: reference sequence name, or first row when `nothing`.
- `overwrite::Bool = false`: rebuild existing output files.

# Custom functions

`score_fn(reference_path, sample_path; logs_dir, label)` receives two aligned FASTA
paths, an optional log directory and a label for the comparison. Return
`IdentityCounts` for the default percentage calculation. For a numerical score,
return a real number or a `RawScore` and choose a suitable normalizer.

With `normalization=f`, Iduna calls `f(score; reference_score)` with the original
score and the reference self score, or `nothing` when it was not requested.
Return a number or a named tuple with `normalized_score` and an optional
`normalization_score` (the divisor recorded in `scores.csv`).

Scores and supplied divisors must convert to finite `Float64` values. The default
percentage lies between 0 and 100. A raw score or a percentage of a reference
score can lie outside this range. An invalid sample or reference score stops the
run before Iduna writes the score tables. Failures in parallel tasks are reported
as task errors.
"""
function epli_score(
        input::Union{AbstractString, AbstractMultipleSequenceAlignment,
            AbstractSequence, AbstractVector{<:AbstractSequence}},
        workdir::AbstractString,
        aligner_fn::Function;
        score_fn = hhsuite_identity_score,
        normalization = nothing,
        normalization_fn = nothing,
        aligner_args::Cmd = Cmd(String[]),
        sample_count::Integer = 45,
        sample_fraction::Real = 0.8,
        sample_seed::Union{Nothing, Integer} = nothing,
        reference_sequence = nothing,
        overwrite::Bool = false,
        compute_reference_self_score::Union{Nothing, Bool} = nothing,
        progress_output::IO = stderr,
        progress_enabled::Bool = _terminal_progress_enabled(progress_output))
    normalizer = _normalization_function(normalization, normalization_fn)
    compute_reference = something(compute_reference_self_score,
        normalizer === self_reference_normalization)
    input_source = input isa AbstractString ? "fasta" :
                   input isa AbstractMultipleSequenceAlignment ? "mitos_msa" :
                   input isa AbstractSequence ? "mitos_sequence" : "mitos_sequences"
    input_fasta = input isa AbstractString ? String(input) : missing
    _validate_sampling_options(sample_count, sample_fraction)
    seed = sample_seed === nothing ? UInt64(rand(UInt32)) :
           _normalize_sample_seed(sample_seed)
    sequences = _sequence_records(input)
    reference_idx = _reference_index(sequences.names, reference_sequence)
    full_input = joinpath(workdir, "input", "full_sequences.fasta")
    reference_msa = joinpath(workdir, "msa", "reference_msa.fasta")
    logs_dir = joinpath(workdir, "logs")
    scores_path = joinpath(workdir, "scores.csv")
    summary_path = joinpath(workdir, "summary.csv")
    write_fasta(full_input, sequences.records)
    reference_msa = _run_aligner(aligner_fn, full_input, reference_msa;
        logs_dir = joinpath(logs_dir, "aligner"),
        run_label = "full",
        overwrite,
        aligner_args)
    sample_specs = NamedTuple[]
    for sample_idx in 1:Int(sample_count)
        label = _sample_label(sample_idx)
        rng = _sample_rng(seed, sample_idx)
        indices = _sample_indices(length(sequences.records), reference_idx, sample_fraction, rng)
        sample_input = joinpath(workdir, "samples", "$(label)_sequences.fasta")
        sample_msa = joinpath(workdir, "samples", "$(label)_msa.fasta")
        write_fasta(sample_input, [sequences.records[i] for i in indices])
        push!(sample_specs,
            (;
                sample = sample_idx,
                sample_label = label,
                sample_sequence_fasta = sample_input,
                sample_msa_fasta = sample_msa,
                n_sequences_reference = length(sequences.records),
                n_sequences_sample = length(indices),
                build_sample_msa = (spec;
                    overwrite = false) -> _run_aligner(
                    aligner_fn, spec.sample_sequence_fasta, spec.sample_msa_fasta;
                    logs_dir = joinpath(logs_dir, "aligner"),
                    run_label = spec.sample_label,
                    overwrite,
                    aligner_args)))
    end
    scored = _score_alignment_samples(reference_msa, sample_specs;
        score_fn,
        normalization_fn = normalizer,
        scores_path,
        logs_dir,
        overwrite,
        compute_reference_self_score = compute_reference,
        progress_desc = "Scoring EPLI samples: ",
        progress_output,
        progress_enabled)
    summary = (;
        epli = scored.epli.value,
        n_samples = length(scored.rows),
        no_comparable_samples = scored.no_comparable_samples,
        samples_without_identity_counts = scored.samples_without_identity_counts,
        sample_count = Int(sample_count),
        sample_fraction = Float64(sample_fraction),
        sample_seed = seed,
        score_function = _function_label(score_fn),
        normalization_function = _function_label(normalizer),
        aligner_args = string(aligner_args),
        input_source,
        input_fasta,
        reference_msa_fasta = reference_msa,
        scores_path)
    CSV.write(summary_path, DataFrame([summary]))
    return merge(summary,
        (;
            workdir = String(workdir),
            summary_path,
            rows = scored.rows,
            epli = scored.epli,
            reference_score = scored.reference_score))
end
