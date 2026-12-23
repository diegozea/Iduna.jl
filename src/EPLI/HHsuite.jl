# HHsuite Alignment Parsing
# -------------------------

function _hhsuite_residue_indices(seq::AbstractString, start::Integer, stop::Integer)
    start >= 1 ||
        throw(ArgumentError("HHsuite residue positions must start at 1 or later."))
    indices = Int[]
    current = Int(start) - 1
    for residue in seq
        if residue in ('-', '.')
            push!(indices, 0)
        else
            current += 1
            push!(indices, current)
        end
    end
    0 <= stop == current ||
        throw(ArgumentError("HHsuite residue positions disagree with the aligned sequence."))
    return indices
end

function _parse_hhsuite_sequence_row(line::AbstractString)
    # HH-suite 3.3 PrintHHR prints the full length in parentheses after the stop.
    m = match(r"^[QT]\s+\S+\s+(\d+)\s+([A-Za-z.~-]+)\s+(\d+)(?:\s+\((\d+)\))?\s*$", line)
    m === nothing && return nothing

    start = parse(Int, m.captures[1])
    seq = m.captures[2]
    stop = parse(Int, m.captures[3])
    total = m.captures[4]
    total === nothing || stop <= parse(Int, total) ||
        throw(ArgumentError("HHsuite residue positions exceed the reported length."))
    # PrintHHR uses %4i for coordinates, but keeps the comparison row fixed when
    # a coordinate needs more digits. Its symbols still begin at the original column.
    comparison_start = m.offsets[2] - max(0, ndigits(start) - 4)
    return (;
        cols = comparison_start:(comparison_start + ncodeunits(seq) - 1),
        indices = _hhsuite_residue_indices(seq, start, stop))
end

function _validated_hhsuite_sequence(lines, side, label)
    first_sequence = nothing
    for line in lines
        startswith(line, side) ||
            throw(ArgumentError("Unexpected row in HHsuite $(label) alignment: $(line)"))
        # Secondary-structure annotations have no residue coordinates. A malformed
        # sequence row must not be skipped in favour of another sequence or consensus.
        occursin(r"^[QT]\s+(?:ss_pred|ss_conf|ss_dssp|sa_dssp)\S*\s+\S+\s*$", line) &&
            continue
        parsed = _parse_hhsuite_sequence_row(line)
        parsed === nothing &&
            throw(ArgumentError("Malformed HHsuite $(label) sequence row: $(line)"))
        if first_sequence === nothing
            first_sequence = parsed
        elseif length(parsed.indices) != length(first_sequence.indices)
            throw(ArgumentError("HHsuite $(label) sequence rows have different alignment widths."))
        end
    end
    first_sequence === nothing &&
        throw(ArgumentError("HHsuite alignment has no recognized $(label) sequence row."))
    return first_sequence
end

function _hhsuite_comparison(line, cols)
    ncodeunits(line) >= last(cols) ||
        throw(ArgumentError("HHsuite comparison row is malformed or truncated."))
    # Check the whole line before slicing so a shifted symbol cannot be discarded.
    for (col, symbol) in pairs(line)
        symbol == ' ' && continue
        col in cols && symbol in "|+.-=" ||
            throw(ArgumentError("Invalid HHsuite comparison symbol at column $col."))
    end
    return line[cols]
end

# FullAlignment::PrintHHR writes query rows, one comparison row, then target rows.
# https://github.com/soedinglab/hh-suite/blob/v3.3.0/src/hhfullalignment.cpp#L209-L385
function _append_hhsuite_block!(positions, codes, lines)
    comparison = findfirst(!startswith("Q "), lines)
    comparison === nothing &&
        throw(ArgumentError("HHsuite alignment requires exactly one comparison row."))
    @views query = _validated_hhsuite_sequence(lines[1:(comparison - 1)], "Q ", "query")
    @views target = _validated_hhsuite_sequence(lines[(comparison + 1):end], "T ", "target")
    length(query.indices) == length(target.indices) ||
        throw(ArgumentError("HHsuite query and target alignment widths differ."))
    append!(codes, _hhsuite_comparison(lines[comparison], query.cols))
    append!(positions, query.indices)
end

_hhr_header(line) = startswith(line, "Probab=") || occursin(r"^No \d+$", line)
# A row of spaces is a valid comparison. Only an empty line or Confidence ends a block.
_hhr_separator(line) = isempty(line) || occursin(r"^Confidence(?: |$)", line)

function _append_hhr_hit!(positions, codes, lines, i)
    before = length(codes)
    while i <= length(lines) && !_hhr_header(lines[i])
        if _hhr_separator(lines[i])
            i += 1
            continue
        end
        stop = something(findnext(_hhr_separator, lines, i), length(lines) + 1)
        _append_hhsuite_block!(positions, codes, @view(lines[i:(stop - 1)]))
        i = stop + 1
    end
    length(codes) > before ||
        throw(ArgumentError("HHsuite hit has no complete alignment block."))
    return i
end

function _parse_hhr(output::AbstractString)
    lines = split(output, r"\r?\n")
    i = findfirst(_hhr_header, lines)
    i === nothing && throw(ArgumentError("HHsuite output has no recognized alignment."))
    positions = Int[]
    codes = Char[]
    summary = nothing
    while i <= length(lines)
        # A full hit starts with No N and >name. Short reports start at Probab.
        if startswith(lines[i], "No ")
            startswith(get(lines, i + 1, ""), ">") ||
                throw(ArgumentError("HHsuite hit has no description line."))
            i += 2
        end
        startswith(get(lines, i, ""), "Probab=") ||
            throw(ArgumentError("HHsuite hit has no summary header."))
        summary === nothing && (summary = _hhalign_summary(lines[i]))
        i = _append_hhr_hit!(positions, codes, lines, i + 1)
    end
    return (; positions, codes, summary)
end

function _identity_counts_from_codes(positions::Vector{Int}, codes::Vector{Char};
        diagnostics = (;))
    length(positions) == length(codes) ||
        throw(ArgumentError("HHsuite positions and comparison symbols have different lengths."))
    all(>=(0), positions) || throw(ArgumentError("HHsuite positions cannot be negative."))
    seen = Dict{Int, Bool}()
    for (pos, code) in zip(positions, codes)
        pos == 0 && continue
        # A reference position counts as matched if any compared row marks it with '|'.
        seen[pos] = get(seen, pos, false) || code == '|'
    end
    matched = count(identity, values(seen))
    return IdentityCounts(matched, length(seen); diagnostics)
end

function _parse_hhalign_float(line::AbstractString, key::AbstractString)
    pattern = Regex("(?:^|\\s)$(key)=(\\S+)")
    m = match(pattern, line)
    m === nothing && return missing
    value = tryparse(Float64, m.captures[1])
    return value === nothing ? missing : value
end

function _hhalign_summary(output::AbstractString)
    m = match(r"^Probab=.*"m, output)
    m === nothing &&
        return (; probability = missing, e_value = missing, hhalign_score = missing)
    line = m.match
    return (;
        probability = _parse_hhalign_float(line, "Probab"),
        e_value = _parse_hhalign_float(line, "E-value"),
        hhalign_score = _parse_hhalign_float(line, "Score"))
end

# HHsuite Execution
# -----------------

function _run_hhsuite_alignment(reference_fasta::AbstractString,
        sample_fasta::AbstractString;
        logs_dir::Union{Nothing, AbstractString} = nothing,
        label::AbstractString = "sample")
    mktempdir() do tmp
        ref_hhm = joinpath(tmp, "reference.hhm")
        sample_hhm = joinpath(tmp, "sample.hhm")
        out_path = joinpath(tmp, "hhalign.out")
        run(pipeline(
            `$(HHsuite_jll.hhmake()) -add_cons -M 100 -i $reference_fasta -o $ref_hhm`,
            stdout = devnull, stderr = devnull))
        run(pipeline(
            `$(HHsuite_jll.hhmake()) -add_cons -M 100 -i $sample_fasta -o $sample_hhm`,
            stdout = devnull, stderr = devnull))
        run(pipeline(
            `$(HHsuite_jll.hhalign()) -glob -M 100 -i $ref_hhm -t $sample_hhm -o $out_path`,
            stdout = devnull, stderr = devnull))
        output = read(out_path, String)
        if logs_dir !== nothing
            mkpath(logs_dir)
            cp(out_path, joinpath(logs_dir, "$(label)_hhalign.out"); force = true)
        end
        return output
    end
end

# Public Score Functions
# ----------------------

"""
    hhsuite_identity_score(reference_msa_fasta, sample_msa_fasta;
                           logs_dir=nothing, label="sample")

Compare two MSA FASTA files with HHsuite and return identity-count fields for EPLI.

# Arguments

- `reference_msa_fasta::AbstractString`: full reference MSA in FASTA format.
- `sample_msa_fasta::AbstractString`: sampled MSA in FASTA format.

# Keywords

- `logs_dir = nothing`: optional directory where the HHalign output is copied.
- `label::AbstractString = "sample"`: label used in the copied log file name.

# Returns

An `IdentityCounts` value with HHalign output in its `diagnostics` field.
"""
function hhsuite_identity_score(reference_msa_fasta::AbstractString,
        sample_msa_fasta::AbstractString;
        logs_dir::Union{Nothing, AbstractString} = nothing,
        label::AbstractString = "sample")
    output = _run_hhsuite_alignment(reference_msa_fasta, sample_msa_fasta;
        logs_dir, label)
    (; positions, codes, summary) = _parse_hhr(output)
    diagnostics = merge(summary, (; score_name = "hhsuite_identity_score"))
    return _identity_counts_from_codes(positions, codes; diagnostics)
end

"""
    hhsuite_profile_score(reference_msa_fasta, sample_msa_fasta;
                          logs_dir=nothing, label="sample")

Return the HHalign profile score as a `RawScore` with optional tool output in
its `diagnostics` field.
"""
function hhsuite_profile_score(reference_msa_fasta::AbstractString,
        sample_msa_fasta::AbstractString;
        logs_dir::Union{Nothing, AbstractString} = nothing,
        label::AbstractString = "sample")
    output = _run_hhsuite_alignment(reference_msa_fasta, sample_msa_fasta;
        logs_dir, label)
    summary = _hhalign_summary(output)
    ismissing(summary.hhalign_score) &&
        error("Could not parse HHalign profile score.")
    return RawScore(summary.hhalign_score;
        diagnostics = merge(summary, (;
            score_name = "hhsuite_profile_score")))
end
