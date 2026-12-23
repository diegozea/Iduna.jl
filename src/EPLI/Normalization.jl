"""
    comparable_positions_normalization(score; reference_score=nothing)

Return a named tuple with the percentage of matches in `normalized_score` and
the number of positions compared in `normalization_score`. Both values are zero
for `IdentityCounts(0, 0)`. A score without counts raises `ArgumentError`.
"""
function comparable_positions_normalization(score::_Score;
        reference_score::Union{Nothing, _Score} = nothing)
    counts = identity_counts(score)::Union{Nothing, IdentityCounts}
    counts === nothing && throw(ArgumentError("This score has no identity counts."))
    comparable = counts.comparable_positions
    comparable == 0 && return _normalization_result(0.0, 0.0)
    return _normalization_result(100 * Float64(counts.matched_positions) / comparable, comparable)
end

"""
    self_reference_normalization(score; reference_score)

Express the raw score as a percentage of the score obtained by comparing the
reference alignment with itself. Return a named tuple with that percentage in
`normalized_score` and the divisor in `normalization_score`. Both raw values must
be finite and the divisor must be nonzero.
"""
function self_reference_normalization(score::_Score;
        reference_score::Union{Nothing, _Score} = nothing)
    reference_score === nothing &&
        error("self_reference_normalization requires a reference self score.")
    # Custom score types may return integers or narrower floats. Convert before
    # arithmetic so their numeric representation does not change the result.
    numerator = _finite_score(raw_score(score)::Real, "Raw score")
    denominator = _finite_score(raw_score(reference_score)::Real, "Reference self score")
    denominator == 0.0 &&
        error("Cannot use self-reference normalization when the reference self score is zero.")
    return _normalization_result(100 * numerator / denominator, denominator)
end

"""
    no_normalization(score; reference_score=nothing)

Return the raw value as a finite `Float64`. Use this when each sample already
has the units you want for the median.
"""
function no_normalization(score::_Score;
        reference_score::Union{Nothing, _Score} = nothing)
    return _finite_score(raw_score(score)::Real, "Raw score")
end

# Keep the CSV fields consistent for both built-in and custom normalizers.
function _normalization_result(value::Real, denominator::Union{Missing, Real} = missing)
    normalized_score = _finite_score(value, "Normalized score")
    normalization_score = ismissing(denominator) ? missing :
                          _finite_score(denominator, "Normalization score")
    return (; normalized_score, normalization_score)
end

function _normalization_result(result::NamedTuple)
    value = get(result, :normalized_score, nothing)::Real
    denominator = get(result, :normalization_score, missing)::Union{Missing, Real}
    return _normalization_result(value, denominator)
end
