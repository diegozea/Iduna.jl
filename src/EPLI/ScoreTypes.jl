"""
    IdentityCounts(matched_positions, comparable_positions; metadata=(;))

Record how many positions matched and how many could be compared. Return these
counts directly from a scoring function. `raw_score` gives the number of matches
as a `Float64`. The default normalization gives the percentage of matches, or zero
when both counts are zero.

Both counts must fit in an `Int` and satisfy `0 ≤ matched ≤ comparable`.
Whole numbers such as `3.0` are accepted. Invalid counts raise `ArgumentError`.
Use `metadata` for optional data such as tool output or a run identifier.
"""
struct IdentityCounts{M}
    matched_positions::Int
    comparable_positions::Int
    metadata::M
    function IdentityCounts(matched::Real, comparable::Real; metadata = (;))
        nmatched = _identity_count(matched)
        ncomparable = _identity_count(comparable)
        nmatched <= ncomparable ||
            throw(ArgumentError("Identity counts require 0 ≤ matched ≤ comparable."))
        return new{typeof(metadata)}(nmatched, ncomparable, metadata)
    end
end

function _identity_count(value::Real)
    isfinite(value) && isinteger(value) && 0 <= value <= typemax(Int) ||
        throw(ArgumentError("Identity counts must be nonnegative Int values; got $(value)."))
    return Int(value)
end

"""
    RawScore(value; metadata=(;))

Return a numerical score from a scoring function. The constructor converts
`value` to a `Float64` and raises `ArgumentError` if the result is non-finite.
Use `metadata` to pass optional data to a custom normalizer.

Choose `normalization=:none`, `:self_reference` or a custom callable.
The default `:comparable_positions` requires `IdentityCounts`.
"""
struct RawScore{M}
    raw_score::Float64
    metadata::M
    function RawScore(value::Real; metadata = (;))
        return new{typeof(metadata)}(_finite_score(value, "Raw score"), metadata)
    end
end

const _Score = Union{IdentityCounts, RawScore}

"""
    NormalizedScore(value; divisor=missing)

Return a sample value from a normalization function. Iduna uses `value` directly
in the median. It records `divisor` in the `normalization_score` column of
`scores.csv` without dividing again.

Both numbers must convert to finite `Float64` values or the constructor raises
`ArgumentError`. Omit `divisor` to leave the column empty.
"""
struct NormalizedScore
    value::Float64
    divisor::Union{Missing, Float64}
    function NormalizedScore(value::Real; divisor::Union{Missing, Real} = missing)
        return new(_finite_score(value, "Normalized score"),
            divisor === missing ? missing : _finite_score(divisor, "Normalization score"))
    end
end

"""
    raw_score(score)

Read the value before normalization as a `Float64`. For `IdentityCounts(3, 4)`
this returns the number of matches, `3.0`. For `RawScore(12)` it returns `12.0`.
"""
raw_score(score::IdentityCounts) = Float64(score.matched_positions)
raw_score(score::RawScore) = score.raw_score
