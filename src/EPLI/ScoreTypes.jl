"""
    IdentityCounts(matched_positions, comparable_positions; diagnostics=(;))

Record how many positions matched and how many could be compared. Return these
counts directly from a scoring function. `raw_score` gives the number of matches
as a `Float64`. The default normalization gives the percentage of matches, or zero
when both counts are zero.

Both counts must fit in an `Int` and satisfy `0 ≤ matched ≤ comparable`.
Whole numbers such as `3.0` are accepted. Invalid counts raise `ArgumentError`.
Use `diagnostics` for optional tool output.
"""
struct IdentityCounts{D}
    matched_positions::Int
    comparable_positions::Int
    diagnostics::D
    function IdentityCounts(matched::Real, comparable::Real; diagnostics = (;))
        nmatched = _identity_count(matched)
        ncomparable = _identity_count(comparable)
        nmatched <= ncomparable ||
            throw(ArgumentError("Identity counts require 0 ≤ matched ≤ comparable."))
        return new{typeof(diagnostics)}(nmatched, ncomparable, diagnostics)
    end
end

function _identity_count(value::Real)
    isfinite(value) && isinteger(value) && 0 <= value <= typemax(Int) ||
        throw(ArgumentError("Identity counts must be nonnegative Int values; got $(value)."))
    return Int(value)
end

"""
    RawScore(value; diagnostics=(;))

Return a numerical score from a scoring function. The constructor converts
`value` to a `Float64` and raises `ArgumentError` if the result is non-finite.
Use `diagnostics` to pass optional data to a custom normalizer.

Choose `normalization=:none`, `:self_reference` or a custom callable.
The default `:comparable_positions` requires `IdentityCounts`.
"""
struct RawScore{D}
    raw_score::Float64
    diagnostics::D
    function RawScore(value::Real; diagnostics = (;))
        return new{typeof(diagnostics)}(_finite_score(value, "Raw score"), diagnostics)
    end
end

const _Score = Union{IdentityCounts, RawScore}

"""
    raw_score(score)

Read the value before normalization as a `Float64`. For `IdentityCounts(3, 4)`
this returns the number of matches, `3.0`. For `RawScore(12)` it returns `12.0`.
"""
raw_score(score::IdentityCounts) = Float64(score.matched_positions)
raw_score(score::RawScore) = score.raw_score
