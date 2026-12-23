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
    RawScore(value; counts=nothing, diagnostics=(;))

Attach optional `IdentityCounts` or tool output to a numerical score. The supplied
value is independent of the counts. It must convert to a finite `Float64` or the
constructor raises `ArgumentError`. Pass your own Julia object as `diagnostics`
to keep extra fields available to a custom normalizer. A scoring function that
only needs the number can return it directly.
"""
struct RawScore{D}
    raw_score::Float64
    counts::Union{Nothing, IdentityCounts}
    diagnostics::D
    function RawScore(value::Real; counts::Union{Nothing, IdentityCounts} = nothing,
            diagnostics = (;))
        raw = _finite_score(value, "Raw score")
        return new{typeof(diagnostics)}(raw, counts, diagnostics)
    end
end

const _Score = Union{Real, IdentityCounts, RawScore}

"""
    raw_score(score)

Read the number before normalization as a `Float64`. For `IdentityCounts(3, 4)`
this returns `3.0`. A real number must pass the same checks as a `RawScore`.
"""
raw_score(score::Real) = RawScore(score).raw_score
raw_score(score::IdentityCounts) = Float64(score.matched_positions)
raw_score(score::RawScore) = score.raw_score

_identity_counts(::Real) = nothing
_identity_counts(score::IdentityCounts) = score
_identity_counts(score::RawScore) = score.counts

_score_diagnostics(::Real) = (;)
_score_diagnostics(score::Union{IdentityCounts, RawScore}) = score.diagnostics
