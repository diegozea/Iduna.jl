"""
    ScoreResult

Optional abstract type for a scoring function that returns its own Julia object.
Implement `raw_score` for your type. If you also have counts or tool output, implement
`Iduna.EPLI.identity_counts` or `Iduna.EPLI.score_diagnostics` as needed.

The same object can be read by several tasks. These methods must return consistent
values without modifying it.
"""
abstract type ScoreResult end

const _Score = Union{Real, ScoreResult}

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
struct IdentityCounts{D} <: ScoreResult
    matched_positions::Int
    comparable_positions::Int
    diagnostics::D
    function IdentityCounts(matched::Real, comparable::Real; diagnostics = (;))
        0 <= matched <= comparable ||
            throw(ArgumentError("Identity counts require 0 ≤ matched ≤ comparable."))
        return new{typeof(diagnostics)}(
            _identity_count(matched), _identity_count(comparable),
            diagnostics)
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
constructor raises `ArgumentError`. A scoring function that only needs the number
can return it directly.
"""
struct RawScore{D} <: ScoreResult
    raw_score::Float64
    counts::Union{Nothing, IdentityCounts}
    diagnostics::D
    function RawScore(value::Real; counts::Union{Nothing, IdentityCounts} = nothing,
            diagnostics = (;))
        return new{typeof(diagnostics)}(_finite_score(value, "Raw score"), counts, diagnostics)
    end
end

"""
    raw_score(score)

Read the number before normalization. For `IdentityCounts(3, 4)` this returns `3.0`.
For a number or a `RawScore`, it returns the supplied value as a finite `Float64`.

Custom `Iduna.EPLI.ScoreResult` types must return a real number that converts to a
finite `Float64`.
"""
raw_score(score::Real) = _finite_score(score, "Raw score")
raw_score(score::IdentityCounts) = Float64(score.matched_positions)
raw_score(score::RawScore) = score.raw_score

"""
    Iduna.EPLI.identity_counts(score)

Return the `IdentityCounts` supplied by the scoring function, or `nothing` by default.
Implement this method for a custom score to include its counts in `scores.csv` and
use the default percentage calculation.
"""
identity_counts(::_Score) = nothing
identity_counts(score::IdentityCounts) = score
identity_counts(score::RawScore) = score.counts

"""
    Iduna.EPLI.score_diagnostics(score)

Return optional tool output. The default is an empty named tuple. Iduna copies
the properties `hhalign_score`, `probability` and `e_value` to `scores.csv`.
Other properties are available to custom normalizers. Diagnostic values can be
missing or non-finite.
"""
score_diagnostics(::_Score) = (;)
score_diagnostics(score::Union{IdentityCounts, RawScore}) = score.diagnostics

# Check extension results once at the callback boundary, retaining values for output.
function _validated_score_values(score::_Score)
    raw = _finite_score(raw_score(score)::Real, "Raw score")
    counts = identity_counts(score)::Union{Nothing, IdentityCounts}
    return raw, counts
end
