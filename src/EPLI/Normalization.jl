# Resolve once per run. With :none each sample reuses its validated raw value.
function _normalizer(method)
    method === :comparable_positions && return _comparable_positions_normalization
    method === :self_reference && return _self_reference_normalization
    method === :none && return nothing
    if method isa Union{Symbol, AbstractString, Nothing}
        throw(ArgumentError("Use :comparable_positions, :self_reference, :none " *
                            "or a callable for normalization."))
    end
    return method
end

# Both callers handle zero divisors first. Even 100 * 0.69 / 0.69 rounds above 100.
function _percentage_ratio(numerator::Float64, denominator::Float64)
    numerator == denominator && return 100.0
    scaled = 100 * numerator
    value = scaled / denominator
    if iszero(numerator) || floatmin(Float64) <= abs(value) < floatmax(Float64) / 2
        return value
    end
    # Avoid intermediate overflow and double rounding near the Float64 limits.
    # Julia 1.12 scopes these settings to the current task, including parallel scoring.
    return setprecision(BigFloat, 256) do
        setrounding(BigFloat, RoundNearest) do
            Float64(100 * BigFloat(numerator) / BigFloat(denominator), RoundNearest)
        end
    end
end

function _percentage_result(numerator::Float64, denominator::Float64)
    return NormalizedScore(_percentage_ratio(numerator, denominator); divisor = denominator)
end

function _comparable_positions_normalization(counts::IdentityCounts;
        reference_score::Union{Nothing, _Score} = nothing)
    comparable = counts.comparable_positions
    comparable == 0 && return NormalizedScore(0.0; divisor = 0.0)
    return _percentage_result(raw_score(counts), Float64(comparable))
end

function _self_reference_normalization(score::_Score;
        reference_score::Union{Nothing, _Score} = nothing)
    reference_score === nothing &&
        error("Normalization with :self_reference requires a reference self score.")
    numerator = raw_score(score)
    denominator = raw_score(reference_score)
    denominator == 0.0 &&
        error("Cannot use self-reference normalization when the reference self score is zero.")
    return _percentage_result(numerator, denominator)
end
