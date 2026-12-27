################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - init                                                                #
# v0.4.0 - one struct, parameter checks, accurate tails, moments               #
################################################################################

# structs ######################################################################
"""
    LogNormal(μ::Number=1.0, σ::Number=1.0, ω::Union{Real,Function}=1.0)
    𝑳(μ, σ, ω)

Log-normal distribution with log-mean `μ`, log-standard deviation `σ` and weight
`ω`:

``f(φ) = ω/(φσ\\sqrt{2π}) ⋅ \\exp(-(\\ln(φ)-μ)^2/2σ^2)``

The unit of `μ` is the unit in which the sojourn time `φ` is expressed before
taking its logarithm, e.g., a median repair time of ten days is written as
`log(10.0)u"d"`. The parameter `σ` is a pure number, which may carry that same
unit. The weight is the probability that the transition is the one taken, either
a number in [0,1] or a function of the time at which the state is entered.

# Example
```julia-repl
julia> LogNormal(log(10.0)u"d", 0.3)             # median of 10 d, ω = 1.0
julia> LogNormal(log(10.0)u"d", 0.3u"d")         # the same distribution
julia> LogNormal(log(10.0)u"d", 0.3, 0.8)        # median of 10 d, ω = 0.8
```
"""
struct LogNormal{X<:Number, Y<:Number, W<:Union{Real,Function}} <: AbstractDistribution
    μ::X            # log-mean, its unit is the unit of the sojourn time
    σ::Y            # log-standard deviation
    ω::W            # weight

    function LogNormal(μ::Number=1.0, σ::Number=1.0, ω::Union{Real,Function}=1.0)
        s = σ isa Real ? σ * _UF.unit(μ) : _UF.uconvert(_UF.unit(μ), σ)
        return new{typeof(μ),typeof(s),typeof(ω)}(
            μ, check_positive("log-standard deviation σ", s), check_weight(ω))
    end
end

"Shorthand for [`LogNormal`](@ref)."
const 𝑳 = LogNormal

# functions ####################################################################
## general
logparams(dst::LogNormal) = (_UF.ustrip(dst.μ), _UF.ustrip(dst.σ))

params(dst::LogNormal)  = (dst.μ, dst.σ, dst.ω)
median(dst::LogNormal)  = exp(_UF.ustrip(dst.μ)) * _UF.unit(dst.μ)
function mean(dst::LogNormal)
    μ, σ = logparams(dst)
    return exp(μ + σ^2 / 2) * _UF.unit(dst.μ)
end
std(dst::LogNormal)     = mean(dst) * sqrt(expm1(_UF.ustrip(dst.σ)^2))
minimum(dst::LogNormal) = zero(dst.μ)
maximum(dst::LogNormal) = Inf * _UF.unit(dst.μ)

## quantile
function cquantile(dst::LogNormal, p::Real)
    μ, σ = logparams(dst)
    return exp(μ + √2 * σ * _SF.erfcinv(2 * p)) * _UF.unit(dst.μ)
end
function quantile(dst::LogNormal, p::Real)
    μ, σ = logparams(dst)
    return exp(μ - √2 * σ * _SF.erfcinv(2 * p)) * _UF.unit(dst.μ)
end

## density
function density(dst::LogNormal, φ::Number)
    φ <= zero(φ) && return 0.0 / _UF.unit(dst.μ)
    μ, σ = logparams(dst)
    return exp(-((log(_UF.ustrip(φ)) - μ) / σ)^2 / 2) / (φ * σ * √(2π))
end
function lower(dst::LogNormal, φ::Number)
    φ <= zero(φ) && return 0.0
    μ, σ = logparams(dst)
    return _SF.erfc(-(log(_UF.ustrip(φ)) - μ) / σ / √2) / 2
end
function upper(dst::LogNormal, φ::Number)
    φ <= zero(φ) && return 1.0
    μ, σ = logparams(dst)
    return _SF.erfc((log(_UF.ustrip(φ)) - μ) / σ / √2) / 2
end
