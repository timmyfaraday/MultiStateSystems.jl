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
# v0.4.0 - one struct, parameter checks, accurate tails                        #
################################################################################

# structs ######################################################################
"""
    Normal(μ::Number=0.0, σ::Number=1.0, ω::Union{Real,Function}=1.0)
    𝑵(μ, σ, ω)

Normal distribution with mean `μ`, standard deviation `σ` and weight `ω`:

``f(φ) = ω/(σ\\sqrt{2π}) ⋅ \\exp(-(φ-μ)^2/2σ^2)``

The weight is the probability that the transition is the one taken, either a
number in [0,1] or a function of the time at which the state is entered.

!!! note
    A sojourn time cannot be negative. A semi-Markov process treats the
    probability of a negative time as a transition without delay, so choose `μ`
    several times larger than `σ`.

# Example
```julia-repl
julia> Normal(10.0u"hr", 2.0u"hr")               # ω = 1.0
julia> Normal(10.0u"hr", 2.0u"hr", 0.8)          # ω = 0.8
```
"""
struct Normal{X<:Number, Y<:Number, W<:Union{Real,Function}} <: AbstractDistribution
    μ::X            # mean
    σ::Y            # standard deviation
    ω::W            # weight

    function Normal(μ::Number=0.0, σ::Number=1.0 * _UF.unit(μ), ω::Union{Real,Function}=1.0)
        s = _UF.uconvert(_UF.unit(μ), σ)
        return new{typeof(μ),typeof(s),typeof(ω)}(
            μ, check_positive("standard deviation σ", s), check_weight(ω))
    end
end

"Shorthand for [`Normal`](@ref)."
const 𝑵 = Normal

# functions ####################################################################
## general
mean(dst::Normal)    = dst.μ
median(dst::Normal)  = dst.μ
std(dst::Normal)     = dst.σ
var(dst::Normal)     = dst.σ^2
params(dst::Normal)  = (dst.μ, dst.σ, dst.ω)
minimum(dst::Normal) = -Inf * _UF.unit(dst.μ)
maximum(dst::Normal) =  Inf * _UF.unit(dst.μ)

## quantile
quantile(dst::Normal, p::Real)  = dst.μ - √2 * _SF.erfcinv(2 * p) * dst.σ
cquantile(dst::Normal, p::Real) = dst.μ + √2 * _SF.erfcinv(2 * p) * dst.σ

## density
density(dst::Normal, φ::Number) =
    exp(-((φ - dst.μ) / dst.σ)^2 / 2) / (dst.σ * √(2π))
lower(dst::Normal, φ::Number) = _SF.erfc(-(φ - dst.μ) / dst.σ / √2) / 2
upper(dst::Normal, φ::Number) = _SF.erfc( (φ - dst.μ) / dst.σ / √2) / 2
