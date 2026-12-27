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
# v0.4.0 - one struct, parameter checks                                        #
################################################################################

# structs ######################################################################
"""
    Exponential(θ::Number=1.0, ω::Union{Real,Function}=1.0)
    𝑬(θ, ω)

Exponential distribution with scale `θ`, i.e., its mean, and weight `ω`:

``f(φ) = ω/θ ⋅ \\exp(-φ/θ)``

The weight is the probability that the transition is the one taken, either a
number in [0,1] or a function of the time at which the state is entered.

# Example
```julia-repl
julia> Exponential(100.0u"hr")                              # ω = 1.0
julia> Exponential(100.0u"hr", 0.8)                         # ω = 0.8
julia> Exponential(100.0u"hr", t -> 0.8 - 1e-5u"1/hr" * t)  # ω(t)
```
"""
struct Exponential{X<:Number, W<:Union{Real,Function}} <: AbstractDistribution
    θ::X            # scale
    ω::W            # weight

    Exponential(θ::X=1.0, ω::W=1.0) where {X<:Number, W<:Union{Real,Function}} =
        new{X,W}(check_positive("scale θ", θ), check_weight(ω))
end

"Shorthand for [`Exponential`](@ref)."
const 𝑬 = Exponential

# functions ####################################################################
## general
scale(dst::Exponential)   = dst.θ
rate(dst::Exponential)    = 1 / dst.θ
params(dst::Exponential)  = (dst.θ, dst.ω)
mean(dst::Exponential)    = dst.θ
std(dst::Exponential)     = dst.θ
minimum(dst::Exponential) = zero(dst.θ)
maximum(dst::Exponential) = Inf * _UF.unit(dst.θ)

## quantile
quantile(dst::Exponential, p::Real)  = -dst.θ * log1p(-p)
cquantile(dst::Exponential, p::Real) = -dst.θ * log(p)

## density
density(dst::Exponential, φ::Number) =
    φ < zero(φ) ? 0.0 / dst.θ : exp(-φ / dst.θ) / dst.θ
lower(dst::Exponential, φ::Number) = φ <= zero(φ) ? 0.0 : -expm1(-φ / dst.θ)
upper(dst::Exponential, φ::Number) = φ <= zero(φ) ? 1.0 : exp(-φ / dst.θ)
