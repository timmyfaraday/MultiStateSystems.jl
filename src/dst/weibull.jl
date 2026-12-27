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
# v0.4.0 - one struct, parameter checks, exact density at zero                 #
################################################################################

# structs ######################################################################
"""
    Weibull(θ::Number=1.0, α::Real=1.0, ω::Union{Real,Function}=1.0)
    𝑾(θ, α, ω)

Weibull distribution with scale `θ`, shape `α` and weight `ω`:

``f(φ) = ω ⋅ α/θ ⋅ (φ/θ)^{α-1} ⋅ \\exp(-(φ/θ)^α)``

A shape above one describes wear-out, a shape below one early failures, and a
shape of one equals an [`Exponential`](@ref) distribution. The weight is the
probability that the transition is the one taken, either a number in [0,1] or a
function of the time at which the state is entered.

# Example
```julia-repl
julia> Weibull(1000.0u"hr", 2.0)                 # ω = 1.0
julia> Weibull(1000.0u"hr", 2.0, 0.8)            # ω = 0.8
```
"""
struct Weibull{X<:Number, Y<:Real, W<:Union{Real,Function}} <: AbstractDistribution
    θ::X            # scale
    α::Y            # shape
    ω::W            # weight

    Weibull(θ::X=1.0, α::Y=1.0, ω::W=1.0) where
        {X<:Number, Y<:Real, W<:Union{Real,Function}} =
        new{X,Y,W}(check_positive("scale θ", θ), check_positive("shape α", α),
                   check_weight(ω))
end

"Shorthand for [`Weibull`](@ref)."
const 𝑾 = Weibull

# functions ####################################################################
## general
scale(dst::Weibull)   = dst.θ
shape(dst::Weibull)   = dst.α
params(dst::Weibull)  = (dst.θ, dst.α, dst.ω)
mean(dst::Weibull)    = dst.θ * _SF.gamma(1 + 1 / dst.α)
std(dst::Weibull)     =
    dst.θ * sqrt(_SF.gamma(1 + 2 / dst.α) - _SF.gamma(1 + 1 / dst.α)^2)
minimum(dst::Weibull) = zero(dst.θ)
maximum(dst::Weibull) = Inf * _UF.unit(dst.θ)

## quantile
quantile(dst::Weibull, p::Real)  = dst.θ * (-log1p(-p))^(1 / dst.α)
cquantile(dst::Weibull, p::Real) = dst.θ * (-log(p))^(1 / dst.α)

## density
function density(dst::Weibull, φ::Number)
    φ < zero(φ) && return 0.0 / dst.θ
    y = φ / dst.θ
    return dst.α / dst.θ * y^(dst.α - 1) * exp(-y^dst.α)
end
lower(dst::Weibull, φ::Number) = φ <= zero(φ) ? 0.0 : -expm1(-(φ / dst.θ)^dst.α)
upper(dst::Weibull, φ::Number) = φ <= zero(φ) ? 1.0 : exp(-(φ / dst.θ)^dst.α)
