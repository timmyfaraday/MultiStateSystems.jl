################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

# A distribution describes the sojourn time φ in a state before a transition,
# and carries a weight ω: the probability that this is the transition taken. The
# weight is either a number or a function of the calendar time t at which the
# state is entered. The weighted functions pdf, cdf and ccdf are derived from the
# functions `density`, `lower` and `upper` of the distribution itself.

# checks #######################################################################
function check_weight(ω::Real)
    0 <= ω <= 1 || throw(ArgumentError("the weight ω needs to be in [0,1], got $ω"))
    return ω
end
check_weight(ω::Function) = ω

function check_positive(name::String, x::Number)
    x > zero(x) || throw(ArgumentError("the $name needs to be positive, got $x"))
    return x
end

# general ######################################################################
weight(dst::AbstractDistribution) = dst.ω
support(dst::AbstractDistribution) = (minimum(dst), maximum(dst))
time_unit(dst::AbstractDistribution) = _UF.unit(maximum(dst))

"""
    MultiStateSystems.pdf(dst, φ::Number, t::Number=zero(φ))

Probability density of the distribution `dst` at sojourn time `φ`, times its
weight at time `t`.
"""
pdf(dst::AbstractDistribution, φ::Number, t::Number=zero(φ)) =
    eval_param(weight(dst), t) * density(dst, _UF.uconvert(time_unit(dst), φ))

"""
    MultiStateSystems.cdf(dst, φ::Number, t::Number=zero(φ))

Probability that the sojourn time does not exceed `φ` for the distribution
`dst`, times its weight at time `t`.
"""
cdf(dst::AbstractDistribution, φ::Number, t::Number=zero(φ)) =
    eval_param(weight(dst), t) * lower(dst, _UF.uconvert(time_unit(dst), φ))

"""
    MultiStateSystems.ccdf(dst, φ::Number, t::Number=zero(φ))

Probability that the sojourn time exceeds `φ` for the distribution `dst`, times
its weight at time `t`.
"""
ccdf(dst::AbstractDistribution, φ::Number, t::Number=zero(φ)) =
    eval_param(weight(dst), t) * upper(dst, _UF.uconvert(time_unit(dst), φ))
