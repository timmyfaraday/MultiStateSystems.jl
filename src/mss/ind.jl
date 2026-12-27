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

# constants ####################################################################
const indices = (:EENS, :GRA)

# functions ####################################################################
"""
    EENS(ugf::MultiStateSystems.AbstractUGF; demand=maximum(ugf.val))
    EENS(usr; demand)

Expected energy not served in a year of 8760 hours, for a constant `demand` of the
user, by default the largest possible output towards that user.

For a `:flow`, this is the expected volume not served. If the probabilities are
time series, the result is a vector with the annual value at each point in time.

# Example
```julia-repl
julia> ugf = UGF(:power, [0.0u"MW", 2.0u"MW"], [0.1, 0.9]);
julia> EENS(ugf)
1752.0 MWh
```
"""
function EENS(ugf::AbstractUGF; demand::Number=maximum(ugf.val))
    isfinite(demand) || throw(ArgumentError(
        "the expected energy not served needs a finite demand, got $demand"))
    u = ugf.msr == :power ? u"MWh" : _UF.unit(demand * u"hr")
    return sum(_UF.uconvert(u, max(demand - val, zero(demand)) * 8760u"hr") .* prb
                    for (val, prb) in zip(ugf.val, ugf.prb))
end
EENS(usr::PropDict; kwargs...) = EENS(usr[:ugf]; kwargs...)

"""
    GRO(ugf::MultiStateSystems.AbstractUGF, GR::Real)
    GRO(usr, GR::Real)

Generation ratio output: the ratio `GR` of the largest possible output towards a
user.
"""
GRO(ugf::AbstractUGF, GR::Real) = GR * maximum(ugf.val)
GRO(usr::PropDict, GR::Real) = GRO(usr[:ugf], GR)

"""
    GRA(ugf::MultiStateSystems.AbstractUGF, GR::Real)
    GRA(ugf::MultiStateSystems.AbstractUGF)
    GRA(usr, GR::Real)
    GRA(usr)

Generation ratio availability: the probability that the output towards a user is at
least the ratio `GR` of its largest possible output. Without `GR`, the result is a
vector for ratios from 0.0 to 1.0 with step 0.01.

# Example
```julia-repl
julia> ugf = UGF(:power, [0.0u"MW", 1.0u"MW", 2.0u"MW"], [0.1, 0.2, 0.7]);
julia> GRA(ugf, 0.5)
0.9
```
"""
function GRA(ugf::AbstractUGF, GR::Real)
    0 <= GR <= 1 || throw(ArgumentError("the ratio GR needs to be in [0,1], got $GR"))
    iszero(GR) && return reduce((a, b) -> a .+ b, ugf.prb)
    # rounding should not exclude a state with exactly this output
    out = GRO(ugf, GR)
    return reduce((a, b) -> a .+ b,
        prb for (val, prb) in zip(ugf.val, ugf.prb) if val >= out || val ≈ out)
end
GRA(ugf::AbstractUGF) = [GRA(ugf, GR) for GR in 0.0:0.01:1.0]
GRA(usr::PropDict, GR::Real) = GRA(usr[:ugf], GR)
GRA(usr::PropDict) = GRA(usr[:ugf])

"""
    set_indices!(usr, dependent::Bool)

Set the indices requested for the user `usr`. If there are `dependent` sources, the
generation ratio availability follows from the state-transition diagram `:std`,
which describes the network itself.
"""
function set_indices!(usr::PropDict, dependent::Bool)
    for ind in get(usr, :ind, ())
        if ind == :EENS usr[:EENS] = EENS(usr) end
        if ind == :GRA
            usr[:GRA] = dependent ? GRA(UGF(get_msr(usr[:std]), usr[:std])) : GRA(usr)
    end end
end
