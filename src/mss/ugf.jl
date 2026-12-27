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
# v0.4.0 - checked input, tolerant state merging                               #
################################################################################

# structs ######################################################################
"""
    UGF(msr::Symbol, val::AbstractVector, prb::AbstractVector; rdc::Bool=true)
    UGF(msr::Symbol, std::MultiStateSystems.AbstractSTD; rdc::Bool=true)

A universal generating function for the measure `msr`, i.e., `:power` or `:flow`,
with the values `val` and associated probabilities `prb`, or those of the solved
state-transition diagram `std`.

The states are sorted and those with the same value are merged, unless
`rdc = false`. The probability of a state is either a number or a time series.

# Fields
- `msr`: the measure,
- `val`: the value of each state,
- `prb`: the probability of each state.

# Example
```julia-repl
julia> ugf = UGF(:power, [0.0u"MW", 0.0u"MW", 2.0u"MW"], [0.1, 0.2, 0.7]);
julia> ugf.val
2-element Vector{Quantity{Float64, 𝐋^2 𝐌 𝐓^-3, Unitful.FreeUnits{(MW,), 𝐋^2 𝐌 𝐓^-3, nothing}}}:
 0.0 MW
 2.0 MW
```
"""
struct UGF{V<:AbstractVector,P<:AbstractVector} <: AbstractUGF
    msr::Symbol
    val::V
    prb::P

    function UGF(msr::Symbol, val::AbstractVector, prb::AbstractVector; rdc::Bool=true)
        msr in MsrSet || throw(ArgumentError(
            "the measure needs to be one of $(join(MsrSet, ", ")), got $msr"))
        length(val) == length(prb) || throw(DimensionMismatch(
            "got $(length(val)) values and $(length(prb)) probabilities"))
        if rdc val, prb = merge_states(val, prb) end
        return new{typeof(val),typeof(prb)}(msr, val, prb)
    end
end

# constructors #################################################################
function UGF(msr::Symbol, std::AbstractSTD; rdc::Bool=true)
    get_info(std, :solved) || throw(ArgumentError(
        "the state-transition diagram needs to be solved first"))
    get_msr(std) == msr || throw(ArgumentError(
        "the state-transition diagram has no measure $msr"))
    return UGF(msr, identity.(get_sprop(std, msr)), get_sprop(std, :prob); rdc=rdc)
end
"""
    UGF(msr::Symbol)

The universal generating function of a perfect element, i.e., with an unlimited
output.
"""
UGF(msr::Symbol) = UGF(msr, [get_max(msr)], [1.0])

# functions ####################################################################
Base.length(ugf::AbstractUGF) = length(ugf.val)
Base.show(io::IO, ugf::UGF) = print(io, "UGF($(ugf.msr), $(length(ugf)) states)")
function Base.show(io::IO, ::MIME"text/plain", ugf::UGF)
    print(io, "UGF($(ugf.msr)) with $(length(ugf)) states:")
    for (n, (val, prb)) in enumerate(zip(ugf.val, ugf.prb))
        n > 20 && (print(io, "\n  …"); break)
        print(io, "\n  ", val, " => ",
              length(prb) == 1 ? only(prb) : "$(prb[1]) … $(prb[end])")
    end
end
