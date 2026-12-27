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
# v0.4.0 - clear errors for a missing or ambiguous measure                     #
################################################################################

# constants ####################################################################
const MsrSet   = (:flow, :power)
const UnitDict = Dict{Symbol,_UF.FreeUnits}(:flow   => u"m^3/hr",
                                            :power  => u"MW")

# functions ####################################################################
## general
get_unit(msr::Symbol) = UnitDict[msr]
get_max(msr::Symbol)  = Inf * get_unit(msr)

## measure of a set of named arguments
"""
    get_msr(kwargs)

The measure, i.e., `:power` or `:flow`, among the named arguments `kwargs`, or
`nothing` if there is none.
"""
function get_msr(kwargs)
    msr = [key for key in keys(kwargs) if key in MsrSet]
    length(msr) <= 1 ||
        throw(ArgumentError("only one measure is supported, got $(join(msr, " and "))"))
    return isempty(msr) ? nothing : only(msr)
end

## measure of an object
get_msr(ugf::AbstractUGF) = ugf.msr
get_msr(std::AbstractSTD) = get(std.props, :msr, nothing)
function get_msr(elm::PropDict)
    haskey(elm, :ugf) && !get_info(elm, :derived) && return get_msr(elm[:ugf])
    haskey(elm, :std) && return get_msr(elm[:std])
    haskey(elm, :ntw) && return get_msr(elm[:ntw][1])
    return nothing
end
"""
    get_msr(ntw::MultiStateSystems.AbstractNetwork)

The measure of the network `ntw`, derived from its components and sources. All
of these need to share the same measure.
"""
function get_msr(ntw::AbstractNetwork)
    msr = unique(m for m in map(get_msr, elements(ntw)) if !isnothing(m))
    isempty(msr) && throw(ArgumentError(
        "the measure of the network is unknown: none of its components or " *
        "sources has a state-transition diagram, generating function or network " *
        "with a `power` or `flow`"))
    length(msr) == 1 || throw(ArgumentError(
        "all elements of a network need the same measure, got $(join(msr, " and "))"))
    return only(msr)
end
