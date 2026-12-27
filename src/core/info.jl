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
# v0.4.0 - one info struct per kind of object                                  #
################################################################################

# structs ######################################################################
"""
    ElementInfo

Bookkeeping of a component, source or user of a network.

- `eval_dep`: the element belongs to an evaluation-dependent group;
- `derived`: the `:ugf` of the element was derived by the package from its `:std`
  or `:ntw`, and hence has to be renewed each time the network is solved.
"""
Base.@kwdef mutable struct ElementInfo <: AbstractInfo
    eval_dep::Bool  = false
    derived::Bool   = false
end
"""
    NetworkInfo

Bookkeeping of a network.
"""
Base.@kwdef mutable struct NetworkInfo <: AbstractInfo
    solved::Bool    = false
end
"""
    STDInfo

Bookkeeping of a state-transition diagram.
"""
Base.@kwdef mutable struct STDInfo <: AbstractInfo
    solved::Bool    = false
end

# functions ####################################################################
get_info(ntw::AbstractNetwork, info::Symbol) = getproperty(ntw.props[:info], info)
get_info(std::AbstractSTD, info::Symbol) = getproperty(std.props[:info], info)
get_info(elm::PropDict, info::Symbol) = getproperty(elm[:info], info)

set_info!(ntw::AbstractNetwork, info::Symbol, value::Bool) =
    setproperty!(ntw.props[:info], info, value)
set_info!(std::AbstractSTD, info::Symbol, value::Bool) =
    setproperty!(std.props[:info], info, value)
set_info!(elm::PropDict, info::Symbol, value::Bool) =
    setproperty!(elm[:info], info, value)
