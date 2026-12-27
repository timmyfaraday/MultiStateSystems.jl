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
# v0.4.0 - errors instead of a silent false, add_state! sets the measure       #
################################################################################

# functions ####################################################################
## general
ns(std::AbstractSTD) = Graphs.nv(std.graph)
states(std::AbstractSTD) = Graphs.vertices(std.graph)

props(std::AbstractSTD, s::Int) = std.sprops[s]
has_prop(std::AbstractSTD, s::Int, prop::Symbol) = haskey(props(std, s), prop)
get_prop(std::AbstractSTD, s::Int, prop::Symbol) = props(std, s)[prop]
get_sprop(std::AbstractSTD, prop::Symbol) =
    [get_prop(std, s, prop) for s in states(std)]
set_prop!(std::AbstractSTD, s::Int, prop::Symbol, value) =
    (props(std, s)[prop] = value)
set_prop!(std::AbstractSTD, sts::AbstractVector{Int}, prop::Symbol, value) =
    foreach(s -> set_prop!(std, s, prop, value[s]), sts)

## measure
function set_msr!(std::AbstractSTD, kwargs)
    msr = get_msr(kwargs)
    isnothing(msr) && return nothing
    get(std.props, :msr, msr) == msr || throw(ArgumentError(
        "the state-transition diagram has the measure $(std.props[:msr]), got $msr"))
    std.props[:msr] = msr
    return nothing
end

## state
"""
    add_state!(std::MultiStateSystems.AbstractSTD; kwargs...)

Add a single state to the state-transition diagram `std`, with the named
arguments `kwargs` as its properties.

The properties known to the package are the measure, i.e., `power` or `flow`,
and the initial probability `init` of the state. Any other property is stored as
is, e.g., a `name`.

# Example
```julia-repl
julia> std = STD()
julia> add_state!(std, name  = "normal operation state",
                       power = 100.0u"MW",
                       init  = 1.0)
```
"""
function add_state!(std::AbstractSTD; kwargs...)
    set_msr!(std, kwargs)
    Graphs.add_vertex!(std.graph)
    std.sprops[ns(std)] = PropDict(kwargs...)

    set_info!(std, :solved, false)
    return true
end
"""
    add_states!(std::MultiStateSystems.AbstractSTD; kwargs...)

Add multiple states to the state-transition diagram `std`. Each of the named
arguments `kwargs` is either an array with a specific value for each state, or a
single value which holds for all states. See [`add_state!`](@ref) for the
properties known to the package.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, name  = ["normal operation state", "failed state"],
                        power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
```
"""
function add_states!(std::AbstractSTD; kwargs...)
    for id in item_indices(kwargs) add_state!(std; item(kwargs, id)...) end
    return true
end
