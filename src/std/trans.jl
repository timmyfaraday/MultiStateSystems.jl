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
# v0.4.0 - errors instead of a silent false, matrix input without zero rates   #
################################################################################

# functions ####################################################################
## general
nt(std::AbstractSTD) = Graphs.ne(std.graph)
transitions(std::AbstractSTD) = Graphs.edges(std.graph)
transitions(std::AbstractSTD, s::Int) =
    [Graphs.Edge(s, to) for to in Graphs.outneighbors(std.graph, s)]

props(std::AbstractSTD, tr::Graphs.Edge) = std.tprops[tr]
has_prop(std::AbstractSTD, tr::Graphs.Edge, prop::Symbol) =
    haskey(props(std, tr), prop)
get_prop(std::AbstractSTD, tr::Graphs.Edge, prop::Symbol) = props(std, tr)[prop]
get_tprop(std::AbstractSTD, prop::Symbol) =
    Dict(tr => get_prop(std, tr, prop) for tr in transitions(std))
set_prop!(std::AbstractSTD, tr::Graphs.Edge, prop::Symbol, value) =
    (props(std, tr)[prop] = value)

## transition
"""
    add_transition!(std::MultiStateSystems.AbstractSTD; kwargs...)

Add a single transition to the state-transition diagram `std`, with the named
arguments `kwargs` as its properties. The argument `states` is obligatory: the
tuple (fr,to) of the from- and to-state. At most one transition is possible from
one state to another.

The other properties known to the package are the transition rate `rate`, i.e., a
number or a function of time, and the distribution `distr` of the sojourn time,
see [`Exponential`](@ref), [`Weibull`](@ref), [`Normal`](@ref) and
[`LogNormal`](@ref). Any other property is stored as is.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transition!(std, states = (1,2),
                            rate   = 0.001u"1/hr")
```
"""
function add_transition!(std::AbstractSTD; kwargs...)
    haskey(kwargs, :states) ||
        throw(ArgumentError("a transition needs the argument `states = (fr,to)`"))
    fr, to = kwargs[:states]
    for s in (fr, to)
        s in states(std) || throw(ArgumentError(
            "transition ($fr,$to) refers to state $s, but there are $(ns(std)) states"))
    end
    tr = Graphs.Edge(fr, to)
    Graphs.add_edge!(std.graph, tr) ||
        throw(ArgumentError("the transition ($fr,$to) already exists"))
    std.tprops[tr] = PropDict(kwargs...)

    set_info!(std, :solved, false)
    return true
end
"""
    add_transitions!(std::MultiStateSystems.AbstractSTD; kwargs...)

Add multiple transitions to the state-transition diagram `std`. Each of the named
arguments `kwargs` is either an array with a specific value for each transition,
or a single value which holds for all transitions. See [`add_transition!`](@ref)
for the properties known to the package.

If `states` is not given, the other arguments need to be matrices, where the
entry (fr,to) holds for the transition between these states. Entries off the
diagonal with a zero rate, and all entries on the diagonal, are not transitions.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transitions!(std, states = [(1,2), (2,1)],
                             rate   = [0.001u"1/hr", 0.01u"1/hr"])
```
or, equivalently,
```julia-repl
julia> add_transitions!(std, rate = [0.000u"1/hr" 0.001u"1/hr"
                                     0.010u"1/hr" 0.000u"1/hr"])
```
"""
function add_transitions!(std::AbstractSTD; kwargs...)
    if haskey(kwargs, :states)
        for id in item_indices(kwargs) add_transition!(std; item(kwargs, id)...) end
        return true
    end

    ids = item_indices(kwargs)
    ndims(ids) == 2 || throw(ArgumentError(
        "transitions need the argument `states`, or matrices as other arguments"))
    for id in ids
        prop = item(kwargs, id)
        id[1] == id[2] && continue
        get(prop, :rate, nothing) isa Number && iszero(prop[:rate]) && continue
        add_transition!(std; states = Tuple(id), prop...)
    end
    return true
end
