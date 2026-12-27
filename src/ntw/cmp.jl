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
# v0.4.0 - errors instead of a silent false, evaluation dependence             #
################################################################################

# functions ####################################################################
## general
nc(ntw::AbstractNetwork) = length(ntw.cmp)
nc(ntw::AbstractNetwork, c_key::UIE) = length(cmp_ids(ntw, c_key))
cmp(ntw::AbstractNetwork) = ntw.cmp
cmp(ntw::AbstractNetwork, c_key::UIE) = ntw.cmp[first(cmp_ids(ntw, c_key))]
cmp_ids(ntw::AbstractNetwork) = 1:nc(ntw)
cmp_ids(ntw::AbstractNetwork, c_key::UIE) = get(ntw.clib, c_key, Int[])

## component (directional)
function _add_component!(ntw::AbstractNetwork, kwargs, ids)
    haskey(kwargs, :node) ⊻ haskey(kwargs, :edge) || throw(ArgumentError(
        "a component needs either the argument `node` or the argument `edge = (fr,to)`"))

    if haskey(kwargs, :node)
        add_vertex!(ntw, kwargs[:node])
        return add_element!(ntw, ntw.cmp, ntw.clib, kwargs[:node], kwargs, ids)
    end

    fr, to = kwargs[:edge]
    fr == to && throw(ArgumentError("the edge ($fr,$to) connects a node to itself"))
    add_vertex!(ntw, min(fr, to))
    add_vertex!(ntw, max(fr, to))
    _MG.add_edge!(ntw.graph, fr, to)
    edge = _MG.MultipleEdge(fr, to, _MG.mul(ntw.graph, fr, to))
    return add_element!(ntw, ntw.cmp, ntw.clib, edge, merge(kwargs, Dict(:edge => edge)), ids)
end
"""
    add_component!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add a single component to the network `ntw`, with the named arguments `kwargs` as
its properties. A component is located either at a `node` or on an `edge`, i.e., a
tuple (fr,to), and only transfers from the first to the second node of its edge.
Several components at the same node are in series, several components on the same
edge are in parallel.

The behavior of a component is given by one of the following arguments. A
component without any of these is perfect, i.e., it has an unlimited capacity:
- `std`: a solved state-transition diagram,
- `ugf`: a universal generating function,
- `ntw`: a tuple with another network and the index of its user.

If `eval_dep = true`, the components added in one go are in the same state at all
times, see [`add_components!`](@ref). Any other argument is stored as is, e.g., a
`name`.

# Example
```julia-repl
julia> ntw = Network()
julia> add_component!(ntw, edge = (1,2),
                           name = "cable 1",
                           std  = solvedSTD(power = [0.0u"MW", 1500.0u"MW"],
                                            prob  = [0.2, 0.8]))
```
"""
add_component!(ntw::AbstractNetwork; kwargs...) =
    _add_component!(ntw, PropDict(kwargs...), nothing)
"""
    add_components!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add multiple components to the network `ntw`. Each of the named arguments `kwargs`
is either an array with a specific value for each component, or a single value
which holds for all components. See [`add_component!`](@ref) for the properties
known to the package.

The components are independent of each other, also if they share the same `std`.
If `eval_dep = true`, the components are evaluation dependent instead: they are in
their first state at the same time, in their second state at the same time, etc.

# Example
```julia-repl
julia> ntw = Network()
julia> add_components!(ntw, edge = [(1,2), (1,2), (2,3)],
                            name = ["cable 1", "cable 2", "cable 3"],
                            std  = solvedSTD(power = [0.0u"MW", 1500.0u"MW"],
                                             prob  = [0.2, 0.8]))
```
"""
function add_components!(ntw::AbstractNetwork; kwargs...)
    idx = item_indices(kwargs)
    ids = group_ids(ntw.cmp, kwargs, length(idx))
    for id in idx _add_component!(ntw, item(kwargs, id), ids) end
    return true
end
## component (bidirectional)
"""
    add_bidirectional_component!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add a single component to the network `ntw` which transfers in both directions of
its `edge`. This adds two components in opposite directions, which are in the same
state at all times. See [`add_component!`](@ref) for the other arguments.

# Example
```julia-repl
julia> ntw = Network()
julia> add_bidirectional_component!(ntw, edge = (1,2),
                                         name = "cable 1",
                                         std  = solvedSTD(power = [0.0u"MW", 1500.0u"MW"],
                                                          prob  = [0.2, 0.8]))
```
"""
add_bidirectional_component!(ntw::AbstractNetwork; kwargs...) =
    _add_bidirectional_component!(ntw, PropDict(kwargs...), nc(ntw) .+ [1, 2])
function _add_bidirectional_component!(ntw::AbstractNetwork, kwargs, ids)
    haskey(kwargs, :edge) || throw(ArgumentError(
        "a bidirectional component needs the argument `edge = (fr,to)`"))
    for edge in (kwargs[:edge], reverse(kwargs[:edge]))
        _add_component!(ntw, merge(kwargs, Dict(:edge => edge, :eval_dep => true)), ids)
    end
    return true
end
"""
    add_bidirectional_components!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add multiple components to the network `ntw` which transfer in both directions of
their `edge`. Each of the named arguments `kwargs` is either an array with a
specific value for each component, or a single value which holds for all
components. See [`add_bidirectional_component!`](@ref) and
[`add_components!`](@ref).

# Example
```julia-repl
julia> ntw = Network()
julia> add_bidirectional_components!(ntw, edge = [(1,2), (2,3)],
                                          name = ["cable 1", "cable 2"],
                                          std  = solvedSTD(power = [0.0u"MW", 1500.0u"MW"],
                                                           prob  = [0.2, 0.8]))
```
"""
function add_bidirectional_components!(ntw::AbstractNetwork; kwargs...)
    idx = item_indices(kwargs)
    ids = group_ids(ntw.cmp, kwargs, 2 * length(idx))
    for id in idx
        _add_bidirectional_component!(ntw, item(kwargs, id),
                                      isnothing(ids) ? nc(ntw) .+ [1, 2] : ids)
    end
    return true
end
