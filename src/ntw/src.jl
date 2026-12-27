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
# v0.4.0 - errors instead of a silent false, dependence                        #
################################################################################

# functions ####################################################################
## general
ns(ntw::AbstractNetwork) = length(ntw.src)
ns(ntw::AbstractNetwork, s_node::Int) = length(src_ids(ntw, s_node))
src(ntw::AbstractNetwork) = ntw.src
src(ntw::AbstractNetwork, s_node::Int) = ntw.src[src_ids(ntw, s_node)]
src_ids(ntw::AbstractNetwork) = 1:ns(ntw)
src_ids(ntw::AbstractNetwork, s_node::Int) = get(ntw.slib, s_node, Int[])

is_dependent(src::PropDict) = get(src, :dep, false) == true

## source
function _add_source!(ntw::AbstractNetwork, kwargs, ids)
    haskey(kwargs, :node) ||
        throw(ArgumentError("a source needs the argument `node`"))
    is_dependent(kwargs) && !(haskey(kwargs, :std) || haskey(kwargs, :ugf)) &&
        throw(ArgumentError("a dependent source needs the argument `std` or `ugf`"))
    add_vertex!(ntw, kwargs[:node])
    return add_element!(ntw, ntw.src, ntw.slib, kwargs[:node], kwargs, ids)
end
"""
    add_source!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add a single source to the network `ntw`, with the named arguments `kwargs` as its
properties. The argument `node` is obligatory.

The behavior of a source is given by one of the following arguments. A source
without any of these is perfect, i.e., it has an unlimited output:
- `std`: a solved state-transition diagram,
- `ugf`: a universal generating function,
- `ntw`: a tuple with another network and the index of its user.

Sources with `dep = true` are in the same state at all times, both within a
network and across all networks it depends on, e.g., wind turbines which see the
same wind. Any other argument is stored as is, e.g., a `name`.

# Example
```julia-repl
julia> ntw = Network()
julia> add_source!(ntw, node = 1,
                        name = "generator 1",
                        std  = solvedSTD(prob  = [0.1, 0.2, 0.7],
                                         power = [0.0u"MW", 0.5u"MW", 2.0u"MW"]))
```
"""
add_source!(ntw::AbstractNetwork; kwargs...) =
    _add_source!(ntw, PropDict(kwargs...), nothing)
"""
    add_sources!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add multiple sources to the network `ntw`. Each of the named arguments `kwargs` is
either an array with a specific value for each source, or a single value which
holds for all sources. See [`add_source!`](@ref) for the properties known to the
package.

The sources are independent of each other, also if they share the same `std`,
unless `dep = true` or `eval_dep = true`. The latter only holds for the sources
added in one go.

# Example
```julia-repl
julia> ntw = Network()
julia> add_sources!(ntw, node = 1:5,
                         std  = solvedSTD(prob  = [0.1, 0.2, 0.7],
                                          power = [0.0u"MW", 0.5u"MW", 2.0u"MW"]),
                         dep  = true)
```
"""
function add_sources!(ntw::AbstractNetwork; kwargs...)
    idx = item_indices(kwargs)
    ids = group_ids(ntw.src, kwargs, length(idx))
    for id in idx _add_source!(ntw, item(kwargs, id), ids) end
    return true
end
