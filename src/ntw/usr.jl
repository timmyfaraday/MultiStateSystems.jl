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
# v0.4.0 - errors instead of a silent false, indices in own file               #
################################################################################

# functions ####################################################################
## general
nu(ntw::AbstractNetwork) = length(ntw.usr)
nu(ntw::AbstractNetwork, u_node::Int) = length(usr_ids(ntw, u_node))
usr(ntw::AbstractNetwork) = ntw.usr
usr(ntw::AbstractNetwork, u_node::Int) = ntw.usr[usr_ids(ntw, u_node)]
usr_ids(ntw::AbstractNetwork) = 1:nu(ntw)
usr_ids(ntw::AbstractNetwork, u_node::Int) = get(ntw.ulib, u_node, Int[])

## user
function _add_user!(ntw::AbstractNetwork, kwargs, ids)
    haskey(kwargs, :node) || throw(ArgumentError("a user needs the argument `node`"))
    unknown = setdiff(get(kwargs, :ind, Symbol[]), indices)
    isempty(unknown) || throw(ArgumentError(
        "unknown index $(join(unknown, ", ")), choose from $(join(indices, ", "))"))
    add_vertex!(ntw, kwargs[:node])
    return add_element!(ntw, ntw.usr, ntw.ulib, kwargs[:node], kwargs, ids)
end
"""
    add_user!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add a single user to the network `ntw`, with the named arguments `kwargs` as its
properties. The argument `node` is obligatory. The argument `ind` lists the
indices to determine when solving the network, i.e., `:EENS` and `:GRA`, see
[`EENS`](@ref) and [`GRA`](@ref). Any other argument is stored as is.

# Example
```julia-repl
julia> ntw = Network()
julia> add_user!(ntw, node = 1,
                      ind  = [:EENS, :GRA])
```
"""
add_user!(ntw::AbstractNetwork; kwargs...) =
    _add_user!(ntw, PropDict(kwargs...), nothing)
"""
    add_users!(ntw::MultiStateSystems.AbstractNetwork; kwargs...)

Add multiple users to the network `ntw`. Each of the named arguments `kwargs` is
either an array with a specific value for each user, or a single value which holds
for all users. See [`add_user!`](@ref) for the properties known to the package.

If `eval_dep = true`, the users are evaluated jointly: state `n` of the generating
function of one user occurs together with state `n` of all others. This is needed
to use these users as elements of another network, as they depend on the same
components.

# Example
```julia-repl
julia> ntw = Network()
julia> add_users!(ntw, node = [1, 5, 8],
                       ind  = [:EENS])
```
"""
function add_users!(ntw::AbstractNetwork; kwargs...)
    idx = item_indices(kwargs)
    ids = group_ids(ntw.usr, kwargs, length(idx))
    for id in idx _add_user!(ntw, item(kwargs, id), ids) end
    return true
end
