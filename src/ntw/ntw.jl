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
# v0.4.0 - checked elements, order of nested networks                          #
################################################################################

# structs ######################################################################
"""
    Network()

An empty network, i.e., a directed multigraph with components, sources and users.

Components are placed at a node or on an edge with [`add_components!`](@ref) and
[`add_bidirectional_components!`](@ref), sources and users at a node with
[`add_sources!`](@ref) and [`add_users!`](@ref). The generating function of each
user follows from [`solve!`](@ref).

# Fields
- `graph`: the directed multigraph,
- `props`: the properties of the network,
- `cmp`, `src`, `usr`: the properties of each component, source and user,
- `clib`, `slib`, `ulib`: the indices of the components, sources and users at a
  given node or edge.

# Example
```julia-repl
julia> ntw = Network()
```
"""
struct Network{I<:Int} <: AbstractNetwork{I}
    graph::_MG.DiMultigraph{I}

    props::PropDict

    cmp::Vector{PropDict}
    src::Vector{PropDict}
    usr::Vector{PropDict}

    clib::LibDict
    slib::LibDict
    ulib::LibDict
end

# constructors #################################################################
Network() = Network(_MG.DiMultigraph(0), PropDict(:info => NetworkInfo()),
                    PropDict[], PropDict[], PropDict[],
                    LibDict(), LibDict(), LibDict())

# functions ####################################################################
## graph
nv(ntw::AbstractNetwork) = _MG.nv(ntw.graph)
ne(ntw::AbstractNetwork) = _MG.ne(ntw.graph, count_mul = true)
function add_vertex!(ntw::AbstractNetwork, node::Int)
    node > 0 || throw(ArgumentError("a node needs to be a positive number, got $node"))
    node > nv(ntw) && _MG.add_vertices!(ntw.graph, node - nv(ntw))
    return nothing
end

## elements
elements(ntw::AbstractNetwork) = Iterators.flatten((ntw.cmp, ntw.src))

"""
    add_element!(ntw, list, lib, key, kwargs, ids)

Add a component, source or user with the properties `kwargs` to the `list` of the
network, and its index to `lib[key]`. If the element is evaluation dependent,
`ids` are the indices of all elements in its group.
"""
function add_element!(ntw::AbstractNetwork, list::Vector{PropDict}, lib::LibDict,
                      key::UIE, kwargs, ids)
    elm = PropDict(pairs(kwargs)...)

    given = [prop for prop in (:std, :ugf, :ntw) if haskey(elm, prop)]
    length(given) <= 1 || throw(ArgumentError(
        "the behavior of an element is given by either `std`, `ugf` or `ntw`, " *
        "got $(join(given, " and "))"))
    if haskey(elm, :ntw)
        elm[:ntw] isa Tuple{AbstractNetwork,Int} || throw(ArgumentError(
            "the argument `ntw` needs to be a tuple (network, index of its user)"))
        1 <= elm[:ntw][2] <= nu(elm[:ntw][1]) || throw(ArgumentError(
            "the network has $(nu(elm[:ntw][1])) users, got user $(elm[:ntw][2])"))
    end

    eval_dep = get(elm, :eval_dep, false)
    elm[:info] = ElementInfo(eval_dep = eval_dep)
    if eval_dep elm[:eval_dep_ids] = isnothing(ids) ? [length(list) + 1] : ids end

    push!(list, elm)
    push!(get!(lib, key, Int[]), length(list))
    set_info!(ntw, :solved, false)

    return true
end

"""
    group_ids(list, kwargs, N::Int)

The indices of the next `N` elements of the `list` if these are evaluation
dependent, `nothing` otherwise.
"""
group_ids(list::Vector{PropDict}, kwargs, N::Int) =
    get(kwargs, :eval_dep, false) == true ? collect(length(list) .+ (1:N)) : nothing

## sub-networks
"""
    subnetworks(ntw::MultiStateSystems.AbstractNetwork)

All networks on which `ntw` depends and `ntw` itself, in the order in which these
have to be solved.
"""
function subnetworks(ntw::AbstractNetwork)
    list, open = AbstractNetwork[], AbstractNetwork[]
    function visit(nn)
        any(x -> x === nn, list) && return
        any(x -> x === nn, open) &&
            throw(ArgumentError("a network cannot be an element of itself"))
        push!(open, nn)
        for elm in elements(nn) if haskey(elm, :ntw) visit(elm[:ntw][1]) end end
        pop!(open)
        push!(list, nn)
    end
    visit(ntw)
    return list
end

## show
function Base.show(io::IO, ntw::Network)
    status = get_info(ntw, :solved) ? "solved" : "unsolved"
    print(io, "Network($(nv(ntw)) nodes, $(nc(ntw)) components, $(ns(ntw)) sources, ",
              "$(nu(ntw)) users, $status)")
end
Base.show(io::IO, ::MIME"text/plain", ntw::Network) = show(io, ntw)
