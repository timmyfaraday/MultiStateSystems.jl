################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init, replaces the path-based reduction of v0.3                     #
# v0.4.1 - no arcs which lead back to a vertex on every path                   #
################################################################################

# The structure function gives the output towards a user for given states of the
# components and sources: the maximum flow from all sources to that user. It is an
# expression of sums, minima and minimum cuts over the element capacities, found
# by reducing the network graph.

# structs ######################################################################
"The capacity of an element, with `type` either `:cmp` or `:src`."
struct Capacity <: AbstractStructureFunction
    type::Symbol
    id::Int
end
"The sum of the arguments, i.e., a parallel connection. Without arguments, it is zero."
struct Sum <: AbstractStructureFunction
    args::Vector{AbstractStructureFunction}
end
"The minimum of the arguments, i.e., a series connection."
struct Min <: AbstractStructureFunction
    args::Vector{AbstractStructureFunction}
end
"The minimum over all `cuts`, i.e., over the sum of the arguments in each cut."
struct MinCut <: AbstractStructureFunction
    args::Vector{AbstractStructureFunction}
    cuts::Vector{Vector{Int}}
end

function parallel(args)
    flat = AbstractStructureFunction[]
    for arg in args arg isa Sum ? append!(flat, arg.args) : push!(flat, arg) end
    return length(flat) == 1 ? only(flat) : Sum(flat)
end
function series(args)
    flat = AbstractStructureFunction[]
    for arg in args arg isa Min ? append!(flat, arg.args) : push!(flat, arg) end
    return length(flat) == 1 ? only(flat) : Min(flat)
end

# show #########################################################################
Base.show(io::IO, f::Capacity) = print(io, f.type == :cmp ? "c" : "s", f.id)
Base.show(io::IO, f::Sum) =
    isempty(f.args) ? print(io, "0") : print(io, "(", join(f.args, " + "), ")")
Base.show(io::IO, f::Min) = print(io, "min(", join(f.args, ", "), ")")
Base.show(io::IO, f::MinCut) =
    print(io, "min(", join((join(f.args[cut], " + ") for cut in f.cuts), ", "), ")")

# graph ########################################################################
const Arc = Tuple{Int,Int,AbstractStructureFunction}

"""
    flow_graph(ntw::MultiStateSystems.AbstractNetwork, u_node::Int)

The arcs (fr,to,capacity) of the graph in which the maximum flow from vertex `s` to
vertex `t` is the output towards a user at node `u_node`.

Each node with components is split into two vertices with these components in
between, and all sources are fed from the vertex `s`.
"""
function flow_graph(ntw::AbstractNetwork, u_node::Int)
    nodal = Dict{Int,Vector{AbstractStructureFunction}}()
    for (id, cmp) in enumerate(ntw.cmp) if haskey(cmp, :node)
        push!(get!(nodal, cmp[:node], []), Capacity(:cmp, id))
    end end
    fr_vertex(node) = 2 * node - 1
    to_vertex(node) = haskey(nodal, node) ? 2 * node : 2 * node - 1

    s, t = 0, to_vertex(u_node)
    arcs = Arc[]
    for (node, caps) in nodal
        push!(arcs, (fr_vertex(node), to_vertex(node), series(caps)))
    end
    for (id, cmp) in enumerate(ntw.cmp) if haskey(cmp, :edge)
        fr, to = Graphs.src(cmp[:edge]), Graphs.dst(cmp[:edge])
        push!(arcs, (to_vertex(fr), fr_vertex(to), Capacity(:cmp, id)))
    end end
    for (id, src) in enumerate(ntw.src)
        push!(arcs, (s, fr_vertex(src[:node]), Capacity(:src, id)))
    end

    return arcs, s, t
end

"The vertices which can be reached from `v`, where `arcs` is a list of (fr,to)."
function reach(arcs, v::Int)
    next = Dict{Int,Vector{Int}}()
    for (fr, to) in arcs push!(get!(next, fr, Int[]), to) end
    found, stack = Set(v), [v]
    while !isempty(stack)
        for to in get(next, pop!(stack), Int[]) if !(to in found)
            push!(found, to)
            push!(stack, to)
    end end end
    return found
end

"""
    prune(arcs::Vector{Arc}, s::Int, t::Int)

Remove all arcs which cannot contribute to a flow from `s` to `t`.

A flow consists of paths which visit each vertex once. Hence, an arc does not
contribute either if its first vertex can only be reached through its second one, or
if its second vertex can only reach `t` through its first one, e.g., the way back
from a feeder to the busbar it is fed from.
"""
function prune(arcs::Vector{Arc}, s::Int, t::Int)
    while true
        N    = length(arcs)
        arcs = Arc[arc for arc in arcs if arc[2] != s && arc[1] != t && arc[1] != arc[2]]
        fr_s = reach([(fr, to) for (fr, to, _) in arcs], s)
        to_t = reach([(to, fr) for (fr, to, _) in arcs], t)
        arcs = Arc[arc for arc in arcs if arc[1] in fr_s && arc[2] in to_t]

        # the vertices which can be reached from `s`, or can reach `t`, without `v`
        without = Dict(v => (reach([(fr, to) for (fr, to, _) in arcs if fr != v && to != v], s),
                             reach([(to, fr) for (fr, to, _) in arcs if fr != v && to != v], t))
                            for v in union(first.(arcs), getindex.(arcs, 2)))
        arcs = Arc[arc for arc in arcs if arc[1] in without[arc[2]][1] &&
                                          arc[2] in without[arc[1]][2]]
        length(arcs) == N && return arcs
    end
end

"Replace all arcs between the same vertices by a single one."
function reduce_parallel(arcs::Vector{Arc})
    ends = unique((fr, to) for (fr, to, _) in arcs)
    return Arc[(fr, to, parallel([arc[3] for arc in arcs if arc[1:2] == (fr, to)]))
                    for (fr, to) in ends]
end

"""
    reduce_series(arcs::Vector{Arc}, s::Int, t::Int)

Eliminate a single vertex with at most two neighbors, or return `nothing` if there
is none.
"""
function reduce_series(arcs::Vector{Arc}, s::Int, t::Int)
    neighbors = Dict{Int,Set{Int}}()
    for (fr, to, _) in arcs
        push!(get!(neighbors, fr, Set{Int}()), to)
        push!(get!(neighbors, to, Set{Int}()), fr)
    end
    for v in sort!(collect(keys(neighbors)))
        (v == s || v == t || length(neighbors[v]) > 2) && continue
        into = [arc for arc in arcs if arc[2] == v]
        from = [arc for arc in arcs if arc[1] == v]
        rest = Arc[arc for arc in arcs if arc[1] != v && arc[2] != v]
        for (fr, _, f) in into, (_, to, g) in from
            fr == to || push!(rest, (fr, to, series([f, g])))
        end
        return rest
    end
    return nothing
end

# structure function ###########################################################
"""
    minimal_cuts(arcs::Vector{Arc}, s::Int, t::Int)

All minimal sets of arcs which separate vertex `s` from vertex `t`, as indices.

Each set of vertices `side` which can be reached from `s` without leaving that set
gives a cut: the arcs from `side` to the vertices which can still reach `t`.
"""
function minimal_cuts(arcs::Vector{Arc}, s::Int, t::Int)
    cuts, found, stack = Set{Vector{Int}}(), Set([Set(s)]), [Set(s)]
    while !isempty(stack)
        side  = pop!(stack)
        other = reach([(to, fr) for (fr, to, _) in arcs
                                if !(fr in side) && !(to in side)], t)
        push!(cuts, [n for (n, (fr, to, _)) in enumerate(arcs)
                       if fr in side && to in other])
        for (fr, to, _) in arcs if fr in side && !(to in side) && to != t
            new = union(side, to)
            new in found && continue
            push!(found, new)
            push!(stack, new)
        end end
        length(found) <= 100_000 || throw(ErrorException(
            "the network is too meshed to determine its structure function"))
    end

    # a cut which contains another one is not minimal
    minimal = Vector{Int}[]
    for cut in sort!(collect(cuts), by = cut -> (length(cut), cut))
        any(issubset(other, cut) for other in minimal) || push!(minimal, cut)
    end
    return minimal
end

"""
    structure_function(ntw::MultiStateSystems.AbstractNetwork, u_node::Int)

The output towards a user at node `u_node` as a function of the capacities of the
components and sources.

Series and parallel connections are reduced to a minimum and a sum. What remains
is a meshed network, for which the output is the minimum over all minimal cuts. A
user which is not connected to any source has an output of zero.
"""
function structure_function(ntw::AbstractNetwork, u_node::Int)
    arcs, s, t = flow_graph(ntw, u_node)
    while true
        arcs = reduce_parallel(prune(arcs, s, t))
        next = reduce_series(arcs, s, t)
        isnothing(next) && break
        arcs = next
    end
    isempty(arcs) && return Sum([])
    length(arcs) == 1 && return arcs[1][3]
    return MinCut([f for (_, _, f) in arcs], minimal_cuts(arcs, s, t))
end
