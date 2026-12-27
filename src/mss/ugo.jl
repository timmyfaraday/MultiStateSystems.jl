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
# v0.4.0 - recursive combination, exact dependent sources, no eval             #
################################################################################

# The universal generating operator combines the generating functions of all
# elements, using the structure function, into the generating function of a user.
# Calculations are done with plain numbers, i.e., (values, probabilities).

# structs ######################################################################
"""
    ElementStates

The states of all elements in a network.

- `val`: the values of each element, for (type,id),
- `grp`: the group of each element, for (type,id), i.e., the elements which are in
  the same state at all times,
- `prb`: the probabilities of the states of each group.
"""
struct ElementStates
    val::Dict{Tuple{Symbol,Int},Vector}
    grp::Dict{Tuple{Symbol,Int},Tuple{Symbol,Int}}
    prb::Dict{Tuple{Symbol,Int},Vector}
end

const Condition = Dict{Tuple{Symbol,Int},Int}

# universal generating operator ################################################
## groups
groups(f::Capacity, sts::ElementStates) = Set([sts.grp[(f.type, f.id)]])
groups(f::AbstractStructureFunction, sts::ElementStates) = groups(f.args, sts)
groups(args::Vector, sts::ElementStates) =
    reduce(union!, (groups(arg, sts) for arg in args); init=Set{Tuple{Symbol,Int}}())

"The groups which are part of more than one argument, and not of the condition."
function shared_groups(args::Vector, sts::ElementStates, cnd::Condition)
    once, more = Set{Tuple{Symbol,Int}}(), Set{Tuple{Symbol,Int}}()
    for arg in args, grp in groups(arg, sts) if !haskey(cnd, grp)
        grp in once ? push!(more, grp) : push!(once, grp)
    end end
    return sort!(collect(more))
end

## operator
"""
    ugo(f::AbstractStructureFunction, sts::ElementStates, cnd::Condition)

The values and probabilities of the structure function `f` for the element states
`sts`, given that the groups in the condition `cnd` are in a specific state.

The arguments of `f` are independent once the state of all groups they share is
known. Hence, the arguments are combined one by one for each combination of the
states of the shared groups, merging equal values after each step.
"""
function ugo(f::Capacity, sts::ElementStates, cnd::Condition)
    val, grp = sts.val[(f.type, f.id)], sts.grp[(f.type, f.id)]
    haskey(cnd, grp) && return [val[cnd[grp]]], [1.0]
    return merge_states(val, sts.prb[grp])
end
ugo(f::AbstractStructureFunction, sts::ElementStates, cnd::Condition) =
    ugo(f.args, sts, cnd, ugfs -> combine(f, ugfs))
function ugo(args::Vector, sts::ElementStates, cnd::Condition, combine::Function)
    shared = shared_groups(args, sts, cnd)
    isempty(shared) && return combine([ugo(arg, sts, cnd) for arg in args])

    parts = map(Iterators.product((eachindex(sts.prb[grp]) for grp in shared)...)) do id
        val, prb = ugo(args, sts, merge(cnd, Condition(zip(shared, id))), combine)
        p = reduce((a, b) -> a .* b, sts.prb[grp][n] for (grp, n) in zip(shared, id))
        return val, [p .* q for q in prb]
    end
    return merge_states(reduce(vcat, first.(vec(parts))), reduce(vcat, last.(vec(parts))))
end

## combination of independent arguments
function combine(op::Function, a::Tuple, b::Tuple)
    val = [op(x, y) for x in a[1] for y in b[1]]
    prb = [p .* q for p in a[2] for q in b[2]]
    return merge_states(val, prb)
end
combine(f::Sum, ugfs) =
    isempty(ugfs) ? ([0.0], [1.0]) : reduce((a, b) -> combine(+, a, b), ugfs)
combine(f::Min, ugfs) = reduce((a, b) -> combine(min, a, b), ugfs)
function combine(f::MinCut, ugfs)
    ids = vec(collect(Iterators.product((eachindex(ugf[1]) for ugf in ugfs)...)))
    val = [minimum(sum(ugfs[n][1][id[n]] for n in cut) for cut in f.cuts) for id in ids]
    prb = [reduce((a, b) -> a .* b, ugfs[n][2][id[n]] for n in eachindex(ugfs)) for id in ids]
    return merge_states(val, prb)
end
combine_users(ugfs) =
    foldl((a, b) -> combine((x, y) -> (x..., y), a, b), ugfs[2:end];
          init=(tuple.(ugfs[1][1]), ugfs[1][2]))

# elements #####################################################################
"""
    Block

The joint states of the users `ids` of a network: `val` holds a tuple with the
output towards each user, `prb` the probability of each state.
"""
struct Block
    ids::Vector{Int}
    val::Vector
    prb::Vector
end
const Blocks = IdDict{AbstractNetwork,Vector{Block}}

"The index of the block with user `id`, and the position of this user in the block."
function find_block(blocks::Vector{Block}, id::Int)
    n = findfirst(block -> id in block.ids, blocks)
    return n, findfirst(==(id), blocks[n].ids)
end

"The generating function of an element as given by the user of the package."
own_ugf(msr::Symbol, elm::PropDict) =
    haskey(elm, :ugf) && !get_info(elm, :derived) ? elm[:ugf] :
    haskey(elm, :std) ? UGF(msr, elm[:std], rdc=false) : UGF(msr)

plain(u, val) = [float(_UF.ustrip(u, v)) for v in val]

"""
    element_states(ntw, msr, u, blocks, dep)

The [`ElementStates`](@ref) of the network `ntw`, for the measure `msr` in the unit
`u`, given the solution `blocks` of the networks it depends on. If there are
dependent sources, `dep` is the index of their current state.
"""
function element_states(ntw::AbstractNetwork, msr::Symbol, u, blocks::Blocks, dep)
    sts = ElementStates(Dict(), Dict(), Dict())
    ref = Dict{Tuple{Symbol,Int},Any}()
    for (type, list) in ((:cmp, ntw.cmp), (:src, ntw.src)), (id, elm) in enumerate(list)
        key, grp = (type, id), (type, first(get(elm, :eval_dep_ids, id)))
        origin = nothing
        if haskey(elm, :ntw)
            sub, uid = elm[:ntw]
            n, col   = find_block(blocks[sub], uid)
            block    = blocks[sub][n]
            val, prb = getindex.(block.val, col), block.prb
            origin   = (objectid(sub), n)
        else
            ugf      = own_ugf(msr, elm)
            val, prb = plain(u, ugf.val), ugf.prb
            if type == :src && is_dependent(elm) val, prb = val[dep:dep], [1.0] end
        end

        sts.val[key], sts.grp[key] = val, grp
        if haskey(sts.prb, grp)
            length(prb) == length(sts.prb[grp]) && isequal(ref[grp], origin) &&
                all(all(isapprox.(p, q, atol=1e-6)) for (p, q) in zip(prb, sts.prb[grp])) ||
                throw(ArgumentError(
                    "evaluation-dependent elements need the same state probabilities. " *
                    "If these are the users of a network, add these to that network " *
                    "in one go with `eval_dep = true`"))
        else
            sts.prb[grp], ref[grp] = prb, origin
    end end
    return sts
end

# solve ########################################################################
"""
    solve_state(ntws, msr, u, dep)

The solution of all networks `ntws`, in the order in which these depend on each
other, given the state `dep` of the dependent sources.
"""
function solve_state(ntws::Vector{AbstractNetwork}, msr::Symbol, u, dep)
    blocks = Blocks()
    for ntw in ntws
        sts, done = element_states(ntw, msr, u, blocks, dep), Set{Int}()
        blocks[ntw] = Block[]
        for (id, usr) in enumerate(ntw.usr) if !(id in done)
            ids = get(usr, :eval_dep_ids, [id])
            str = AbstractStructureFunction[ntw.usr[n][:str] for n in ids]
            push!(blocks[ntw], Block(ids, ugo(str, sts, Condition(), combine_users)...))
            union!(done, ids)
    end end end
    return blocks
end

"The unit shared by all given values of the networks, or the default unit."
function common_unit(ntws::Vector{AbstractNetwork}, msr::Symbol)
    units = Set{Any}()
    for ntw in ntws, elm in elements(ntw)
        if haskey(elm, :std) || (haskey(elm, :ugf) && !get_info(elm, :derived))
            for v in own_ugf(msr, elm).val push!(units, _UF.unit(v)) end
    end end
    return length(units) == 1 ? only(units) : get_unit(msr)
end

"The points in time shared by all state-transition diagrams of the networks."
function common_time(ntws::Vector{AbstractNetwork})
    time, N = [Inf]u"yr", 1
    for ntw in ntws, elm in elements(ntw)
        if haskey(elm, :std)
            t = get_prop(elm[:std], :time)
            length(t) == 1 && continue
            N == 1 || (length(t) == N && all(isapprox.(t, time))) || throw(ArgumentError(
                "all state-transition diagrams need the same points in time"))
            time, N = t, length(t)
        end
    end
    for ntw in ntws, elm in elements(ntw)
        if haskey(elm, :ugf) && !get_info(elm, :derived)
            n = maximum(length, elm[:ugf].prb)
            n == 1 || n == N || N == 1 || throw(ArgumentError(
                "all time series need the same number of points in time"))
            if n > 1 && N == 1 time, N = 1:n, n end
        end
    end
    return time
end

"""
    dependent_states(ntws, msr, u)

The probability and the value of each joint state of the dependent sources in the
networks `ntws`, or `nothing` if there are none.
"""
function dependent_states(ntws::Vector{AbstractNetwork}, msr::Symbol, u)
    ugfs = [own_ugf(msr, src) for ntw in ntws for src in ntw.src if is_dependent(src)]
    isempty(ugfs) && return nothing
    prb  = first(ugfs).prb
    for ugf in ugfs
        length(ugf.prb) == length(prb) &&
            all(all(isapprox.(p, q, atol=1e-6)) for (p, q) in zip(ugf.prb, prb)) ||
            throw(ArgumentError("dependent sources need the same state probabilities"))
    end
    return prb, reduce((a, b) -> max.(a, b), plain(u, ugf.val) for ugf in ugfs)
end

"""
    solve!(ntw::MultiStateSystems.AbstractNetwork)

Determine the universal generating function `:ugf` of each user in the network
`ntw`, and the indices `:ind` requested for that user. All networks on which `ntw`
depends are solved as well.

The output towards a user is the maximum flow from all sources to that user, given
the state of all components and sources. The following properties are set for each
user:
- `:str`: the structure function,
- `:ugf`: the universal generating function,
- `:std`: the corresponding state-transition diagram,
- `:EENS`, `:GRA`: the indices, if requested.

If there are dependent sources, `:std` and `:GRA` describe the network itself: the
output towards the user if all dependent sources are at their rated output, relative
to the largest rated output of a dependent source.

!!! note
    A network which is an element of another one more than once is treated as
    several identical but independent networks. Only its dependent sources are the
    same in all of them.

# Example
```julia-repl
julia> std = solvedSTD(prob = [0.1, 0.9], power = [0.0u"MW", 1.0u"MW"])
julia> ntw = Network()
julia> add_source!(ntw, node = 1)
julia> add_components!(ntw, edge = [(1,2), (1,2)], std = std)
julia> add_user!(ntw, node = 2, ind = [:EENS, :GRA])
julia> solve!(ntw)
julia> ntw.usr[1][:ugf]
```
"""
function solve!(ntw::AbstractNetwork)
    ntws = subnetworks(ntw)
    msr  = get_msr(ntw)
    u    = common_unit(ntws, msr)
    time = common_time(ntws)
    for nn in ntws
        str = Dict(node => structure_function(nn, node) for node in keys(nn.ulib))
        for usr in nn.usr usr[:str] = str[usr[:node]] end
    end

    deps = dependent_states(ntws, msr, u)
    if isnothing(deps)
        blocks = solve_state(ntws, msr, u, nothing)
        for nn in ntws set_users!(nn, msr, u, time, blocks[nn]) end
    else
        prb, val = deps
        rated, r = findmax(val)
        sols = [solve_state(ntws, msr, u, n) for n in eachindex(prb)]
        for nn in ntws
            set_users!(nn, msr, u, time, [mix([sol[nn][n] for sol in sols], prb)
                                            for n in eachindex(sols[1][nn])])
            set_network_std!(nn, msr, u, time, sols[r][nn], rated)
    end end

    for nn in ntws
        for elm in elements(nn) set_ugf!(elm, msr) end
        for usr in nn.usr set_indices!(usr, !isnothing(deps)) end
        set_info!(nn, :solved, true)
    end
    return ntw
end

"The states of a block over all states of the dependent sources, with probability `prb`."
function mix(blocks::Vector{Block}, prb::AbstractVector)
    val = reduce(vcat, block.val for block in blocks)
    p   = reduce(vcat, [p .* q for q in block.prb] for (p, block) in zip(prb, blocks))
    return Block(blocks[1].ids, merge_states(val, p)...)
end

function set_users!(ntw::AbstractNetwork, msr::Symbol, u, time, blocks::Vector{Block})
    for block in blocks, (n, id) in enumerate(block.ids)
        ugf = UGF(msr, getindex.(block.val, n) .* u, block.prb, rdc=false)
        ntw.usr[id][:ugf] = ugf
        ntw.usr[id][:std] = STD(ugf; time = series_time(ugf, time))
    end
end
series_time(ugf::AbstractUGF, time) =
    maximum(length, ugf.prb) == length(time) ? time : [Inf]u"yr"

function set_network_std!(ntw::AbstractNetwork, msr::Symbol, u, time,
                          blocks::Vector{Block}, rated::Real)
    for block in blocks, (n, id) in enumerate(block.ids)
        ugf = UGF(msr, getindex.(block.val, n) ./ rated .* u, block.prb, rdc=false)
        ntw.usr[id][:std] = STD(ugf; time = series_time(ugf, time))
    end
end

function set_ugf!(elm::PropDict, msr::Symbol)
    haskey(elm, :ugf) && !get_info(elm, :derived) && return nothing
    elm[:ugf] = haskey(elm, :ntw) ? elm[:ntw][1].usr[elm[:ntw][2]][:ugf] :
                                    UGF(msr, own_ugf(msr, elm).val, own_ugf(msr, elm).prb)
    set_info!(elm, :derived, true)
    return nothing
end
