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
# v0.4.0 - errors instead of a silent false, no eval, time series              #
################################################################################

# structs ######################################################################
"""
    STD()
    STD(Ns::Int)
    STD(ugf::MultiStateSystems.AbstractUGF; time)

A state-transition diagram, respectively empty, with `Ns` states without
properties, or solved and with the states of the universal generating function
`ugf`.

States and transitions are added with [`add_states!`](@ref) and
[`add_transitions!`](@ref), after which the state probabilities follow from
[`solve!`](@ref). If the state probabilities are known, use [`solvedSTD`](@ref).

# Fields
- `graph`: the directed graph with a vertex for each state and an edge for each
  transition,
- `props`: the properties of the diagram, e.g., its `:time` once solved,
- `sprops`: the properties of each state, e.g., its `:prob` once solved,
- `tprops`: the properties of each transition.

# Example
```julia-repl
julia> std = STD()
julia> ugf = UGF(:power, [0.0u"MW", 2.0u"MW"], [0.3, 0.7])
julia> std = STD(ugf)
```
"""
struct STD{I<:Int} <: AbstractSTD{I}
    graph::Graphs.DiGraph{I}

    props::PropDict
    sprops::Dict{I,PropDict}
    tprops::Dict{Graphs.Edge{I},PropDict}
end

# constructors #################################################################
STD(Ns::Int=0) =
    STD(Graphs.DiGraph(Ns), PropDict(:info => STDInfo()),
        Dict{Int,PropDict}(s => PropDict() for s in 1:Ns),
        Dict{Graphs.Edge{Int},PropDict}())
STD(ugf::AbstractUGF; kwargs...) =
    solvedSTD(; prob = ugf.prb, NamedTuple{(ugf.msr,)}((ugf.val,))..., kwargs...)

"""
    solvedSTD(; prob::AbstractVector, time::AbstractVector=[Inf]u"yr", kwargs...)

A solved state-transition diagram with given state probabilities `prob`, and any
other state properties `kwargs`, e.g., the `power` of each state.

The probability of a state is either a number, or a vector with its value at each
point in `time`. The probabilities need to add up to one.

# Example
```julia-repl
julia> std = solvedSTD(prob  = [0.1, 0.2, 0.7],
                       power = [0.0u"MW", 0.5u"MW", 2.0u"MW"])

julia> std = solvedSTD(prob  = [[1.0, 0.9], [0.0, 0.1]],
                       time  = [0.0, 1.0]u"yr",
                       power = [2.0u"MW", 0.0u"MW"])
```
"""
function solvedSTD(; prob::AbstractVector, time::AbstractVector=[Inf]u"yr", kwargs...)
    isempty(prob) && throw(ArgumentError("at least one state is needed"))
    all(length(p) == length(time) for p in prob) || throw(ArgumentError(
        "the probability of each state needs one value for each of the " *
        "$(length(time)) points in time"))
    total = reduce((a, b) -> a .+ b, prob)
    all(isapprox.(total, 1.0, atol=1e-6)) || throw(ArgumentError(
        "the state probabilities need to add up to one"))

    std = STD()
    add_states!(std; prob = prob, kwargs...)
    std.props[:time] = time
    set_info!(std, :solved, true)

    return std
end

# functions ####################################################################
## general
props(std::AbstractSTD) = std.props
has_prop(std::AbstractSTD, prop::Symbol) = haskey(props(std), prop)
get_prop(std::AbstractSTD, prop::Symbol) = props(std)[prop]
set_prop!(std::AbstractSTD, prop::Symbol, value) = (props(std)[prop] = value)

## initial probability
"""
    initial_probability(std::MultiStateSystems.AbstractSTD)

The initial probability of each state, throws an `ArgumentError` if these are
missing or do not add up to one.
"""
function initial_probability(std::AbstractSTD)
    ns(std) > 0 || throw(ArgumentError("the state-transition diagram has no states"))
    all(has_prop(std, s, :init) for s in states(std)) || throw(ArgumentError(
        "each state needs an initial probability `init` to solve a time-dependent process"))
    init = get_sprop(std, :init)
    all(>=(0), init) && isapprox(sum(init), 1.0, atol=1e-6) || throw(ArgumentError(
        "the initial probabilities need to be positive and add up to one, got $init"))
    return init
end

## output
"""
    set_solution!(std, cls, time, prob)

Store the state probabilities `prob` at `time`, obtained with the stochastic
process `cls`.
"""
function set_solution!(std::AbstractSTD, cls::AbstractStochasticProcess, time, prob)
    set_prop!(std, :cls, cls)
    set_prop!(std, :time, time)
    set_prop!(std, states(std), :prob, prob)
    set_info!(std, :solved, true)
    return std
end

## show
function Base.show(io::IO, std::STD)
    status = get_info(std, :solved) ? "solved" : "unsolved"
    print(io, "STD($(ns(std)) states, $(nt(std)) transitions, $status)")
end
Base.show(io::IO, ::MIME"text/plain", std::STD) = show(io, std)
