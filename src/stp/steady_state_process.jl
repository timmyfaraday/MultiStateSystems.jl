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
# v0.4.0 - algorithm without subtractions, check on a unique steady state      #
################################################################################

# types ########################################################################
"""
    SteadyStateProcess()

The steady state of a Markov process: the state probabilities of a
state-transition diagram in the long run, when these no longer depend on time.
All transitions need a constant `rate` or an [`Exponential`](@ref) distribution.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transitions!(std, states = [(1,2), (2,1)],
                             rate   = [0.001u"1/hr", 0.01u"1/hr"])
julia> solve!(std, SteadyStateProcess())
```
"""
struct SteadyStateProcess <: AbstractMarkovProcess end

# functions ####################################################################
## recurrent states
"""
    recurrent_states(std::MultiStateSystems.AbstractSTD)

The states which keep being visited in the long run. Throws an `ArgumentError` if
the long run depends on the initial state, i.e., if there are several groups of
states which cannot be left once entered.
"""
function recurrent_states(std::AbstractSTD)
    graph = Graphs.DiGraph(ns(std))
    for tr in transitions(std)
        iszero(get_prop(std, tr, :rate)) || Graphs.add_edge!(graph, tr)
    end
    classes = Graphs.attracting_components(graph)
    length(classes) == 1 || throw(ArgumentError(
        "there is no unique steady state: the process can end up in any of the " *
        "state groups $(join(classes, ", "))"))
    return sort(only(classes))
end

## stochastic process
"""
    steady_state(R::Matrix)

The steady-state probabilities for an irreducible matrix `R` of transition rates,
using the algorithm of Grassmann, Taksar and Heyman. This is a Gaussian
elimination without subtractions, so that small probabilities are accurate too.
"""
function steady_state(R::Matrix)
    A, N = copy(R), size(R, 1)
    for n in N:-1:2
        A[1:n-1, n] ./= sum(A[n, 1:n-1])
        for j in 1:n-1, i in 1:n-1
            i == j || (A[i, j] += A[i, n] * A[n, j])
    end end

    p = ones(eltype(A), N)
    for n in 2:N
        p[n] = sum(p[i] * A[i, n] for i in 1:n-1)
    end
    return p ./ sum(p)
end

"""
    solve!(std::MultiStateSystems.AbstractSTD, cls::SteadyStateProcess)

Determine the steady-state probability `:prob` of each state in the
state-transition diagram `std`, see [`SteadyStateProcess`](@ref).

The solution does not depend on the initial probabilities. It is unique if the
process cannot end up in more than one group of states, otherwise an
`ArgumentError` is thrown. States which are left for good have a probability of
zero. Rates with an uncertainty from Measurements.jl are supported.
"""
function solve!(std::AbstractSTD, cls::SteadyStateProcess; kwargs...)
    ns(std) > 0 || throw(ArgumentError("the state-transition diagram has no states"))
    set_rates!(std)
    is_homogeneous(std) || throw(ArgumentError(
        "a process with time-dependent rates has no steady state"))

    # a steady state only depends on the ratio of the rates
    idx = recurrent_states(std)
    u   = nt(std) == 0 ? _UF.NoUnits :
            _UF.unit(get_prop(std, first(transitions(std)), :rate))
    sol = steady_state(rate_matrix(std, u, nothing)[idx, idx])

    prob = zeros(eltype(sol), ns(std))
    prob[idx] = sol

    return set_solution!(std, cls, [Inf]u"yr", prob)
end
