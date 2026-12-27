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
# v0.4.0 - time stepping which preserves the total probability                 #
################################################################################

# types ########################################################################
"""
    SemiMarkovProcess()

A continuous-time semi-Markov process: the transitions of a state-transition
diagram depend on the time already spent in a state. Each transition has a
distribution `distr` of the sojourn time, i.e., an [`Exponential`](@ref),
[`Weibull`](@ref), [`Normal`](@ref) or [`LogNormal`](@ref) distribution, with a
weight: the probability that this is the transition taken. The states need an
initial probability `init`.

The weights of all transitions out of a state add up to one. If they add up to
less, there is a probability that the state is never left. A weight can be a
function of the time at which the state is entered.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transitions!(std, states = [(1,2), (2,1)],
                             distr  = [Weibull(10.0u"yr", 2.0),
                                       LogNormal(log(10.0)u"d", 0.3)])
julia> solve!(std, SemiMarkovProcess(), tsim = 20.0u"yr", dt = 1.0u"d")
```
"""
struct SemiMarkovProcess <: AbstractSemiMarkovProcess end

# functions ####################################################################
## discretisation
# The unknown is the expected number of entries into a state during each time
# step. An entry during a step is equally likely at any moment of that step, so
# that the probability of leaving `k` steps later follows from the cumulative
# distribution, averaged over a step. This only takes differences of cumulative
# distributions, and hence preserves the total probability for any time step.
"""
    mean_over_steps(f::Function, dt::Real, N::Int)

The mean of the function `f` over each of the first `N` steps of length `dt`.
"""
function mean_over_steps(f::Function, dt::Real, N::Int)
    x, w = (-√(3/5), 0.0, √(3/5)), (5/18, 8/18, 5/18)
    avg  = zeros(N)
    fr   = f(0.0)
    for n in 1:N
        lb, ub = (n-1) * dt, n * dt
        to = f(ub)
        # a distribution which is narrow compared to the step needs more points
        avg[n] = abs(to - fr) < 1e-2 && n > 1 ?
            sum(w[i] * f(lb + (1 + x[i]) / 2 * dt) for i in 1:3) :
            _QGK.quadgk(f, lb, lb + dt/4, lb + dt/2, ub, rtol=1e-10, atol=1e-14*dt)[1] / dt
        fr = to
    end
    return avg
end

"""
    Kernel

A transition of a semi-Markov process with time step `dt`.

- `fr`, `to`: the states,
- `ω`: the weight for an entry at time zero, followed by the weight for an entry
  during each step,
- `first`: the probability that the sojourn time ends during each step after an
  entry at time zero,
- `rdF`: the probability that the sojourn time ends `k-1` steps after the step of
  the entry, in reversed order, i.e., `rdF[K-k+1]`,
- `kmin`: the smallest `k` for which this probability is not zero.
"""
struct Kernel
    fr::Int
    to::Int
    ω::Vector{Float64}
    first::Vector{Float64}
    rdF::Vector{Float64}
    kmin::Int
end
function Kernel(fr::Int, to::Int, dst::AbstractDistribution, t::AbstractRange, tol::Real)
    u, dt, N = _UF.unit(eltype(t)), Float64(_UF.ustrip(step(t))), length(t) - 1
    F(x) = Float64(lower(dst, _UF.uconvert(time_unit(dst), x * u)))

    # number of steps until the sojourn time has ended, up to the tolerance
    K = something(findfirst(k -> F(k * dt) >= 1 - tol, 1:N), N)

    ω     = [eval_param(weight(dst), x * u) for x in vcat(0.0, ((1:N) .- 0.5) .* dt)]
    first = [F(k * dt) - (k == 1 ? 0.0 : F((k-1) * dt)) for k in 1:N]

    # the last step also covers the tail beyond the tolerance
    K < N && (K += 1)
    avg = mean_over_steps(F, dt, K)
    K < N && (avg[K] = 1.0)
    dF   = max.(diff(vcat(0.0, avg)), 0.0)
    kmin = something(findfirst(>(0.0), dF), K + 1)

    return Kernel(fr, to, ω, first, reverse(dF), kmin)
end

"The probability of ending during step `i` for entries `m`, except for those during step `i` itself."
function convolve(kernel::Kernel, m::Vector{Float64}, i::Int)
    rdF, ω, K = kernel.rdF, kernel.ω, length(kernel.rdF)
    acc = 0.0
    @inbounds @simd for j in max(1, i-K+1):min(i-1, i-kernel.kmin+1)
        acc += rdF[K-i+j] * ω[j+1] * m[j]
    end
    return acc
end

## stochastic process
"""
    set_distributions!(std::MultiStateSystems.AbstractSTD)

Set the distribution `:distr` of each transition with a constant `:rate` only,
and check the distributions.
"""
function set_distributions!(std::AbstractSTD)
    for s in states(std)
        trs = transitions(std, s)
        any(tr -> has_prop(std, tr, :distr), trs) || isempty(trs) || begin
            all(tr -> has_prop(std, tr, :rate) && get_prop(std, tr, :rate) isa Number, trs) ||
                throw(ArgumentError("each transition out of state $s needs a `distr`"))
            total = sum(get_prop(std, tr, :rate) for tr in trs)
            for tr in trs
                set_prop!(std, tr, :distr,
                    Exponential(1 / total, Float64(get_prop(std, tr, :rate) / total)))
        end end
        all(tr -> has_prop(std, tr, :distr), trs) ||
            throw(ArgumentError("each transition out of state $s needs a `distr`"))
    end
end

"""
    solve!(std::MultiStateSystems.AbstractSTD, cls::SemiMarkovProcess;
           tsim::Number=1.0u"yr", dt::Number=4.0u"hr", tol::Real=1e-8)

Determine the probability `:prob` of each state in the state-transition diagram
`std` over time, see [`SemiMarkovProcess`](@ref).

Next to the probability, two other properties are set for each state: the expected
number of entries `:H` since time zero, and the frequency of entries `:h`, i.e.,
its derivative.

# Arguments
- `tsim`: the simulated time,
- `dt`: the time step of both the calculation and the output,
- `tol`: the tail probability of a sojourn time that is neglected.

!!! note
    The error decreases with the square of the time step, and the computational
    effort increases with it. The probabilities are positive and add up to one for
    any time step, so compare the results for two time steps to judge the
    accuracy.
"""
function solve!(std::AbstractSTD, cls::SemiMarkovProcess;
                tsim::Number=1.0u"yr", dt::Number=4.0u"hr", tol::Real=1e-8)
    init = Float64.(initial_probability(std))
    set_distributions!(std)

    t  = time_range(tsim, dt)
    N  = length(t) - 1
    Ns = ns(std)

    kernels = [Kernel(Graphs.src(tr), Graphs.dst(tr), get_prop(std, tr, :distr), t, tol)
                    for tr in transitions(std)]
    for s in states(std)
        out = [k.ω for k in kernels if k.fr == s]
        isempty(out) && continue
        total = sum(out)
        all(ω -> all(>=(0), ω), out) || throw(ArgumentError(
            "the weights of the transitions out of state $s need to be positive during " *
            "the whole simulation, but the smallest is $(minimum(minimum, out))"))
        all(<=(1 + 1e-6), total) || throw(ArgumentError(
            "the weights of the transitions out of state $s need to add up to at most " *
            "one, but add up to $(maximum(total)). For competing exponential " *
            "distributions, use a `rate` for each transition"))
    end

    # expected number of entries into each state during each step
    m    = [zeros(N) for _ in 1:Ns]
    p    = [zeros(N+1) for _ in 1:Ns]
    exits, entries = zeros(length(kernels)), zeros(Ns)
    for s in 1:Ns p[s][1] = init[s] end

    # entries and exits during the same step
    B = zeros(Ns, Ns)
    for i in 1:N
        fill!(entries, 0.0)
        fill!(B, 0.0)
        for (n, k) in enumerate(kernels)
            exits[n] = init[k.fr] * k.ω[1] * k.first[i] + convolve(k, m[k.fr], i)
            entries[k.to] += exits[n]
            B[k.to, k.fr] -= k.ω[i+1] * k.rdF[end]
        end
        if !iszero(B)
            for s in 1:Ns B[s, s] += 1.0 end
            entries .= B \ entries
        end
        for s in 1:Ns
            m[s][i]   = entries[s]
            p[s][i+1] = p[s][i] + entries[s]
        end
        for (n, k) in enumerate(kernels)
            p[k.fr][i+1] -= exits[n] + k.ω[i+1] * k.rdF[end] * m[k.fr][i]
    end end

    # rounding can lead to a probability just below zero
    for s in 1:Ns p[s] .= max.(p[s], 0.0) end

    u⁻¹ = _UF.unit(eltype(t))^-1
    for s in 1:Ns
        set_prop!(std, s, :H, vcat(0.0, cumsum(m[s])))
        set_prop!(std, s, :h, frequency(m[s], Float64(_UF.ustrip(step(t)))) * u⁻¹)
    end
    return set_solution!(std, cls, t, p)
end

"""
    frequency(m::Vector, dt::Real)

The frequency at each point in time, given the expected number of entries `m`
during each step of length `dt`.
"""
function frequency(m::Vector, dt::Real)
    length(m) == 1 && return [m[1], m[1]] ./ dt
    inner = (m[1:end-1] .+ m[2:end]) ./ 2
    return vcat(max(1.5 * m[1] - 0.5 * m[2], 0.0), inner,
                max(1.5 * m[end] - 0.5 * m[end-1], 0.0)) ./ dt
end

## state convolution
"""
    state_conv(dst, h::AbstractVector, t::AbstractRange)
    state_conv(dst, std::MultiStateSystems.AbstractSTD, s::Int)

The probability over time of being in a state which is left after a sojourn time
with distribution `dst`, if this state is entered with the frequency `h` at the
points in time `t`, or together with state `s` of the solved semi-Markov process
`std`.

This gives the probability of states with a short sojourn time, e.g., a voltage
dip of milliseconds, without including them in the semi-Markov process, which
would then need a very small time step.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transitions!(std, states = [(1,2), (2,1)],
                             distr  = [Weibull(10.0u"yr", 2.0),
                                       LogNormal(log(10.0)u"d", 0.3)])
julia> solve!(std, SemiMarkovProcess(), tsim = 20.0u"yr", dt = 1.0u"d")
julia> state_conv(LogNormal(log(2.0)u"hr", 0.25), std, 2)
```
"""
function state_conv(dst::AbstractDistribution, h::AbstractVector, t::AbstractRange)
    length(h) == length(t) || throw(DimensionMismatch(
        "got $(length(h)) frequencies for $(length(t)) points in time"))
    dt = step(t)
    return _state_conv(dst, [_UF.uconvert(_UF.NoUnits, (h[i] + h[i+1]) / 2 * dt)
                                for i in 1:length(h)-1], t)
end
function state_conv(dst::AbstractDistribution, std::AbstractSTD, s::Int)
    has_prop(std, s, :H) || throw(ArgumentError(
        "the state-transition diagram is not solved with the SemiMarkovProcess()"))
    return _state_conv(dst, diff(get_prop(std, s, :H)), get_prop(std, :time))
end
function _state_conv(dst::AbstractDistribution, m::Vector{Float64}, t::AbstractRange)
    u, dt, N = _UF.unit(eltype(t)), Float64(_UF.ustrip(step(t))), length(m)
    S(x) = Float64(upper(dst, _UF.uconvert(time_unit(dst), x * u)))

    # number of steps until the state is left
    K  = something(findfirst(k -> S(k * dt) <= 1e-14, 1:N), N)
    K < N && (K += 1)
    rS = reverse(mean_over_steps(S, dt, K))
    ω  = [Float64(eval_param(weight(dst), (j - 0.5) * dt * u)) for j in 1:N]

    p = zeros(N + 1)
    for i in 1:N
        acc = 0.0
        @inbounds @simd for j in max(1, i-K+1):i
            acc += rS[K-i+j] * ω[j] * m[j]
        end
        p[i+1] = acc
    end
    return p
end

# deprecated: the interpolation factor of v0.3 is no longer needed
state_conv(dst::AbstractDistribution, h::AbstractVector, t::AbstractRange, ::Int) =
    state_conv(dst, h, t)
