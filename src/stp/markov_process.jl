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
# v0.4.0 - matrix exponentials, time-dependent rates                           #
################################################################################

# types ########################################################################
"""
    MarkovProcess()

A continuous-time Markov process: the transition rates of a state-transition
diagram do not depend on the time already spent in a state. All transitions need
a `rate`, i.e., a number or a function of time, or an [`Exponential`](@ref)
distribution. The states need an initial probability `init`.

# Example
```julia-repl
julia> std = STD()
julia> add_states!(std, power = [100.0u"MW", 0.0u"MW"],
                        init  = [1.0, 0.0])
julia> add_transitions!(std, states = [(1,2), (2,1)],
                             rate   = [0.001u"1/hr", 0.01u"1/hr"])
julia> solve!(std, MarkovProcess(), tsim = 1.0u"yr", dt = 1.0u"d")
```
"""
struct MarkovProcess <: AbstractMarkovProcess end

# functions ####################################################################
## homogeneous process
"""
    transition_matrix(R::Matrix, dt::Real)

The probability of being in state `to` a time `dt` after being in state `fr`,
given the matrix `R` of transition rates.

Uses uniformization with scaling and squaring, which only adds and multiplies
positive numbers, so that small probabilities are accurate too.
"""
function transition_matrix(R::Matrix, dt::Real)
    N   = size(R, 1)
    out = [sum(R[n, :]) for n in 1:N]
    Λ   = maximum(out)
    iszero(Λ) && return Matrix{eltype(R)}(_LA.I, N, N)

    # number of squarings, so that at most one transition is expected per step
    x = _value(Λ) * dt
    k = max(0, ceil(Int, log2(x)))
    λ = Λ * dt / 2^k

    A = R ./ Λ
    for n in 1:N A[n, n] = (Λ - out[n]) / Λ end

    term = Matrix{eltype(A)}(_LA.I, N, N) .* exp(-λ)
    P    = copy(term)
    for n in 1:24
        term = term * A .* (λ / n)
        P   += term
    end
    for _ in 1:k P = P * P end

    return P
end
_value(x::Real) = Float64(x)

## inhomogeneous process
"""
    markov_step(R::Function, p::Vector, t::Real, dt::Real)

The state probabilities at `t+dt`, given those at `t`, i.e., `p`, using the
fourth-order commutator-free exponential integrator with two exponentials.
"""
function markov_step(R::Function, p::Vector, t::Real, dt::Real)
    Q₁, Q₂ = generator(R(t + (1/2 - √3/6) * dt)), generator(R(t + (1/2 + √3/6) * dt))
    a₁, a₂ = 1/4 + √3/6, 1/4 - √3/6
    return exp(dt .* (a₂ .* Q₁ .+ a₁ .* Q₂)) * (exp(dt .* (a₁ .* Q₁ .+ a₂ .* Q₂)) * p)
end
"The matrix Q for which dp/dt = Q⋅p."
generator(R::Matrix) = _LA.Matrix(transpose(R) - _LA.Diagonal(vec(sum(R, dims=2))))

"""
    markov_interval(R::Function, p::Vector, t::Real, dt::Real, tol::Real)

The state probabilities at `t+dt`, given those at `t`, i.e., `p`, for the matrix
of transition rates `R(t)`. The interval is split until the estimated error is
below `tol`.
"""
function markov_interval(R::Function, p::Vector, t::Real, dt::Real, tol::Real, depth::Int=0)
    one = markov_step(R, p, t, dt)
    two = markov_step(R, markov_step(R, p, t, dt/2), t + dt/2, dt/2)
    maximum(abs, one - two) <= 15 * tol && return two
    depth < 40 || throw(ErrorException(
        "the time-dependent rates vary too fast to reach the tolerance $tol"))
    mid = markov_interval(R, p, t, dt/2, tol/2, depth + 1)
    return markov_interval(R, mid, t + dt/2, dt/2, tol/2, depth + 1)
end

## stochastic process
"""
    solve!(std::MultiStateSystems.AbstractSTD, cls::MarkovProcess;
           tsim::Number=1.0u"yr", dt::Number=1.0u"d", tol::Real=1e-8)

Determine the probability `:prob` of each state in the state-transition diagram
`std` over time, see [`MarkovProcess`](@ref).

# Arguments
- `tsim`: the simulated time,
- `dt`: the time between two points of the output, which does not influence the
  accuracy,
- `tol`: the tolerance on the state probabilities for each time step, only used
  if the rates depend on time.
"""
function solve!(std::AbstractSTD, cls::MarkovProcess;
                tsim::Number=1.0u"yr", dt::Number=1.0u"d", tol::Real=1e-8)
    init = initial_probability(std)
    set_rates!(std)

    t = time_range(tsim, dt)
    u = _UF.unit(tsim)
    h = _UF.ustrip(step(t))

    if is_homogeneous(std)
        P   = permutedims(transition_matrix(rate_matrix(std, u^-1, zero(tsim)), h))
        sol = [float.(init) .* one(eltype(P))]
        for _ in 2:length(t) push!(sol, P * sol[end]) end
    else
        R(x) = rate_matrix(std, u^-1, x * u)
        sol = [float.(init)]
        for x in _UF.ustrip.(t[1:end-1])
            push!(sol, markov_interval(R, sol[end], x, h, tol))
    end end

    return set_solution!(std, cls, t, [[p[s] for p in sol] for s in states(std)])
end

## time
"""
    time_range(tsim::Number, dt::Number)

The points in time from zero to `tsim` with step `dt`, in the unit of `tsim`.
"""
function time_range(tsim::Number, dt::Number)
    dt = _UF.uconvert(_UF.unit(tsim), float(dt))
    zero(dt) < dt <= tsim * (1 + 1e-9) || throw(ArgumentError(
        "the time step dt needs to be positive and at most tsim, got $dt and $tsim"))
    # rounding should not drop the last point in time
    return range(zero(dt), step=dt, length=floor(Int, tsim / dt * (1 + 1e-12)) + 1)
end
