################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

# functions ####################################################################
"""
    set_rates!(std::MultiStateSystems.AbstractSTD)

Set the rate `:rate` of each transition with an exponential distribution `:distr`.

The transitions out of one state are either
- competing, i.e., all have a weight of one, and the first one to occur is taken:
  the rate of each transition is `1/θ`; or
- weighted, i.e., the weights add up to one: the rate of each transition is
  `ω/θ`. This is a Markov process if all these transitions share the same `θ`.
"""
function set_rates!(std::AbstractSTD)
    for s in states(std)
        trs = [tr for tr in transitions(std, s) if has_prop(std, tr, :distr)]
        isempty(trs) && continue

        distr = [get_prop(std, tr, :distr) for tr in trs]
        all(dst -> dst isa Exponential, distr) || throw(ArgumentError(
            "state $s has a transition with a non-exponential distribution, " *
            "use the SemiMarkovProcess() instead"))
        all(dst -> weight(dst) isa Real, distr) || throw(ArgumentError(
            "state $s has a transition with a time-dependent weight, use the " *
            "SemiMarkovProcess() or a time-dependent `rate` instead"))

        ω = weight.(distr)
        if !all(isone, ω)
            length(trs) == length(transitions(std, s)) && isapprox(sum(ω), 1, atol=1e-6) &&
                all(dst -> scale(dst) ≈ scale(first(distr)), distr) ||
                throw(ArgumentError(
                    "the weighted exponential distributions out of state $s are " *
                    "not a Markov process, which needs weights that add up to one " *
                    "and a shared scale θ, use the SemiMarkovProcess() instead"))
        end
        for (tr, dst) in zip(trs, distr)
            set_prop!(std, tr, :rate, weight(dst) * rate(dst))
    end end

    for tr in transitions(std)
        has_prop(std, tr, :rate) || throw(ArgumentError(
            "transition ($(Graphs.src(tr)),$(Graphs.dst(tr))) has no `rate` or `distr`"))
        r = get_prop(std, tr, :rate)
        r isa Number && r < zero(r) && throw(ArgumentError(
            "transition ($(Graphs.src(tr)),$(Graphs.dst(tr))) has a negative rate"))
    end
    return nothing
end

"""
    rate_matrix(std::MultiStateSystems.AbstractSTD, u, t)

The rates at time `t` as a matrix of numbers, in the unit `u`: entry (fr,to)
holds the rate of the transition from state `fr` to state `to`. The diagonal is
zero, as a transition from a state to itself does not affect a Markov process.
"""
function rate_matrix(std::AbstractSTD, u, t)
    rates = [Graphs.src(tr) == Graphs.dst(tr) ? 0.0 :
                float(_UF.ustrip(u, _rate(get_prop(std, tr, :rate), t)))
             for tr in transitions(std)]
    R = zeros(isempty(rates) ? Float64 : promote_type(typeof.(rates)...), ns(std), ns(std))
    for (tr, r) in zip(transitions(std), rates)
        R[Graphs.src(tr), Graphs.dst(tr)] = r
    end
    return R
end
_rate(r::Number, t) = r
_rate(r::Function, t) = r(t)

"""
    is_homogeneous(std::MultiStateSystems.AbstractSTD)

Whether none of the transition rates depends on time.
"""
is_homogeneous(std::AbstractSTD) =
    all(get_prop(std, tr, :rate) isa Number for tr in transitions(std))
