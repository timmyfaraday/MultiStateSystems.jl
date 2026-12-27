################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# The model that both papers on the protection of LVDC systems share:          #
# - the short-circuit in a feeder, i.e., a capacitor which discharges through  #
#   the resistance and the inductance of the cable,                            #
# - the probability that a protection device clears the fault before the       #
#   voltage of the dc bus drops below its minimum, and                         #
# - the state-transition diagram of a feeder.                                  #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

# SHORT-CIRCUIT ################################################################
# all values in SI units: V, A, F, m, s
const V_DC, V_MIN, I_MAX, I2T = 750.0, 637.5, 200.0, 5000.0
const R_CABLE, L_CABLE = 3.08e-3, 2.94e-7

"""
    fault(x; Cb)

The current `i`, the bus voltage `v`, and the integral `i2t` of the squared
current as function of time, for a short-circuit at a distance `x` from a bus
with capacitance `Cb`. The time `t_end` is that at which the current first
returns to zero.
"""
function fault(x; Cb)
    R, L = 2 * R_CABLE * x, 2 * L_CABLE * x
    α    = R / (2 * L)
    β    = sqrt(complex(α^2 - 1 / (L * Cb)))            # imaginary if underdamped
    a, b = -α + β, -α - β
    k    = V_DC / (L * (a - b))
    E(s, t) = (exp(s * t) - 1) / s                      # integral of exp(s t)
    return (i     = t -> real(k * (exp(a * t) - exp(b * t))),
            v     = t -> V_DC - real(k * (E(a, t) - E(b, t))) / Cb,
            i2t   = t -> real(k^2 * (E(2a, t) - 2 * E(a + b, t) + E(2b, t))),
            t_end = isreal(β) ? Inf : π / imag(β),
            t_max = isreal(β) ? log(real(b / a)) / real(a - b) : atan(imag(β) / α) / imag(β))
end

"the time in the interval `(lo, hi)` at which the increasing function `f` becomes positive, `Inf` if it does not"
function crossing(f, lo, hi)
    if isinf(hi)
        hi = 1e-6
        while f(hi) < 0
            hi *= 2
            hi > 1e3 && return Inf
        end
    end
    f(hi) < 0 && return Inf
    while hi - lo > 1e-12 * hi
        mid = (lo + hi) / 2
        f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return hi
end

# TIMELY FAULT CLEARANCE PROBABILITY ###########################################
# delay between the trigger and the interruption of a circuit breaker
const DELAY = Dict("SSCB" => 11e-6, "HCB" => 1.1e-3, "MCB" => 5.1e-3)

"""
    clearance(device, x; Cb, Vmin)

The probability that the `device` clears a fault at a distance `x` before the
voltage of the bus drops below `Vmin`. Multiple devices are joined by a plus,
e.g., `"fuse+MCB"`, and interrupt the fault independently of each other.
"""
function clearance(device, x; Cb, Vmin=V_MIN)
    occursin("+", device) && return 1 - prod(1 - clearance(d, x; Cb, Vmin) for d in split(device, "+"))
    f = fault(x; Cb)
    τ = crossing(t -> Vmin - f.v(t), 0.0, f.t_end)
    # a fuse triggers on the I²t-value, a circuit breaker on the current
    t = device == "fuse" ? crossing(t -> f.i2t(t) - I2T, 0.0, f.t_end) :
                           crossing(t -> f.i(t) - I_MAX, 0.0, f.t_max) + DELAY[device]
    isinf(t) && return 0.0
    return _MSS.cdf(LogNormal(log(t)u"s", 0.05u"s"), τ * u"s")
end

"the clearance probability of a fault in the cable, uniform over its length `L`, and of one in the converter at its end"
function clearance_feeder(device, L; N=400, kwargs...)
    return (cable     = sum(clearance(device, (n - 0.5) / N * L; kwargs...) for n in 1:N) / N,
            converter = clearance(device, L; kwargs...))
end

# STATE-TRANSITION DIAGRAM #####################################################
# Rate of the random cable failures. Both papers print 7.43e-4 1/yr/km, yet their
# figures follow from 7.43e-2 1/yr/km, i.e., 7.43e-5 1/yr/m: only this value gives
# the range of the state probabilities in Figs. 12 and 13 of the first paper.
const RANDOM = 7.43e-2u"1/yr/km"

"""
    feeder(ρ, L; repair, recovery, Pp, converter)

The solved diagram of a feeder with length `L` [m] and clearance probabilities
`ρ`. A failure of the cable, either random or through wear-out, or of the
converter leads to one of three states:
2. the fault is cleared in time,
3. the fault is cleared, but too late, and the voltage of the bus dips,
4. the protection of the feeder fails with probability `Pp`, and all other
   protection devices of the bus operate.
In states 3 and 4 the bus is unavailable until it is recovered. The recovery
takes hours and the repair days, so that both are considered to start
together: the probability of an unavailable bus follows from `state_conv`.

As in the papers, each of the `n` failures has a weight of `1/n`.

Returns the probability of each state `s1` to `s6` in the papers, and the
frequencies `f2`, `f3` and `f5` at which the states 2, 3 and 5 are entered.
"""
function feeder(ρ, L; repair, recovery, Pp=0.0, converter=true, λ=RANDOM, tsim=25.0u"yr", dt=0.5u"d")
    failures = Any[(w -> Exponential(1 / (λ * L * u"m") |> u"yr", w), ρ.cable, repair.cable),
                   (w -> Weibull(21.0u"yr", 3.51, w), ρ.cable, repair.cable)]
    converter && push!(failures, (w -> Weibull(15.0u"yr", 3.81, w), ρ.converter, repair.converter))
    n = length(failures)

    std = STD()
    add_state!(std, name = "available", power = Inf * u"MW", init = 1.0)
    for (k, (distr, p, rep)) in enumerate(failures)
        add_states!(std, name = ["timely", "untimely", "refusal"], power = zeros(3)u"MW", init = zeros(3))
        weights = (p * (1 - Pp), (1 - p) * (1 - Pp), Pp) ./ n
        for (m, w) in enumerate(weights)
            s = 3 * (k - 1) + m + 1
            add_transitions!(std, states = [(1, s), (s, 1)], distr = [distr(w), rep])
    end end
    solve!(std, SemiMarkovProcess(); tsim, dt)

    total(key, m) = sum(_MSS.get_prop(std, 3 * (k - 1) + m + 1, key) for k in 1:n)
    down(m, dst)  = sum(_MSS.state_conv(dst, std, 3 * (k - 1) + m + 1) for k in 1:n)
    s3, s5 = down(2, recovery[1]), down(3, recovery[2])
    per_year(h) = ustrip.(u"yr^-1", h)
    return (time = _MSS.get_prop(std, :time), s1 = probability(std, 1), s2 = total(:prob, 1),
            s3 = s3, s4 = total(:prob, 2) .- s3, s5 = s5, s6 = total(:prob, 3) .- s5,
            f2 = per_year(total(:h, 1)), f3 = per_year(total(:h, 2)), f5 = per_year(total(:h, 3)))
end
