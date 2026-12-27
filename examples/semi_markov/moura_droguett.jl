################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Mathematical formulation and numerical treatment based on transition         #
# frequency densities and quadrature methods for non-homogeneous semi-Markov   #
# processes, Moura and Droguett, Reliability Engineering & System Safety, 2009.#
#                                                                              #
# The two examples which are used to verify the semi-Markov process:           #
# 1. A component which degrades before it fails. It has a semi-analytical      #
#    solution, as no state is entered twice. The script shows the difference   #
#    for three time steps, which drops with the square of the time step.       #
# 2. An optical monitoring system for oil wells. The weights of the            #
#    transitions change over time, and the normal operation state has a        #
#    transition to itself. The probabilities after one year are compared with  #
#    those of a Monte Carlo simulation with 4.8e7 samples.                     #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")

using QuadGK

# 1. DEGRADATION ###############################################################
degrade, fail = Exponential(1000.0u"hr"), Weibull(250.0u"hr", 1.5)

"the solved diagram: 1 normal operation, 2 degraded, 3 failed"
function degradation(dt)
    std = STD()
    add_states!(std, name = ["normal operation", "degraded", "failed"], init = [1.0, 0.0, 0.0])
    add_transitions!(std, states = [(1,2), (2,3)], distr = [degrade, fail])
    return solve!(std, SemiMarkovProcess(); tsim = 4500.0u"hr", dt)
end

"the semi-analytical probability of each state at time `t`"
function analytical(t)
    p1 = _MSS.ccdf(degrade, t)
    p2 = iszero(t) ? 0.0 : quadgk(x -> _MSS.pdf(degrade, x) * _MSS.ccdf(fail, t - x), zero(t), t, rtol=1e-10)[1]
    return [p1, p2, 1 - p1 - p2]
end

points    = collect(0.0:50.0:4500.0) .* u"hr"
reference = reduce(hcat, analytical.(points))
styles    = [:solid, :dash, :dot]
fig_a = plot(; PAPER..., xlabel = "time [hr]", ylabel = "probability [-]", legend = :right)
for s in 1:3 plot!(fig_a, ustrip.(points), reference[s, :]; color = :black, linestyle = styles[s], label = ["normal operation", "degraded", "failed"][s]) end
fig_b = plot(; PAPER..., xlabel = "time [hr]", ylabel = "difference [-]", yscale = :log10, legend = :bottomright)

rows = Any[]
println("1. degradation\n  time step [hr]   largest difference")
for (n, dt) in enumerate((50.0, 10.0, 2.0))
    std  = degradation(dt * u"hr")
    step = round(Int, 50.0 / dt)
    diff = [maximum(abs(probability(std, s)[(k-1) * step + 1] - reference[s, k]) for s in 1:3) for k in eachindex(points)]
    plot!(fig_b, ustrip.(points)[2:end], diff[2:end]; color = :black, linestyle = styles[n], label = "time step of $dt hr")
    push!(rows, ("degradation largest difference", "dt = $dt hr", sig(maximum(diff)), ""))
    @printf("  %14.1f   %18.2e\n", dt, maximum(diff))
end
write_figure(@__DIR__, "fig_degradation.pdf", plot(fig_a, fig_b, layout = (2, 1), size = (600, 560)))

# 2. OPTICAL MONITORING SYSTEM #################################################
names = ["normal operation", "reinstallation", "restoration", "halted"]
std = STD()
add_states!(std, name = names, init = [1.0, 0.0, 0.0, 0.0])
add_transitions!(std, states = [(1,1), (1,2), (2,1), (2,3), (3,1), (3,4)],
                      distr  = [Exponential(10000.0u"hr", t -> -0.00004u"hr^-1" * t + 0.6),
                                Weibull(150.0u"hr", 1.36, t -> 0.00004u"hr^-1" * t + 0.4),
                                Exponential(20.0u"hr", 0.82),
                                LogNormal(2.5u"hr", 0.25u"hr", 0.18),
                                Exponential(20.0u"hr", 0.62),
                                LogNormal(4.0u"hr", 0.4u"hr", 0.38)])
solve!(std, SemiMarkovProcess(), tsim = 8760.0u"hr", dt = 4.0u"hr")

monte_carlo = [0.884151, 0.0037098, 0.0012432, 0.110896]
println("\n2. optical monitoring system, after one year\n  state               script   Monte Carlo")
for s in 1:4
    push!(rows, ("monitoring system", names[s], sig(probability(std, s)[end]), monte_carlo[s]))
    @printf("  %-16s %9.6f %13.6f\n", names[s], probability(std, s)[end], monte_carlo[s])
end
write_csv(@__DIR__, "tab_results.csv", ("example", "quantity", "script", "monte_carlo"), rows)

time = time_of(std, u"hr")
write_figure(@__DIR__, "fig_monitoring_system.pdf", plot(
    plot(time, probability(std, 1); PAPER..., color = :black, label = names[1], ylabel = "probability [-]", xlabel = "time [hr]"),
    plot(time, [probability(std, 2) probability(std, 3) probability(std, 4)]; PAPER..., color = :black, linestyle = [:solid :dash :dot],
         label = reshape(names[2:4], 1, :), ylabel = "probability [-]", xlabel = "time [hr]", legend = :topleft),
    layout = (2, 1), size = (600, 560)))
