################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# A semi-Markovian approach to evaluate the availability of low voltage direct #
# current systems with integrated battery storage, § 4: Results.               #
#                                                                              #
# An industrial LVDC system is fed by the ac grid, through an ac/dc converter, #
# and by a battery, through a dc/dc converter. It supplies two loads, each     #
# through an inverter. The power electronics wear out, i.e., their failure     #
# follows a Weibull distribution, and their repair a log-normal distribution.  #
# The script reproduces                                                        #
# - the availability of all components, Figs. 11 to 13 and 16 to 22,           #
# - the transition rates of the dc/dc converter, Fig. 14,                      #
# - the availability of the dc bus, Figs. 24 to 27, and of the loads, Fig. 28, #
# each through a semi-Markov process, and through a Markov process which has   #
# exponential distributions with the same mean.                                #
#                                                                              #
# Differences from the paper:                                                  #
# - The weight of the second IGBT in the dc/dc converter, 0.5 - 0.0146/yr t,   #
#   Table 3, becomes negative after 34.2 years. The weights are limited to the #
#   range from zero to one.                                                    #
# - The paper gives the results as figures only, see tab_results.csv for the   #
#   values of this script. Its text states three results which the script      #
#   checks: the equal steady state of both processes, the overestimation by    #
#   the Markov process after 16 years for the ac/dc converter, and an error of #
#   an order of magnitude in the first decade.                                 #
# - Eq. (15) is evaluated with the unavailability of the grid one battery      #
#   reserve time earlier, and equals one before that.                          #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")

using SpecialFunctions: gamma

# SETTINGS #####################################################################
tsim, dt = 40.0u"yr", 8.0u"hr"

repair   = LogNormal(log(4)u"d", 0.3u"d")
repair_e = Exponential(exp(log(4) + 0.3^2 / 2)u"d")

"the exponential distribution with the same mean as the Weibull distribution (θ, α)"
exponential(θ, α) = Exponential(θ * gamma(1 + 1/α))

# COMPONENTS, TABLE 2 ##########################################################
wear_out = Dict("ac/dc"  => (20.00u"yr", 2.38), "inv 1"   => (19.20u"yr", 2.64), "inv 2"   => (22.10u"yr", 2.13),
                "C ac/dc" => (50.00u"yr", 5.12), "C dc/dc" => (31.65u"yr", 8.50),
                "C inv 1" => (52.00u"yr", 5.12), "C inv 2" => (60.00u"yr", 5.00))
igbt     = [(55.60u"yr", 2.31), (21.10u"yr", 3.24)]                             # those of the dc/dc converter

"a diagram with an available state and an unavailable state for each failure distribution"
function component(failures, repair)
    N   = length(failures)
    std = STD()
    add_states!(std, power = [1.0; zeros(N)] .* u"MW", init = [1.0; zeros(N)])
    for n in 1:N
        add_transitions!(std, states = [(1, n+1), (n+1, 1)], distr = [failures[n], repair])
    end
    return std
end

semi(std; tsim=tsim, dt=dt)   = solve!(std, SemiMarkovProcess(); tsim, dt)
markov(std; tsim=tsim, dt=dt) = solve!(std, MarkovProcess(); tsim, dt)

"the weight of the transition through IGBT 1 (`k = 1`) and IGBT 2 (`k = -1`), Table 3"
weight(k) = t -> clamp(0.5 + k * 0.0146u"yr^-1" * t, 0.0, 1.0)

S = Dict{String,Any}(key => semi(component([Weibull(par...)], repair)) for (key, par) in wear_out)
M = Dict{String,Any}(key => markov(component([exponential(par...)], repair_e)) for (key, par) in wear_out)

S["battery"] = semi(component([Exponential(55.0u"yr")], repair))
M["battery"] = markov(component([Exponential(55.0u"yr")], repair_e))

S["dc/dc"]   = semi(component([Weibull(igbt[1]..., weight(1)), Weibull(igbt[2]..., weight(-1))], repair))
S["dc/dc homogeneous"] = semi(component([Weibull(igbt[1]..., 0.5), Weibull(igbt[2]..., 0.5)], repair))
# both failures are equally likely, with twice the mean time to failure for each
M["dc/dc"]   = markov(component([Exponential(2 * igbt[n][1] * gamma(1 + 1/igbt[n][2])) for n in 1:2], repair_e))

time = time_of(S["ac/dc"])
A(std) = probability(std, 1)

# FIGS. 11 TO 22 ###############################################################
"draw the unavailability in the `series`, `label => values`; thinned out to 1000 points"
function draw(series, t=time; styles=[:solid, :dash, :dot, :dashdot], kwargs...)
    idx = unique(round.(Int, range(1, length(t), length=1000)))
    plt = plot(; PAPER..., xlabel = "time [yr]", ylabel = "availability [-]", size = (600, 340), legend = :outertop, legend_columns = 2, yformatter = :plain, kwargs...)
    for (n, (label, val)) in enumerate(series)
        plot!(plt, t[idx], val[idx]; color = :black, linestyle = styles[n], label = label)
    end
    return plt
end
figure(name, series...; kwargs...) = write_figure(@__DIR__, name, draw(series; kwargs...))
both(key) = ("semi-Markov" => A(S[key]), "Markov" => A(M[key]))

figure("fig_11.pdf", both("ac/dc")...)

# the ac/dc converter with an expected life of one year
short_S = semi(component([Weibull(1.0u"yr" / gamma(1 + 1/2.38), 2.38)], repair), tsim = 10.0u"yr")
short_M = markov(component([Exponential(1.0u"yr")], repair_e), tsim = 10.0u"yr")
write_figure(@__DIR__, "fig_12.pdf", draw(("semi-Markov" => A(short_S), "Markov" => A(short_M)), time_of(short_S)))

figure("fig_13.pdf", "inv 1, semi-Markov" => A(S["inv 1"]), "inv 1, Markov" => A(M["inv 1"]),
                     "inv 2, semi-Markov" => A(S["inv 2"]), "inv 2, Markov" => A(M["inv 2"]))
figure("fig_16.pdf", "time-inhomogeneous semi-Markov" => A(S["dc/dc"]),
                     "time-homogeneous semi-Markov" => A(S["dc/dc homogeneous"]), "Markov" => A(M["dc/dc"]))
for (n, key) in zip([17, 18, 19, 20, 22], ["C ac/dc", "C dc/dc", "C inv 1", "C inv 2", "battery"])
    figure("fig_$n.pdf", both(key)...)
end

long = (tsim = 100.0u"yr", dt = 1.0u"d")
long_S = semi(component([Weibull(wear_out["C dc/dc"]...)], repair); long...)
long_M = markov(component([exponential(wear_out["C dc/dc"]...)], repair_e); long...)
write_figure(@__DIR__, "fig_21.pdf", draw(("semi-Markov" => A(long_S), "Markov" => A(long_M)), time_of(long_S)))

# FIG. 14 ######################################################################
"the transition rate out of the available state for the weights `ω`, eq. (17), since the entry at time zero"
function rate(ω)
    x = (0.1:0.1:40.0)u"yr"
    f = [sum(ω[n](t) * _MSS.pdf(Weibull(igbt[n]...), t) for n in 1:2) for t in x]
    F = [sum(ω[n](t) * _MSS.cdf(Weibull(igbt[n]...), t) for n in 1:2) for t in x]
    return ustrip.(u"yr^-1", f ./ (1 .- F))
end
alone(n) = [_MSS.pdf(Weibull(igbt[n]...), t) / _MSS.ccdf(Weibull(igbt[n]...), t) for t in (0.1:0.1:40.0)u"yr"]
write_figure(@__DIR__, "fig_14.pdf", draw(("IGBT 1" => ustrip.(u"yr^-1", alone(1)), "IGBT 2" => ustrip.(u"yr^-1", alone(2)),
    "both, time-homogeneous" => rate([t -> 0.5, t -> 0.5]), "both, time-inhomogeneous" => rate([weight(1), weight(-1)])),
    collect(0.1:0.1:40.0), ylabel = "transition rate [1/yr]"))

# SYSTEM, FIG. 23 ##############################################################
A_grid = 0.9999

"a solved diagram with availability `A`"
available(A) = solvedSTD(prob = [A, 1 .- A], power = [1.0u"MW", 0.0u"MW"], time = collect(time .* u"yr"))

"""
    system(C; repair, T, capacitors)

The availability of the dc bus, of load 1 and of load 2 for the components `C`,
through the structure functions of eqs. (18) to (22). A battery reserve time
`T` of `nothing` stands for a perfect battery, and of zero for no battery.
"""
function system(C; repair, T=nothing, capacitors=true)
    grid = available(fill(A_grid, length(time)))
    ntw  = Network()
    # nodes: 1 ac grid, 2 battery, 3 dc bus without reserve time, 4 with reserve time,
    #        5 with the capacitors of the inverters, 6 dc bus, 7 load 1, 8 load 2
    add_users!(ntw, node = 6:8)
    add_source!(ntw, node = 1, std = grid)
    add_component!(ntw, edge = (1,3), std = C["ac/dc"])
    if T != 0u"d"
        add_source!(ntw, node = 2, std = C["battery"])
        add_component!(ntw, edge = (2,3), std = C["dc/dc"])
    end

    # battery reserve time, eqs. (15) and (16)
    if isnothing(T) || T == 0u"d"
        add_component!(ntw, edge = (3,4))
    else
        U   = 1 .- A_grid .* A(C["ac/dc"])
        lag = round(Int, uconvert(NoUnits, T / dt))
        add_component!(ntw, edge = (3,4), std = available([n > lag ? 1 - U[n-lag] * _MSS.ccdf(repair, T) : 1.0 for n in eachindex(U)]))
    end

    if capacitors
        add_components!(ntw, edge = [(4,5), (4,5)], std = [C["C inv 1"], C["C inv 2"]])
        add_component!(ntw, node = 5, std = C["C ac/dc"])
        add_component!(ntw, edge = (5,6), std = C["C dc/dc"])
    else
        add_components!(ntw, edge = [(4,5), (5,6)])
    end
    add_components!(ntw, edge = [(6,7), (6,8)], std = [C["inv 1"], C["inv 2"]])
    solve!(ntw)
    # the system is available if any power is delivered
    return [1 .- usr[:ugf].prb[findfirst(iszero, usr[:ugf].val)] for usr in ntw.usr]
end
bus(C; kwargs...) = system(C; capacitors = false, kwargs...)[1]

sm, mk = (; repair = repair), (; repair = repair_e)
perfect = bus(S; sm...), bus(M; mk...)
without = bus(S; sm..., T = 0u"d"), bus(M; mk..., T = 0u"d")
reserve = [bus(S; sm..., T = T) for T in (2u"d", 4u"d", 6u"d")]
total   = system(S; sm..., T = 4u"d"), system(M; mk..., T = 4u"d")

figure("fig_24.pdf", "semi-Markov" => perfect[1], "Markov" => perfect[2])
figure("fig_25.pdf", "semi-Markov" => without[1], "Markov" => without[2])
figure("fig_26.pdf", "reserve time of 2 days" => reserve[1], "4 days" => reserve[2], "6 days" => reserve[3], "no battery" => without[1])
figure("fig_27.pdf", "semi-Markov" => total[1][1], "Markov" => total[2][1])
figure("fig_28.pdf", "load 1, semi-Markov" => total[1][2], "load 1, Markov" => total[2][2],
                     "load 2, semi-Markov" => total[1][3], "load 2, Markov" => total[2][3])

# RESULTS ######################################################################
at(val, t) = val[argmin(abs.(time .- t))]
rows = Any[]
add_row!(name, s, m) = push!(rows, (name, (sig(1 - at(x, t)) for x in (s, m) for t in (5, 10, 20, 40))...))
for key in ["ac/dc", "dc/dc", "inv 1", "inv 2", "C ac/dc", "C dc/dc", "C inv 1", "C inv 2", "battery"] add_row!(key, A(S[key]), A(M[key])) end
add_row!("dc bus, perfect battery", perfect...)
add_row!("dc bus, no battery", without...)
add_row!("dc bus, 4 days", reserve[2], bus(M; mk..., T = 4u"d"))
add_row!("dc bus, all components", total[1][1], total[2][1])
add_row!("load 1", total[1][2], total[2][2])
add_row!("load 2", total[1][3], total[2][3])
write_csv(@__DIR__, "tab_results.csv", ("unavailability", ("$p $t yr" for p in ("semi-Markov", "Markov") for t in (5, 10, 20, 40))...), rows)

println("\nunavailability", " "^12, "semi-Markov: 5 yr      10 yr      20 yr      40 yr | Markov: 40 yr")
for row in rows @printf("%-34s %10.3e %10.3e %10.3e %10.3e | %10.3e\n", row[1], row[2:5]..., row[9]) end

cross = time[findfirst(n -> time[n] > 1 && A(S["ac/dc"])[n] < A(M["ac/dc"])[n], eachindex(time))]
@printf("\nMarkov overestimates the availability of the ac/dc converter from %.1f yr, paper: 16 yr\n", cross)
@printf("steady state, Fig. 12: %.6f (semi-Markov), %.6f (Markov)\n", A(short_S)[end], A(short_M)[end])
@printf("dc bus after 5 yr: the unavailability of Markov is %.1f times that of semi-Markov\n",
        (1 - at(total[2][1], 5)) / (1 - at(total[1][1], 5)))
