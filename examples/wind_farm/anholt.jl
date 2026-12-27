################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Analytical Model for Availability Assessment of Large-Scale Offshore Wind    #
# Farms Including Their Collector System, § III: Case study.                   #
#                                                                              #
# The Anholt wind farm has 111 wind turbines of 3.6 MW in twelve feeders. Its  #
# output is determined for three scenarios: (1) fully reliable, (2) with the   #
# reliability of the wind turbines, and (3) with that of the cables as well.   #
# The script reproduces                                                        #
# - the clusters of the wind turbine output, Table I,                          #
# - the expected energy not served over the number of clusters, Fig. 6,        #
# - the generation ratio availability, Fig. 7,                                 #
# - the probability distributions of the output, Figs. 8 and 9, and            #
# - the effect of modeling each failure mode as a state, rather than using a   #
#   single failed state with the average failure and repair rate, Fig. 10.     #
#                                                                              #
# Results, for eight clusters:                                                 #
#                                                                              #
#                                              script    paper                 #
#   GRA for a ratio of 95 %, scenario 3        85.9 %    85.9 % (*)            #
#   start of the impact on GRA, scenario 2     95 %      96.4 %                #
#   start of the impact on GRA, scenario 3     75 %      74.7 %                #
#   EENS due to the cables [GWh/yr]            19.72     19.89                 #
#   EENS due to the wind turbines [GWh/yr]     7.21      3.89                  #
#                                                                              #
# (*) The GRA of the paper, 88.88 % and 76.32 % for scenario 2 and 3, includes #
# the probability of 11.12 % that there is no output because of the wind. The  #
# GRA of the package describes the network itself, as defined by eq. (22),     #
# i.e., 76.32 / 88.88 = 85.9 %.                                                #
#                                                                              #
# Differences from the paper:                                                  #
# - The EENS due to the wind turbines differs. The value of the script follows #
#   from the data as well: the unavailability of a wind turbine in Table II,   #
#   0.471 %, times the output of the wind farm, 1534 GWh/yr, is 7.2 GWh/yr.    #
# - A single failed state with the exact averages gives the same EENS. With the#
#   rounded averages of the paper, the difference is 0.13 MWh/yr for the wind  #
#   turbines, against 3.2 MWh/yr in the paper.                                 #
# - The paper clusters the output with k-means from a random start. The script #
#   starts from equally spaced centers, so that the result is reproducible.    #
# - The scripts of the package up to v0.3.1 swapped the labels of the clusters #
#   if k-means did not return these in ascending order.                        #
################################################################################
# Authors: Tom Van Acker, Gayan Abeynayake                                     #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")

using DelimitedFiles

"the rows of the comma-separated file `name` in the folder `data`"
read_data(name) = readdlm(joinpath(@__DIR__, "data", name), ',', skipstart=1)

# WIND TURBINE OUTPUT, § II-B1 #################################################
"""
    cluster(x, K) -> centers, labels

Cluster the wind turbine output `x` in `K` ascending levels: no output, rated
output, and `K-2` centers in between which follow from k-means.
"""
function cluster(x, K)
    rated   = maximum(x)
    centers = [(k - 0.5) / (K-2) * rated for k in 1:K-2]
    labels  = zeros(Int, length(x))
    while true
        labels .= [argmin(abs.(centers .- xi)) for xi in x]
        next    = [sum(x[labels .== k]) / count(==(k), labels) for k in 1:K-2]
        next ≈ centers && break
        centers = next
    end
    labels .+= 1
    labels[x .== 0.0]   .= 1
    labels[x .== rated] .= K
    return [0.0; centers; rated], labels
end

"the state-transition diagram of the wind turbine output for `K` clusters"
function wind_std(x, K)
    power, labels = cluster(x, K)
    # number of transitions over the time spent in the state, for samples of 10 min
    count_  = zeros(K, K)
    for n in 1:length(x)-1 count_[labels[n], labels[n+1]] += 1 end
    rate    = count_ ./ (sum(count_, dims=2) .* 10.0u"minute") .|> u"hr^-1"

    std = STD()
    add_states!(std, power = power .* u"MW")
    add_transitions!(std, rate = rate)
    solve!(std, SteadyStateProcess())
    return std
end

# RELIABILITY, § II-B2 AND TABLES II AND III ###################################
"the solved diagram with one available state and a failed state for each `λ` and `μ`"
function failure_std(λ, μ)
    N   = length(λ)
    std = STD()
    add_states!(std, power = [Inf; zeros(N)] .* u"MW")
    add_transitions!(std, states = [(1, n+1) for n in 1:N], rate = λ)
    add_transitions!(std, states = [(n+1, 1) for n in 1:N], rate = μ)
    solve!(std, SteadyStateProcess())
    return std
end
"the same with a single failed state, with the average failure and repair rate, eqs. (5) and (6)"
average_std(λ, μ) = failure_std([sum(λ)], [sum(λ) / sum(λ ./ μ)])

turbine_λ, turbine_μ = read_data("turbine.csv")[:, 2] .* u"1/yr", read_data("turbine.csv")[:, 3] .* u"1/hr"

# failure rate per length for each cross-section, and that of the two terminations
cable_λ = Dict(150 => 0.00743u"1/yr/km", 240 => 0.00743u"1/yr/km", 500 => 0.00945u"1/yr/km")
term_λ  = 0.00168u"1/yr"
cable_rates(length, section) =
    ([cable_λ[section] * length * u"km" |> u"yr^-1", term_λ, term_λ],
     [0.0006944u"1/hr", 0.000926u"1/hr", 0.000926u"1/hr"])

# NETWORK, FIG. 5 ##############################################################
feeders = read_data("feeders.csv")

"""
    wind_farm(wind; turbine, cable)

The solved network of the wind farm for the wind turbine output `wind`. The
functions `turbine` and `cable` give the diagram for given failure and repair
rates, `nothing` stands for fully reliable.
"""
function wind_farm(wind; turbine=nothing, cable=nothing)
    wtr = Network()
    add_user!(wtr, node = 1)
    add_source!(wtr, node = 2, std = wind, dep = true)
    isnothing(turbine) ? add_component!(wtr, edge = (2,1)) :
                         add_component!(wtr, edge = (2,1), std = turbine(turbine_λ, turbine_μ))

    farm = Network()
    add_user!(farm, node = 1, ind = [:EENS, :GRA])
    for f in 1:12
        rows  = feeders[feeders[:, 1] .== f, :]
        edges = tuple.(Int.(rows[:, 2]), Int.(rows[:, 3]))
        feeder = Network()
        add_user!(feeder, node = 1)
        add_sources!(feeder, node = first.(edges), ntw = (wtr, 1))
        isnothing(cable) ? add_components!(feeder, edge = edges) :
            add_components!(feeder, edge = edges,
                std = [cable(cable_rates(rows[n, 4], Int(rows[n, 5]))...) for n in eachindex(edges)])
        add_source!(farm, node = 1, ntw = (feeder, 1))
    end
    return solve!(farm).usr[1]
end

GWh(x) = ustrip(u"GW*hr", x)

# TABLE I ######################################################################
x = Float64.(read_data("anholt.csv")[:, 2])
seven = wind_std(x, 7)
write_csv(@__DIR__, "tab_1.csv", ("cluster", "power_MW", "probability"),
    [(n, sig(ustrip(u"MW", _MSS.get_prop(seven, n, :power)), 4), sig(probability(seven, n))) for n in 1:7])

# FIG. 6 #######################################################################
names    = ["fully reliable" "wind turbines" "wind turbines and cables"]
settings = [(;), (; turbine = failure_std), (; turbine = failure_std, cable = failure_std)]

clusters = 3:15
eens = [GWh(wind_farm(wind_std(x, K); setting...)[:EENS]) for K in clusters, setting in settings]
fig_6 = plot(clusters, eens; PAPER..., marker = [:circle :square :diamond], color = :black, markercolor = :white, label = names,
             xlabel = "number of wind speed clusters [-]", ylabel = "EENS [GWh/yr]", size = (600, 320), legend = :bottomright)
write_figure(@__DIR__, "fig_6.pdf", fig_6)
write_csv(@__DIR__, "fig_6.csv", ("clusters", "reliable_GWh", "turbines_GWh", "turbines_cables_GWh"),
    [(K, sig.(eens[n, :], 7)...) for (n, K) in enumerate(clusters)])

# FIG. 7 #######################################################################
wind   = wind_std(x, 8)
result = [wind_farm(wind; setting...) for setting in settings]
ratio  = 0:100
fig_7  = plot(ratio, reduce(hcat, 100 .* usr[:GRA] for usr in result); PAPER..., color = :black, linestyle = [:dot :dash :solid],
              label = names, xlabel = "generation ratio criterion [%]", ylabel = "GRA [%]", size = (600, 320), legend = :bottomleft)
write_figure(@__DIR__, "fig_7.pdf", fig_7)
write_csv(@__DIR__, "fig_7.csv", ("ratio_percent", "reliable", "turbines", "turbines_cables"),
    [(r, (sig(usr[:GRA][r+1]) for usr in result)...) for r in ratio])

# FIGS. 8 TO 10 ################################################################
"the probability of each output [MW], those of `a` minus those of `b` if given"
function distribution(a, b=nothing)
    prob = Dict(round(ustrip(u"MW", v), digits=4) => p for (v, p) in zip(a[:ugf].val, a[:ugf].prb))
    isnothing(b) || for (v, p) in distribution(b) prob[v] = get(prob, v, 0.0) - p end
    return prob
end
function draw(prob, limit; kwargs...)
    prob = sort!([v => p for (v, p) in prob if abs(p) >= limit])
    return scatter(first.(prob), last.(prob); PAPER..., color = :white, markersize = 2.5, label = nothing,
                   xlabel = "power delivered at the PCC [MW]", kwargs...)
end
fig_8 = plot(draw(distribution(result[2]), 1e-5, ylabel = "p [-]", title = "(a) wind turbines"),
             draw(distribution(result[3]), 1e-5, ylabel = "p [-]", title = "(b) wind turbines and cables"),
             layout = (2, 1), size = (600, 560))
write_figure(@__DIR__, "fig_8.pdf", fig_8)
write_figure(@__DIR__, "fig_9.pdf",
    draw(distribution(result[3], result[2]), 1e-5, ylabel = raw"$\Delta p$ [-]", size = (600, 320)))

average = [wind_farm(wind; turbine = average_std), wind_farm(wind; turbine = average_std, cable = average_std)]
# the averages of the paper, rounded to 1.954 1/yr and 0.04715 1/hr for the wind turbine
rounded(λ, μ) = failure_std([1.954u"1/yr"], [0.04715u"1/hr"])
paper = [wind_farm(wind; turbine = rounded), wind_farm(wind; turbine = rounded, cable = average_std)]
write_figure(@__DIR__, "fig_10.pdf",
    draw(distribution(result[3], paper[2]), 1e-12, ylabel = raw"$\Delta p$ [-]", size = (600, 320)))

# RESULTS ######################################################################
start(usr) = findlast(>(0.9999), usr[:GRA]) - 1
E = [GWh(usr[:EENS]) for usr in result]
rows = [("EENS fully reliable [GWh/yr]", E[1], missing),
        ("EENS due to the wind turbines [GWh/yr]", E[2] - E[1], 3.89),
        ("EENS due to the cables [GWh/yr]", E[3] - E[2], 19.89),
        ("GRA(95 %) wind turbines [%]", 100 * result[2][:GRA][96], 100.0),
        ("GRA(95 %) wind turbines and cables [%]", 100 * result[3][:GRA][96], 100 * 76.32 / 88.88),
        ("start of the impact, wind turbines [%]", start(result[2]), 96.4),
        ("start of the impact, wind turbines and cables [%]", start(result[3]), 74.7),
        ("EENS several minus single failed state, wind turbines [MWh/yr]", 1e3 * (E[2] - GWh(average[1][:EENS])), missing),
        ("the same with the rounded averages [MWh/yr]", 1e3 * (E[2] - GWh(paper[1][:EENS])), 3.2)]
write_csv(@__DIR__, "tab_results.csv", ("quantity", "script", "paper"), [(r[1], sig(r[2]), ismissing(r[3]) ? "" : sig(r[3])) for r in rows])
println("\n", rpad("eight clusters", 66), lpad("script", 9), lpad("paper", 9))
for (name, script, paper) in rows
    println(rpad(name, 66), lpad(@sprintf("%.2f", script), 9), lpad(ismissing(paper) ? "-" : @sprintf("%.2f", paper), 9))
end
