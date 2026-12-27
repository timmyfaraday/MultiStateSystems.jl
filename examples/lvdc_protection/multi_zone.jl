################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Availability of Multi-infeed Industrial LVDC Grids with Multiple Zones       #
# Considering Timely Protection, Emmers, Van Acker, Driesen, ICDCM 2025.       #
#                                                                              #
# An industrial LVDC system has two ac sources, and five load feeders on a dc  #
# bus. The bus is either a single one, or split in two zones by a solid-state  #
# circuit breaker (SSCB), with or without a cable in between. The protection   #
# of a feeder may fail, after which all devices on its bus operate. The script #
# reproduces                                                                   #
# - the clearance probability of a mechanical circuit breaker (MCB) and of a   #
#   fuse over the distance to the fault, Fig. 3,                               #
# - the unavailability of a single bus for each protection device, Fig. 4, and #
#   for each probability of protection failure, Fig. 5,                        #
# - the unavailability of a split bus, Figs. 6 and 7, and                      #
# - the unavailability and the number of interruptions of a load which is      #
#   supplied by two feeders, Figs. 8 and 9.                                    #
#                                                                              #
# Differences from the paper:                                                  #
# - A protection failure in one zone propagates to the other zone if the SSCB  #
#   in between fails as well, i.e., with the probability Pp. The scripts of    #
#   the package up to v0.3.1 used 1 - Pp.                                      #
# - The fuse and MCB in series interrupt a fault independently of each other.  #
#   The former scripts took the largest of both clearance probabilities.       #
# - The frequency of the interruptions in Fig. 9 is that of the minimal cuts:  #
#   one feeder fails while the other one is unavailable, or both fail together.#
#   The former scripts used a convolution over the entire simulation, omitted  #
#   the sources of a single bus, and used the source of zone 1 for zone 2.     #
# - Fig. 6 compares the zones, of 25 mF each, with a single bus of 50 mF, as in#
#   Table I. Zone 2 is then slightly less available than the single bus during #
#   some years, as a smaller capacitance leaves less time to clear a fault. The#
#   paper finds the split bus to be better throughout, as is the case for a    #
#   single bus of 25 mF.                                                       #
# - The paper finds a similar unavailability for both systems in Fig. 8. This  #
#   holds for feeders with an SSCB. For the MCB of its caption, the dips in the#
#   voltage of the single bus dominate. The script shows both.                 #
# - The rate of the random cable failures, see faults.jl.                      #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")
include("faults.jl")

# SETTINGS, TABLES I TO III ####################################################
const A_GRID = 0.99999
length_load   = [100, 200, 150, 50, 100]                                        # feeders 1 to 5 [m]
length_source = 20
length_bridge = 200
zones         = [[1, 2], [3, 4, 5]]                                             # load feeders of each zone
single, split_ = 50e-3, 25e-3                                                   # capacitance of a single bus and of a zone [F]

repair   = (cable = LogNormal(log(14)u"d", 0.1u"d"), converter = LogNormal(log(10)u"d", 0.2u"d"))
recovery = (LogNormal(log(2)u"hr", 0.25u"hr"), LogNormal(log(20)u"hr", 0.05u"hr"))

const SOLVED = Dict{Any,Any}()
"the solved diagram of a feeder with length `L`, each one is only solved once"
solved(device, L, Cb, Pp; converter=true) = get!(SOLVED, (device, L, Cb, Pp, converter)) do
    feeder(clearance_feeder(device, L; Cb), L; repair, recovery, Pp, converter)
end
loads(device, Cb, Pp) = [solved(device, L, Cb, Pp) for L in length_load]
source(Cb, Pp)        = solved("SSCB", length_source, Cb, Pp)
bridge(Cb, Pp)        = solved("SSCB", length_bridge, Cb, Pp; converter=false)

time = ustrip.(u"yr", source(single, 0.0).time)

# SYSTEM, EQS. (5) TO (7) ######################################################
"a component which is unavailable with probability `U`"
component(U) = solvedSTD(prob = [1 .- U, U], power = [Inf, 0.0]u"MW", time = collect(time .* u"yr"))
"the probability that a feeder itself is unavailable, while its bus is available"
down(f) = f.s2 .+ f.s4 .+ f.s6
"the probability that a feeder takes down its bus"
trip(f) = f.s3 .+ f.s5

grid = solvedSTD(prob = [A_GRID, 1 - A_GRID], power = [1.0, 0.0]u"MW")

"the unavailability of each user in the network `ntw`"
unavailability(ntw) = [usr[:ugf].prb[findfirst(iszero, usr[:ugf].val)] for usr in ntw.usr]

"""
    single_bus(device; Pp)

The unavailability of the bus, of a load at each feeder, and of a load which is
supplied by the feeders 2 and 4, for load feeders protected by the `device`.
"""
function single_bus(device; Pp=0.0)
    L, S = loads(device, single, Pp), source(single, Pp)
    ntw  = Network()
    add_sources!(ntw, node = [1, 2], std = grid)
    add_components!(ntw, edge = [(1,3), (2,3)], std = component(down(S)))
    add_component!(ntw, node = 3, std = component(sum(trip, L) .+ 2 .* trip(S)))
    add_components!(ntw, edge = [(3, 3+n) for n in 1:5], std = [component(down(f)) for f in L])
    add_components!(ntw, edge = [(5,9), (7,9)])
    add_users!(ntw, node = 3:9)
    U = unavailability(solve!(ntw))
    return (bus = U[1], loads = U[2:6], AB = U[7])
end

"""
    split_bus(device; Pp, breakers)

The same for a split bus. The `breakers` are the zones at whose side there is an
SSCB in the 200 m cable between both zones, `nothing` stands for a single SSCB
without cable.
"""
function split_bus(device; Pp=0.0, breakers=nothing)
    L, S = loads(device, split_, Pp), source(split_, Pp)
    U    = [sum(trip, L[zones[z]]) .+ trip(S) for z in 1:2]
    # protection failure in the other zone, while all breakers in between fail
    n    = isnothing(breakers) ? 1 : length(breakers)
    far  = [sum(f.s5 for f in L[zones[3-z]]) .+ S.s5 for z in 1:2]
    U    = [U[z] .+ Pp^n .* far[z] for z in 1:2]
    if !isnothing(breakers)
        B = bridge(split_, Pp)
        # a cable that cannot be isolated from a zone takes it down until its repair
        U = [U[z] .+ (z in breakers ? trip(B) : 1 .- B.s1) for z in 1:2]
    end
    ntw = Network()
    add_sources!(ntw, node = [1, 2], std = grid)
    add_components!(ntw, edge = [(1,3), (2,4)], std = component(down(S)))
    add_components!(ntw, node = [3, 4], std = component.(U))
    if isnothing(breakers)
        add_bidirectional_component!(ntw, edge = (3,4))
    else
        add_bidirectional_component!(ntw, edge = (3,4), std = component(down(bridge(split_, Pp))))
    end
    add_components!(ntw, edge = [(3,5), (3,6), (4,7), (4,8), (4,9)], std = [component(down(f)) for f in L])
    add_components!(ntw, edge = [(6,10), (8,10)])
    add_users!(ntw, node = 3:10)
    V = unavailability(solve!(ntw))
    return (zones = V[1:2], loads = V[3:7], AB = V[8])
end

# FIGURES ######################################################################
idx = 60:40:length(time)
"draw the unavailabilities `label => values` on a logarithmic scale"
function draw(values; kwargs...)
    plt = plot(; PAPER..., xlabel = "time [yr]", ylabel = "dc bus unavailability [-]", yscale = :log10, size = (600, 340),
               legend = :outertop, legend_columns = 2, kwargs...)
    for ((label, val), style) in zip(values, (:solid, :dash, :dot, :dashdot, :dashdotdot))
        plot!(plt, time[idx], val[idx]; color = :black, linestyle = style, label)
    end
    return plt
end

x = 1:200
write_figure(@__DIR__, "icdcm_fig_3.pdf", plot(x, [clearance(d, xi; Cb = single) for xi in x, d in ("MCB", "fuse")]; PAPER...,
    color = :black, linestyle = [:solid :dash], label = ["MCB" "fuse"], xlabel = "fault distance [m]",
    ylabel = "fault clearance probability [-]", size = (600, 300), legend = :right))

devices = ["MCB", "fuse", "fuse+MCB", "SSCB"]
fig_4 = [d => single_bus(d).bus for d in devices]
write_figure(@__DIR__, "icdcm_fig_4.pdf", draw(fig_4))

failure = [0.01, 0.001, 0.0001, 0.0]
fig_5 = ["Pp = $Pp" => single_bus("SSCB"; Pp).bus for Pp in failure]
write_figure(@__DIR__, "icdcm_fig_5.pdf", draw(fig_5))

one, two = single_bus("MCB"; Pp = 0.001), split_bus("MCB"; Pp = 0.001)
fig_6 = ["single bus" => one.bus, "zone 1" => two.zones[1], "zone 2" => two.zones[2]]
write_figure(@__DIR__, "icdcm_fig_6.pdf", draw(fig_6))

options = ["200 m, SSCB at zone 1" => [1], "200 m, SSCB at zone 2" => [2], "200 m, SSCB at both" => [1, 2]]
cables  = [name => split_bus("MCB"; Pp = 0.001, breakers) for (name, breakers) in options]
fig_7   = [["single bus" => one.bus; "split bus, 0 m" => two.zones[z]; [name => res.zones[z] for (name, res) in cables]] for z in 1:2]
write_figure(@__DIR__, "icdcm_fig_7a.pdf", draw(fig_7[1], title = "zone 1"))
write_figure(@__DIR__, "icdcm_fig_7b.pdf", draw(fig_7[2], title = "zone 2"))

other = single_bus("SSCB"; Pp = 0.001), split_bus("SSCB"; Pp = 0.001)
fig_8 = ["single bus, MCB" => one.AB, "split bus, MCB" => two.AB, "single bus, SSCB" => other[1].AB, "split bus, SSCB" => other[2].AB]
write_figure(@__DIR__, "icdcm_fig_8.pdf", draw(fig_8, ylabel = "load unavailability [-]"))

# FIG. 9 #######################################################################
"the frequency at which a feeder takes down its bus"
trips(f) = f.f3 .+ f.f5
"the frequency at which a load is interrupted that is supplied by the feeders 2 and 4"
function interruptions(L, S, Pp, U; split)
    if split
        # each side fails on its own, or together through the failure of the breaker in between
        side  = [sum(trips, L[zones[z]]) .+ trips(S) .+ L[2z].f2 for z in 1:2]
        joint = Pp .* (sum(f -> f.f5, L) .+ 2 .* S.f5)
        return side[1] .* U[4] .+ side[2] .* U[2] .+ joint
    else
        return sum(trips, L) .+ 2 .* trips(S) .+ L[2].f2 .* down(L[4]) .+ L[4].f2 .* down(L[2])
    end
end
single_f(d, U) = interruptions(loads(d, single, 0.001), source(single, 0.001), 0.001, U; split = false)
split_f(d, U)  = interruptions(loads(d, split_, 0.001), source(split_, 0.001), 0.001, U; split = true)
fig_9 = ["single bus, MCB" => single_f("MCB", one.loads), "split bus, MCB" => split_f("MCB", two.loads),
         "single bus, SSCB" => single_f("SSCB", other[1].loads), "split bus, SSCB" => split_f("SSCB", other[2].loads)]
write_figure(@__DIR__, "icdcm_fig_9.pdf", draw(fig_9, ylabel = "interruptions [1/yr]"))

# RESULTS ######################################################################
at(val, t) = val[argmin(abs.(time .- t))]
rows = [(replace("$fig $name", "," => ""), (sig(at(val, t)) for t in (5, 10, 15, 25))...) for (fig, values) in
        ("Fig. 4" => fig_4, "Fig. 5" => fig_5, "Fig. 6" => fig_6, "Fig. 7a" => fig_7[1], "Fig. 7b" => fig_7[2], "Fig. 8" => fig_8, "Fig. 9" => fig_9)
        for (name, val) in values]
write_csv(@__DIR__, "icdcm_results.csv", ("quantity", "5_yr", "10_yr", "15_yr", "25_yr"), rows)
println("\n", " "^40, "5 yr      10 yr      15 yr      25 yr")
for row in rows @printf("%-34s %10.2e %10.2e %10.2e %10.2e\n", row...) end
