################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# The Impact of Protection Devices on the Availability of Low-Voltage Direct   #
# Current Microgrids, Emmers, Van Acker, Ravyts, Driesen, Reliability          #
# Engineering & System Safety.                                                 #
#                                                                              #
# A dc bus is fed by an active front-end and supplies feeders of 100 m, each   #
# with a converter at its end. The feeders are protected by a solid-state      #
# (SSCB), hybrid (HCB) or mechanical circuit breaker (MCB), or by a fuse. A    #
# fault that is not cleared in time takes down the bus. The script reproduces  #
# - the short-circuit current, voltage and I²t-value, Figs. 5 to 7,            #
# - the clearance probabilities, Table 4, and their sensitivity to the bus     #
#   capacitance, the feeder length and the minimum voltage, Figs. 17 to 19,    #
# - the state probabilities of a feeder, Figs. 10 to 13, and                   #
# - the availability of the bus, Figs. 14 to 16, and                           #
# - the state probabilities for given clearance probabilities, Figs. 20 to 23. #
#                                                                              #
# Results, the clearance probability for a fault in the cable / converter [%]: #
#                                                                              #
#              script           paper                                          #
#   SSCB       100.0 / 100.0    100.0 / 100.0                                  #
#   HCB         79.6 / 100.0     80.0 / 100.0                                  #
#   MCB          1.7 /  45.1      1.9 /  45.0                                  #
#   fuse       100.0 / 100.0    100.0 / 100.0                                  #
#                                                                              #
# Differences from the paper:                                                  #
# - The paper averages the clearance probability over the cable in steps of    #
#   one meter, which includes the fault at its end. The script uses 400 steps, #
#   and evaluates each step at its middle.                                     #
# - The rate of the random cable failures, see faults.jl.                      #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")
include("faults.jl")

const CB = 50e-3                                                                # capacitance of the dc bus [F]
devices  = ["MCB", "fuse", "HCB", "SSCB"]
styles   = Dict("MCB" => :solid, "fuse" => :dot, "HCB" => :dash, "SSCB" => :dashdot)

# FIGS. 5 TO 7 #################################################################
t = range(1e-6, 10e-3, length=1000)
faults = [(x, fault(x; Cb = CB)) for x in (50, 70, 90)]
"draw the property `key` of the faults at 50, 70 and 90 m, with its `limit`"
function draw_fault(key, limit, ylabel; kwargs...)
    plt = plot(; PAPER..., xlabel = "time [ms]", ylabel, size = (600, 300), legend = :topright, yformatter = :plain, kwargs...)
    for ((x, f), color) in zip(faults, (:black, :gray50, :gray75))
        plot!(plt, 1e3 .* t, getfield(f, key).(t); color, label = "$x m")
    end
    return hline!(plt, [limit]; color = :red, linestyle = :dash, label = "limit")
end
write_figure(@__DIR__, "fig_5.pdf", draw_fault(:i, I_MAX, "current [A]"))
write_figure(@__DIR__, "fig_6.pdf", draw_fault(:v, V_MIN, "voltage [V]"))
write_figure(@__DIR__, "fig_7.pdf", draw_fault(:i2t, I2T, raw"$I^2t$ [A$^2$s]", ylims = (0, 2e4), legend = :topleft))

# TABLE 4 ######################################################################
ρ     = Dict(d => clearance_feeder(d, 100; Cb = CB) for d in devices)
paper = Dict("SSCB" => (100.0, 100.0), "HCB" => (80.0, 100.0), "MCB" => (1.9, 45.0), "fuse" => (100.0, 100.0))
write_csv(@__DIR__, "tab_4.csv", ("device", "cable_percent", "converter_percent", "paper_cable", "paper_converter"),
    [(d, sig(100 * ρ[d].cable), sig(100 * ρ[d].converter), paper[d]...) for d in devices])
println("\ndevice   cable [%]  paper   converter [%]  paper")
for d in devices
    @printf("%-7s %10.1f %6.1f %15.1f %6.1f\n", d, 100 * ρ[d].cable, paper[d][1], 100 * ρ[d].converter, paper[d][2])
end

# FIGS. 17 TO 19 ###############################################################
"draw the clearance probability of the `devices` over `x`, where `f(device, x)` returns that of the cable and converter"
function sensitivity(f, x, devices=devices; kwargs...)
    plt = plot(; PAPER..., ylabel = "fault clearance probability [-]", size = (600, 400), legend = :outerright, kwargs...)
    for d in devices
        val = [f(d, xi) for xi in x]
        plot!(plt, x, getfield.(val, :cable); color = :black, linestyle = styles[d], label = "$d cable")
        plot!(plt, x, getfield.(val, :converter); color = :gray60, linestyle = styles[d], label = "$d converter")
    end
    return plt
end
write_figure(@__DIR__, "fig_17.pdf", sensitivity((d, C) -> clearance_feeder(d, 100; Cb = C, N = 100), 10 .^ range(-4.5, 0, length=120);
    xscale = :log10, xlabel = "bus capacitance [F]"))
write_figure(@__DIR__, "fig_18.pdf", sensitivity((d, L) -> clearance_feeder(d, L; Cb = CB, N = 100), range(1, 200, length=120);
    xlabel = "feeder length [m]"))
write_figure(@__DIR__, "fig_19.pdf", sensitivity((d, V) -> clearance_feeder(d, 100; Cb = CB, Vmin = V, N = 100), range(225, 637.5, length=80),
    ["MCB", "HCB"]; xlabel = "minimum voltage threshold [V]"))

# FIGS. 10 TO 13 ###############################################################
repair   = (cable = LogNormal(log(14)u"d", 0.03u"d"), converter = LogNormal(log(14)u"d", 0.03u"d"))
recovery = (LogNormal(log(2)u"hr", 0.5u"hr"), LogNormal(log(2)u"hr", 0.5u"hr"))
solve_feeder(ρ) = feeder(ρ, 100; repair, recovery)

F    = Dict(d => solve_feeder(ρ[d]) for d in devices)
time = ustrip.(u"yr", F["MCB"].time)
idx  = 60:40:length(time)                                                       # after the first repairs

"draw the `values`, `label => (values, style)`, over time"
function draw(values; kwargs...)
    plt = plot(; PAPER..., xlabel = "time [yr]", ylabel = "state probability [-]", size = (600, 340), legend = :outerright, kwargs...)
    for (label, val, style, color) in values
        plot!(plt, time[idx], val[idx]; linestyle = style, color, label)
    end
    return plt
end
for (n, key) in ((10, :s1), (11, :s2), (12, :s3), (13, :s4))
    # the clearance probability of the SSCB is one up to the machine precision
    shown  = n in (12, 13) ? ["MCB", "HCB", "fuse"] : devices
    values = [(d, F[d][key], styles[d], :black) for d in shown]
    write_figure(@__DIR__, "fig_$n.pdf", n == 10 ? draw(values; yformatter = :plain) : draw(values; yscale = :log10))
end

# FIGS. 14 TO 16 ###############################################################
"the availability of a bus with `n` feeders `f`, eq. (12)"
function bus(f, n)
    std = solvedSTD(prob = [1 .- f.s3, f.s3], power = [1.0u"MW", 0.0u"MW"], time = f.time)
    ntw = Network()
    add_source!(ntw, node = 1, std = solvedSTD(prob = [1.0], power = [1.0u"MW"]))
    add_components!(ntw, edge = [(k, k+1) for k in 1:n], std = fill(std, n))
    add_user!(ntw, node = n + 1)
    solve!(ntw)
    ugf = ntw.usr[1][:ugf]
    return ugf.prb[findfirst(>(0.0u"MW"), ugf.val)]
end
ylabel, yformatter = "dc bus availability [-]", :plain
write_figure(@__DIR__, "fig_14.pdf", draw([(d, bus(F[d], 2), styles[d], :black) for d in ("MCB", "HCB")]; ylabel, yformatter))
feeders = (1, 5, 10, 15, 20)
buses   = Dict(d => [bus(F[d], n) for n in feeders] for d in ("MCB", "HCB"))
for (n, d) in ((15, "MCB"), (16, "HCB"))
    write_figure(@__DIR__, "fig_$n.pdf", draw([("$k feeders", buses[d][m], (:solid, :dash, :dot, :dashdot, :dashdotdot)[m], :black)
                                               for (m, k) in enumerate(feeders)]; ylabel, yformatter))
end
write_csv(@__DIR__, "tab_bus.csv", ("feeders", "minimum_availability_MCB", "minimum_availability_HCB"),
    [(k, sig(minimum(buses["MCB"][m]), 9), sig(minimum(buses["HCB"][m]), 9)) for (m, k) in enumerate(feeders)])
println("\nfeeders   lowest availability of the bus: MCB         HCB")
for (m, k) in enumerate(feeders) @printf("%7d %41.7f %11.7f\n", k, minimum(buses["MCB"][m]), minimum(buses["HCB"][m])) end

# TABLE 6 AND FIGS. 20 TO 23 ###################################################
table_6 = [(cable = 0.0, converter = 0.0), (cable = 0.2, converter = 0.9999), (cable = 0.4, converter = 1.0),
           (cable = 0.6, converter = 1.0), (cable = 0.8, converter = 1.0), (cable = 1.0, converter = 1.0)]
six = solve_feeder.(table_6)
for (n, key) in ((20, :s1), (21, :s2), (22, :s3), (23, :s4))
    write_figure(@__DIR__, "fig_$n.pdf", draw([("L$k", f[key], (:solid, :dash, :dot, :dashdot, :dashdotdot, :solid)[k], k == 6 ? :gray60 : :black)
                                               for (k, f) in enumerate(six)]; yformatter = :plain))
end
