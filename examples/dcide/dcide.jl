################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# The availability of a system that is designed in DCIDE.                      #
#                                                                              #
# DCIDE is a tool to design dc systems, see https://dcide.app. The script reads#
# a design which is exported as a JSON file, adds the reliability data to its  #
# elements, and determines the power each load may expect. The data are chosen #
# for the illustration.                                                        #
################################################################################
# Authors: Glenn Emmers, Tom Van Acker                                         #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
# v0.4.1 - availability for the demand of the motors                           #
################################################################################

using AdditionalUnits, JSON, MultiStateSystems, Printf, Unitful

const _MSS = MultiStateSystems

json = JSON.parsefile(joinpath(@__DIR__, "data", "test.json"))

# RELIABILITY DATA #############################################################
"an element that fails after a mean time `λ` and is repaired after a mean time `μ`"
data(λ, μ) = Dict(:failure => Dict(:distr => Exponential, :λ => λ, :k => nothing),
                  :repair  => Dict(:distr => Exponential, :μ => μ, :σ => nothing))

availability = Dict("GRID-1" => Dict(:A => 0.9999),                             # a constant availability
                    "U-1"    => data(20.0u"yr", 5.0u"hr"),
                    "U-2"    => data(21.0u"yr", 5.0u"hr"),
                    "U-3"    => data(22.0u"yr", 5.0u"hr"),
                    "U-4"    => data(23.0u"yr", 5.0u"hr"),
                    "U-5"    => data(19.0u"yr", 5.0u"hr"),
                    "BUS-1"  => data(50.0u"yr", 10.0u"hr"))

for element in json["componentInstances"]
    haskey(availability, element["designator"]) || continue
    element["specifications"]["availability"] = availability[element["designator"]]
end

# DEMAND #######################################################################
# the design does not give the power of its motors
for element in json["componentInstances"]
    element["componentType"] == "motor" || continue
    element["configuration"]["ports"][1]["power"]["value"] = 30e3               # W
end

# RESULTS ######################################################################
solve!(json)

for element in json["componentInstances"]
    if haskey(element, "ugf")
        println("\n", element["designator"], ", ", element["componentType"])
        for (val, prb) in zip(element["ugf"].val, element["ugf"].prb)
            println("  ", rpad(val, 12), @sprintf("%.8f", prb))
    end end
end

function show_results(name, res)
    println(rpad(name, 8), rpad(res["demand"], 14), @sprintf("%.6f", res["availability"]),
            "       ", @sprintf("%.3f", ustrip(u"MWh", res["EENS"])))
end
println("\nload    demand        availability   EENS [MWh/yr]")
for element in json["componentInstances"]
    element["componentType"] == "motor" && show_results(element["designator"], element)
end
show_results("all", json["system"])
