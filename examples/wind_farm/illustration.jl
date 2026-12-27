################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Analytical Model for Availability Assessment of Large-Scale Offshore Wind    #
# Farms Including Their Collector System, § II: Illustration.                  #
#                                                                              #
# A wind farm with four wind turbines and four cables. All wind turbines see   #
# the same wind, i.e., these are dependent sources. The script reproduces      #
# - the output of each feeder, eq. (19), and of the network, eq. (20),         #
# - the output at the point of common coupling, eq. (21), and                  #
# - the generation ratio availability, eq. (24), and the expected energy not   #
#   served, eq. (25).                                                          #
#                                                                              #
# All values equal those in the paper.                                         #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

include("../common.jl")

# ELEMENTS, EQS. (13) AND (14) #################################################
wtr = solvedSTD(prob = [0.3, 0.7], power = [0.0u"MW", 2.0u"MW"])
cbl = solvedSTD(prob = [0.1, 0.9], power = [0.0u"MW", 4.0u"MW"])

# NETWORK, FIG. 3 ##############################################################
# feeder with a wind turbine at the nodes 2 and 3, and the substation at node 1
feeder = Network()
add_user!(feeder, node = 1)
add_sources!(feeder, node = [2, 3], std = wtr, dep = true)
add_components!(feeder, edge = [(2,1), (3,2)], std = cbl)

# wind farm with two of these feeders
farm = Network()
add_user!(farm, node = 1, ind = [:EENS, :GRA])
add_sources!(farm, node = 1, ntw = [(feeder,1), (feeder,1)])

solve!(farm)

# RESULTS ######################################################################
"the output and probability of each state in a solved state-transition diagram"
output(std) = zip(ustrip.(u"MW", _MSS.get_sprop(std, :power)), _MSS.get_sprop(std, :prob))

usr   = farm.usr[1]
rows  = Any[]
for (name, std) in ("eq. (19), feeder" => feeder.usr[1][:std], "eq. (20), network" => usr[:std],
                    "eq. (21), wind farm" => STD(usr[:ugf]))
    println("\n", name, ": output [MW], probability [-]")
    for (val, prb) in output(std)
        @printf("  %4.1f   %.6f\n", val, prb)
        push!(rows, (replace(name, "," => ""), val, sig(prb)))
end end
write_csv(@__DIR__, "tab_illustration.csv", ("ugf", "output_MW", "probability"), rows)

println("\nstructure function of a feeder: ", feeder.usr[1][:str])
@printf("eq. (24), GRA(0.7) = %.4f, paper: 0.8019\n", usr[:GRA][71])
@printf("eq. (25), EENS = %.2f MWh, paper: 28137.12 MWh\n", ustrip(u"MWh", usr[:EENS]))
