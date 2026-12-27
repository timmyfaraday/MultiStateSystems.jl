################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# The availability of a design as a JSON file: DCIDE > JSON > JSON > DCIDE.    #
#                                                                              #
# julia --project assess.jl design.json reliability.json result.json           #
#                                                                              #
# The result is the design, with an additional entry "availabilityAssessment". #
# See `dcide_availability` for the format of the reliability data.             #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.5.0 - init                                                                #
################################################################################

using MultiStateSystems

length(ARGS) == 3 ||
    error("usage: julia --project assess.jl design.json reliability.json result.json")
design, data, result = ARGS

println("written: ", dcide_availability(design, result, data = data))
