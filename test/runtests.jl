################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker, Glenn Emmers                                         #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - init                                                                #
# v0.4.0 - state-transition diagram, network and DCIDE tests                   #
################################################################################

# using pkgs
using AdditionalUnits
using JSON
using Measurements
using MultiStateSystems
using QuadGK
using Random
using Test
using Unitful

# pkg const
const _MSM = Measurements
const _MSS = MultiStateSystems

@testset "MultiStateSystems" begin
    # state-transition diagrams
    include("distributions.jl")
    include("state_transition_diagram.jl")
    include("steady_state_process.jl")
    include("markov_process.jl")
    include("semi_markov_process.jl")

    # networks
    include("universal_generating_function.jl")
    include("universal_generating_operator.jl")
    include("network.jl")
    include("indices.jl")

    # io
    include("dcide.jl")
end
