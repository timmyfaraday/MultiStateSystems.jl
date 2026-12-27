################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

@testset "State-Transition Diagram" begin

    @testset "Input" begin
        std = STD()
        add_state!(std, power = 1.0u"MW", init = 1.0)
        add_state!(std, power = 0.0u"MW", init = 0.0)
        @test _MSS.get_msr(std) == :power
        @test add_transition!(std, states = (1,2), rate = 0.1u"1/hr")
        @test_throws ArgumentError add_transition!(std, states = (1,2), rate = 0.1u"1/hr")
        @test_throws ArgumentError add_transition!(std, states = (1,3), rate = 0.1u"1/hr")
        @test_throws ArgumentError add_transition!(std, rate = 0.1u"1/hr")
        @test_throws ArgumentError add_state!(std, flow = 1.0u"m^3/hr")
        @test_throws ArgumentError add_states!(std, power = [1.0, 2.0]u"MW", init = [1.0, 0.0, 0.0])
        @test_throws ArgumentError UGF(:power, std)
        @test_throws ArgumentError solve!(STD(), SteadyStateProcess())
    end

    @testset "Transition matrix" begin
        rate = [0.0 0.1 0.0; 0.2 0.0 0.3; 0.4 0.0 0.0]u"1/hr"
        std = STD(3)
        add_transitions!(std, rate = rate)
        @test _MSS.nt(std) == 4
        @test _MSS.get_prop(std, _MSS.Graphs.Edge(2,3), :rate) == 0.3u"1/hr"
    end

    @testset "Solved" begin
        @test_throws ArgumentError solvedSTD(prob = [0.1, 0.8], power = [0.0, 1.0]u"MW")
        @test_throws ArgumentError solvedSTD(prob = [[0.1, 0.2], [0.9, 0.8]], power = [0.0, 1.0]u"MW")
        std = solvedSTD(prob = [[0.1, 0.2], [0.9, 0.8]], time = [0.0, 1.0]u"yr",
                        power = [0.0, 1.0]u"MW")
        ugf = UGF(:power, std)
        @test ugf.prb == [[0.1, 0.2], [0.9, 0.8]]
        @test _MSS.get_sprop(STD(ugf, time = [0.0, 1.0]u"yr"), :prob) == ugf.prb
    end

end
