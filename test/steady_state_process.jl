################################################################################
#  Copyright 2021, Tom Van Acker                                               #
################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models.                          #
# See http://github.com/timmyfaraday/MultiStateSystems.jl                      #
################################################################################

@testset "Steady State Process" begin
    
    @testset "2003 System" begin
        # Example from: Reliability of Safety-Critical System - Theory and 
        # Applications (ch. 5)
        global λ = 5e-4u"1/hr"
        global μ = 1e-1u"1/hr"

        std²³ = include(joinpath(_MSS.BASE_DIR,"test/elements/2003_system.jl"))
        
        solve!(std²³, SteadyStateProcess())
        prb = [np[end] for np in _MSS.get_sprop(std²³, :prob)]
        sol = [ μ*(2*λ*λ + 2*λ*μ + μ*μ + λ*μ),
                3*λ*μ*(λ + μ),
                6*μ*λ*λ,
                6*λ*λ*λ] ./ (6*λ*λ*λ + 11*λ*λ*μ + 5*λ*μ*μ + μ*μ*μ + λ*μ*μ)

        @test isapprox(sum(prb), 1.0, rtol=1e-6)
        @test all(isapprox.(prb, sol, rtol=1e-6))
    end

    @testset "2003 System with Measurements Uncertainty" begin
        # Example from: Reliability of Safety-Critical System - Theory and 
        # Applications (ch. 5)
        global λ = (5e-4 ± 1e-5)u"1/hr"
        global μ = (1e-1 ± 1e-2)u"1/hr"

        std²³ = include(joinpath(_MSS.BASE_DIR,"test/elements/2003_system.jl"))

        solve!(std²³, SteadyStateProcess())
        prb = [np[end] for np in _MSS.get_sprop(std²³, :prob)]
        sol = [ μ*(2*λ*λ + 2*λ*μ + μ*μ + λ*μ),
                3*λ*μ*(λ + μ),
                6*μ*λ*λ,
                6*λ*λ*λ] ./ (6*λ*λ*λ + 11*λ*λ*μ + 5*λ*μ*μ + μ*μ*μ + λ*μ*μ)

        @test isapprox(sum(prb), 1.0, rtol=1e-6)
        @test all(isapprox.(prb, sol, rtol=1e-6))

        @test isapprox(_MSM.uncertainty(sum(prb)), 0.0, atol=1e-6)
    end

    @testset "Recurrent states" begin
        # state 1 is left for good, rates without unit
        std = STD()
        add_states!(std, power = [2.0u"MW", 1.0u"MW", 0.0u"MW"])
        add_transitions!(std, states = [(1,2), (2,3), (3,2)], rate = [0.1, 1e-14, 1.0])
        solve!(std, SteadyStateProcess())
        prb = _MSS.get_sprop(std, :prob)
        @test prb[1] == 0.0
        @test prb[3] ≈ 1e-14 rtol=1e-12
        # no unique steady state
        std = STD()
        add_states!(std, power = [2.0u"MW", 1.0u"MW", 0.0u"MW"])
        add_transitions!(std, states = [(1,2), (1,3)], rate = [0.1, 0.1])
        @test_throws ArgumentError solve!(std, SteadyStateProcess())
    end
end
