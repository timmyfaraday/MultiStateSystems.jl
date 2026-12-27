################################################################################
#  Copyright 2021, Tom Van Acker                                               #
################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models.                          #
# See http://github.com/timmyfaraday/MultiStateSystems.jl                      #
################################################################################

@testset "Markov Process" begin

    @testset "Coal Fired Power Generating Unit" begin
        # Example from: A Multi-State Markov Model for a Short-Term Reliability
        # Analysis of a Power Generating Unit (p. 4)
        stdᶜᶠ = include(joinpath(_MSS.BASE_DIR,"test/elements/coal_fired_power_generating_unit.jl"))
        
        solve!(stdᶜᶠ, MarkovProcess(), tsim = 1.0u"yr")
        prb_m = [np[end] for np in _MSS.get_sprop(stdᶜᶠ, :prob)]
        
        solve!(stdᶜᶠ, SteadyStateProcess())  
        prb_s = [np[end] for np in _MSS.get_sprop(stdᶜᶠ, :prob)]
        
        @test isapprox(sum(prb_m), 1.0, rtol=1e-6)
        @test all(isapprox.(prb_m, prb_s, rtol=1e-6))
    end

    @testset "Two states" begin
        λ, μ = 0.02u"1/hr", 0.3u"1/hr"
        std = STD()
        add_states!(std, power = [1.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
        add_transitions!(std, states = [(1,2), (2,1)], rate = [λ, μ])
        solve!(std, MarkovProcess(), tsim = 50.0u"hr", dt = 0.5u"hr")
        t = _MSS.get_prop(std, :time)
        @test all(_MSS.get_prop(std, 1, :prob) .≈ μ/(λ+μ) .+ λ/(λ+μ) .* exp.(-(λ+μ) .* t))
        # the time step does not influence the accuracy
        solve!(std, MarkovProcess(), tsim = 50.0u"hr", dt = 25.0u"hr")
        @test _MSS.get_prop(std, 1, :prob)[2] ≈ μ/(λ+μ) + λ/(λ+μ) * exp(-(λ+μ) * 25.0u"hr")
    end

    @testset "Time-dependent rate" begin
        # Weibull hazard rate: the probability to survive follows from the distribution
        θ, α = 100.0u"hr", 2.5
        std = STD()
        add_states!(std, power = [1.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
        add_transition!(std, states = (1,2), rate = t -> α / θ * (t / θ)^(α - 1))
        solve!(std, MarkovProcess(), tsim = 200.0u"hr", dt = 4.0u"hr")
        t = _MSS.get_prop(std, :time)
        @test maximum(abs, _MSS.get_prop(std, 1, :prob) .- _MSS.ccdf.(Weibull(θ, α), t)) < 1e-7
        @test_throws ArgumentError solve!(std, SteadyStateProcess())
    end

    @testset "Distributions" begin
        mk(distr) = begin
            std = STD()
            add_states!(std, power = [2.0u"MW", 1.0u"MW", 0.0u"MW"], init = [1.0, 0.0, 0.0])
            add_transitions!(std, states = [(1,2), (1,3)], distr = distr)
            add_transitions!(std, states = [(2,1), (3,1)], distr = Exponential(10.0u"hr"))
            std
        end
        # weighted exponential distributions are the same for a semi-Markov process
        std = mk([Exponential(100.0u"hr", 0.8), Exponential(100.0u"hr", 0.2)])
        solve!(std, MarkovProcess(), tsim = 100.0u"hr", dt = 0.5u"hr")
        prb_m = last.(_MSS.get_sprop(std, :prob))
        solve!(std, SemiMarkovProcess(), tsim = 100.0u"hr", dt = 0.5u"hr")
        @test last.(_MSS.get_sprop(std, :prob)) ≈ prb_m rtol=1e-5
        # competing exponential distributions
        std = mk([Exponential(100.0u"hr"), Exponential(50.0u"hr")])
        solve!(std, SteadyStateProcess())
        @test _MSS.get_sprop(std, :prob) ≈ [1.0, 0.1, 0.2] ./ 1.3
        # not a Markov process
        for distr in ([Exponential(100.0u"hr", 0.8), Exponential(50.0u"hr", 0.2)],
                      [Exponential(100.0u"hr", 0.8), Exponential(100.0u"hr", 0.8)],
                      [Exponential(100.0u"hr", t -> 0.8), Exponential(100.0u"hr", 0.2)],
                      [Weibull(100.0u"hr", 2.0, 0.8), Exponential(100.0u"hr", 0.2)])
            @test_throws ArgumentError solve!(mk(distr), MarkovProcess())
        end
    end

end
