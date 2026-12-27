################################################################################
#  Copyright 2022, Tom Van Acker, Glenn Emmers                                 #
################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models.                          #
# See http://github.com/timmyfaraday/MultiStateSystems.jl                      #
################################################################################

@testset "Semi Markov Process" begin

    @testset "AC/DC converter capacitance" begin
        # Example from: A semi-Markovian approach to evaluate the availability
        # of LVDC systems with integrated battery storage
        std = include(joinpath(_MSS.BASE_DIR,"test/elements/CAP_ac.jl"))
        
        solve!(std, MarkovProcess(), tsim = 1.0u"yr")
        prb_m = [np[end] for np in _MSS.get_sprop(std, :prob)]
        
        solve!(std, SemiMarkovProcess(), tsim = 1.0u"yr")  
        prb_s = [np[end] for np in _MSS.get_sprop(std, :prob)]
        
        @test isapprox(sum(prb_s), 1.0, rtol=1e-5)
        @test all(isapprox.(prb_m, prb_s, rtol=1e-5))
    end

    @testset "Optical Monitoring System" begin
        # Example considering a multi-state Markov model for an optical monitoring system
        # taken from:
        # > Mathematical formulation and numerical treatment based on transition frequency
        # densities and quadrature methods for non-homogeneous semi-Markov processes by 
        # M. das Chagas Moura, and E. L. Droguett (2009)

        stdᵒᵐˢ = include(joinpath(_MSS.BASE_DIR,"test/elements/optical_monitoring_system.jl"))
        solve!(stdᵒᵐˢ, SemiMarkovProcess(), tsim = 8760.0u"hr")
        prb_oms = [np[end] for np in _MSS.get_sprop(stdᵒᵐˢ, :prob)]
        # extrapolated from dt = 2 hr and dt = 1 hr, in line with a Monte Carlo
        # simulation of 4.8e7 samples: 0.88415(5), 0.003710(9), 0.001243(5), 0.11090(5)
        ref_oms = [0.88409305, 0.00370353857, 0.00124152566, 0.1109618849]
        @test sum(prb_oms) ≈ 1.0 atol=1e-12
        @test all(isapprox.(prb_oms, ref_oms, rtol=2e-5))
        @test all(p -> all(>=(0), p), _MSS.get_sprop(stdᵒᵐˢ, :prob))

        # second-order accuracy
        solve!(stdᵒᵐˢ, SemiMarkovProcess(), tsim = 8760.0u"hr", dt = 8.0u"hr")
        prb_8hr = [np[end] for np in _MSS.get_sprop(stdᵒᵐˢ, :prob)]
        @test 3 < (prb_8hr[2] - ref_oms[2]) / (prb_oms[2] - ref_oms[2]) < 5
    end

    @testset "Semi-Analytical Example" begin
        # A semi-analytical example example of a multi-state semi-Markov model
        # taken from: 
        # > Mathematical formulation and numerical treatment based on transition frequency
        # densities and quadrature methods for non-homogeneous semi-Markov processes by 
        # M. das Chagas Moura, and E. L. Droguett (2009)
        stdˢᵃ = include(joinpath(_MSS.BASE_DIR,"test/elements/semi_analytical_example.jl"))
        solve!(stdˢᵃ, SemiMarkovProcess(), tsim = 4500.0u"hr", dt = 1.0u"hr")
        prb_sa = [np[end] for np in _MSS.get_sprop(stdˢᵃ, :prob)]

        # analytical solution
        dt      = 3.0u"hr"
        tsim    = 4500.0u"hr"
        t       = 0u"hr":dt:tsim
        dst1 = _MSS.Exponential(1000.0u"hr")
        dst2 = _MSS.Weibull(250.0u"hr", 1.5)
        PA1 = 1.0 .- _MSS.cdf.(dst1,t,t)
        PA2 = [quadgk(x -> _MSS.pdf.(dst1,x,x) * (1.0 - _MSS.cdf(dst2,nt.-x,nt)),zero(nt),nt,rtol=1e-8)[1] for nt in t]

        @test isapprox(sum(prb_sa), 1.0, rtol=1e-4)
        @test isapprox(prb_sa[1]+prb_sa[2], PA1[end]+PA2[end], rtol = 1e-5)
    end

    @testset "State through convolution" begin
        # Example to see whether a state can be obtained through convolution
        stdᶜᵛ, stdˢᵐ = include(joinpath(_MSS.BASE_DIR,"test/elements/circuitbreaker_feeder.jl"))
        solve!(stdᶜᵛ, SemiMarkovProcess(), tsim = 0.5u"yr", dt = 0.5u"d")
        solve!(stdˢᵐ, SemiMarkovProcess(), tsim = 0.5u"yr", dt = 0.5u"hr")

        t = stdᶜᵛ.props[:time]
        num_states = 4
        state_probs = [zeros(length(t)) for _ in 1:num_states]

        for n in 1:length(stdᶜᵛ.sprops)
            state_name = stdᶜᵛ.sprops[n][:name]
            prob = stdᶜᵛ.sprops[n][:prob]
            h = stdᶜᵛ.sprops[n][:h]
            if occursin("A", state_name)
                state_probs[1] .+= prob
            elseif occursin("U", state_name)
                state_probs[2] .+= vcat(0, prob[2:end])
            elseif occursin("V", state_name)
                corrective_prob = _MSS.state_conv(_MSS.LogNormal(log(2.0)u"hr", 0.25u"hr"), h, stdᶜᵛ.props[:time], 100000)
                state_probs[3] .+= corrective_prob
                state_probs[4] .+= vcat(0, prob[2:end]) .- corrective_prob
                
            end
        end

        stdᶜᵛ² = _MSS.solvedSTD(
            prob = [state_probs[n] for n in 1:num_states],
            time = collect(stdᶜᵛ.props[:time]),
            power = [(Inf)u"MW", 10.0u"MW", 0.0u"MW", 10.0u"MW"],
            name = ["A", "U1", "V", "U2"]
        )
        
        prb_cv = [np[end] for np in _MSS.get_sprop(stdᶜᵛ², :prob)]
        prb_sm = [np[end] for np in _MSS.get_sprop(stdˢᵐ, :prob)]
        @test isapprox(sum(prb_cv), 1.0, rtol=1e-7)
        @test isapprox(sum(prb_sm), 1.0, rtol=1e-7)
        @test all(isapprox(prb_cv, prb_sm, rtol=1e-7))
    end

    @testset "Coarse time step" begin
        # a repair which is much shorter than the time step
        std = STD()
        add_states!(std, power = [1.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
        add_transitions!(std, states = [(1,2), (2,1)],
                              distr  = [Weibull(20.0u"yr", 2.4), LogNormal(log(2.0)u"hr", 0.25)])
        solve!(std, SemiMarkovProcess(), tsim = 10.0u"yr", dt = 1.0u"d")
        A, U = _MSS.get_sprop(std, :prob)
        @test all(A .+ U .≈ 1.0)
        # the unavailability is the failure frequency times the mean repair time
        @test U[end] ≈ uconvert(NoUnits, _MSS.get_prop(std, 2, :h)[end] *
                                         _MSS.mean(LogNormal(log(2.0)u"hr", 0.25))) rtol=1e-3
        # expected number of repairs and failures
        @test _MSS.get_prop(std, 2, :H)[end] ≈ _MSS.get_prop(std, 1, :H)[end] rtol=1e-3
    end

    @testset "Density without bound" begin
        # a single transition: the probability follows from the distribution
        dst = Weibull(100.0u"hr", 0.5)
        std = STD()
        add_states!(std, power = [1.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
        add_transition!(std, states = (1,2), distr = dst)
        solve!(std, SemiMarkovProcess(), tsim = 500.0u"hr", dt = 5.0u"hr")
        @test all(_MSS.get_prop(std, 1, :prob) .≈ _MSS.ccdf.(dst, _MSS.get_prop(std, :time)))
    end

    @testset "Initial state and rates" begin
        std = STD()
        add_states!(std, power = [2.0u"MW", 1.0u"MW", 0.0u"MW"], init = [0.7, 0.2, 0.1])
        add_transitions!(std, states = [(1,2), (1,3), (2,1), (3,1)],
                              rate = [1/100.0u"hr", 1/200.0u"hr", 1/20.0u"hr", 1/30.0u"hr"])
        solve!(std, MarkovProcess(), tsim = 300.0u"hr", dt = 1.0u"hr")
        prb_m = _MSS.get_sprop(std, :prob)
        solve!(std, SemiMarkovProcess(), tsim = 300.0u"hr", dt = 1.0u"hr")
        prb_s = _MSS.get_sprop(std, :prob)
        @test first.(prb_s) == [0.7, 0.2, 0.1]
        @test all(maximum(abs, m - s) < 1e-4 for (m, s) in zip(prb_m, prb_s))
    end

    @testset "Input" begin
        mk(distr; init=[1.0, 0.0, 0.0]) = begin
            std = STD()
            add_states!(std, power = [2.0u"MW", 1.0u"MW", 0.0u"MW"], init = init)
            add_transitions!(std, states = [(1,2), (1,3)], distr = distr)
            std
        end
        # the weights add up to two
        @test_throws ArgumentError solve!(mk([Exponential(1.0u"yr"), Exponential(2.0u"yr")]),
                                          SemiMarkovProcess())
        @test_throws ArgumentError solve!(mk([Exponential(1.0u"yr", 0.5), Exponential(2.0u"yr", 0.5)],
                                             init = [0.5, 0.0, 0.0]), SemiMarkovProcess())
        std = mk([Exponential(1.0u"yr", 0.5), Exponential(2.0u"yr", 0.5)])
        @test_throws ArgumentError solve!(std, SemiMarkovProcess(), dt = 0.0u"hr")
        @test_throws ArgumentError state_conv(Exponential(1.0u"hr"), std, 1)
    end

    @testset "Feeder with a circuit breaker" begin
        # a fault that is not cleared takes down the bus for two hours, after which the
        # feeder is isolated: either as a separate state, or by convolution
        fault(ω) = Weibull(15.0u"yr", 3.81, ω)
        repair   = LogNormal(log(10.0)u"d", 0.2)
        isolate  = LogNormal(log(2.0)u"hr", 0.25)

        std = STD()
        add_states!(std, name = ["A", "U", "V"], init = [1.0, 0.0, 0.0])
        add_transitions!(std, states = [(1,2), (1,3), (2,1), (3,1)],
                              distr  = [fault(0.9), fault(0.1), repair, repair])
        solve!(std, SemiMarkovProcess(), tsim = 0.5u"yr", dt = 1.0u"hr")
        V = state_conv(isolate, std, 3)[end]

        ref = STD()
        add_states!(ref, name = ["A", "U1", "V", "U2"], init = [1.0, 0.0, 0.0, 0.0])
        add_transitions!(ref, states = [(1,2), (1,3), (2,1), (3,4), (4,1)],
                              distr  = [fault(0.9), fault(0.1), repair, isolate,
                                        LogNormal(log(9.914)u"d", 0.2)])
        solve!(ref, SemiMarkovProcess(), tsim = 0.5u"yr", dt = 1.0u"hr")

        prb = [_MSS.get_prop(std, n, :prob)[end] for n in 1:3]
        res = [_MSS.get_prop(ref, n, :prob)[end] for n in 1:4]
        @test isapprox([prb[1], prb[2], V, prb[3] - V], res, rtol = 1e-7)
        @test all(isapprox.([prb[2], V, prb[3] - V], res[2:4], rtol = 5e-3))
    end

end
