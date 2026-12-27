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

# The output towards a user is the maximum flow from all sources to that user. The
# tests below compare the generating function with the maximum flow for each of the
# element states, using an independent implementation.

"Maximum flow from the vertex `s` to the vertex `t`, given the matrix `C` of capacities."
function max_flow(C::Matrix, s::Int, t::Int)
    C, flow, N = copy(C), 0.0, size(C, 1)
    while true
        prev, queue = zeros(Int, N), [s]
        prev[s] = s
        while !isempty(queue)
            x = popfirst!(queue)
            for y in 1:N if prev[y] == 0 && C[x, y] > 1e-12
                prev[y] = x
                push!(queue, y)
        end end end
        prev[t] == 0 && return flow
        step, y = Inf, t
        while y != s step = min(step, C[prev[y], y]); y = prev[y] end
        y = t
        while y != s
            C[prev[y], y] -= step
            C[y, prev[y]] += step
            y = prev[y]
        end
        flow += step
    end
end

"The probability of each output towards node `u`, by enumeration of all states."
function enumerate_states(N, edges, bidir, nodes, srcs, u, elms)
    out = Dict{Float64,Float64}()
    for id in Iterators.product(fill(1:2, length(elms))...)
        val = [elm[1][n] for (elm, n) in zip(elms, id)]
        prb = prod(elm[2][n] for (elm, n) in zip(elms, id); init = 1.0)

        # node n is split into the vertices n and N+n, all sources are fed from 2N+1
        C = zeros(2N+1, 2N+1)
        cap = Iterators.Stateful(val)
        for (fr, to) in edges C[N+fr, to] += popfirst!(cap) end
        for (fr, to) in bidir
            v = popfirst!(cap)
            C[N+fr, to] += v
            C[N+to, fr] += v
        end
        for n in 1:N C[n, N+n] = 1e3 end
        for n in nodes C[n, N+n] = min(C[n, N+n], popfirst!(cap)) end
        for n in srcs C[2N+1, n] += popfirst!(cap) end

        flow = round(max_flow(C, 2N+1, N+u), digits = 6)
        out[flow] = get(out, flow, 0.0) + prb
    end
    return out
end

@testset "Network" begin

    @testset "Random networks" begin
        rng, wrong = Xoshiro(2026), 0
        for _ in 1:400
            N = rand(rng, 2:6)
            pairs = [(a, b) for a in 1:N for b in 1:N if a != b]
            edges = rand(rng, pairs, rand(rng, 1:5))
            bidir = rand(rng, pairs, rand(rng, 0:2))
            nodes = rand(rng, 1:N, rand(rng, 0:2))
            srcs  = rand(rng, 1:N, rand(rng, 1:2))
            u     = rand(rng, 1:N)
            elms  = [(float.(rand(rng, 0:4, 2)), (p = rand(rng); [p, 1-p]))
                        for _ in 1:sum(length, (edges, bidir, nodes, srcs))]

            stds = Iterators.Stateful(solvedSTD(power = val .* u"MW", prob = prb)
                                        for (val, prb) in elms)
            ntw = Network()
            for edge in edges add_component!(ntw, edge = edge, std = popfirst!(stds)) end
            for edge in bidir add_bidirectional_component!(ntw, edge = edge, std = popfirst!(stds)) end
            for node in nodes add_component!(ntw, node = node, std = popfirst!(stds)) end
            for node in srcs add_source!(ntw, node = node, std = popfirst!(stds)) end
            add_user!(ntw, node = u)
            solve!(ntw)

            ref = enumerate_states(N, edges, bidir, nodes, srcs, u, elms)
            ugf = ntw.usr[1][:ugf]
            sol = Dict(round(ustrip(val), digits = 6) => prb for (val, prb) in zip(ugf.val, ugf.prb))
            all(isapprox(get(sol, val, 0.0), prb, atol = 1e-9) for (val, prb) in ref) &&
                isapprox(sum(ugf.prb), 1.0) || (wrong += 1)
        end
        @test wrong == 0
    end

    stdᵃ = solvedSTD(prob = [0.1, 0.9], power = [0.0u"MW", 1.0u"MW"])

    @testset "User without a source" begin
        # https://github.com/timmyfaraday/MultiStateSystems.jl/issues/2
        ntw = Network()
        add_source!(ntw, node = 1, std = stdᵃ)
        add_component!(ntw, edge = (2,1), std = stdᵃ)
        add_user!(ntw, node = 2)
        solve!(ntw)
        @test ntw.usr[1][:ugf].val == [0.0u"MW"]
        @test ntw.usr[1][:ugf].prb == [1.0]
    end

    @testset "Structure function" begin
        ntw = Network()
        add_sources!(ntw, node = [1,2])
        add_components!(ntw, edge = [(2,3), (1,3), (1,2)], std = stdᵃ)
        add_user!(ntw, node = 3)
        solve!(ntw)
        # c1 is fed by s2, and by s1 through c3
        @test all(occursin(elm, string(ntw.usr[1][:str])) for elm in ("s1", "s2", "c1", "c2", "c3"))
        @test ntw.usr[1][:ugf].prb ≈ [0.01, 0.18, 0.81]
    end

    @testset "Large networks" begin
        # 200 identical feeders in parallel, each with three components in series
        ntw = Network()
        add_source!(ntw, node = 1)
        for n in 1:200
            add_components!(ntw, edge = [(1,2n), (2n,2n+1), (2n+1,402)], std = stdᵃ)
        end
        add_user!(ntw, node = 402)
        solve!(ntw)
        ugf = ntw.usr[1][:ugf]
        @test length(ugf) == 201
        @test sum(ugf.val .* ugf.prb) ≈ 200 * 0.9^3 * u"MW"
    end

    @testset "Solve again" begin
        std = STD()
        add_states!(std, power = [1.0u"MW", 0.0u"MW"])
        add_transitions!(std, states = [(1,2), (2,1)], rate = [1.0u"1/yr", 9.0u"1/yr"])
        solve!(std, SteadyStateProcess())
        ntw = Network()
        add_source!(ntw, node = 1, std = std)
        add_user!(ntw, node = 1)
        solve!(ntw)
        @test ntw.usr[1][:ugf].prb ≈ [0.1, 0.9]

        _MSS.set_prop!(std, _MSS.Graphs.Edge(1,2), :rate, 3.0u"1/yr")
        solve!(std, SteadyStateProcess())
        solve!(ntw)
        @test ntw.usr[1][:ugf].prb ≈ [0.25, 0.75]
    end

    @testset "Units" begin
        ntw = Network()
        add_sources!(ntw, node = 1, std = [solvedSTD(prob = [0.1, 0.9], power = [0.0u"kW", 500.0u"kW"]),
                                           solvedSTD(prob = [0.1, 0.9], power = [0.0u"MW", 0.5u"MW"])])
        add_user!(ntw, node = 1)
        solve!(ntw)
        @test ntw.usr[1][:ugf].val ≈ [0.0u"MW", 0.5u"MW", 1.0u"MW"]
        @test ntw.usr[1][:ugf].prb ≈ [0.01, 0.18, 0.81]
    end

    @testset "Time series" begin
        time = [0.0, 1.0, 2.0]u"yr"
        stdᵗ = solvedSTD(prob = [[0.0, 0.1, 0.2], [1.0, 0.9, 0.8]], time = time,
                         power = [0.0u"MW", 1.0u"MW"])
        ntw = Network()
        add_source!(ntw, node = 1, std = stdᵃ)
        add_component!(ntw, edge = (1,2), std = stdᵗ)
        add_user!(ntw, node = 2, ind = [:EENS, :GRA])
        solve!(ntw)
        usr = ntw.usr[1]
        @test usr[:ugf].prb[2] ≈ 0.9 .* [1.0, 0.9, 0.8]
        @test _MSS.get_prop(usr[:std], :time) == time
        @test usr[:EENS] ≈ 8760.0u"MWh" .* (1 .- usr[:ugf].prb[2])

        add_component!(ntw, node = 2, std = solvedSTD(
            prob = [[0.0, 0.1], [1.0, 0.9]], time = time[1:2], power = [0.0, 1.0]u"MW"))
        @test_throws ArgumentError solve!(ntw)
    end

    @testset "Input" begin
        ntw = Network()
        @test_throws ArgumentError add_component!(ntw, std = stdᵃ)
        @test_throws ArgumentError add_component!(ntw, node = 1, edge = (1,2), std = stdᵃ)
        @test_throws ArgumentError add_component!(ntw, node = 0, std = stdᵃ)
        @test_throws ArgumentError add_component!(ntw, edge = (1,1), std = stdᵃ)
        @test_throws ArgumentError add_component!(ntw, node = 1, std = stdᵃ, ugf = UGF(:power, stdᵃ))
        @test_throws ArgumentError add_components!(ntw, edge = [(1,2), (2,3)], std = [stdᵃ])
        @test_throws ArgumentError add_source!(ntw, std = stdᵃ)
        @test_throws ArgumentError add_source!(ntw, node = 1, dep = true)
        @test_throws ArgumentError add_source!(ntw, node = 1, ntw = (Network(), 1))
        @test_throws ArgumentError add_user!(ntw, node = 1, ind = [:LOLE])
        @test_throws ArgumentError solve!(ntw)

        # a single symbol list holds for all users
        add_users!(ntw, node = [1,2,3], ind = [:EENS])
        @test all(usr[:ind] == [:EENS] for usr in ntw.usr)

        # different measures
        add_source!(ntw, node = 1, std = stdᵃ)
        add_component!(ntw, edge = (1,2), std = solvedSTD(prob = [1.0], flow = [1.0u"m^3/hr"]))
        @test_throws ArgumentError solve!(ntw)
    end

    @testset "Evaluation dependence" begin
        # without evaluation dependence, both sources are independent
        ntw = Network()
        add_sources!(ntw, node = [1,1], std = stdᵃ, eval_dep = false)
        add_user!(ntw, node = 1)
        solve!(ntw)
        @test ntw.usr[1][:ugf].prb ≈ [0.01, 0.18, 0.81]

        # two users behind the same component are used in a second network
        sub = Network()
        add_source!(sub, node = 1, std = stdᵃ)
        add_components!(sub, edge = [(1,2), (1,3)], std = stdᵃ)
        add_users!(sub, node = [2,3], eval_dep = true)
        ntw = Network()
        add_sources!(ntw, node = [1,1], ntw = [(sub,1), (sub,2)], eval_dep = true)
        add_user!(ntw, node = 1)
        solve!(ntw)
        @test ntw.usr[1][:ugf].val ≈ [0.0, 1.0, 2.0]u"MW"
        @test ntw.usr[1][:ugf].prb ≈ [0.1 + 0.9 * 0.01, 0.9 * 0.18, 0.9 * 0.81]

        # users which are not evaluated jointly
        sub = Network()
        add_source!(sub, node = 1, std = stdᵃ)
        add_users!(sub, node = [1,1])
        ntw = Network()
        add_sources!(ntw, node = [1,1], ntw = [(sub,1), (sub,2)], eval_dep = true)
        add_user!(ntw, node = 1)
        @test_throws ArgumentError solve!(ntw)
    end

    @testset "Nested networks" begin
        # the order of the networks follows from their dependence
        a, b, c = Network(), Network(), Network()
        add_source!(a, node = 1, std = stdᵃ)
        add_user!(a, node = 1)
        add_source!(b, node = 1, ntw = (a,1))
        add_component!(b, edge = (1,2), std = stdᵃ)
        add_user!(b, node = 2)
        add_sources!(c, node = [1,1], ntw = [(a,1), (b,1)])
        add_user!(c, node = 1)
        solve!(c)
        @test c.usr[1][:ugf].prb ≈ [0.1 * 0.19, 0.9 * 0.19 + 0.1 * 0.81, 0.9 * 0.81]

        add_source!(a, node = 1, ntw = (c,1))
        @test_throws ArgumentError solve!(c)
    end

    @testset "Dependent sources" begin
        # two wind farms with a limited cable, all turbines see the same wind
        wtr = solvedSTD(prob = [0.2, 0.5, 0.3], power = [0.0u"MW", 2.0u"MW", 5.0u"MW"])
        cbl = solvedSTD(prob = [0.1, 0.9], power = [0.0u"MW", 8.0u"MW"])
        sub = Network()
        add_sources!(sub, node = [1,1], std = wtr, dep = true)
        add_component!(sub, edge = (1,2), std = cbl)
        add_user!(sub, node = 2, ind = [:EENS])
        ntw = Network()
        add_sources!(ntw, node = [1,1], ntw = (sub,1))
        add_user!(ntw, node = 1, ind = [:EENS, :GRA])
        solve!(ntw)
        ugf = ntw.usr[1][:ugf]
        @test ugf.val ≈ [0.0, 4.0, 8.0, 16.0]u"MW"
        @test ugf.prb ≈ [0.2 + 0.8 * 0.01, 0.5 * 0.18, 0.5 * 0.81 + 0.3 * 0.18, 0.3 * 0.81]
        # the network itself: 8 MW is 1.6 times the rated output of a turbine
        @test _MSS.get_sprop(ntw.usr[1][:std], :power) ≈ [0.0, 1.6, 3.2]u"MW"
        @test _MSS.get_sprop(ntw.usr[1][:std], :prob) ≈ [0.01, 0.18, 0.81]
        @test ntw.usr[1][:GRA][51] ≈ 0.99
        @test sub.usr[1][:EENS] ≈ EENS(sub.usr[1][:ugf])
    end

end
