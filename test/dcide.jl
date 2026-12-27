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

@testset "DCIDE" begin

    data(name) = JSON.parsefile(joinpath(_MSS.BASE_DIR, "examples/dcide/data", name))
    function availability!(json)
        for element in json["componentInstances"]
            type = element["componentType"]
            av = type == "utility"   ? Dict(:A => 0.999) :
                 type == "converter" ? Dict(
                    :failure => Dict(:distr => Exponential, :λ => 20.0u"yr", :k => nothing),
                    :repair  => Dict(:distr => Exponential, :μ => 5.0u"d",   :σ => nothing)) : nothing
            isnothing(av) || (element["specifications"]["availability"] = av)
        end
        return json
    end
    ugf(json, n) = json["componentInstances"][n]["ugf"]

    json = availability!(data("test.json"))
    solve!(json)
    A = 20.0u"yr" / (20.0u"yr" + 5.0u"d") |> NoUnits

    @testset "Results" begin
        # the panel is fed by the utility, or by the battery through the DC bus
        for n in (2, 4, 8, 11) @test sum(ugf(json, n).prb) ≈ 1.0 end
        # each motor depends on its own converter
        @test ugf(json, 8).prb[1] > 1 - A
        @test ugf(json, 8).prb[1] ≈ 1 - A * (1 - ugf(json, 4).prb[1])
        @test _MSS.get_prop(json["componentInstances"][3]["std"], 1, :prob) ≈ A
        @test all(haskey(c, "std") for c in json["connections"])
    end

    @testset "Direction of a connection" begin
        # the same design, with one cable drawn in the other direction
        other = availability!(data("reversed_connection.json"))
        solve!(other)
        @test ugf(other, 11).prb[1] ≈ 1 - A * (1 - ugf(other, 4).prb[1])
    end

    @testset "Element" begin
        element(av...) = Dict("specifications" => Dict(av...))
        std = _MSS.get_std(Dict("id" => "switch"))
        @test _MSS.get_prop(std, 1, :prob) == 1
        @test _MSS.get_prop(std, 1, :power) == Inf * u"MW"
        for type in ("AC", "DC")
            ports = [Dict(type => Dict("power" => Dict("nom" => 1000)))]
            std = _MSS.get_std(element("availability" => Dict(:A => 0.95),
                                       "electrical" => Dict("ports" => ports)))
            @test _MSS.get_sprop(std, :prob) ≈ [0.95, 0.05]
            @test _MSS.get_sprop(std, :power) == [1000.0u"W", 0.0u"W"]
        end
    end

    @testset "Minimal design" begin
        # only the entries that are needed, i.e., without specifications
        element(id, type, n) = Dict{String,Any}("id" => id, "componentType" => type,
                                    "configuration" => Dict("ports" => fill("port", n)))
        cable(id, fr, to) = Dict{String,Any}("id" => id,
                                    "from" => Dict("componentInstanceId" => fr),
                                    "to"   => Dict("componentInstanceId" => to))
        json = Dict{String,Any}(
            "componentInstances" => [element("PV", "PV", 1), element("motor", "motor", 1),
                                     element("bus", "bus", 3)],
            "connections" => [cable("cable 1", "PV", "bus"), cable("cable 2", "bus", "motor")])
        solve!(json)
        @test ugf(json, 2).prb ≈ [1.0]
        @test haskey(json["componentInstances"][1], "std")
        @test all(haskey(c, "std") for c in json["connections"])
    end

    @testset "Input" begin
        json = data("test.json")
        json["componentInstances"][1]["componentType"] = "windmill"
        @test_throws ArgumentError solve!(json)
        json = data("test.json")
        json["componentInstances"][1]["specifications"]["availability"] = Dict(:B => 1.0)
        @test_throws ArgumentError solve!(json)
    end

end
