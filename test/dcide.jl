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
# v0.4.1 - parallel units, flow direction, ratings, demand of the loads        #
# v0.5.0 - assessment with plain JSON                                          #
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

    # a small design, i.e., elements in a row with an availability and a power in kW
    function element(id, type; A = nothing, P = nothing, set = nothing, units = 1,
                     dirs = fill("bidirectional", type == "converter" ? 2 : 1))
        ports = [Dict{String,Any}("DC" => Dict("power" =>
                    Dict("nom" => isnothing(P) ? nothing : 1000P))) for _ in dirs]
        confs = [Dict{String,Any}("voltageType" => "DC", "powerFlowDirection" => dir,
                    "power" => Dict{String,Any}("value" => isnothing(set) ? nothing : 1000set)) for dir in dirs]
        specs = Dict{String,Any}("electrical" => Dict("ports" => ports))
        isnothing(A) || (specs["availability"] = Dict(:A => A))
        return Dict{String,Any}("id" => id, "designator" => id, "componentType" => type,
                                "multiple" => Dict{String,Any}("type" => "parallel", "amount" => units),
                                "specifications" => specs, "configuration" => Dict("ports" => confs))
    end
    cable(fr, to) = Dict{String,Any}("id" => "$fr-$to",
        "from" => Dict("componentInstanceId" => fr[1:end-1], "port" => parse(Int, fr[end])),
        "to"   => Dict("componentInstanceId" => to[1:end-1], "port" => parse(Int, to[end])))
    design(elements, cables) = Dict{String,Any}("componentInstances" => elements,
        "connections" => [cable(c...) for c in cables])
    result(json, id) = only(c for c in json["componentInstances"] if c["id"] == id)

    @testset "Parallel units" begin
        chain = [("grid0", "conv0"), ("conv1", "load0")]
        for (demand, A) in ((40, 1 - 0.1^2), (80, 0.9^2), (100, 0.0))
            json = solve!(design([element("grid", "utility"),
                                  element("conv", "converter", A = 0.9, P = 40, units = 2),
                                  element("load", "motor", P = demand)], chain))
            load = result(json, "load")
            @test load["ugf"].val ≈ [0.0, 40.0, 80.0]u"kW"
            @test load["ugf"].prb ≈ [0.01, 0.18, 0.81]
            @test load["demand"] ≈ demand * u"kW"
            @test load["availability"] ≈ A atol=1e-12
            @test load["EENS"] ≈ (0.01 * demand + 0.18 * max(demand - 40, 0) +
                                  0.81 * max(demand - 80, 0)) * 8.76u"MWh"
        end
        # parallel units of a source and a load, e.g., two batteries and three motors
        json = solve!(design([element("bat", "battery", A = 0.9, P = 30, units = 2),
                              element("load", "motor", P = 10, units = 3)], [("bat0", "load0")]))
        @test result(json, "load")["demand"] ≈ 30.0u"kW"
        @test result(json, "load")["availability"] ≈ 0.99
        # not supported, rather than ignored
        json = design([element("grid", "utility"), element("bus", "bus", units = 2)], [("grid0", "bus0")])
        @test_throws ArgumentError solve!(json)
        json["componentInstances"][2]["multiple"]["amount"] = 0
        @test_throws ArgumentError solve!(json)
        json["componentInstances"][2]["multiple"] = Dict("type" => "series", "amount" => 2)
        @test_throws ArgumentError solve!(json)
    end

    @testset "Flow direction" begin
        # grid - conv 1 - bus 1 - conv 2 - bus 2 - load, with a battery at bus 1
        chain = [("grid0", "conva0"), ("conva1", "busa0"), ("bat0", "busa1"),
                 ("busa2", "convb0"), ("convb1", "busb0"), ("busb1", "load0")]
        elements(dirs; bat = ["bidirectional"]) = [
            element("grid", "utility", A = 0.9), element("bat", "battery", A = 0.8, dirs = bat),
            element("conva", "converter"), element("convb", "converter", dirs = dirs),
            element("busa", "bus", dirs = fill("bidirectional", 3)),
            element("busb", "bus", dirs = fill("bidirectional", 2)), element("load", "motor", P = 1)]
        for (dirs, A) in ((["bidirectional", "bidirectional"], 0.98), (["input", "output"], 0.98),
                          (["input", "bidirectional"], 0.98), (["output", "input"], 0.0),
                          (["bidirectional", "input"], 0.0))
            json = solve!(design(elements(dirs), chain))
            @test result(json, "load")["availability"] ≈ A atol=1e-12
        end
        @test_throws ArgumentError solve!(design(elements(["input", "input"]), chain))
        # a battery which only charges does not feed the bus
        json = solve!(design(elements(["input", "output"], bat = ["input"]), chain))
        @test result(json, "load")["availability"] ≈ 0.9
        # the port of a bus restricts the cable
        json = design(elements(["bidirectional", "bidirectional"]), chain)
        result(json, "busa")["configuration"]["ports"][3]["powerFlowDirection"] = "input"
        @test result(solve!(json), "load")["availability"] ≈ 0.0
        # the direction of the product, if the design does not have one
        json = design(elements(["bidirectional", "bidirectional"]), chain)
        convb = result(json, "convb")
        for port in convb["configuration"]["ports"] delete!(port, "powerFlowDirection") end
        for (port, dir) in zip(convb["specifications"]["electrical"]["ports"], ["output", "input"])
            port["powerFlowDirection"] = dir
        end
        @test result(solve!(json), "load")["availability"] ≈ 0.0
    end

    @testset "Ratings and demand" begin
        # an element without reliability data is limited to its rated power
        chain = [("grid0", "conv0"), ("conv1", "load0")]
        json  = solve!(design([element("grid", "utility", P = 80), element("conv", "converter", P = 40),
                               element("load", "motor")], chain))
        load  = result(json, "load")
        @test load["ugf"].val ≈ [40.0u"kW"]
        @test isnothing(load["demand"]) && !haskey(load, "EENS") && !haskey(json, "system")
        @test load["availability"] ≈ 1.0
        # the smallest rating of the ports, the maximum if there is no nominal value,
        # and only for the voltage type of the port
        conv  = element("conv", "converter", P = 40)
        ports = conv["specifications"]["electrical"]["ports"]
        ports[2] = Dict("DC" => Dict("power" => Dict("nom" => nothing, "max" => 30e3)),
                        "AC" => Dict("power" => Dict("nom" => 10e3)))
        @test _MSS.dcide_power(conv) ≈ 30.0u"kW"
        # the power in the design has priority over the rated power
        @test _MSS.dcide_demand(element("load", "motor", P = 40, set = 25, units = 2)) ≈ 50.0u"kW"
        # the ports of a bus do not have a rating of the bus
        json = solve!(design([element("grid", "utility"), element("bus", "bus", P = 40)], [("grid0", "bus0")]))
        @test result(json, "bus")["ugf"].val == [Inf * u"W"]
    end

    @testset "Shared capacity" begin
        # two loads of 40 kW on two units of 40 kW: each load can do with a single
        # unit, both at the same time cannot
        loads(; kwargs...) = [element("grid", "utility"),
            element("conv", "converter", A = 0.9, P = 40, units = 2),
            element("bus", "bus", dirs = fill("bidirectional", 3)),
            element("loada", "motor"; P = 40, kwargs...), element("loadb", "motor", P = 40)]
        chain = [("grid0", "conv0"), ("conv1", "bus0"), ("bus1", "loada0"), ("bus2", "loadb0")]
        json  = solve!(design(loads(), chain))
        for id in ("loada", "loadb") @test result(json, id)["availability"] ≈ 0.99 end
        @test json["system"]["demand"] ≈ 80.0u"kW"
        @test json["system"]["availability"] ≈ 0.81
        @test json["system"]["EENS"] ≈ (0.18 * 40 + 0.01 * 80) * 8.76u"MWh"
        # many feeders on the same busbar, the paths back to it are not a mesh
        ids   = 1:20
        many  = design(vcat(element("grid", "utility"),
                            element("bus", "bus", dirs = fill("bidirectional", 2)),
                            [element("conv$n-", "converter", A = 0.99) for n in ids],
                            [element("load$n-", "motor", P = 10) for n in ids]),
                       vcat(("grid0", "bus0"), [("bus1", "conv$n-0") for n in ids],
                            [("conv$n-1", "load$n-0") for n in ids]))
        @test solve!(many)["system"]["availability"] ≈ 0.99^20
        # too many different demands
        for n in ids
            result(many, "load$n-")["configuration"]["ports"][1]["power"]["value"] = 2.0^n
        end
        @test_logs (:warn, r"too many loads") solve!(many)
        @test !haskey(many, "system") && result(many, "load3-")["availability"] ≈ 0.99
        # solved once more, with a load of an unknown demand
        json["componentInstances"][4] = element("loada", "motor")
        @test !haskey(solve!(json), "system")
    end

    # reliability data for the tests only
    qty(value, unit) = Dict{String,Any}("value" => value, "unit" => unit)
    rdata = Dict{String,Any}(
        "components" => Dict{String,Any}(
            "drive"  => Dict("failureRate" => qty(1.0, "1/yr"), "repairTime" => qty(1, "yr"), "source" => "test"),
            "better" => Dict("failureRate" => qty(1.0, "1/yr"), "repairTime" => qty(8760/9, "h")),
            "cable"  => Dict("failureRate" => qty(2.0, "1/(km yr)"), "repairTime" => qty(365/2, "d"))),
        "defaults"   => Dict{String,Any}("converter" => "drive", "cable" => "cable"))

    @testset "Assessment" begin
        chain = [("grid0", "bus0"), ("bus1", "conva0"), ("bus1", "convb0"),
                 ("conva1", "loada0"), ("convb1", "loadb0")]
        json = design([element("grid", "utility"), element("bus", "bus"),
                       element("conva", "converter", P = 10, units = 2), element("convb", "converter", P = 10),
                       element("loada", "motor", P = 10), element("loadb", "motor", P = 5)], chain)
        json["connections"][1]["length"] = qty(500, "m")        # 1/yr for 0.5 yr, A = 2/3
        result(json, "convb")["specifications"]["availability"] = Dict{String,Any}("A" => 0.8)
        copy = deepcopy(json)
        res  = dcide_availability(json, data = rdata)
        @test json == copy                                      # the design is not changed

        value(x, keys...) = foldl(getindex, keys; init = x)["value"]
        comp = res["components"]
        A    = (cable = 2/3, a = 1 - 0.5^2, b = 0.8)
        @test comp["conva"]["reliability"]["availability"] ≈ 0.5
        @test comp["conva"]["reliability"]["source"] == "test"
        @test value(comp, "conva", "reliability", "repairTime") ≈ 8760
        @test comp["convb"]["reliability"]["source"] == "design"
        @test res["connections"]["grid0-bus0"]["reliability"]["availability"] ≈ A.cable
        @test isnothing(res["connections"]["bus1-conva0"]["reliability"])
        @test comp["loada"]["supply"]["availability"] ≈ A.cable * A.a
        @test comp["loadb"]["supply"]["availability"] ≈ A.cable * A.b
        @test comp["bus"]["supply"]["availability"] ≈ A.cable
        @test res["system"]["availability"] ≈ prod(A)
        @test value(res, "system", "demand") ≈ 15e3
        @test value(res, "system", "downtime") ≈ (1 - prod(A)) * 8760
        @test value(res, "system", "energyNotServed") ≈
            8760 * (10 * (1 - A.cable * A.a) + 5 * (1 - A.cable * A.b))
        # the contribution: the system without the failures of that element, all units at once
        @test value(res["connections"], "grid0-bus0", "contribution") ≈ (A.a * A.b - prod(A)) * 8760
        @test value(comp, "conva", "contribution") ≈ (A.cable * A.b - prod(A)) * 8760
        @test value(comp, "convb", "contribution") ≈ (A.cable * A.a - prod(A)) * 8760
        @test value(comp, "grid", "contribution") == 0
        codes = [w["code"] for w in res["warnings"]]
        @test count(==("no-data"), codes) == 2                  # no data, and cables without a length

        # another component for a type, or for a single element
        better = dcide_availability(json, data = rdata, defaults = Dict("converter" => "better"))
        @test better["components"]["conva"]["reliability"]["availability"] ≈ 0.9
        result(json, "convb")["specifications"]["availability"] = Dict{String,Any}("component" => "better")
        single = dcide_availability(json, data = rdata)
        @test single["components"]["convb"]["reliability"]["availability"] ≈ 0.9
        @test single["components"]["conva"]["reliability"]["availability"] ≈ 0.5
        # without any data, nothing fails
        delete!(result(json, "convb")["specifications"], "availability")
        @test dcide_availability(json)["system"]["availability"] == 1.0
    end

    @testset "Assessment with files" begin
        mktempdir() do dir
            input, output = joinpath(BASE_DIR, "examples/dcide/data/test.json"), joinpath(dir, "result.json")
            open(io -> JSON.print(io, rdata), joinpath(dir, "data.json"), "w")
            dcide_availability(input, output, data = joinpath(dir, "data.json"))
            before, after = JSON.parsefile(input), JSON.parsefile(output)
            res = after["availabilityAssessment"]
            @test all(after[key] == before[key] for key in keys(before))
            # the design does not give the demand of its motors
            @test haskey(res, "system") && isnothing(res["system"])
            @test Set(w["code"] for w in res["warnings"]) == Set(["no-data", "no-demand", "battery"])
            @test Set(keys(res["components"])) == Set(c["id"] for c in before["componentInstances"])
            @test Set(keys(res["connections"])) == Set(c["id"] for c in before["connections"])
            # the output is an input as well, the previous result is replaced
            for c in after["componentInstances"]
                c["componentType"] == "motor" && (c["configuration"]["ports"][1]["power"]["value"] = 30e3)
            end
            open(io -> JSON.print(io, after), output, "w")
            dcide_availability(output, output, data = rdata)
            res = JSON.parsefile(output)["availabilityAssessment"]
            @test 0 < res["system"]["availability"] < 1
            @test res["system"]["demand"]["value"] == 60e3
            # the same as with the network itself
            for c in after["componentInstances"]
                c["componentType"] == "converter" && (c["specifications"]["availability"] = Dict(:A => 0.5))
            end
            @test solve!(after)["system"]["availability"] ≈ res["system"]["availability"]
        end
    end

    @testset "Assessment input" begin
        chain = [("grid0", "wind0"), ("wind1", "load0")]
        json  = design([element("grid", "utility"), element("wind", "converter"), element("load", "motor", P = 1)], chain)
        conv  = result(json, "wind")
        conv["componentType"] = "windmill"
        @test_throws "windmill" dcide_availability(json)
        @test dcide_availability(json, roles = Dict("windmill" => :component))["system"]["availability"] == 1
        @test dcide_availability(json, roles = Dict("windmill" => "component"))["system"]["availability"] == 1
        @test_throws "unknown role" dcide_availability(json, roles = Dict("windmill" => :mill))
        conv["componentType"] = "converter"
        for av in (Dict("A" => 1.1), Dict("A" => "high"), Dict("component" => "other"),
                   Dict("failureRate" => qty(1, "1/yr")), Dict("repairTime" => qty(1, "h")),
                   Dict("failureRate" => qty(1, "1/week"), "repairTime" => qty(1, "h")),
                   Dict("failureRate" => qty(-1, "1/yr"), "repairTime" => qty(1, "h")))
            conv["specifications"]["availability"] = av
            @test_throws ArgumentError dcide_availability(json, data = rdata)
        end
        delete!(conv["specifications"], "availability")
        json["connections"][1]["to"]["componentInstanceId"] = "gone"
        @test_throws "both ends" dcide_availability(json)
        @test_throws ArgumentError dcide_availability(Dict("a" => 1))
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
