################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.5.0 - init                                                                #
################################################################################

# The availability of a DCIDE design, with plain JSON as input and output. All
# quantities are written as in DCIDE, i.e., {"value": 16.55, "unit": "h"}.

# constants ####################################################################
const HOURS = 8760                                                              # h/yr

const dcide_units_time   = Dict("h" => 1.0, "min" => 1/60, "d" => 24.0, "yr" => HOURS)
const dcide_units_length = Dict("m" => 1.0, "km" => 1e3, "ft" => 0.3048)
const dcide_units_rate   = Dict("1/h" => 1.0, "1/yr" => 1/HOURS)
const dcide_units_rate_length = Dict("1/(km yr)" => 1/HOURS/1e3)

const dcide_assumptions = [
    "The results are averages in the long run, for constant failure and repair rates.",
    "The elements fail and are repaired independently of each other.",
    "Protection is perfect: a fault only affects the element itself.",
    "The demand is constant, and each unit can always supply its rated power.",
    "The repair times are those of the data, which may leave out the wait for spare parts."]

# reliability data #############################################################
quantity(value, unit) = Dict{String,Any}("value" => value, "unit" => unit)

"The value of a quantity `{value, unit}` in the base unit of `units`, `nothing` if not given."
function read_quantity(qty, units, name)
    isnothing(field(qty, "value")) && return nothing
    value, unit = qty["value"], field(qty, "unit")
    haskey(units, unit) || throw(ArgumentError(
        "the $name has the unit $unit, choose from $(join(sort!(collect(keys(units))), ", "))"))
    value isa Real && isfinite(value) && value >= 0 || throw(ArgumentError(
        "the $name needs to be a positive number, got $value"))
    return float(value) * units[unit]
end

"""
    element_reliability(element, type, data, defaults)

The reliability of a single unit of a DCIDE element with the given `type`, as an entry
of the results, from its own data, or the `data` of its component or the default one: its `"availability"`, and if known its `"failureRate"`, `"repairTime"`
and `"source"`. The result is a string with the reason if there are no data.
"""
function element_reliability(element, type, data, defaults)
    name  = "DCIDE element $(dcide_name(element))"
    given = field(element, "specifications", "availability")
    A     = field(given, "A")
    if !isnothing(A)
        A isa Real && 0 <= A <= 1 || throw(ArgumentError(
            "the availability of the $name needs to be in [0,1], got $A"))
        return Dict{String,Any}("availability" => float(A), "source" => "design")
    end

    key = isnothing(given) ? get(defaults, type, nothing) : field(given, "component")
    if isnothing(given) && isnothing(key) return "there are no reliability data" end
    if isnothing(key)
        entry, source = given, "design"
    else
        entry = field(data, "components", key)
        isnothing(entry) && throw(ArgumentError(
            "there are no reliability data for the component $key"))
        source = field(entry, "source")
    end

    rate = field(entry, "failureRate")
    if haskey(dcide_units_rate_length, field(rate, "unit"))
        len = read_quantity(field(element, "length"), dcide_units_length, "length of the $name")
        isnothing(len) && return "the length is not given"
        λ = read_quantity(rate, dcide_units_rate_length, "failure rate of the $name") * len
    else
        λ = read_quantity(rate, dcide_units_rate, "failure rate of the $name")
    end
    r = read_quantity(field(entry, "repairTime"), dcide_units_time, "repair time of the $name")
    (isnothing(λ) || isnothing(r)) && throw(ArgumentError(
        "the reliability of the $name needs a `failureRate` and a `repairTime`"))

    res = Dict{String,Any}("availability" => 1 / (1 + λ * r), "source" => source,
                           "failureRate" => quantity(λ * HOURS, "1/yr"),
                           "repairTime"  => quantity(r, "h"))
    isnothing(key) || (res["component"] = key)
    return res
end

# results ######################################################################
"The supply of a user, from the values in W and the probabilities of its states."
function supply(val, prb, demand)
    served(v) = isnothing(demand) ? v > 0 : v >= demand || v ≈ demand
    down = sum((p for (v, p) in zip(val, prb) if !served(v)); init = 0.0)
    res  = Dict{String,Any}(
        "demand"       => isnothing(demand) ? nothing : quantity(demand, "W"),
        "availability" => 1 - down,
        "downtime"     => quantity(down * HOURS, "h/yr"))
    isnothing(demand) || (res["energyNotServed"] = quantity(
        sum(max(demand - v, 0.0) * p for (v, p) in zip(val, prb)) * HOURS / 1e3, "kWh/yr"))
    return res
end
plain_watt(x) = isnothing(x) ? nothing : float(ustrip(u"W", x))

"""
    contributions(ntw, usr)

The reduction of the downtime of the user `usr`, in h/yr, if an element never fails,
for each element with the key (type is a cable, position in the design).
"""
function contributions(ntw::AbstractNetwork, usr::PropDict)
    sts    = element_states(ntw, :power, u"W", Blocks(), nothing)
    demand = plain_watt(usr[:demand])
    function down(sts)
        val, prb = ugo(usr[:str], sts, Condition())
        return supply(val, prb, demand)["downtime"]["value"]
    end

    groups = Dict{Tuple{Bool,Int},Set{Tuple{Symbol,Int}}}()
    for (type, list) in ((:cmp, ntw.cmp), (:src, ntw.src)), (n, elm) in enumerate(list)
        elm[:type] == "demand" && continue
        grp = sts.grp[(type, n)]
        length(sts.prb[grp]) == 2 &&
            push!(get!(groups, (elm[:type] == "cable", elm[:id]), Set{Tuple{Symbol,Int}}()), grp)
    end

    base = down(sts)
    return Dict(key => begin
        prb = merge(sts.prb, Dict(grp => [1.0, 0.0] for grp in grps))
        max(base - down(ElementStates(sts.val, sts.grp, prb)), 0.0)
    end for (key, grps) in groups)
end

"The remarks on a design that limit the validity of the results."
function dcide_warnings(design, roles, missing_data, system)
    list = Dict{String,Any}[]
    note(code, message, ids) = isempty(ids) || push!(list,
        Dict{String,Any}("code" => code, "message" => message, "ids" => ids))
    components = design["componentInstances"]
    of(type) = [c["id"] for c in components if c["componentType"] == type]

    for reason in sort!(unique(last.(missing_data)))
        note("no-data", "Assumed to never fail, as $reason.",
             [id for (id, why) in missing_data if why == reason])
    end
    note("no-demand", "The power of the load is not given: it counts as served if there " *
         "is any output, and the design as a whole is not assessed.",
         [c["id"] for c in components if roles[c["componentType"]] == :load &&
                                         isnothing(dcide_demand(c))])
    note("battery", "The state of charge is not taken into account: the battery can supply " *
         "its rated power for any duration, which overestimates the availability.", of("battery"))
    note("PV", "The irradiance is not taken into account: the PV system can supply its rated " *
         "power at all times, which overestimates the availability.", of("PV"))
    loads = [c["id"] for c in components if roles[c["componentType"]] == :load]
    isempty(loads) && note("no-load", "The design has no loads to assess.", ["design"])
    isnothing(system) && !isempty(loads) && all(w["code"] != "no-demand" for w in list) &&
        note("too-large", "There are too many loads with a different demand to assess the " *
             "design as a whole.", loads)
    return list
end

# assessment ###################################################################
"""
    dcide_availability(design::AbstractDict; data=Dict(), defaults=Dict(), roles=Dict())
    dcide_availability(input::AbstractString, output::AbstractString; kwargs...)

Assess the availability of a `design` of DCIDE. The result only has plain values, so
that it can be written as JSON. With the paths of two files, the design is read from
the `input`, and written to the `output` with the result in an additional entry
`"availabilityAssessment"`. The rest of the design is not changed.

# Arguments
- `data`: the reliability data, or the path of a JSON file with these data. The package
  does not come with any data: an element without data never fails, with a warning;
- `defaults`: replaces the component that is used for a type in the `data`, e.g.,
  `Dict("converter" => "pv-inverter")`;
- `roles`: the role of other component types, i.e., `:source`, `:load`, `:bus` or
  `:component`, e.g., `Dict("charger" => :load)`.

An element can have its own data in the entry `"availability"` of its
`"specifications"`, which is either
- `{"A": 0.999}`,
- `{"failureRate": {"value": 0.1, "unit": "1/yr"}, "repairTime": {"value": 8, "unit": "h"}}`,
- `{"component": "rectifier"}`, i.e., one of the components in the `data`.

# Reliability data
The `data` have the entry `"components"`, with a `"failureRate"`, a `"repairTime"` and
preferably a `"source"` for the name of each component, and the entry `"defaults"`, with
the name of the component for each type in DCIDE, and for `"cable"`:
```json
{"components": {"drive": {"failureRate": {"value": 0.1, "unit": "1/yr"},
                          "repairTime": {"value": 8, "unit": "h"}, "source": "…"}},
 "defaults": {"converter": "drive"}}
```
The unit of a failure rate is `1/yr`, `1/h` or, for a cable with a length, `1/(km yr)`.
That of a repair time is `min`, `h`, `d` or `yr`.

# Result
- `"system"`: the supply of all loads together, `nothing` if a demand is unknown;
- `"components"`, `"connections"`: for the `id` of each element its `"reliability"`,
  its `"contribution"`, i.e., the reduction of the downtime of the system if this
  element never fails, and for a load, bus or panel its `"supply"`;
- `"warnings"`, `"assumptions"`: the limits of the assessment.

A supply has the `"demand"`, the `"availability"`, i.e., the probability that this
demand is served, the `"downtime"` and the `"energyNotServed"`. That of a single load
or bus also has its `"states"`, and holds if all other loads do not need any power.

# Example
```julia-repl
julia> dcide_availability("design.json", "result.json", data = "reliability.json")
```
"""
function dcide_availability(design::AbstractDict; data=Dict{String,Any}(),
                            defaults::AbstractDict=Dict{String,String}(),
                            roles::AbstractDict=Dict{String,Symbol}())
    roles    = merge(dcide_roles, Dict{String,Symbol}(k => Symbol(v) for (k, v) in roles))
    data isa AbstractString && (data = JSON.parsefile(data))
    defaults = merge(Dict{String,String}(something(field(data, "defaults"), Dict())),
                     Dict{String,String}(defaults))
    check_design(design, roles)

    # reliability data
    lists = (("componentInstances", false), ("connections", true))
    rel, missing_data = Dict{String,Any}(), Tuple{String,String}[]
    for (list, is_cable) in lists, element in design[list]
        type = is_cable ? "cable" : element["componentType"]
        !is_cable && roles[type] == :load && continue
        res = element_reliability(element, type, data, defaults)
        res isa String ? push!(missing_data, (element["id"], res)) : (rel[element["id"]] = res)
    end
    function std(element; power)
        A = haskey(rel, element["id"]) ? rel[element["id"]]["availability"] : 1.0
        return A == 1 ? solvedSTD(prob = [1.0], power = [power]) :
                        solvedSTD(prob = [A, 1 - A], power = [power, 0.0u"W"])
    end

    # network
    ntw = build_network(design; roles = roles, std = std)
    solve!(ntw)
    n      = findfirst(usr -> usr[:type] == "system", ntw.usr)
    system = isnothing(n) ? nothing : ntw.usr[n]
    saved  = isnothing(system) ? Dict() : contributions(ntw, system)
    result(usr) = supply(plain_watt.(usr[:ugf].val), usr[:ugf].prb, plain_watt(get(usr, :demand, nothing)))

    # results
    res = Dict{String,Any}(
        "tool"        => Dict{String,Any}("name" => "MultiStateSystems.jl",
                                          "version" => string(pkgversion(@__MODULE__))),
        "system"      => isnothing(system) ? nothing : result(system),
        "components"  => Dict{String,Any}(), "connections" => Dict{String,Any}(),
        "warnings"    => dcide_warnings(design, roles, missing_data, system),
        "assumptions" => copy(dcide_assumptions))
    for (list, is_cable) in lists, (id, element) in enumerate(design[list])
        entry = Dict{String,Any}("reliability" => get(rel, element["id"], nothing))
        entry["contribution"] = isnothing(system) ? nothing :
            quantity(get(saved, (is_cable, id), 0.0), "h/yr")
        if !is_cable
            entry["designator"], entry["units"] = dcide_name(element), dcide_units(element)
        end
        res[is_cable ? "connections" : "components"][element["id"]] = entry
    end
    for usr in ntw.usr
        usr[:type] == "system" && continue
        entry = result(usr)
        entry["states"] = [Dict{String,Any}("probability" => p,
            "power" => isfinite(v) ? quantity(plain_watt(v), "W") : nothing)
            for (v, p) in zip(usr[:ugf].val, usr[:ugf].prb)]
        res["components"][usr[:name]]["supply"] = entry
    end
    return res
end
function dcide_availability(input::AbstractString, output::AbstractString; kwargs...)
    design = JSON.parsefile(input)
    design["availabilityAssessment"] = dcide_availability(design; kwargs...)
    open(io -> JSON.print(io, design, 2), output, "w")
    return output
end
