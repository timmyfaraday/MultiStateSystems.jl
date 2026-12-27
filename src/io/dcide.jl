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
# v0.4.0 - nodes follow from the ports, errors for unsupported components      #
# v0.4.1 - parallel units, flow direction, ratings, demand of the loads        #
# v0.5.0 - roles of the component types                                        #
################################################################################

# constants ####################################################################
"The role of each component type of DCIDE in the network."
const dcide_roles = Dict{String,Symbol}(
    "utility" => :source, "battery" => :source, "PV" => :source, "motor" => :load,
    "bus" => :bus, "panel" => :bus, "switch" => :component, "protection" => :component,
    "converter" => :component, "transformer" => :component)

# functions ####################################################################
## state-transition diagram
"The entry of a dictionary for any of the `keys`, `nothing` if it is not there."
function field(dict, keys...)
    for key in keys
        dict isa AbstractDict || return nothing
        dict = get(dict, key, nothing)
    end
    return dict
end

"""
    dcide_ports(element)

The ports of a DCIDE element, each with its flow `direction`, its rated `power` and
the power that is `set` by the user in the design. The direction is seen from the
element, i.e., an `"input"` only takes power. The configuration of the design has
priority over the specifications of the product. The rated power is the nominal
one, or the maximum if there is none, for the voltage type of the port.
"""
function dcide_ports(element)
    confs = something(field(element, "configuration", "ports"), [])
    specs = something(field(element, "specifications", "electrical", "ports"), [])
    return map(1:max(length(confs), length(specs))) do n
        conf, spec = get(confs, n, nothing), get(specs, n, nothing)
        type  = field(conf, "voltageType")
        types = isnothing(type) ? ("AC", "DC") : (type,)
        rated = [field(spec, type, "power", key) for key in ("nom", "max") for type in types]
        id    = findfirst(!isnothing, rated)
        set   = field(conf, "power", "value")
        return (direction = something(field(conf, "powerFlowDirection"),
                                      field(spec, "powerFlowDirection"), "bidirectional"),
                power     = isnothing(id) ? Inf * u"W" : float(rated[id]) * u"W",
                set       = isnothing(set) ? nothing : abs(float(set)) * u"W")
    end
end

"Whether power can flow `:in` or `:out` of an element through its port `n`."
function can_flow(ports, n::Int, way::Symbol)
    n in eachindex(ports) || return true
    return ports[n].direction != (way == :in ? "output" : "input")
end

"""
    dcide_power(element)

The rated power of a single unit of a DCIDE element, i.e., the smallest rated power
of its ports. The power is unlimited if it is not given.
"""
dcide_power(element) =
    minimum(port.power for port in dcide_ports(element); init = Inf * u"W")

"""
    dcide_units(element)

The number of parallel units of a DCIDE element, i.e., the `"amount"` in its entry
`"multiple"`.
"""
function dcide_units(element)
    N = something(field(element, "multiple", "amount"), 1)
    N == 1 && return 1
    N isa Integer && N > 1 || throw(ArgumentError(
        "the DCIDE element $(dcide_name(element)) has an invalid number of units: $N"))
    type = something(field(element, "multiple", "type"), "parallel")
    type == "parallel" || throw(ArgumentError(
        "the DCIDE element $(dcide_name(element)) has $N units in $type, only " *
        "parallel units are supported"))
    return Int(N)
end

dcide_name(element) = something(field(element, "designator"), field(element, "id"), "")

"""
    dcide_demand(element)

The demand of a DCIDE load, i.e., the power set in the design, or its rated power if
there is none, for all its parallel units. The result is `nothing` if neither is
given.
"""
function dcide_demand(element)
    ports = dcide_ports(element)
    set   = [port.set for port in ports if !isnothing(port.set)]
    power = isempty(set) ? dcide_power(element) : sum(set)
    return isfinite(power) ? dcide_units(element) * power : nothing
end

"""
    is_tractable(demand)

Whether the output towards all loads together can be determined: the number of its
values, i.e., the sums of any selection of the demands, needs to be limited.
"""
function is_tractable(demand; limit = 20_000)
    sums = Set(0.0)
    for d in demand
        union!(sums, [round(s + ustrip(u"W", d), digits=3) for s in sums])
        length(sums) > limit && return false
    end
    return true
end

"""
    get_std(element)

The state-transition diagram of a single unit of a DCIDE element, i.e., an entry of
its `"componentInstances"` or `"connections"`, following from the entry
`"availability"` in its `"specifications"`:
- with an availability `:A`, a solved diagram with two states;
- with a `:failure`, i.e., `:distr`, `:λ` and `:k`, and a `:repair`, i.e.,
  `:distr`, `:μ` and `:σ`, a diagram with two states and these distributions;
- without this entry, an element which never fails.

The output is limited to the rated power, see [`MultiStateSystems.dcide_power`](@ref).
"""
function get_std(element; power = dcide_power(element))
    av = field(element, "specifications", "availability")
    isnothing(av) && return solvedSTD(prob = [1.0], power = [power])

    power = [power, 0.0u"W"]
    A = field(av, :A)
    isnothing(A) || return solvedSTD(prob = [A, 1 - A], power = power)

    distr = map(((:failure, :λ, :k), (:repair, :μ, :σ))) do (event, par, shape)
        isnothing(field(av, event, :distr)) && throw(ArgumentError(
            "the availability of a DCIDE element needs either `:A`, or the " *
            "distributions of its `:failure` and `:repair`"))
        pars = filter(!isnothing, [field(av, event, par), field(av, event, shape)])
        return field(av, event, :distr)(pars...)
    end

    std = STD()
    add_states!(std, name = ["Available", "Unavailable"], power = power, init = [1.0, 0.0])
    add_transitions!(std, states = [(1,2), (2,1)], distr = collect(distr))
    return std
end

## network
"""
    check_design(json::AbstractDict, roles::AbstractDict)

Throws an `ArgumentError` if the `json` is not a DCIDE design, if it has components of
a type without a role, or if a cable is not connected at both ends.
"""
function check_design(json::AbstractDict, roles::AbstractDict)
    all(key -> field(json, key) isa AbstractVector, ("componentInstances", "connections")) ||
        throw(ArgumentError("a DCIDE design needs the lists `componentInstances` and " *
                            "`connections`"))
    wrong = setdiff(values(roles), (:source, :load, :bus, :component))
    isempty(wrong) || throw(ArgumentError(
        "unknown role $(join(wrong, ", ")), choose from source, load, bus, component"))
    types = unique(element["componentType"] for element in json["componentInstances"])
    other = sort!([type for type in types if !haskey(roles, type)])
    isempty(other) || throw(ArgumentError(
        "the DCIDE component type $(join(other, ", ")) is not supported, give its role"))
    ids   = Set(element["id"] for element in json["componentInstances"])
    loose = [element["id"] for element in json["connections"]
                if !all(field(element, side, "componentInstanceId") in ids for side in ("from", "to"))]
    isempty(loose) || throw(ArgumentError(
        "the DCIDE connection $(join(loose, ", ")) is not connected at both ends"))
end

"""
    build_network(json::AbstractDict; roles=dcide_roles, std=get_std)

The network of a DCIDE design. The behavior of its elements is not solved yet. It
follows from the function `std(element; power)`, see
[`MultiStateSystems.get_std`](@ref). The `roles` give the role of each component type:
`:source`, `:load`, `:bus` or `:component`. By default,

- utilities, batteries and PV systems are sources;
- motors are users, followed by the buses and panels;
- buses and panels are components at a node;
- switches, protection, converters and transformers are components on an edge in
  between their two ports, or at a node if these do not have two ports;
- connections are components on an edge, i.e., the cables.

The output of a bus or panel is not limited, as the powers at its ports are not a
rating of the busbar. A component on an edge transfers in the directions its ports allow, a cable in the
directions the ports at its ends allow. Parallel units of a source or a component are
independent of each other. The parallel conductors of a cable are a single element.

If the demand of each motor is known, the last user is the design as a whole, with
type `"system"`. It receives the power of all motors together, up to the demand of
each, and hence accounts for the capacity they share. It is left out, with a warning,
if there are too many loads with a different demand.

Each element has the position `:id` in the DCIDE design, its `:name` and its `:type`
as properties. A motor has its `:demand` as well, if it is known.
"""
function build_network(json::AbstractDict; roles::AbstractDict=dcide_roles, std=get_std)
    check_design(json, roles)
    ntw = Network()

    # each port has its own node, except for the ports of a bus or panel
    node, ports, N = Dict{String,Vector{Int}}(), Dict{String,Vector}(), 0
    for element in json["componentInstances"]
        role, id  = roles[element["componentType"]], element["id"]
        ports[id] = dcide_ports(element)
        n         = role == :component && length(ports[id]) == 2 ? 2 : 1
        node[id]  = collect(N .+ (1:n))
        N += n
    end
    port(side) = something(field(side, "port"), 0) + 1
    function terminal(side)
        nodes = node[side["componentInstanceId"]]
        return length(nodes) == 1 ? only(nodes) : nodes[port(side)]
    end
    flow(side, way) = can_flow(ports[side["componentInstanceId"]], port(side), way)

    # the edge(s) between two nodes, in the directions that are allowed
    function add_edge!(edge, forth, back; units = 1, prop...)
        forth || back || throw(ArgumentError(
            "no power can flow through the DCIDE element $(prop[:name]), given the " *
            "flow direction of its ports"))
        for _ in 1:units
            forth && back ? add_bidirectional_component!(ntw; edge = edge, prop...) :
                add_component!(ntw; edge = forth ? edge : reverse(edge), prop...)
        end
    end

    users, loads = PropDict[], PropDict[]
    for (id, element) in enumerate(json["componentInstances"])
        type, nodes, prts = element["componentType"], node[element["id"]], ports[element["id"]]
        prop, units = (id = id, name = element["id"], type = type), dcide_units(element)
        role, power = roles[type], dcide_power(element)
        if role == :source
            # a source which only takes power, e.g., a charging battery, has no output
            can_flow(prts, 1, :out) || (power = 0.0u"W")
            behavior = std(element; power = power)
            for _ in 1:units add_source!(ntw; node = only(nodes), std = behavior, prop...) end
        elseif role == :load
            demand = dcide_demand(element)
            push!(loads, PropDict(:node => only(nodes), pairs(prop)...))
            isnothing(demand) || (loads[end][:demand] = demand)
        elseif length(nodes) == 2
            add_edge!(Tuple(nodes),
                      can_flow(prts, 1, :in) && can_flow(prts, 2, :out),
                      can_flow(prts, 2, :in) && can_flow(prts, 1, :out);
                      units = units, std = std(element; power = power), prop...)
        else
            units == 1 || throw(ArgumentError(
                "the DCIDE element $(dcide_name(element)) has $units parallel units, " *
                "this is not supported for a $type without two ports"))
            role == :bus && (power = Inf * u"W")
            add_component!(ntw; node = only(nodes), std = std(element; power = power), prop...)
            role == :bus && push!(users, PropDict(:node => only(nodes), pairs(prop)...))
        end
    end
    for usr in Iterators.flatten((loads, users)) add_user!(ntw; usr...) end

    for (id, element) in enumerate(json["connections"])
        fr, to = element["from"], element["to"]
        add_edge!((terminal(fr), terminal(to)), flow(fr, :out) && flow(to, :in),
                                                flow(to, :out) && flow(fr, :in);
                  std = std(element; power = dcide_power(element)),
                  id = id, name = element["id"], type = "cable")
    end

    # the design as a whole, i.e., a node which is fed by all loads
    known    = !isempty(loads) && all(haskey(load, :demand) for load in loads)
    feasible = known && is_tractable(load[:demand] for load in loads)
    known && !feasible && @warn "there are too many loads with a different demand to " *
                                "evaluate the DCIDE design as a whole"
    if feasible
        for load in loads
            add_component!(ntw; edge = (load[:node], N + 1), type = "demand",
                                std = solvedSTD(prob = [1.0], power = [load[:demand]]))
        end
        add_user!(ntw; node = N + 1, type = "system",
                       demand = sum(load[:demand] for load in loads))
    end

    return ntw
end

"""
    solve_elements!(ntw::MultiStateSystems.AbstractNetwork, cls; kwargs...)

Solve all state-transition diagrams in the network `ntw` which are not solved yet,
using the stochastic process `cls`.
"""
function solve_elements!(ntw::AbstractNetwork, cls::AbstractStochasticProcess; kwargs...)
    for elm in elements(ntw)
        haskey(elm, :std) && !get_info(elm[:std], :solved) &&
            solve!(elm[:std], cls; kwargs...)
    end
end

## output
"""
    availability(ugf::MultiStateSystems.AbstractUGF, demand)

The probability that the output is at least the `demand`, or that there is any output
if the demand is `nothing`.
"""
function availability(ugf::AbstractUGF, demand)
    served(val) = isnothing(demand) ? val > zero(val) : val >= demand || val ≈ demand
    return sum(prb for (val, prb) in zip(ugf.val, ugf.prb) if served(val);
               init = zero(first(ugf.prb)))
end

"The results of a user: its generating function, demand and indices."
function user_results(usr::PropDict)
    demand = get(usr, :demand, nothing)
    res    = Dict{String,Any}("ugf" => usr[:ugf], "demand" => demand,
                              "availability" => availability(usr[:ugf], demand))
    isnothing(demand) || (res["EENS"] = EENS(usr[:ugf], demand = demand))
    return res
end

"""
    extend_json!(json::AbstractDict, ntw::MultiStateSystems.AbstractNetwork)

Add the results of the network `ntw` to the DCIDE design `json`: an entry `"std"`
for each source, component and connection, i.e., the diagram of a single unit, and
the following entries for each motor, bus and panel:
- `"ugf"`: the generating function of the output it can receive,
- `"demand"`: the demand, `nothing` if it is unknown,
- `"availability"`: the probability that the demand is served, or that there is any
  output if the demand is unknown,
- `"EENS"`: the expected energy not served in a year, if the demand is known.

These entries hold for a single load, i.e., if all others do not need any power. The
entry `"system"` of the `json` has the same results for all motors together, if the
demand of each is known. Its `"availability"` is the probability that all demand is
served at the same time.
"""
function extend_json!(json::AbstractDict, ntw::AbstractNetwork)
    delete!(json, "system")
    for elm in elements(ntw)
        elm[:type] == "demand" && continue
        list = elm[:type] == "cable" ? "connections" : "componentInstances"
        json[list][elm[:id]]["std"] = elm[:std]
    end
    for usr in ntw.usr
        if usr[:type] == "system" json["system"] = user_results(usr)
        else merge!(json["componentInstances"][usr[:id]], user_results(usr)) end
    end
    return json
end

## solve
"""
    solve!(json::AbstractDict, cls=SteadyStateProcess(); kwargs...)

Solve a design of DCIDE, i.e., a tool to design DC systems, given as the `json`
dictionary it exports.

The behavior of a component, source or connection is given by an additional entry
`"availability"` in its `"specifications"`, see [`MultiStateSystems.get_std`](@ref).
The corresponding state-transition diagrams are solved with the stochastic process
`cls` and its named arguments `kwargs`. The results are added to `json`, see
[`MultiStateSystems.extend_json!`](@ref).

# Example
```julia-repl
julia> using JSON
julia> json = JSON.parsefile("design.json")
julia> json["componentInstances"][1]["specifications"]["availability"] =
            Dict(:A => 0.9999)
julia> solve!(json)
```
"""
function solve!(json::AbstractDict, cls::AbstractStochasticProcess=SteadyStateProcess();
                kwargs...)
    ntw = build_network(json)
    solve_elements!(ntw, cls; kwargs...)
    solve!(ntw)
    return extend_json!(json, ntw)
end
