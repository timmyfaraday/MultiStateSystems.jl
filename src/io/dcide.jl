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
################################################################################

# constants ####################################################################
const dcide_bus_types = ("bus", "panel")
const dcide_cmp_types = ("switch", "protection", "converter", "transformer")
const dcide_src_types = ("utility", "battery", "PV")
const dcide_usr_types = ("motor",)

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
    dcide_power(element)

The nominal power of a DCIDE element, i.e., that of the first port, either AC or
DC. The power is unlimited if it is not given.
"""
function dcide_power(element)
    ports = field(element, "specifications", "electrical", "ports")
    (isnothing(ports) || isempty(ports)) && return Inf * u"W"
    for type in ("AC", "DC")
        nom = field(first(ports), type, "power", "nom")
        isnothing(nom) || return float(nom) * u"W"
    end
    return Inf * u"W"
end

"""
    get_std(element)

The state-transition diagram of a DCIDE element, i.e., an entry of its
`"componentInstances"` or `"connections"`, following from the entry
`"availability"` in its `"specifications"`:
- with an availability `:A`, a solved diagram with two states;
- with a `:failure`, i.e., `:distr`, `:λ` and `:k`, and a `:repair`, i.e.,
  `:distr`, `:μ` and `:σ`, a diagram with two states and these distributions;
- without this entry, a perfect element with an unlimited power.
"""
function get_std(element)
    av = field(element, "specifications", "availability")
    isnothing(av) && return solvedSTD(prob = [1.0], power = [Inf]u"MW")

    power = [dcide_power(element), 0.0u"W"]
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
    build_network(json::AbstractDict)

The network of a DCIDE design. The behavior of its elements is not solved yet.

- utilities, batteries and PV systems are sources;
- motors are users, followed by the buses and panels;
- buses and panels are components at a node;
- switches, protection, converters and transformers are components on an edge in
  between their two ports, or at a node if these do not have two ports;
- connections are components on an edge, i.e., the cables.

All components on an edge are bidirectional. Each element has the position `:id`
in the DCIDE design, its `:name` and its `:type` as properties.
"""
function build_network(json::AbstractDict)
    ntw = Network()

    # each port has its own node, except for the ports of a bus or panel
    node, N = Dict{String,Vector{Int}}(), 0
    for element in json["componentInstances"]
        type  = element["componentType"]
        ports = type in dcide_cmp_types &&
                length(field(element, "configuration", "ports")) == 2 ? 2 : 1
        node[element["id"]] = collect(N .+ (1:ports))
        N += ports
    end
    function terminal(side)
        nodes = node[side["componentInstanceId"]]
        return length(nodes) == 1 ? only(nodes) : nodes[side["port"] + 1]
    end

    users = PropDict[]
    for (id, element) in enumerate(json["componentInstances"])
        type, nodes = element["componentType"], node[element["id"]]
        prop = (id = id, name = element["id"], type = type)
        if type in dcide_src_types
            add_source!(ntw; node = only(nodes), std = get_std(element), prop...)
        elseif type in dcide_usr_types
            add_user!(ntw; node = only(nodes), prop...)
        elseif type in dcide_bus_types
            add_component!(ntw; node = only(nodes), std = get_std(element), prop...)
            push!(users, PropDict(:node => only(nodes), pairs(prop)...))
        elseif type in dcide_cmp_types && length(nodes) == 1
            add_component!(ntw; node = only(nodes), std = get_std(element), prop...)
        elseif type in dcide_cmp_types
            add_bidirectional_component!(ntw; edge = Tuple(nodes),
                                              std = get_std(element), prop...)
        else
            throw(ArgumentError("the DCIDE component type $type is not supported"))
        end
    end
    for usr in users add_user!(ntw; usr...) end

    for (id, element) in enumerate(json["connections"])
        add_bidirectional_component!(ntw; edge = (terminal(element["from"]),
                                                  terminal(element["to"])),
                                          std = get_std(element),
                                          id = id, name = element["id"], type = "cable")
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
    extend_json!(json::AbstractDict, ntw::MultiStateSystems.AbstractNetwork)

Add the results of the network `ntw` to the DCIDE design `json`: an entry `"std"`
for each source, component and connection, and an entry `"ugf"` for each user, bus
and panel.
"""
function extend_json!(json::AbstractDict, ntw::AbstractNetwork)
    for elm in elements(ntw)
        list = elm[:type] == "cable" ? "connections" : "componentInstances"
        json[list][elm[:id]]["std"] = elm[:std]
    end
    for usr in ntw.usr
        json["componentInstances"][usr[:id]]["ugf"] = usr[:ugf]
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
