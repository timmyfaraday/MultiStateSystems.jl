# DCIDE

## Introduction

[DCIDE](https://dcide.app) is a tool to design dc systems, which exports a design as a
JSON file. The package determines the output towards each load of such a design:

```@example dcide
using JSON, MultiStateSystems, Unitful

json = JSON.parsefile(joinpath(BASE_DIR, "examples/dcide/data/test.json"))

for element in json["componentInstances"]
    if element["componentType"] == "converter"
        element["specifications"]["availability"] =
            Dict(:failure => Dict(:distr => Exponential, :λ => 20.0u"yr", :k => nothing),
                 :repair  => Dict(:distr => Exponential, :μ => 5.0u"hr", :σ => nothing))
    end
end

solve!(json)
motor = only(c for c in json["componentInstances"] if c["designator"] == "M-2")
[motor["ugf"].val motor["ugf"].prb]
```

The design does not give the power of its motors, hence `"availability"` is the
probability that there is any output. With a demand, it is the probability that this
demand is served, and the expected energy not served is known as well:

```@example dcide
for element in json["componentInstances"]
    if element["componentType"] == "motor"
        element["configuration"]["ports"][1]["power"]["value"] = 30e3
    end
end

solve!(json)
motor["demand"], motor["availability"], motor["EENS"]
```

Each load is evaluated as if it is the only one. The entry `"system"` has the results
for all loads together, i.e., the probability that these are served at the same time:

```@example dcide
json["system"]["demand"], json["system"]["availability"], json["system"]["EENS"]
```

```@docs
solve!(json::AbstractDict, cls::MultiStateSystems.AbstractStochasticProcess=SteadyStateProcess(); kwargs...)
```

## Elements

| Role | Component type in DCIDE |
|:-----|:------------------------|
| source | `utility`, `battery`, `PV` |
| component on an edge | `switch`, `protection`, `converter`, `transformer`, and all cables |
| component at a node, and user | `bus`, `panel` |
| user | `motor` |

Any other type results in an `ArgumentError`, unless its role is given to
[`dcide_availability`](@ref). The following entries of an element are
taken into account:

| Entry in DCIDE | Use |
|:---------------|:----|
| `powerFlowDirection` of a port | a component only transfers in the directions its ports allow, a cable in those the ports at its ends allow |
| rated `power` of a port, for its `voltageType` | the output is limited to the smallest rating, also without reliability data; the maximum is used if there is no nominal power |
| `multiple` | independent parallel units, each with the full rated power; the parallel conductors of a cable are a single element |
| `power` in the configuration of a motor | the demand, by default its rated power |

!!! note
    A battery and a PV system are sources which can supply their rated power at all
    times: the state of charge and the irradiance are not taken into account. A fault
    does not affect the elements next to it, i.e., protection is assumed to be perfect.

```@docs
MultiStateSystems.build_network
MultiStateSystems.dcide_power
```

## Availability

```@docs
MultiStateSystems.get_std
```

## Results

```@docs
MultiStateSystems.extend_json!
```

## Assessment with JSON files

`dcide_availability` reads a design and writes it back with the results, using plain JSON
only. Hence, another program can show the results, or call the package as a service. The
package does not come with reliability data:

```@example dcide
qty(value, unit) = Dict("value" => value, "unit" => unit)
data = Dict(
    "components" => Dict(
        "drive"  => Dict("failureRate" => qty(0.05, "1/yr"), "repairTime" => qty(5, "h")),
        "busbar" => Dict("failureRate" => qty(0.02, "1/yr"), "repairTime" => qty(10, "h"))),
    "defaults"   => Dict("converter" => "drive", "bus" => "busbar"))

design = JSON.parsefile(joinpath(BASE_DIR, "examples/dcide/data/test.json"))
for element in design["componentInstances"]
    if element["componentType"] == "motor"
        element["configuration"]["ports"][1]["power"]["value"] = 30e3
    end
end

res = dcide_availability(design, data = data)
print(JSON.json(res["system"]))
```

```@docs
dcide_availability
```
