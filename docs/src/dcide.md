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

Any other type results in an `ArgumentError`.

## Availability

```@docs
MultiStateSystems.get_std
```

## Results

```@docs
MultiStateSystems.extend_json!
```
