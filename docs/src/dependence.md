# Dependence

## Introduction

By default, all elements of a network are independent of each other. There are two ways in
which they may depend on each other.

## Dependent sources

Sources with `dep = true` are in the same state at all times, e.g., wind turbines which
see the same wind. This also holds across networks, so that the sources in the feeders of
a wind farm depend on each other as well.

The example compares two wind turbines with dependent and independent output:

```@example dep
using MultiStateSystems, Unitful

wind = solvedSTD(prob = [0.3, 0.7], power = [0.0u"MW", 2.0u"MW"])

function farm(dep)
    ntw = Network()
    add_sources!(ntw, node = [1, 1], std = wind, dep = dep)
    add_user!(ntw, node = 1)
    solve!(ntw)
    return [ntw.usr[1][:ugf].val ntw.usr[1][:ugf].prb]
end
farm(true)
```

```@example dep
farm(false)
```

All dependent sources need the same number of states with the same probabilities. Their
output may differ, e.g., for wind turbines with a different rating.

With dependent sources, the properties `:std` and `:GRA` of a user describe the network
itself, rather than the wind: the output if all dependent sources are at their rated
output, see [`solve!`](@ref solve!(ntw::MultiStateSystems.AbstractNetwork)). The properties `:ugf` and
`:EENS` do include the wind.

## Elements which are the same

Elements with `eval_dep = true` that are added by one call of a plural function are in the
same state at all times. Use this if one physical element is represented more than once:

```@example dep
transformer = solvedSTD(prob = [0.9, 0.1], power = [10.0u"MW", 0.0u"MW"])

ntw = Network()
add_source!(ntw, node = 1)
add_components!(ntw, edge = [(1,2), (1,2)], std = transformer, eval_dep = true)
add_user!(ntw, node = 2)
solve!(ntw)
[ntw.usr[1][:ugf].val ntw.usr[1][:ugf].prb]
```

A bidirectional component is an example: it consists of two components, one for each
direction, which are in the same state.
