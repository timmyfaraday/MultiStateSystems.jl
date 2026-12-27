# Networks

## Introduction

A network connects sources, components and users. It is a directed graph:
- a **source** is located at a node, and gives an output,
- a **component** is located on an edge or at a node, and limits the power that it can
  transfer,
- a **user** is located at a node, and receives the output.

The output towards a user is the maximum flow from all sources to that user, given the
state of all sources and components. Hence, a series connection is limited by its
weakest element, and the output of a parallel connection adds up.

```@example network
using MultiStateSystems, Unitful

unit  = solvedSTD(prob = [0.95, 0.05], power = [50.0u"MW", 0.0u"MW"])
cable = solvedSTD(prob = [0.99, 0.01], power = [80.0u"MW", 0.0u"MW"])

ntw = Network()
add_sources!(ntw, node = [1, 2], std = unit)
add_components!(ntw, edge = [(1,3), (2,3)], std = cable)
add_bidirectional_component!(ntw, edge = (1,2), std = cable)
add_user!(ntw, node = 3, ind = [:EENS])
solve!(ntw)
ntw.usr[1][:str]
```

This is the structure function towards the user, i.e., its output for given states of the
sources `s` and components `c`. Its value for all combinations of states gives the
[generating function](@ref "Generating Functions"):

```@example network
[ntw.usr[1][:ugf].val ntw.usr[1][:ugf].prb]
```

```@docs
Network
```

## The arguments

All elements are added in the same way: the named arguments are the properties of the
element. The plural functions take a vector for the arguments that differ between the
elements, and a single value for those that are the same.

| Argument | Of | Meaning |
|:---------|:---|:--------|
| `node` | source, component, user | the node at which the element is located |
| `edge` | component | the tuple `(fr, to)` of nodes |
| `std` | source, component | a solved state-transition diagram |
| `ugf` | source, component | a generating function |
| `ntw` | source, component | another network and the index of its user, `(ntw, 1)` |
| `dep` | source | the source is dependent, see [Dependence](@ref) |
| `eval_dep` | source, component, user | the elements are in the same state, see [Dependence](@ref) |
| `ind` | user | the [Indices](@ref) to determine |

An element without `std`, `ugf` or `ntw` is perfect: it never fails and has an unlimited
capacity.

## Sources

```@docs
add_source!
add_sources!
```

## Components

```@docs
add_component!
add_components!
add_bidirectional_component!
add_bidirectional_components!
```

## Users

```@docs
add_user!
add_users!
```

## Solution

```@docs
solve!(ntw::MultiStateSystems.AbstractNetwork)
```

## Networks in networks

A network can be the source or a component of another network. This splits a large system
into small ones, which are solved much faster:

```@example network
feeder = Network()
add_source!(feeder, node = 2, std = unit)
add_component!(feeder, edge = (2,1), std = cable)
add_user!(feeder, node = 1)

plant = Network()
add_sources!(plant, node = 1, ntw = fill((feeder, 1), 10))
add_user!(plant, node = 1, ind = [:EENS])
solve!(plant)
plant.usr[1][:EENS]
```

There is no need to solve the feeder first. Although it is the same network, the plant
has ten independent feeders.
