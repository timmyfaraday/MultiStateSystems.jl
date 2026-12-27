# Generating Functions

## Introduction

A universal generating function holds the possible outputs of an element, or towards a
user, with their probabilities. The operator combines the functions of all elements into
that of a user when a [network](@ref "Networks") is solved, see
[Universal generating operator](@ref).

```@docs
UGF
UGF(msr::Symbol)
```

## Results of a network

The following properties are set for each user in a solved network:

| Property | Content |
|:---------|:--------|
| `ntw.usr[1][:str]` | the structure function |
| `ntw.usr[1][:ugf]` | the generating function |
| `ntw.usr[1][:std]` | a solved state-transition diagram, to use in another network |
| `ntw.usr[1][:EENS]`, `ntw.usr[1][:GRA]` | the [Indices](@ref), if requested |

The structure function shows how the output depends on the sources `s` and components `c`,
numbered in the order in which they are added.
