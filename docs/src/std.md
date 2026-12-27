# State-Transition Diagrams

## Introduction

A state-transition diagram (`STD`) is a directed graph: each vertex is a state of a
component, each edge a transition between two states. Both have properties, which are
passed as named arguments.

| Property | Of | Meaning |
|:---------|:---|:--------|
| `power` or `flow` | state | the output of the component in this state |
| `init` | state | the probability of the state at time zero |
| `name` | state | a description, which is not used by the package |
| `rate` | transition | a transition rate: a number, or a function of time |
| `distr` | transition | the distribution of the time until the transition, see [Distributions](@ref) |

Any other property is stored as is. The states are numbered in the order in which they
are added.

```@docs
STD
```

## States

```@docs
add_state!
add_states!
```

## Transitions

```@docs
add_transition!
add_transitions!
```

## Results

A [stochastic process](@ref "Stochastic Processes") adds the probability `:prob` to each
state, and the points in `:time` to the diagram. Use the following functions, which are
not exported, to read the properties of the diagram `std`:

| Function | Result |
|:---------|:-------|
| `MultiStateSystems.get_prop(std, :time)` | a property of the diagram |
| `MultiStateSystems.get_prop(std, 2, :prob)` | a property of state 2 |
| `MultiStateSystems.get_sprop(std, :prob)` | a property of all states |

If the state probabilities are known beforehand, there is no need for transitions:

```@docs
solvedSTD
```
