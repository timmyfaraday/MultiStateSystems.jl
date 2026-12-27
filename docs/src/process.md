# Stochastic Processes

## Introduction

A stochastic process gives the probability of each state in a
[state-transition diagram](@ref "State-Transition Diagrams"):

```julia
solve!(std, cls; tsim, dt)
```

| Process `cls` | Transitions | Result |
|:--------------|:------------|:-------|
| [`SteadyStateProcess`](@ref) | constant `rate`, or `Exponential` | the probabilities in the long run |
| [`MarkovProcess`](@ref) | `rate`, which may depend on time, or `Exponential` | the probabilities over time |
| [`SemiMarkovProcess`](@ref) | any `distr` with a weight | the probabilities over time |

Use a semi-Markov process if a rate depends on the time spent in the state, e.g., for
wear-out or a realistic repair time. In the long run, only the mean of each distribution
matters. During the first years, however, the difference with a Markov process may be an
order of magnitude, see [LVDC system with a battery](@ref).

## Steady state

```@docs
SteadyStateProcess
solve!(std::MultiStateSystems.AbstractSTD, cls::SteadyStateProcess)
```

## Markov

```@docs
MarkovProcess
solve!(std::MultiStateSystems.AbstractSTD, cls::MarkovProcess)
```

## Semi-Markov

```@docs
SemiMarkovProcess
solve!(std::MultiStateSystems.AbstractSTD, cls::SemiMarkovProcess)
```

## Short sojourn times

```@docs
state_conv
```
