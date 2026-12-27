# Distributions

## Introduction

A distribution describes the time ``φ`` spent in a state before a transition is made,
i.e., the sojourn time. The parameters have the unit of a time.

| Distribution | Short | Typical use |
|:-------------|:------|:------------|
| [`Exponential`](@ref) | `𝑬` | random failures, i.e., a constant failure rate |
| [`Weibull`](@ref) | `𝑾` | wear-out, for a shape above one |
| [`Normal`](@ref) | `𝑵` | a planned duration with some spread |
| [`LogNormal`](@ref) | `𝑳` | repairs |

The short form is typed as `\biE`, `\biW`, `\biN` and `\biL`, followed by a tab.

!!! note
    The package Distributions.jl exports the same names. Import only one of both, or use
    the full name, e.g., `MultiStateSystems.Weibull`.

## Weights

Each distribution has a weight ``ω``, by default one. If more than one transition leaves
a state, the weight is the probability that this transition is the one taken. The
weights out of a state add up to one:

```julia
add_transitions!(std, states = [(1,2), (1,3)],
                      distr  = [Weibull(20.0u"yr", 2.0, 0.7), Weibull(30.0u"yr", 3.0, 0.3)])
```

The weight can also be a function of the time at which the state is entered, e.g.,
`t -> 0.5 + 0.01u"1/yr" * t`.

!!! warning
    A weight is not the same as two failures which compete, i.e., where the first one to
    occur is the one that counts. Take two failures with the same failure rate ``λ``. If
    these compete, the state is left at the rate ``2λ``. With a weight of 0.5 each, it is
    left at the rate ``λ``. For constant rates, use a `rate` for each transition, which
    then compete.

## Exponential

```@docs
Exponential
𝑬
```

## Weibull

```@docs
Weibull
𝑾
```

## Normal

```@docs
Normal
𝑵
```

## LogNormal

```@docs
LogNormal
𝑳
```

## Functions

These functions are not exported.

```@docs
MultiStateSystems.pdf
MultiStateSystems.cdf
MultiStateSystems.ccdf
```
