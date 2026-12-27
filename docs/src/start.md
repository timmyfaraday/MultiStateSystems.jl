# Getting Started

This page determines how much energy a load misses in a year. The load is supplied by
a generator, through two parallel cables:

```
generator (node 1) ===== cable 1, cable 2 ===== load (node 2)
```

## The states of a component

A cable can carry 60 MW and fails once in ten years on average. A repair takes ten
days. This is a [state-transition diagram](@ref "State-Transition Diagrams") with two
states, and a transition for the failure and for the repair:

```@example start
using MultiStateSystems, Unitful

cable = STD()
add_states!(cable, name  = ["available", "unavailable"],
                   power = [60.0u"MW", 0.0u"MW"],
                   init  = [1.0, 0.0])
add_transitions!(cable, states = [(1,2), (2,1)],
                        distr  = [Exponential(10.0u"yr"), Exponential(10.0u"d")])
nothing # hide
```

Quantities have a unit, through the package
[Unitful.jl](https://github.com/PainterQubits/Unitful.jl).

## The probability of each state

A [stochastic process](@ref "Stochastic Processes") gives the probability of each
state, here in the long run:

```@example start
solve!(cable, SteadyStateProcess())
MultiStateSystems.get_sprop(cable, :prob)
```

The generator delivers 100 MW, 50 MW or nothing. Its state probabilities are known, so
there is nothing to solve:

```@example start
generator = solvedSTD(prob  = [0.90, 0.07, 0.03],
                      power = [100.0u"MW", 50.0u"MW", 0.0u"MW"])
nothing # hide
```

## The network

A [network](@ref "Networks") connects the sources, components and users:

```@example start
ntw = Network()
add_source!(ntw, node = 1, std = generator)
add_components!(ntw, edge = [(1,2), (1,2)], std = cable)
add_user!(ntw, node = 2, ind = [:EENS, :GRA])
solve!(ntw)
nothing # hide
```

The output towards the load is the smallest of the output of the generator, `s1`, and
the sum of what both cables can carry, `c1 + c2`:

```@example start
load = ntw.usr[1]
load[:str]
```

The result is a [generating function](@ref "Generating Functions"), i.e., each possible
output with its probability:

```@example start
[load[:ugf].val load[:ugf].prb]
```

The [indices](@ref "Indices") follow from this function: the expected energy not served
for a demand of 100 MW, and the probability that at least half of it is delivered:

```@example start
load[:EENS], GRA(load, 0.5)
```

## Wear-out

Suppose that a cable wears out: it rarely fails in the first years. This is a Weibull
distribution. As the failure rate now depends on the age of the cable, a semi-Markov
process is needed. It gives the state probabilities over time:

```@example start
cable = STD()
add_states!(cable, power = [60.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
add_transitions!(cable, states = [(1,2), (2,1)],
                        distr  = [Weibull(11.3u"yr", 3.0), LogNormal(log(10.0)u"d", 0.3)])
solve!(cable, SemiMarkovProcess(), tsim = 20.0u"yr", dt = 1.0u"d")

time = MultiStateSystems.get_prop(cable, :time)
U    = MultiStateSystems.get_prop(cable, 2, :prob)
[time[1:1826:end] U[1:1826:end]]
```

A network takes such a diagram in the same way. All its results are then time series as
well.
