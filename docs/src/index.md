# MultiStateSystems.jl

## Overview

MultiStateSystems.jl is a Julia package to determine the availability and the
reliability of systems whose components have more than two states, e.g., a wind
farm which delivers any part of its rated power, or a dc grid in which a fault
either takes down one feeder or the entire bus.

The approach has two steps:
1. The states of each component are described by a **state-transition diagram**. A
   stochastic process gives the probability of each state: a Markov process, its
   steady state, or a semi-Markov process if the failure and repair rates depend on
   the time already spent in a state, e.g., for wear-out.
2. The components are combined in a **network** of sources, components and users. The
   universal generating operator gives the probability of each possible output
   towards a user, and reliability indices such as the expected energy not served.

This avoids a single state-transition diagram for the entire system, of which the
number of states grows exponentially with the number of components.

## Installation

The latest stable release of MultiStateSystems.jl can be installed using the Julia
package manager:

```
] add MultiStateSystems
```

In order to test whether the package works, run:

```
] test MultiStateSystems
```

## Where to go from here

- [Getting Started](@ref): a small system from start to end.
- The manual: [State-Transition Diagrams](@ref), [Distributions](@ref),
  [Stochastic Processes](@ref), [Networks](@ref), [Dependence](@ref),
  [Generating Functions](@ref), [Indices](@ref) and [DCIDE](@ref).
- [Examples](@ref): the numerical illustrations of the papers that use the package.
- [Mathematical Background](@ref) and the [Developer's Guide](@ref).

## Acknowledgements

The primary developer is Tom Van Acker
([@timmyfaraday](https://github.com/timmyfaraday)), with support from the following
contributors:
- Glenn Emmers ([@glenn-sergej](https://github.com/Glenn-sergej)): semi-Markov
  implementation, DCIDE implementation, LVDC examples
- Gayan Abeynayake ([@gayan86](https://github.com/gayan86)): Anholt wind farm example

## License

This code is provided under a BSD license.
