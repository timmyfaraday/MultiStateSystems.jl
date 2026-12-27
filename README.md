# MultiStateSystems.jl

<a href="https://github.com/timmyfaraday/MultiStateSystems.jl/actions?query=workflow%3ACI"><img src="https://github.com/timmyfaraday/MultiStateSystems.jl/workflows/CI/badge.svg"></img></a>
<a href="https://timmyfaraday.github.io/MultiStateSystems.jl/"><img src="https://github.com/timmyfaraday/MultiStateSystems.jl/workflows/Documentation/badge.svg"></img></a>

[![Active Development](https://img.shields.io/badge/Maintenance%20Level-Actively%20Developed-brightgreen.svg)](https://github.com/timmyfaraday/MultiStateSystems.jl)

## Overview

MultiStateSystems.jl is a Julia package to determine the availability and the reliability of systems whose components have more than two states, e.g., a wind farm which delivers any part of its rated power. The states of each component are described by a state-transition diagram, which is solved as a Markov process, its steady state, or a semi-Markov process for failure and repair rates that are not constant, e.g., due to wear-out. The components are then combined in a network of sources, components and users, for which the universal generating operator gives the output towards each user, and reliability indices such as the expected energy not served.

## Installation

The latest stable release of MultiStateSystems.jl can be installed using the Julia package manager:

```julia
(v1.11) pkg> add MultiStateSystems
```
This package supports Julia v1.11 and later.

In order to test whether the package works, run:
```julia
(v1.11) pkg> test MultiStateSystems
```

## Usage

```julia
using MultiStateSystems, Unitful

# a cable that wears out, and is repaired in ten days
cable = STD()
add_states!(cable, power = [60.0u"MW", 0.0u"MW"], init = [1.0, 0.0])
add_transitions!(cable, states = [(1,2), (2,1)],
                        distr  = [Weibull(11.3u"yr", 3.0), LogNormal(log(10.0)u"d", 0.3)])
solve!(cable, SemiMarkovProcess(), tsim = 20.0u"yr", dt = 1.0u"d")

# two of these cables between a generator of 100 MW and a load
ntw = Network()
add_source!(ntw, node = 1, std = solvedSTD(prob = [1.0], power = [100.0u"MW"]))
add_components!(ntw, edge = [(1,2), (1,2)], std = cable)
add_user!(ntw, node = 2, ind = [:EENS])
solve!(ntw)

ntw.usr[1][:ugf]            # the possible outputs and their probability over time
ntw.usr[1][:EENS]           # the expected energy not served over time
```

The [documentation](https://timmyfaraday.github.io/MultiStateSystems.jl/) has an introduction, a manual and the mathematical background.

## Examples

The numerical illustrations of the papers that use the package can be found in the `examples`-folder. They run on the current version.

| Folder | Paper |
|:-------|:------|
| `wind_farm` | [Analytical Model for Availability Assessment of Large-Scale Offshore Wind Farms Including Their Collector System](https://doi.org/10.1109/TSTE.2021.3075182) |
| `lvdc_battery` | [A semi-Markovian approach to evaluate the availability of low voltage direct current systems with integrated battery storage](https://doi.org/10.1016/j.ress.2023.109811) |
| `lvdc_protection` | The Impact of Protection Devices on the Availability of Low-Voltage Direct Current Microgrids, and Availability of Multi-infeed Industrial LVDC Grids with Multiple Zones Considering Timely Protection |

## Contributing

Changes reach `main` through a pull request that the package owner, Tom Van Acker ([@timmyfaraday](https://github.com/timmyfaraday)), reviews. The template asks for a summary, the changes, any breaking changes and how they were validated.

## Acknowledgements

The primary developer is Tom Van Acker ([@timmyfaraday](https://github.com/timmyfaraday)), with support from the following contributors:
- Glenn Emmers ([@glenn-sergej](https://github.com/Glenn-sergej)): semi-Markov implementation, DCIDE implementation, LVDC examples
- Gayan Abeynayake ([@gayan86](https://github.com/gayan86)): Anholt wind farm example

## License

This code is provided under a BSD license.
