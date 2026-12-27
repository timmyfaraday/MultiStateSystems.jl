# Examples

The folder `examples` of the repository holds the numerical illustrations of the papers
that use the package. Each subfolder has its own environment (`Project.toml`) and scripts
which run from scratch. The scripts share only `examples/common.jl`.

The header of each script says what it reproduces of the paper, and how its results
differ. The tables and figures are written to `output/` in the subfolder, which the
repository holds as well. A name which ends in a number is that of the table or figure in
the paper.

To run a script, instantiate the environment of its subfolder first, which requires Julia
v1.11 or later, e.g.,

```
julia --project=examples/wind_farm -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/wind_farm examples/wind_farm/anholt.jl
```

Each script takes less than a minute, most of it for compilation.

## Offshore wind farm

Folder `wind_farm`. M. G. Abeynayake, T. Van Acker, D. Van Hertem and J. Liang,
*Analytical Model for Availability Assessment of Large-Scale Offshore Wind Farms
Including Their Collector System*, IEEE Transactions on Sustainable Energy, 12(4), 2021,
[doi:10.1109/TSTE.2021.3075182](https://doi.org/10.1109/TSTE.2021.3075182).

| Section | Script | Content | Tables and figures |
|:--------|:-------|:--------|:-------------------|
| II | `illustration.jl` | a wind farm with four wind turbines | eqs. (19) to (25) |
| III | `anholt.jl` | the Anholt wind farm, with 111 wind turbines and their cables | Table I, Figs. 6 to 10 |

The illustration gives the values of the paper. For the Anholt wind farm, the expected
energy not served due to the cables is within 1 % of the paper. That due to the wind
turbines is 7.2 instead of 3.9 GWh/yr. The former value also follows by hand from the data
in the paper.

## LVDC system with a battery

Folder `lvdc_battery`. G. Emmers, T. Van Acker and J. Driesen, *A semi-Markovian approach
to evaluate the availability of low voltage direct current systems with integrated battery
storage*, Reliability Engineering & System Safety, 243, 109811, 2024,
[doi:10.1016/j.ress.2023.109811](https://doi.org/10.1016/j.ress.2023.109811).

| Section | Script | Content | Tables and figures |
|:--------|:-------|:--------|:-------------------|
| 4 | `lvdc_battery.jl` | the components, dc bus and loads of an industrial LVDC system, with a semi-Markov and a Markov process | Figs. 11 to 14, 16 to 22 and 24 to 28 |

## Protection of LVDC systems

Folder `lvdc_protection`. The short-circuit, the protection devices and the feeders are
modeled in `faults.jl`, which both papers share.

1. G. Emmers, T. Van Acker, S. Ravyts and J. Driesen, *The Impact of Protection Devices
   on the Availability of Low-Voltage Direct Current Microgrids*, Reliability Engineering
   & System Safety.
2. G. Emmers, T. Van Acker and J. Driesen, *Availability of Multi-infeed Industrial LVDC
   Grids with Multiple Zones Considering Timely Protection*, ICDCM, 2025.

| Paper | Script | Content | Tables and figures |
|:------|:-------|:--------|:-------------------|
| 1 | `protection_devices.jl` | the probability to clear a fault in time, and its impact on the dc bus | Table 4, Figs. 5 to 7 and 10 to 23 |
| 2 | `multi_zone.jl` | a system with a single dc bus against one with two zones | Figs. 3 to 9, as `icdcm_fig_*.pdf` |

Both papers print a rate of 7.43e-4 1/yr/km for the random cable failures, whereas their
figures follow from 7.43e-2 1/yr/km. The scripts use the latter.

## Verification of the semi-Markov process

Folder `semi_markov`. M. das Chagas Moura and E. L. Droguett, *Mathematical formulation
and numerical treatment based on transition frequency densities and quadrature methods for
non-homogeneous semi-Markov processes*, Reliability Engineering & System Safety, 94(2),
2009.

| Script | Content |
|:-------|:--------|
| `moura_droguett.jl` | a component which degrades, against a semi-analytical solution, and an optical monitoring system for oil wells, against a Monte Carlo simulation |

## DCIDE design

Folder `dcide`.

| Script | Content |
|:-------|:--------|
| `dcide.jl` | the output towards the loads of a design from DCIDE, see [DCIDE](@ref) |
