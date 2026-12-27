# Data of the Anholt wind farm

| File | Content |
|:-----|:--------|
| `anholt.csv` | ten-minute averages over 2013: the wind speed at the Anholt wind farm [m/s], and the power [MW] a Siemens SWT-3.6-120 wind turbine delivers at that wind speed |
| `Anholt.xlsx` | the source of `anholt.csv`, including the time stamps |
| `feeders.csv` | the inter-array cables: the feeder, the nodes `fr` and `to`, the length [km] and the cross-section [mm²]. The power goes from `fr` to `to`. Node 1 is the offshore substation, all other nodes have a wind turbine |
| `turbine.csv` | failure rate [1/yr] and repair rate [1/hr] of the sub-assemblies of a wind turbine, Table II of the paper |

The wind speeds are from the open data of
[Ørsted](https://orsted.com/en/our-business/offshore-wind/wind-data). There are 52,214
samples: 346 of the 52,560 ten-minute intervals in a year are missing.
