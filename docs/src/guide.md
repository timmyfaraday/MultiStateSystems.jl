# Developer's Guide

## Structure of the code

| Folder | Content |
|:-------|:--------|
| `src/core` | abstract types, solution flags, measures and shared functions |
| `src/dst` | distributions |
| `src/std` | state-transition diagrams |
| `src/stp` | stochastic processes |
| `src/ntw` | networks: sources, components and users |
| `src/mss` | generating functions, structure function, generating operator and indices |
| `src/io` | import of designs from DCIDE |

The abbreviations return in the names: `cmp`, `src` and `usr` for a component, source and
user, `msr` for a measure, `prb` for a probability and `val` for an output. A function
with a name that starts with `n` counts, e.g., `ns(std)` is the number of states.

## To add ...

- **a distribution**: add a file to `src/dst` with a struct that has a weight `ω`, and the
  functions `density`, `lower` and `upper`, i.e., the unweighted density, distribution and
  survival function. See `src/dst/weibull.jl`.
- **an index**: add a function to `src/mss/ind.jl`, and its name to `indices`.
- **a measure**: add its name to `MsrSet` and its unit to `UnitDict` in `src/core/msr.jl`.
- **an example**: add a subfolder to `examples` with its own `Project.toml`, and a row to
  the page [Examples](@ref).

## Tests and documentation

Run the tests, and build the documentation, with

```
julia --project -e 'using Pkg; Pkg.test()'
julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'
```

The examples in the documentation run during its build, which fails if one of these does
not work, if a reference is broken, or if an exported function is not documented.

## Internal functions

```@autodocs
Modules = [MultiStateSystems]
Public  = false
Filter  = f -> !(f in (MultiStateSystems.pdf, MultiStateSystems.cdf, MultiStateSystems.ccdf,
                       MultiStateSystems.get_std, MultiStateSystems.extend_json!))
```
