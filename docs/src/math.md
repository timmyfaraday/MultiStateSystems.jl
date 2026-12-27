# Mathematical Background

## Markov process

With the rates ``λ_{ij}(t)`` of the transitions from state ``i`` to state ``j``, the state
probabilities ``p_i(t)`` follow from

```math
\frac{\mathrm{d} p_j(t)}{\mathrm{d} t} = \sum_{i \neq j} p_i(t) λ_{ij}(t) - p_j(t) \sum_{i \neq j} λ_{ji}(t).
```

For constant rates, the solution is a matrix exponential, which is determined by
uniformization. It has only positive terms, so the result does not suffer from
cancellation. Rates which depend on time are integrated by a fourth-order method with an
adaptive step.

The steady state follows from the same equation with a derivative of zero. It is solved by
the algorithm of Grassmann, Taksar and Heyman, a Gaussian elimination without
subtractions. Small probabilities are therefore as accurate as large ones.

## Semi-Markov process

Each transition from state ``i`` to state ``j`` has a density ``f_{ij}(φ)`` and
distribution function ``F_{ij}(φ)`` of the sojourn time ``φ``, and a weight ``ω_{ij}(t)``
for a state which is entered at time ``t``. The frequency ``h_j(t)`` at which state ``j``
is entered follows from a set of Volterra integral equations:

```math
h_j(t) = \sum_i \left( p_i(0) ω_{ij}(0) f_{ij}(t) + \int_0^t h_i(τ) ω_{ij}(τ) f_{ij}(t-τ) \mathrm{d} τ \right).
```

The probability of a state is that it has been entered, and not been left since:

```math
p_i(t) = p_i(0) R_i(t,0) + \int_0^t h_i(τ) R_i(t-τ,τ) \mathrm{d} τ,
\qquad R_i(φ,τ) = 1 - \sum_j ω_{ij}(τ) F_{ij}(φ).
```

The density ``f`` may be infinite at zero, e.g., for a Weibull distribution with a shape
below one, or very narrow with respect to the time step, e.g., for a repair of hours in a
simulation of years. The package therefore does not sample it. The unknown is the expected
number of entries into a state during each time step, i.e., the integral of ``h``. These
entries are spread uniformly over the step. The expected number of exits then only depends
on the average of ``F`` over a step, which is always finite.

This has three consequences:
- each entry into one state is an exit from another one, so the probabilities add up to one
  for any time step,
- all terms are positive, and so are the probabilities,
- the error decreases with the square of the time step.

The script `examples/semi_markov/moura_droguett.jl` shows this for a case with a
semi-analytical solution.

## Universal generating function

The universal generating function of an element ``c`` with the outputs ``v_s`` and
probabilities ``p_s(t)`` of its states ``s`` is

```math
ω_c(z,t) = \sum_s p_s(t) \, z^{v_s}.
```

States with the same output are merged, which keeps the number of terms small.

## Universal generating operator

The operator combines the functions of all elements into that of a user ``u``:

```math
ω_u(z,t) = \sum_{γ} \left( \prod_{s \in γ} p_s(t) \right) z^{f_u(γ)},
```

where the tuple ``γ`` has a state for each element, and the structure function ``f_u(γ)``
gives the output towards the user.

The number of tuples grows exponentially with the number of elements. The package avoids
this in three steps:
1. **Structure function**: the output towards a user is the maximum flow from the sources
   to that user. Series and parallel connections in the network are reduced step by step to
   minima and sums. What remains, e.g., a bridge, is a minimum over all minimal cuts.
2. **Folding**: the function of a sum or minimum follows from that of its arguments, two at
   a time, where states with the same output are merged after each step.
3. **Conditioning**: folding needs independent arguments. If an element appears more than
   once, or is in the same state as another one, the operator is applied for each of its
   states, and the results are weighted with the probability of that state. The same holds
   for the state which all dependent sources share.

## Reliability indices

With the output ``v_i`` and probability ``p_i`` of each state towards a user, the expected
energy not served for a demand ``D``, and the generation ratio availability for a ratio
``r``, are

```math
\mathrm{EENS} = 8760\,\mathrm{hr} \cdot \sum_i p_i \max(D - v_i, 0),
\qquad
\mathrm{GRA}(r) = \sum_{i:\, v_i \geq r \cdot \max_j v_j} p_i.
```
