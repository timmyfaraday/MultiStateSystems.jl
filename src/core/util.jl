################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - init                                                                #
# v0.4.0 - checked named arguments, tolerant state merging, no type piracy     #
################################################################################

# named arguments ##############################################################
"""
    is_single(key::Symbol, value)

Whether the `value` of the named argument `key` holds for all items, rather than
being an array with a specific value for each item. A vector of symbols passed as
the indices `ind` holds for all users.
"""
is_single(key::Symbol, value) = !(value isa AbstractVecOrMat)
is_single(key::Symbol, value::AbstractVector{Symbol}) = key == :ind

"""
    item_indices(kwargs)

The indices of the items described by the named arguments `kwargs`, throws an
`ArgumentError` if the arrays do not share the same size.
"""
function item_indices(kwargs)
    arrays = [key => value for (key, value) in pairs(kwargs) if !is_single(key, value)]
    isempty(arrays) && return CartesianIndices((1,))
    allequal(size(value) for (_, value) in arrays) ||
        throw(ArgumentError("the array arguments need to have the same size, got " *
            join(("$key: $(join(size(value), "×"))" for (key, value) in arrays), ", ")))
    return CartesianIndices(last(first(arrays)))
end

"""
    item(kwargs, id; excl=())

The named arguments of the item with index `id`, except for those in `excl`.
"""
item(kwargs, id; excl=()) =
    PropDict(key => is_single(key, value) ? value : value[id]
                for (key, value) in pairs(kwargs) if !(key in excl))

# weights ######################################################################
"""
    eval_param(ω, t::Number)

Evaluate the parameter `ω`, i.e., a number or a function of time, at time `t`.

# Example
```julia-repl
julia> MultiStateSystems.eval_param(0.95, 10.0u"hr")
0.95

julia> MultiStateSystems.eval_param(t -> 0.9 + 0.01u"1/hr" * t, 5.0u"hr")
0.95
```
"""
eval_param(ω::Number, t::Number) = ω
eval_param(ω::Function, t::Number) = _UF.uconvert(_UF.NoUnits, ω(t))

# state-space reduction ########################################################
"""
    merge_states(val::AbstractVector, prb::AbstractVector)

Sort the states by value and merge those with the same value, adding up their
probabilities. Values which only differ by rounding, i.e., by less than 1e-10 of
the largest finite value, are the same value. The probabilities can be numbers
or time series, the values can be numbers or tuples of numbers.
"""
function merge_states(val::AbstractVector, prb::AbstractVector)
    length(val) == length(prb) || throw(DimensionMismatch(
        "got $(length(val)) values and $(length(prb)) probabilities"))
    isempty(val) && return collect(val), collect(prb)

    atol = 1e-10 * largest(val)
    idx  = sortperm(val)
    mval, mprb = [val[idx[1]]], eltype(prb)[prb[idx[1]]]
    for ni in Iterators.drop(idx, 1)
        # rounding can separate equal tuples, hence all candidates are checked
        id = findlast_same(mval, val[ni], atol)
        if isnothing(id)
            push!(mval, val[ni])
            push!(mprb, prb[ni])
        else
            mprb[id] = mprb[id] .+ prb[ni]
        end
    end

    return mval, mprb
end

largest(val::AbstractVector{<:Number}) =
    maximum(abs(v) for v in val if isfinite(v); init=zero(float(first(val))))
largest(val::AbstractVector{<:Tuple}) = maximum(largest(collect(v)) for v in val)

same(a::Number, b::Number, atol) = isequal(a, b) || abs(a - b) <= atol
same(a::Tuple, b::Tuple, atol) = all(same(x, y, atol) for (x, y) in zip(a, b))

findlast_same(mval::Vector{<:Number}, v, atol) =
    same(mval[end], v, atol) ? length(mval) : nothing
function findlast_same(mval::Vector{<:Tuple}, v, atol)
    for id in reverse(eachindex(mval))
        same(mval[id], v, atol) && return id
        # the first entries are sorted
        first(mval[id]) < first(v) - atol && return nothing
    end
    return nothing
end
