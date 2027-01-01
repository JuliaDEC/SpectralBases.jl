# The position in `fine` of each function of `coarse`.
function nested_modes(fine::FourierBasis, coarse::FourierBasis)
    positions = indexin(modes(coarse), modes(fine))
    nothing in positions && throw(ArgumentError(
        "prolong!: the fine basis lacks a Fourier function of the coarse basis"))
    return Vector{Int}(positions)
end

"""
    prolong!(c_fine, fine::FourierBasis, c_coarse, coarse::FourierBasis)
    prolong!(c_fine, fine::SplineFourierBasis, c_coarse, coarse::SplineFourierBasis)

Write into `c_fine` the coefficients, in the basis `fine`, of the function that has the coefficients
`c_coarse` in the basis `coarse`. The function is the same, up to round-off.

Two Fourier bases are nested if each function of `coarse` is a function of `fine`. Two
spline–Fourier bases are nested if also the degrees are equal, the last breaks are equal, and each
break of `coarse` is a break of `fine`. The comparison of the breaks has no tolerance.

Throws an `ArgumentError` for a pair that is not nested and for coefficients whose indices do not
start at 1, and a `DimensionMismatch` if the coefficients do not fit to their basis, before an entry
of `c_fine` changes. If the element type of `c_fine` cannot hold the result, the conversion throws its
own error after `c_fine` is zeroed, so its old entries are then lost.

```jldoctest
julia> using FunctionSpacesBase: prolong!

julia> prolong!(zeros(5), FourierBasis(2), [1.0, 2.0, 3.0], FourierBasis(1))
5-element Vector{Float64}:
 1.0
 2.0
 0.0
 3.0
 0.0
```
"""
function prolong!(c_fine, fine::FourierBasis{<:Any, D}, c_coarse,
        coarse::FourierBasis{<:Any, D}) where {D}
    positions = nested_modes(fine, coarse)
    Base.require_one_based_indexing(c_fine, c_coarse)
    check_coefficients(c_fine, fine)
    check_coefficients(c_coarse, coarse)
    c = copy(c_coarse)      # the two vectors can be one
    fill!(c_fine, 0)
    c_fine[positions] = c
    return c_fine
end

# The fine splines hold the coarse function, so its values at their Greville points determine it.
function prolong!(c_fine, fine::SplineFourierBasis, c_coarse, coarse::SplineFourierBasis)
    degree(fine.radial) == degree(coarse.radial) ||
        throw(ArgumentError("prolong!: the degrees of the splines differ"))
    x, y = radial_breaks(fine), radial_breaks(coarse)
    # `lt = <` because `isless` tells -0.0 from 0.0.
    last(x) == last(y) && all(t -> insorted(t, x; lt = <), y) ||
        throw(ArgumentError("prolong!: the breaks of the splines are not nested"))
    positions = nested_modes(fine.angular, coarse.angular)
    Base.require_one_based_indexing(c_fine, c_coarse)
    check_coefficients(c_fine, fine)
    check_coefficients(c_coarse, coarse)
    ξ = nodes(fine.radial)
    values = spline_matrix(coarse.radial, ξ, 0) * reshape(c_coarse, nbasis(coarse))
    C = lu(spline_matrix(fine.radial, ξ, 0)) \ values
    fill!(c_fine, 0)
    reshape(c_fine, nbasis(fine))[:, positions] = C
    return c_fine
end
