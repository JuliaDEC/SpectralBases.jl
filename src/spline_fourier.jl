"""
    SplineFourierBasis(breaks, degree, angular)

The products ``B_i(\\rho)\\,f_k(\\theta, \\zeta)`` of the clamped B-splines ``B_i`` of the given degree on
`breaks` and the functions ``f_k`` of the [`DoubleFourierBasis`](@ref) `angular`. The number type is
that of `angular`. The first break is the axis ``\\rho = 0``.

The coefficients are a matrix with one row per spline and one column per mode, and `nbasis` returns
its shape. A vector with the same entries serves as well. The points of `tabulate` are a tuple of
three vectors, ``\\rho``, ``\\theta`` and ``\\zeta``. The table holds the derivatives in ``\\rho`` up to the
degree of the splines. At a break, a derivative that jumps has its value from the right, and at the
last break from the left.

Throws an `ArgumentError` if the breaks are not finite and strictly increasing, if there are fewer
than two, if the first one is not zero, or if the degree is negative. `tabulate` throws an
`ArgumentError` for a radius outside the breaks and a `DomainError` for an infinite angle.

```jldoctest
julia> using FunctionSpacesBase: nbasis

julia> basis = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 1; nfp = 5));

julia> nbasis(basis)
(5, 15)
```
"""
struct SplineFourierBasis{T} <: AbstractFieldBasis{T, 3}
    radial::BSplineBasis{T, GeneralMesh{T}}
    angular::DoubleFourierBasis{T}

    function SplineFourierBasis(breaks::AbstractVector, degree::Integer,
            angular::DoubleFourierBasis{T}) where {T}
        m = GeneralMesh{T}(breaks)
        axis = first(breakpoints(m))
        iszero(axis) || throw(ArgumentError("the first break is $axis, not the axis ρ = 0"))
        return new{T}(BSplineBasis(m, degree), angular)
    end
end

nbasis(b::SplineFourierBasis) = (nbasis(b.radial), ndofs(b.angular))
ndofs(b::SplineFourierBasis) = prod(nbasis(b))
modes(b::SplineFourierBasis) = modes(b.angular)
radial_breaks(b::SplineFourierBasis) = breakpoints(mesh(b.radial))

struct SplineFourierTable{T} <: AbstractBasisTable{T, 3}
    basis::SplineFourierBasis{T}
    B::Vector{Matrix{T}}      # the derivatives of the splines, of the orders 0 to the degree
    angular::FourierTable{T, 2}
end

# The derivatives of order d of all splines at the points x: one row per point.
function spline_matrix(b::BSplineBasis{T}, x, d) where {T}
    B = zeros(promote_type(T, eltype(x)), length(x), nbasis(b))
    for (i, t) in enumerate(x)
        j, values = evaluate_all(b, t, d)
        B[i, j:(j + length(values) - 1)] = values
    end
    return B
end

function tabulate(b::SplineFourierBasis{T}, points::NTuple{3, AbstractVector}) where {T}
    ρ, edge = convert(Vector{T}, points[1]), last(radial_breaks(b))
    for t in ρ
        0 ≤ t ≤ edge || throw(ArgumentError("a radial point is $t, outside 0 ≤ ρ ≤ $edge"))
    end
    B = [spline_matrix(b.radial, ρ, d) for d in 0:degree(b.radial)]
    return SplineFourierTable{T}(b, B, tabulate(b.angular, points[2:3]))
end

Base.size(t::SplineFourierTable) = (size(t.B[1], 1), size(t.angular)...)
ndofs(t::SplineFourierTable) = ndofs(t.basis)

"""
    SpectralBases.radial_matrix(table, d)

The derivatives of order `d` of the B-splines at the radial points of `table`, the table of a
[`SplineFourierBasis`](@ref): one row per point and one column per spline. The matrix belongs to the
table, so a caller does not change it.

Throws an `ArgumentError` if `d` is negative or larger than the degree of the splines.

```jldoctest
julia> using FunctionSpacesBase: tabulate

julia> basis = SplineFourierBasis([0, 1], 1, DoubleFourierBasis(0, 0));

julia> SpectralBases.radial_matrix(tabulate(basis, ([0, 0.25], [0], [0])), 1)
2×2 Matrix{Float64}:
 -1.0  1.0
 -1.0  1.0
```
"""
function radial_matrix(t::SplineFourierTable, d::Integer)
    p = length(t.B) - 1
    0 ≤ d ≤ p ||
        throw(ArgumentError("the radial order $d is not between 0 and the degree $p"))
    return t.B[d + 1]
end

# An array of values as a matrix: one row per radius, one column per pair of angles.
radial_rows(v, t::SplineFourierTable) = reshape(v, size(t.B[1], 1), size(t.angular.F, 2))

function check_operators(t::SplineFourierTable, ops)
    foreach(op -> radial_matrix(t, op[1]), ops)
end

function eval_and_derivs!(u, t::SplineFourierTable, c, ops)
    check_arrays(t, c, u, ops)
    check_operators(t, ops)
    C = reshape(c, nbasis(t.basis))
    for (v, op) in zip(u, ops)
        S, F = angular_factors(t.angular, op[2:3])
        mul!(radial_rows(v, t), rmul!(radial_matrix(t, op[1]) * C, S), F)
    end
    return u
end

function assemble_dual!(c̄, t::SplineFourierTable, u, ops)
    check_arrays(t, c̄, u, ops)
    check_operators(t, ops)
    C̄ = reshape(c̄, nbasis(t.basis))
    for (v, op) in zip(u, ops)
        S, F = angular_factors(t.angular, op[2:3])
        W = rmul!(radial_rows(v, t) * transpose(F), S)
        mul!(C̄, transpose(radial_matrix(t, op[1])), W, true, true)
    end
    return c̄
end
