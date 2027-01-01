"""
    space, blocks = regular_space(basis)
    space, blocks = regular_space(basis, boundary)

The coefficients of the functions of a [`SplineFourierBasis`](@ref) that are regular at the axis, as an
`AffineSpace` of `FunctionSpacesBase`, and the ranges of its unknowns: `blocks[k]` holds the unknowns
of the mode `modes(basis)[k]`, and they change the coefficients of this mode only.

The radial factor of a mode with the poloidal number ``m`` satisfies the conditions that its
derivatives of the orders ``d \\le p`` with ``d < m`` or odd ``d - m`` vanish at ``\\rho = 0``, where
``p`` is the degree of the splines. In the first radial cell the function is then a polynomial in
``\\rho\\cos\\theta`` and ``\\rho\\sin\\theta``. The basis of the space is computed in extended precision and
then rounded, for the accuracy on meshes that are graded towards the axis.

The matrix of the space is sparse. Each spline that vanishes in the first cell has an unknown of its
own, except the last spline where `boundary` fixes its coefficient.

`boundary` holds one number per mode, the coefficient at the last break. This is the value of the
radial factor there. Without `boundary` the values at the last break are unknowns.

On one cell a mode with ``m > p`` has no regular function except zero. Its block is empty, and its
boundary value must be zero.

Throws a `DimensionMismatch` if `boundary` does not have one entry per mode, and an `ArgumentError`
if an entry is not finite or contradicts the conditions at the axis.

```jldoctest
julia> basis = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 0; parity = :cosine));

julia> space, blocks = regular_space(basis);

julia> blocks
3-element Vector{UnitRange{Int64}}:
 1:3
 4:6
 7:8
```
"""
function regular_space(b::SplineFourierBasis{T},
        boundary::Union{Nothing, AbstractVector} = nothing) where {T}
    nsplines, nmodes = nbasis(b)
    edge = isnothing(boundary) ? zeros(T, nmodes) : convert(Vector{T}, boundary)
    length(edge) == nmodes || throw(DimensionMismatch(
        "the boundary has $(length(edge)) values, and the basis has $nmodes modes"))
    all(isfinite, edge) || throw(ArgumentError("a boundary value is not finite"))

    p = degree(b.radial)
    outer = nsplines - p - 1                        # the splines that vanish in the first cell
    fixed = !isnothing(boundary)
    one_fixed_cell = fixed && outer == 0
    # The powers can be nearly dependent on a graded mesh, and the precision of T is not enough then.
    powers, axis = setprecision(BigFloat, max(256, 2precision(T))) do
        P = power_coefficients(radial_breaks(b), p)
        P, map(b.angular.k) do (m, _)
            A = P[:, (m + 1):2:end]
            # Each column ends with 1, so the differences span the functions that end with 0.
            orthonormal(one_fixed_cell ? A[:, 1:(end - 1)] - A[:, 2:end] : A)
        end
    end
    # Rounded out here: in the block above, a `BigFloat` keeps the extended precision.
    axis = [sparse(T.(Q)) for Q in axis]
    # Each other spline is an unknown of its own, except the last one where the boundary fixes it.
    free = sparse(one(T) * I, outer, outer - (fixed && outer > 0))
    stops = cumsum(size(Q, 2) + size(free, 2) for Q in axis)
    blocks = [(start + 1):stop for (start, stop) in zip([0; stops[1:(end - 1)]], stops)]
    E = blockdiag((B for Q in axis for B in (Q, free))...)

    c₀ = zeros(T, nsplines, nmodes)
    if one_fixed_cell
        for (k, (m, _)) in enumerate(b.angular.k)
            if m ≤ p
                c₀[:, k] = edge[k] * T.(powers[:, m + 1])
            elseif !iszero(edge[k])
                throw(ArgumentError(
                    "one radial cell of degree $p has no regular function of the mode m = $m " *
                    "with the boundary value $(edge[k])"))
            end
        end
    else
        c₀[end, :] = edge
    end
    return AffineSpace(E, vec(c₀)), blocks
end

# Column d + 1 holds the coefficients of ρ^d in the first p + 1 splines, divided by the last one, the
# largest. By the identity of Marsden, coefficient i of ρ^d is a multiple of the elementary symmetric
# polynomial of degree d of the knots i + 1 to i + p. The knots up to p + 1 are zero, so row i + 1 has
# one factor more than row i: a break, or the last break again.
function power_coefficients(breaks, p)
    P = zeros(BigFloat, p + 1, p + 1)
    P[:, 1] .= 1
    for i in 1:p, d in 1:i

        P[i + 1, d + 1] = P[i, d + 1] + breaks[min(i + 1, end)] * P[i, d]
    end
    return P ./ P[end:end, :]
end

# An orthonormal basis of the span of the columns of A, which are independent.
orthonormal(A) = qr(A).Q * Matrix{eltype(A)}(I, size(A)...)
