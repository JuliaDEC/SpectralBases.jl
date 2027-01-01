"""
    space, blocks = regular_space(basis)
    space, blocks = regular_space(basis, boundary)

The coefficients of the functions of a [`SplineFourierBasis`](@ref) that are regular at the axis, as an
`AffineSpace` of `FunctionSpacesBase`, and the ranges of its unknowns: `blocks[k]` holds the unknowns
of the mode `modes(basis)[k]`, and they change the coefficients of this mode only.

The radial factor of a mode with the poloidal number ``m`` satisfies the conditions that its
derivatives of the orders ``d \\le p`` with ``d < m`` or odd ``d - m`` vanish at ``\\rho = 0``, where
``p`` is the degree of the splines. In the first radial cell the function is then a polynomial in
``\\rho\\cos\\theta`` and ``\\rho\\sin\\theta``.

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
    D = reduce(vcat, [spline_matrix(b.radial, [zero(T)], d) for d in 0:p])
    # Row d grows as h^(-d) with the width h of the first cell.
    D ./= maximum(abs, D; dims = 2)
    last_spline = T.((1:nsplines)' .== nsplines)
    profiles = map(b.angular.k, edge) do (m, _), value
        R = D[[d < m || isodd(d - m) for d in 0:p], :]
        isnothing(boundary) && return solutions(R, zero(T))
        size(R, 1) < nsplines && return solutions([R; last_spline], value)
        # The conditions at the axis leave no function: one cell, and m > p.
        iszero(value) || throw(ArgumentError(
            "one radial cell of degree $p has no regular function of the mode m = $m with " *
            "the boundary value $value"))
        return solutions(R, zero(T))
    end
    stops = cumsum(size(E, 2) for (E, _) in profiles)
    blocks = [(stop - size(E, 2) + 1):stop for (stop, (E, _)) in zip(stops, profiles)]
    E = blockdiag((sparse(E) for (E, _) in profiles)...)
    return AffineSpace(E, reduce(vcat, last.(profiles))), blocks
end

# The solutions of R c = (0, …, 0, r) for independent rows of R: an orthonormal basis of the null
# space, and the shortest solution. With R' = Q₁U, that is c = Q₁(U' \ (0, …, 0, r)).
function solutions(R::Matrix{T}, r::T) where {T}
    l, n = size(R)
    l == 0 && return Matrix{T}(I, n, n), zeros(T, n)
    factors = qr(Matrix(R'))
    Q = factors.Q * Matrix{T}(I, n, n)
    return Q[:, (l + 1):n], Q[:, 1:l] * (factors.R' \ [zeros(T, l - 1); r])
end
