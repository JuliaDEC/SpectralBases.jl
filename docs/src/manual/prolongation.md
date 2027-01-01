# Prolongation

[`prolong!`](@ref SpectralBases.prolong!) writes the coefficients of a function into a finer basis. A solver can thus start on a coarse
basis and continue on a finer one from the same function.

```@example prolong
using FunctionSpacesBase, SpectralBases

coarse = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1; nfp = 4))
fine = SplineFourierBasis([0, 0.25, 0.5, 1], 3, DoubleFourierBasis(2, 2; nfp = 2))
c = [cos(k) for k in 1:ndofs(coarse)]
f = prolong!(zeros(ndofs(fine)), fine, c, coarse)

function values_at(basis, c, points)
    table = tabulate(basis, points)
    u = zeros(size(table))
    eval_and_derivs!((u,), table, c, ((0, 0, 0),))
    return u
end
points = ([0, 0.1, 0.7, 1], [0.3, 4.0], [0.0, 1.0, 2.0])
values_at(fine, f, points) ≈ values_at(coarse, c, points)
```

## Nested bases

The function is the same only if the fine basis contains it. `prolong!` accepts exactly these pairs:

- **Fourier bases:** each function of the coarse basis is a function of the fine one. More modes, a
  divisor of `nfp` with enough modes, and a basis of both parities in place of one satisfy this. In the
  example, the coarse functions have ``4n\zeta`` in the phase, and the fine ones have ``2n'\zeta`` with
  ``n' = 2n``.
- **Spline–Fourier bases:** the Fourier functions are nested, the degrees of the splines are equal, the
  last breaks are equal, and each coarse break is a fine one.

The breaks are compared exactly. Two meshes that agree up to round-off are not nested, so build the fine
breaks from the coarse ones:

```@example prolong
breaks = [0, 0.1, 0.4, 1]
midpoints = (breaks[1:(end - 1)] + breaks[2:end]) / 2
SplineFourierBasis(sort([breaks; midpoints]), 3, DoubleFourierBasis(1, 1; nfp = 4))
nothing # hide
```

A regular function stays regular. Its fine coefficients are thus in the space of
[`regular_space`](@ref) for the fine basis, up to round-off, and `FunctionSpacesBase.coordinates` gives the
unknowns.

## Limits

The radial part solves a linear system with the values of the fine splines. The result is exact in exact
arithmetic, and the round-off grows with the condition number of the matrix.
[The mathematics](../mathematics/prolongation.md#Round-off) says why, and gives this number for some meshes.

## How it fails

Every other pair throws an `ArgumentError`, and so do vectors whose indices do not start at 1. Coefficients of
a wrong length throw a `DimensionMismatch`. The output keeps its content in these cases:

```@example prolong
other = SplineFourierBasis([0, 0.3, 0.6, 1], 3, DoubleFourierBasis(2, 2; nfp = 2))
try # hide
prolong!(zeros(ndofs(other)), other, c, coarse)
catch err; showerror(stdout, err); end # hide
```

The output needs an element type that can hold the result. Otherwise the conversion throws an error, for example
for an output of `Float64` and coarse coefficients that are dual numbers. The output is zeroed before this, so its
old content is then lost.
