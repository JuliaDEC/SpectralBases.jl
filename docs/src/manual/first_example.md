# First example

The function

```math
f(\rho, \theta, \zeta) = \rho\cos\theta + \tfrac{1}{10}\,\rho^2\cos(2\theta - 5\zeta)
```

lives on a solid torus with five field periods. Its radial factors are polynomials, so cubic splines times
Fourier functions hold it exactly:

```@example first
using FunctionSpacesBase, SpectralBases

angular = DoubleFourierBasis(2, 1; nfp = 5, parity = :cosine)
basis = SplineFourierBasis([0, 0.25, 0.5, 1], 3, angular)
nbasis(basis)
```

There are 6 splines and 8 cosines. The coefficients form a matrix of this shape, and [`modes`](@ref)
says which cosine belongs to which column. The phase of a mode is ``k \cdot (\theta, \zeta)``:

```@example first
modes(basis)
```

The coefficients of a radial factor follow from its values at a few radii. The matrix of the values of the
splines comes from a table:

```@example first
x = range(0, 1, 11)
B = SpectralBases.radial_matrix(tabulate(basis, (x, [0.0], [0.0])), 0)
profile(f) = B \ f.(x)

column(k) = findfirst(mode -> mode.k == k, modes(basis))
C = zeros(nbasis(basis))
C[:, column((1, 0))] = profile(ρ -> ρ)
C[:, column((2, -5))] = profile(ρ -> ρ^2 / 10)
nothing # hide
```

Now evaluate the function and its derivative in ``\zeta`` on a grid of 3 × 2 × 2 points. The points are
one vector per variable, and an operator is a tuple of three derivative orders:

```@example first
ρ, θ, ζ = [0.1, 0.5, 1.0], [0.3, 2.0], [0.0, 0.7]
table = tabulate(basis, (ρ, θ, ζ))
u = (zeros(size(table)), zeros(size(table)))
eval_and_derivs!(u, table, C, ((0, 0, 0), (0, 0, 1)))

f = [r * cos(t) + r^2 * cos(2t - 5z) / 10 for r in ρ, t in θ, z in ζ]
f_ζ = [r^2 * sin(2t - 5z) / 2 for r in ρ, t in θ, z in ζ]
u[1] ≈ f, u[2] ≈ f_ζ
```

In the coordinates ``x = \rho\cos\theta`` and ``y = \rho\sin\theta`` of the cross-section, ``f`` is a
polynomial with coefficients that are smooth in ``\zeta``. It is thus smooth at the axis ``\rho = 0``.
[`regular_space`](@ref) gives the space of the functions with this property. The distance of the
coefficients to it is zero up to round-off:

```@example first
using LinearAlgebra: norm

space, blocks = regular_space(basis)
function distance(C)
    c = vec(C)
    return norm(c - FunctionSpacesBase.extend(space, FunctionSpacesBase.coordinates(space, c)))
end
distance(C) < 1e-13
```

The function ``\rho^2\cos\theta`` has no continuous second derivative at the axis, and it is not in the
space:

```@example first
D = zeros(nbasis(basis))
D[:, column((1, 0))] = profile(ρ -> ρ^2)
distance(D) > 1e-2
```
