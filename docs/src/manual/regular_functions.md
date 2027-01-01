# Regular functions and fixed boundaries

A smooth function on a solid torus is more than a smooth function of ``\rho``, ``\theta`` and ``\zeta``:
at the axis ``\rho = 0`` all values of ``\theta`` are one point. The function ``\cos\theta``, for example,
has no limit there. [`regular_space`](@ref) gives the coefficients of the functions that are smooth near
the axis.

```@example regular
using FunctionSpacesBase, SpectralBases
using FunctionSpacesBase: coordinates, embed, extend, nunknowns, restrict

basis = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 0; parity = :cosine))
space, blocks = regular_space(basis)
ndofs(space), nunknowns(space)
```

The conditions are linear. For a mode with the poloidal number ``m``, the derivatives in ``\rho`` of the
orders ``d \le p`` with ``d < m`` or odd ``d - m`` vanish at ``\rho = 0``. For cubic splines:

| ``m`` | orders that vanish | the function starts with |
|:--|:--|:--|
| 0 | 1, 3 | ``1, \rho^2`` |
| 1 | 0, 2 | ``\rho, \rho^3`` |
| 2 | 0, 1, 3 | ``\rho^2`` |
| 3 | 0, 1, 2 | ``\rho^3`` |
| 4 and more | 0, 1, 2, 3 | zero in the first cell |

## Unknowns

The space is an `AffineSpace` of `FunctionSpacesBase`. A solver works with the unknowns `y`, and all
coefficients `extend(space, y)` satisfy the conditions. No multiplier and no penalty is needed:

```@example regular
y = collect(1.0:nunknowns(space))
C = reshape(extend(space, y), nbasis(basis))
C[1, 2:3]                       # the modes m = 1 and m = 2 are zero at the axis
```

The maps `embed`, `restrict` and `coordinates` take a change of the unknowns, a gradient and given
coefficients to the other side.

The second result says which unknowns belong to which mode. Range `k` changes column `k` of the
coefficients only:

```@example regular
blocks
```

The operators of many problems couple the modes weakly, and a preconditioner can then treat each block on
its own. [Extending the package](extending.md) has an example.

## Fixed boundary values

With a second argument, the value of each mode at the last break is fixed. The entries have the order of
`modes(basis)`:

```@example regular
boundary = [3.0, 1.0, 0.1]
fixed, blocks = regular_space(basis, boundary)
C = reshape(extend(fixed, rand(nunknowns(fixed))), nbasis(basis))
C[end, :] ≈ boundary
```

Each block has one unknown less. A change of the unknowns keeps the boundary:

```@example regular
dC = reshape(embed(fixed, rand(nunknowns(fixed))), nbasis(basis))
maximum(abs, dC[end, :]) < 1e-14
```

## Limits

- The function is smooth in the first cell. At the other breaks it has the continuity of the splines.
- For ``m > p`` the function is zero in the first cell. The function ``\rho^m`` is at most ``h^m`` there,
  with the width ``h`` of the cell. This is at most ``h^{p+1}`` for ``h \le 1``, the order of the error of
  the splines.
- The space is exact up to the rounding of its basis, also if the cells grow quickly from the axis.
  [The mathematics](../mathematics/regular_space.md#Round-off) says why this needs extended precision, and where
  it ends. `regular_space` computes with `BigFloat` numbers for this, whatever the number type of the basis, so
  call it before an iteration and not in each step.
- The conditions are for the components of a scalar function. A vector field in the directions of
  ``\rho`` and ``\theta`` has other ones.

## How it fails

On a single cell, a mode with ``m > p`` is zero everywhere. Its block is empty, and a boundary value
other than zero contradicts the conditions:

```@example regular
single = SplineFourierBasis([0, 1], 2, DoubleFourierBasis(3, 0; parity = :cosine))
try # hide
regular_space(single, [1, 1, 1, 0.001])
catch err; showerror(stdout, err); end # hide
```

A second cell removes the contradiction. A boundary of a wrong length throws a `DimensionMismatch`, and an
entry that is not finite an `ArgumentError`.
