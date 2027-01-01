# Splines times Fourier functions

A [`SplineFourierBasis`](@ref) holds the functions

```math
f(\rho, \theta, \zeta) = \sum_{i,k} C_{ik}\,B_i(\rho)\,f_k(\theta, \zeta)
```

with the clamped B-splines ``B_i`` of one degree and the functions ``f_k`` of a
[`DoubleFourierBasis`](@ref). It fits to fields on a solid torus, where ``\rho = 0`` is the axis and the
last break is the boundary.

```@example spline
using FunctionSpacesBase, SpectralBases

breaks = [0, 0.2, 0.5, 1]
basis = SplineFourierBasis(breaks, 3, DoubleFourierBasis(2, 1; nfp = 3))
nbasis(basis), ndofs(basis)
```

| argument | meaning |
|:--|:--|
| `breaks` | the ends of the radial cells: strictly increasing, the first one 0. The basis keeps a copy |
| `degree` | the degree ``p \ge 0`` of the splines. They have ``p - 1`` continuous derivatives at each inner break |
| `angular` | the Fourier functions. They set the number type of the basis |

The number of splines is the number of cells plus the degree. A repeated break, which would lower the
continuity at one radius, is not available.

## Coefficients

The coefficients are a matrix ``C`` with one row per spline and one column per mode, and `nbasis` is its
shape. The columns have the order of `modes(basis)`. A vector with the entries of the matrix, column by
column, serves as well. This is what a solver holds, for example a part of a larger vector of unknowns.

At ``\rho = 0`` only the first spline is not zero, and at the last break only the last one. Both have
the value 1 there. Row 1 of ``C`` therefore holds the Fourier coefficients at the axis, and the last row
those at the boundary.

## Points and tables

The points are a tuple of three vectors, and the table belongs to their grid. The package has no
quadrature rule: any points serve.

```@example spline
ρ, θ, ζ = [0, 0.3, 1], range(0, 2π, 9)[1:8], [0, 0.5]
table = tabulate(basis, (ρ, θ, ζ))
size(table)
```

An array of values has this size. `eval_and_derivs!` overwrites one array per operator, and an operator
is a tuple with the derivative orders in ``\rho``, ``\theta`` and ``\zeta``:

```@example spline
C = zeros(nbasis(basis))
C[end, 1] = 1                                    # the last spline, times 1
value, slope = zeros(size(table)), zeros(size(table))
eval_and_derivs!((value, slope), table, C, ((0, 0, 0), (1, 0, 0)))
value[:, 1, 1], slope[3, 1, 1]
```

The slope of the last spline at the end is ``p/h`` with the width ``h`` of the last cell, here
``3/0.5``.

`assemble_dual!` applies the transpose, and adds to its first argument. A caller sets this argument to
zero first, and multiplies the values with the quadrature weights. With the values of a derivative of an
energy density this gives the gradient of the energy in the coefficients.

```@example spline
C̄ = zeros(nbasis(basis))
assemble_dual!(C̄, table, (ones(size(table)),), ((0, 0, 0),))
sum(C̄ .* C) ≈ sum(value)
```

## Limits

- The table holds the radial derivatives up to the degree ``p``. At a break the derivative of order
  ``p`` jumps, and the table has the value from the right, and at the last break the one from the left.
- Derivatives in the angles have any order.
- Each evaluation allocates an array of radial points by modes, and a few small ones. The table has no
  work array, so several tasks can use one table at the same time.
- The coefficients can have another number type than the basis, such as the dual numbers of
  `ForwardDiff`. The arrays of values then need this type too.
- The coefficients must not share memory with an array of values: the result is then undefined.

## How it fails

- The constructor throws an `ArgumentError` for fewer than two breaks, for breaks that are not finite and
  strictly increasing, for a first break other than 0, and for a negative degree.
- `tabulate` throws an `ArgumentError` for a radius outside the breaks, `NaN` included, and a
  `DomainError` for an infinite angle. `NaN` as an angle gives `NaN` at its points.
- `eval_and_derivs!` and `assemble_dual!` throw a `DimensionMismatch` if an array does not fit, and an
  `ArgumentError` if an operator is not a tuple of three orders or if its radial order is above the
  degree. They test all arguments before they write:

```@example spline
try # hide
eval_and_derivs!((value,), table, C, ((4, 0, 0),))
catch err; showerror(stdout, err); end # hide
```
