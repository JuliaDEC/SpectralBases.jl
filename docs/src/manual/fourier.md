# Fourier bases

| basis | functions | points |
|:--|:--|:--|
| [`FourierBasis`](@ref) | cosine and sine of ``n\,n_\mathrm{fp}\zeta``, ``0 \le n \le N`` | `(ζ,)` |
| [`DoubleFourierBasis`](@ref) | cosine and sine of ``m\theta - n\,n_\mathrm{fp}\zeta``, ``0 \le m \le M``, ``\lvert n\rvert \le N`` | `(θ, ζ)` |

Each entry of `points` is a vector of angles. The period of the functions in ``\zeta`` is
``2\pi/n_\mathrm{fp}``, with the number of field periods `nfp`. With `nfp = 1`, the default, the basis
covers the full torus.

## The modes and their order

[`modes`](@ref) lists the functions in the order of the coefficients. Each entry has the numbers `k` of
the phase ``k\cdot x`` and the field `sine`:

```@example fourier
using FunctionSpacesBase, SpectralBases

basis = DoubleFourierBasis(1, 1; nfp = 5)
modes(basis)
```

- The cosines come first, and the sines follow.
- In each group ``m`` runs slowly, and ``n`` runs from ``-N`` to ``N`` within each ``m``.
- For two angles `k` is ``(m, -n\,n_\mathrm{fp})``. The minus sign is that of the phase.
- For ``m = 0`` only ``n \ge 0`` occurs, because ``n`` and ``-n`` give the same functions up to a sign.
- The sine of zero is not in the basis.

A program that needs one mode looks for its entry, and does not compute a position:

```@example fourier
findfirst(==((k = (1, -5), sine = true)), modes(basis))
```

## Parity

`parity = :both` is the default. `parity = :cosine` keeps the cosines, the functions with
``f(-\theta, -\zeta) = f(\theta, \zeta)``. `parity = :sine` keeps the sines, which change their sign. In a
configuration with stellarator symmetry each field has one of the two parities. A derivative in an angle
exchanges them, and the table serves it for every parity:

```@example fourier
even = DoubleFourierBasis(1, 1; nfp = 5, parity = :cosine)
table = tabulate(even, ([0.3], [0.2]))
u = (zeros(1, 1),)
c = [0.0, 0.0, 0.0, 0.0, 1.0]           # cos(θ - 5ζ)
eval_and_derivs!(u, table, c, ((0, 1),))
only(u[1]) ≈ 5 * sin(0.3 - 5 * 0.2)
```

## The table of modes

`truncation = :rectangular` keeps all pairs ``(m, n)``. `truncation = :elliptic` keeps those with
``(mN)^2 + (nM)^2 \le (MN)^2``, the integer form of ``(m/M)^2 + (n/N)^2 \le 1``. If ``M`` or ``N`` is zero,
both options give the same table.

```@example fourier
ndofs(DoubleFourierBasis(8, 8)), ndofs(DoubleFourierBasis(8, 8; truncation = :elliptic))
```

## Evaluation

The table serves every derivative, of any order. An operator is a tuple of orders, one per angle. The
table holds two dense matrices with one row per function and one column per point of the grid, so its
memory is the product of the two numbers. The evaluation is a matrix product. There is no fast Fourier
transform, and the points need not be equidistant.

The coefficients must not share memory with an array of values: the result is then undefined.

## How it fails

- The constructors throw an `ArgumentError` for a negative mode number, for `nfp` below 1, for an unknown
  parity or truncation, for an element type that is not a concrete floating-point type, and if no function
  is left, as for the sines with ``M = N = 0``. They throw an `OverflowError` if ``n\,n_\mathrm{fp}`` is
  larger than the largest `Int`, and an `InexactError` if a mode number or `nfp` alone is.
- `tabulate` throws a `DomainError` for an infinite angle. `NaN` gives `NaN` at its points.
- `eval_and_derivs!` and `assemble_dual!` throw a `DimensionMismatch` if an array does not fit, and an
  `ArgumentError` if an operator is not a tuple of derivative orders. They test all arguments before they
  write.
