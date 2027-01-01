# Splines and the evaluation

This page belongs to [`SplineFourierBasis`](@ref) and [`SpectralBases.radial_matrix`](@ref).

A code such as `prop:bspline` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*. The note is not public.

## The space

Let ``0 = x_0 < x_1 < \dots < x_L = a`` be the breaks, and ``p \ge 0`` the degree. The radial factors are
the piecewise polynomials of degree at most ``p`` on these cells with ``p - 1`` continuous derivatives at
the inner breaks. Call this space ``\mathcal S``. The function space of the basis is the span of the
products of ``\mathcal S`` with the [Fourier functions](fourier.md).

The dimension of ``\mathcal S`` is ``L + p`` (`prop:spline-space`): a polynomial on the first cell has
``p + 1`` coefficients, and at each of the ``L - 1`` inner breaks only the derivative of order ``p`` can jump,
which adds one.

## B-splines

The knots ``t_1 \le \dots \le t_{L+2p+1}`` are the breaks, with the first and the last one ``p + 1`` times.
The B-splines of degree 0 are 1 on one cell and 0 elsewhere. For a higher degree

```math
B_{i,p}(x) = \frac{x - t_i}{t_{i+p} - t_i}\,B_{i,p-1}(x)
 + \frac{t_{i+p+1} - x}{t_{i+p+1} - t_{i+1}}\,B_{i+1,p-1}(x),
```

where a term with the denominator zero is zero. `SimpleSplines` evaluates them. These pages use the following
facts (`prop:bspline`, `prop:spline-space`), with ``B_i = B_{i,p}``:

- ``B_i \ge 0``, the support of ``B_i`` is ``[t_i, t_{i+p+1}]``, and ``\sum_iB_i = 1``.
- The ``L + p`` splines are a basis of ``\mathcal S``.
- On each cell exactly ``p + 1`` of them are not zero, and these are a basis of the polynomials of degree
  at most ``p`` there.
- At ``x = 0`` only ``B_1`` is not zero, and at ``x = a`` only the last one. Both have the value 1.
- ``B_i' = p\bigl(B_{i,p-1}/(t_{i+p} - t_i) - B_{i+1,p-1}/(t_{i+p+1} - t_{i+1})\bigr)``.

They follow from the identity of Marsden (`lem:marsden`),
``(y - x)^p = \sum_i\prod_{j=1}^p(y - t_{i+j})\,B_i(x)``, in
[M. J. Marsden, *An identity for spline functions with applications to variation-diminishing spline
approximation*, J. Approx. Theory 3 (1970), 7–49](https://doi.org/10.1016/0021-9045(70)90058-4).

A derivative of order ``d \le p`` is piecewise a polynomial of degree ``p - d``. The one of order ``p`` is
constant in each cell and jumps at the breaks. The table takes the value from the right, and at ``x = a``
the one from the left. Above ``p`` all derivatives vanish in the cells and are no functions at the breaks, so
the table refuses them.

## Evaluation

The grid has ``n_\rho`` radii and ``n_\alpha`` pairs of angles. Let ``\mathsf B_d`` be the
``n_\rho \times (L + p)`` matrix of the radial derivatives of order ``d``, ``\mathsf F`` the matrix with one
row per Fourier function and one column per pair of angles, and ``C`` the matrix of coefficients. By
[the formula for the derivatives](fourier.md#Derivatives), an operator ``(d, d_1, d_2)`` has a diagonal
matrix ``S`` of factors, and ``\mathsf F`` holds ``F_k`` or ``F_k'``. The values are

```math
U = \mathsf B_d\,C\,S\,\mathsf F .
```

The code computes this from the left. With ``n_k`` Fourier functions, the first product costs
``n_\rho(L + p)n_k`` multiplications and the second one ``n_\rho n_kn_\alpha``. The first one is the
smaller one if the grid has more pairs of angles than there are splines. One product over all
coefficients at every point would cost ``n_\rho n_\alpha(L + p)n_k``.

## The transpose

For values ``\bar U``, the derivative of ``\sum_{ij}\bar U_{ij}U_{ij}`` in the coefficients is

```math
\bar C = \mathsf B_d^{\mathsf T}\,\bar U\,\mathsf F^{\mathsf T}S ,
```

because ``\operatorname{tr}(\bar U^{\mathsf T}\mathsf B_dCS\mathsf F)
= \operatorname{tr}(S\mathsf F\bar U^{\mathsf T}\mathsf B_dC)``. `assemble_dual!` computes this from the
right, with the same number of multiplications. Let ``W`` be an energy, the sum over the points of weights times a
density ``w(u, u_\rho, \dots)``. Its gradient (`prop:transpose`) is the sum of these terms over the operators,
with the weights times the derivatives of ``w`` as ``\bar U``. It is the exact gradient of the discrete energy,
for every choice of points.

## Accuracy

For a radial factor with ``p + 1`` bounded derivatives, the distance to ``\mathcal S`` is at most
``Ch^{p+1}``, with the largest cell width ``h``. In ``d`` derivatives the order is ``p + 1 - d``, on meshes
whose cells have comparable widths. This is a classical result, and the example measures it: a cubic
spline that is fitted to the function ``\cos 3\rho`` at many points.

```@example order
using FunctionSpacesBase, SpectralBases

function fit_error(cells)
    basis = SplineFourierBasis(range(0, 1, cells + 1), 3, DoubleFourierBasis(0, 0))
    ρ = range(0, 1, 20cells + 1)
    B = SpectralBases.radial_matrix(tabulate(basis, (ρ, [0.0], [0.0])), 0)
    return maximum(abs, B * (B \ cos.(3ρ)) - cos.(3ρ))
end
orders = [log2(fit_error(n) / fit_error(2n)) for n in (8, 16)]
all(>(3.7), orders)
```

The order falls if the function has fewer derivatives. A factor ``\sqrt\rho``, for example, gives the order
``\frac12`` on equal cells. The errors of the splines and of the Fourier sums add.

## What is proved, measured and assumed

| statement | state |
|:--|:--|
| dimension, formula for the values, transpose | derived above; tests compare them with a direct sum |
| facts about B-splines | quoted |
| order ``p + 1`` | quoted, and measured in the example for ``p = 3`` |
