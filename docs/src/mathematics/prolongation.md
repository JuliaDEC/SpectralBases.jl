# The prolongation

This page belongs to [`prolong!`](@ref SpectralBases.prolong!). A prolongation takes the coefficients of a function in a coarse
basis to those in a fine basis, without a change of the function. It exists for all functions of the coarse
space if and only if the spaces are nested, ``V_{\text{coarse}} \subset V_{\text{fine}}``. The coefficients
are then unique, because the functions of the fine basis are independent.

A code such as `cor:nested` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*. The note is not public.

## Nested Fourier functions

Each Fourier function is ``\cos(k\cdot x)`` or ``\sin(k\cdot x)``. By `prop:modes`, functions with different
numbers ``k`` of the half table, or of a different kind, are orthogonal. A coarse function that is not in the
fine basis is thus orthogonal to all its functions, and the spaces are not nested. So they are nested if and
only if each coarse function is in the list of the fine ones. The prolongation copies the coefficient to
the position in this list and sets the others to zero.

The list holds ``k = (m, -nN_f)``. The comparison therefore covers the case of different numbers of field
periods.

## Nested splines

**Corollary** (`cor:nested`). Let ``\mathcal S`` and ``\mathcal S'`` be the splines of the same degree ``p`` on
two sets of breaks of the same interval, each with ``p - 1`` continuous derivatives. Then
``\mathcal S \subset \mathcal S'`` if and only if each break of ``\mathcal S`` is a break of ``\mathcal S'``.

*Proof.* If each coarse break is a fine one, then a fine cell is in one coarse cell. A function of
``\mathcal S`` is then a polynomial in each fine cell, and has ``p - 1`` continuous derivatives everywhere.
Conversely, let ``\tau`` be an inner break of ``\mathcal S``. The function ``\max(x - \tau, 0)^p``, or the step
at ``\tau`` for ``p = 0``, is in ``\mathcal S``, and its derivative of order ``p`` jumps at ``\tau``. A
function of ``\mathcal S'`` has this jump only at a break. ∎

The corollary also holds for splines of two degrees, with more conditions on the breaks. The package has
simple breaks only, and with these ``\mathcal S \subset \mathcal S'`` fails for two degrees as soon as
``\mathcal S`` has an inner break or the higher degree. It refuses all pairs of two degrees.

For products of splines and Fourier functions, both factors must be nested. The comparison of the breaks is
exact, since a shift of a break by one unit of round-off already leaves the space.

## The collocation problem

Let ``B_i`` and ``\tilde B_j`` be the coarse and the fine splines, and ``c`` and ``\tilde c`` the
coefficients of one Fourier function. The function ``f = \sum_ic_iB_i`` is in the fine space, so
``f = \sum_j\tilde c_j\tilde B_j`` for one ``\tilde c``. At the points ``\xi_1 < \dots < \xi_n``, one per fine
spline, this gives

```math
\sum_j\tilde B_j(\xi_l)\,\tilde c_j = \sum_iB_i(\xi_l)\,c_i, \qquad l = 1, \dots, n .
```

This is a collocation problem. For a general function its solution is an interpolating spline with an error.
Here the exact ``\tilde c`` solves the equations, because ``f`` is in the fine space. **If the matrix is
invertible, the solution is therefore ``\tilde c`` itself, and not an approximation.** The equations hold
for each Fourier function with the same matrix, so the code factorises it once.

The points are the Greville points of the fine splines, the means of ``p`` knots,
``\xi_j = (t_{j+1} + \dots + t_{j+p})/p`` for ``p \ge 1``. For ``p = 0`` they are the midpoints of the cells,
and the matrix is the identity.

**The matrix is invertible.** A general criterion is that of
[I. J. Schoenberg and A. Whitney, *On Pólya frequence functions. III. The positivity of translation
determinants with an application to the interpolation problem by spline curves*, Trans. Amer. Math. Soc. 74
(1953), 246–259](https://doi.org/10.1090/S0002-9947-1953-0053177-X). For the Greville points and simple
inner breaks, a count of sign changes is enough.

*Proof.* Let ``p \ge 1``, and let ``f = \sum_j\tilde c_j\tilde B_j \ne 0`` vanish at all points. Take a largest
interval ``[\sigma, \tau]`` of ``K`` fine cells such that ``f`` is not identically zero in any of them. If
``\sigma`` is an inner break, then ``f`` is zero in the cell on its left, so the coefficients of all splines
that are not zero there vanish. The same holds for ``\tau``. On ``[\sigma, \tau]``, ``f`` is thus a
combination of splines with their support in ``[\sigma, \tau]``. Let ``e \in \{0, 1, 2\}`` be the number of ends
that are inner breaks. Each cell more adds one such spline, and each end that is an end of the mesh adds
``p``, so their number is ``K - p + (2 - e)p = K + (1 - e)p``. For ``e = 2`` and ``K \le p`` there is no such
spline and ``f`` is zero, so this case does not occur.

The points of these splines are different. They lie in ``[\sigma, \tau]``, and an end that is an inner break is
none of them, because it is a simple knot. With the zeros at these ends, ``f`` has at least
``K + (1 - e)p + e`` different zeros in ``[\sigma, \tau]``, with one gap less between them. In each gap ``f``
is somewhere not zero, so ``f'`` has both signs there. Hence ``f'`` changes its sign at least
``K + (1 - e)p + e - 1`` times.

Now differentiate again. Between two places where a function has different signs its derivative has a sign
too, so each derivative has at least the number of sign changes minus one. If the function vanishes at an end,
this adds one. At an inner break ``f`` and its first ``p - 1`` derivatives vanish, since ``f`` is zero on the
other side. So each of the ``p - 1`` steps from ``f'`` to ``f^{(p)}`` adds at least ``e - 1`` sign changes,
and ``f^{(p)}`` has at least

```math
K + (1 - e)p + e - 1 + (p - 1)(e - 1) = K
```

of them. But ``f^{(p)}`` is constant in each of the ``K`` cells, so it has at most ``K - 1``. This is a
contradiction. ∎

## Regular functions stay regular

The prolongation does not change the function, and the conditions at the axis are conditions on the
function. In the fine basis they are the same, since the degree is the same. The prolongation of a regular
function is thus in the fine space of [`regular_space`](@ref). A fixed boundary value stays fixed too. In
floating-point numbers the distance to this space has the size of the [error of the prolongation](#Round-off),
because the space itself is [exact up to the rounding of its basis](regular_space.md#Round-off).

## Round-off

The solution has an error of the size ``\kappa\varepsilon``, with the condition number ``\kappa`` of the
collocation matrix. ``\kappa`` does not change if the whole mesh is scaled. It grows with the degree, and with
strong changes of the cell widths. Some values in the maximum norm, rounded up:

| fine breaks | ``p = 1`` | ``p = 3`` | ``p = 5`` | ``p = 7`` |
|:--|--:|--:|--:|--:|
| 50 equal cells | 1 | 5 | 12 | 36 |
| ``(i/50)^2``, ``i = 0, \dots, 50`` | 1 | 5 | 12 | 38 |
| ``0, 2^{-20}, 2^{-19}, \dots, 1`` | 1 | 6 | 22 | 96 |
| ``0, 10^{-4}, 1`` | 1 | 7 | 35 | 212 |

## What is proved, measured and assumed

| statement | state |
|:--|:--|
| conditions for nested spaces | proved above |
| exact solution of the collocation problem | proved above for exact arithmetic |
| regular functions stay regular | proved above; tested for the degrees 0, 1, 3 and 5 |
| condition numbers | measured for the meshes of the table; no bound for all meshes is claimed |
