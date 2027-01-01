# The conditions at the axis

This page belongs to [`regular_space`](@ref). It uses the facts about B-splines of
[the previous page](spline_fourier.md#B-splines).

## Why there are conditions

Let ``\hat x = \rho\cos\theta`` and ``\hat y = \rho\sin\theta``. A function on the solid torus is smooth if it
is a smooth function of ``(\hat x, \hat y, \zeta)``. The coordinates ``(\rho, \theta)`` are singular at
``\rho = 0``, so a smooth function of ``(\rho, \theta, \zeta)`` need not be smooth in this sense.

Take one mode, ``u = \hat u(\rho)\,e^{im\theta}``, with an integer ``m``. The modes ``\cos m\theta`` and
``\sin m\theta`` have the same conditions, because they are combinations of ``e^{im\theta}`` and
``e^{-im\theta}``, and the conditions depend on ``|m|`` only. A factor ``e^{-inN_f\zeta}`` changes nothing.

**Powers.** The order ``d`` is *admissible* for ``m`` if ``d \ge |m|`` and ``d - m`` is even.

- If ``d`` is admissible, then ``\rho^de^{im\theta}`` is a polynomial in ``\hat x`` and ``\hat y``.
- If not, then ``\rho^de^{im\theta}`` is not ``d`` times continuously differentiable at the axis.

*Proof.* Let ``z = \hat x + i\hat y = \rho e^{i\theta}``. For an admissible ``d``,
``\rho^de^{im\theta} = z^{(d+m)/2}\,\bar z^{(d-m)/2}``, with exponents that are integers and not negative.
Now let the function have ``d`` continuous derivatives. Its derivatives of order ``d`` are homogeneous of
degree 0: they are constant on each ray. Since they are continuous at the origin, they are constant. The
function is then a polynomial, homogeneous of degree ``d``, and a sum of terms ``z^a\bar z^b`` with
``a + b = d``. Such a term has the mode ``a - b``, and ``|a - b| \le d`` with the parity of ``d``. So ``d`` is
admissible. ∎

## The conditions for splines

On the first cell ``[0, h]`` a spline is a polynomial,
``\hat u(\rho) = \sum_{d=0}^p \hat u^{(d)}(0)\,\rho^d/d!``.

**Proposition** (`prop:axis-spline`). Let ``m \ge 0``, and let ``\hat u^{(d)}(0) = 0`` for all ``d \le p`` that
are not admissible: for ``d < m`` and for odd ``d - m``. Then ``u`` is a polynomial in ``\hat x`` and ``\hat y``
for ``\rho < h``, and thus smooth. If ``m \le p``, then ``\hat u(\rho) = \rho^mg(\rho^2)`` there, with a
polynomial ``g`` of degree at most ``\lfloor(p - m)/2\rfloor``. If ``m > p``, then ``\hat u = 0`` there.

*Proof.* Only the admissible powers remain in the sum: ``d = m, m + 2, \dots`` up to ``p``. Each of them gives
a polynomial in ``\hat x`` and ``\hat y``. ∎

All conditions are necessary for a smooth function: if the lowest order with a coefficient that is not
admissible is ``d``, then ``u`` is a polynomial, plus a multiple of ``\rho^de^{im\theta}``, plus terms
``\rho^je^{im\theta}`` with ``j > d``. The last ones have ``d`` continuous derivatives, because a derivative
of order ``d`` is homogeneous of degree ``j - d > 0``. The middle one has not.

Two examples show that both kinds of conditions count. ``\rho\cos 2\theta`` violates ``d < m`` and is not
differentiable at the axis. ``\rho^2\cos\theta`` violates the parity, and its Laplacian ``3\cos\theta`` has no
limit there.

## The conditions are independent

Let ``\mathsf D_{di} = B_i^{(d)}(0)`` for ``0 \le d \le p``. The derivative of ``\hat u = \sum_ic_iB_i`` of order
``d`` at the axis is ``(\mathsf Dc)_d``, so each condition is one row of ``\mathsf D``.

**Lemma** (`lem:axis-rows`). Every set of rows of ``\mathsf D`` is independent. Moreover
``\mathsf D_{di} = 0`` for ``d < i - 1``.

*Proof.* The first ``p + 1`` splines are a basis of the polynomials of degree at most ``p`` on the first
cell. A polynomial is given by its derivatives at 0, so the first ``p + 1`` columns of ``\mathsf D`` form an
invertible matrix, and its rows are independent. For the second statement, ``B_1`` has the value 1 at 0. The
formula for ``B_i'`` shows that the derivative of ``B_{i,p}`` is a combination of ``B_{i,p-1}`` and
``B_{i+1,p-1}``. In the basis of degree ``p - 1``, which has one zero knot less, these have the numbers
``i - 1`` and ``i``. So ``B_{i,p}^{(d)}`` is a combination of splines of degree ``p - d`` with numbers
from ``i - d``. For ``i - d > 1`` all of them vanish at 0. ∎

**Proposition** (`prop:mode-matrix`). Let ``\mathcal O_m`` be the set of the orders ``d \le p`` that are not
admissible for ``m``, and ``n_\rho = L + p`` the number of splines. The regular radial factors of the mode
have the dimension ``n_\rho - |\mathcal O_m|``, with

```math
|\mathcal O_m| = m + \Bigl\lceil\frac{p - m}2\Bigr\rceil \quad (m \le p), \qquad
|\mathcal O_m| = p + 1 \quad (m > p).
```

*Proof.* The dimension follows from the lemma. The orders that are not admissible are
``0, \dots, m - 1`` and ``m + 1, m + 3, \dots \le p``. ∎

A sum over modes is regular if each term is, since the term ``m`` is an average of rotated copies of the
function, ``\frac1{2\pi}\int_0^{2\pi}u(\rho, \theta + \alpha)\,e^{-im\alpha}\,\mathrm d\alpha``. The matrix of
all conditions is thus block diagonal, and the code solves one small problem per mode.

## The boundary

**Corollary** (`cor:axis-boundary`). A fixed boundary value ``\hat u(a) = r`` is the condition
``c_{n_\rho} = r``. It is independent of the conditions at the axis if the mesh has two cells or more, or if
``m \le p``. For one cell and ``m > p`` it contradicts them, unless ``r = 0``.

*Proof.* With two cells, the last spline is zero near the axis. The last column of ``\mathsf D`` is then
zero, and the new condition is the last unit vector. With one cell ``\hat u`` is a polynomial. For
``m \le p`` the function ``\rho^m`` satisfies the conditions at the axis and has ``\hat u(a) \ne 0``, so the
new condition does not follow from the others. For ``m > p`` only ``\hat u = 0`` satisfies them. ∎

## The affine space

**Proposition** (`prop:affine`). Let ``R`` be a matrix with independent rows, the columns of ``E`` an
orthonormal basis of its null space, and ``c_0`` a vector with ``Rc_0 = b``. Then ``y \mapsto c_0 + Ey`` is a
bijection onto the solutions of ``Rc = b``, and ``c \mapsto E^{\mathsf T}(c - c_0)`` inverts it.

*Proof.* ``R(c_0 + Ey) = b``. If ``Rc = b``, then ``c - c_0`` is in the null space, so it is ``Ey`` for one
``y``. ``E^{\mathsf T}E = I`` gives ``y = E^{\mathsf T}(c - c_0)``. ∎

`FunctionSpacesBase` calls this an `AffineSpace`, and its manual has the other maps. The code finds ``E`` and
``c_0`` for each mode from a QR factorisation of the transpose,

```math
R^{\mathsf T} = \begin{pmatrix} Q_1 & Q_2\end{pmatrix}\begin{pmatrix} U \\ 0\end{pmatrix},
```

with an orthogonal matrix ``(Q_1\;Q_2)`` and an invertible triangular matrix ``U``. Then
``Rc = U^{\mathsf T}Q_1^{\mathsf T}c``. The null space is the range of ``E = Q_2``, and
``c_0 = Q_1U^{-\mathsf T}b`` is the solution without a part in this null space, the shortest one. Here
``b = (0, \dots, 0, r)``, or ``b = 0`` without a boundary.

The entries of row ``d`` of ``\mathsf D`` grow as ``h^{-d}``. The code divides each row by its largest entry.
This changes no solution, because the right side of these rows is zero, and it brings the rows to one size.

## Accuracy

Let ``\hat u`` be the radial factor of a smooth function, with ``m \ge 0``. The conditions do not lower the
order ``p + 1`` of the splines.

*Proof.* Let ``q`` be the Taylor polynomial of ``\hat u`` at 0 of degree ``p``. The function is smooth, so ``q``
holds admissible powers only, and it is a regular element of ``\mathcal S``. The rest ``\hat u - q`` is at
most ``C\rho^{p+1}``. Approximate it by a spline ``s`` with the error ``O(h^{p+1})``, where ``h`` is the
largest cell width and each coefficient is bounded by a constant times the largest value of the rest near
the support of its spline. Such approximations exist; this is quoted. The first ``p + 1`` coefficients are
then ``O(h^{p+1})``. Set them to zero. This changes ``s`` by ``O(h^{p+1})``, and by the lemma all derivatives
of the new spline at 0 up to the order ``p`` vanish. So ``q`` plus the new spline is regular and has the error
``O(h^{p+1})``. ∎

For ``m > p`` this includes the loss in the first cell, where the function is zero and ``\rho^m`` is not.

## What is proved, measured and assumed

| statement | state |
|:--|:--|
| smooth in the first cell, independence, dimensions | proved above; the tests check the conditions and the dimensions for the degrees 2, 3 and 5 and one, two and four cells |
| boundary | proved above; tested for the same cases |
| order ``p + 1`` | proved above, with a quoted result for splines |
| other radii than the first cell | the function has the continuity of the splines at the breaks |
