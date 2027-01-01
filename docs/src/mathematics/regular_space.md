# The conditions at the axis

This page belongs to [`regular_space`](@ref). It uses the facts about B-splines of
[the previous page](spline_fourier.md#B-splines).

A code such as `lem:powers` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*. The note is not public.

## Why there are conditions

Let ``\hat x = \rho\cos\theta`` and ``\hat y = \rho\sin\theta``. A function on the solid torus is smooth if it
is a smooth function of ``(\hat x, \hat y, \zeta)``. The coordinates ``(\rho, \theta)`` are singular at
``\rho = 0``, so a smooth function of ``(\rho, \theta, \zeta)`` need not be smooth in this sense.

Take one mode, ``u = \hat u(\rho)\,e^{im\theta}``, with an integer ``m``. The modes ``\cos m\theta`` and
``\sin m\theta`` have the same conditions, because they are combinations of ``e^{im\theta}`` and
``e^{-im\theta}``, and the conditions depend on ``|m|`` only. A factor ``e^{-inN_f\zeta}`` changes nothing.

**Lemma** (`lem:powers`). The order ``d`` is *admissible* for ``m`` if ``d \ge |m|`` and ``d - m`` is even.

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

All conditions are necessary for a smooth function (`prop:axis-order`): if the lowest order with a
coefficient that is not admissible is ``d``, then ``u`` is a polynomial, plus a multiple of
``\rho^de^{im\theta}``, plus terms ``\rho^je^{im\theta}`` with ``j > d``. The last ones have ``d`` continuous
derivatives, because a derivative of order ``d`` is homogeneous of degree ``j - d > 0``. The middle one has
not.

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
all conditions is thus block diagonal, and the code finds one small basis per mode.

## The powers in the B-splines

The code does not solve the conditions. It starts from their solutions in the first cell, the admissible
powers, and needs their coefficients. Let ``\mathsf e_d`` be the elementary symmetric polynomial of degree
``d``, the sum of all products of ``d`` different arguments.

**Coefficients of a power.** For ``0 \le d \le p`` and ``0 \le \rho \le a``,

```math
\rho^d = \sum_i a_i^{(d)}B_i(\rho), \qquad
a_i^{(d)} = \binom pd^{-1}\mathsf e_d(t_{i+1}, \dots, t_{i+p}) .
```

*Proof.* Compare the coefficients of ``y^{p-d}`` on both sides of the
[identity of Marsden](spline_fourier.md#B-splines) (`lem:marsden`),
``(y - \rho)^p = \sum_i\prod_{j=1}^p(y - t_{i+j})\,B_i(\rho)``. They are ``\binom pd(-\rho)^d`` on the left
and ``\sum_i(-1)^d\,\mathsf e_d(t_{i+1}, \dots, t_{i+p})\,B_i(\rho)`` on the right. ∎

In the first cell only ``i \le p + 1`` counts. The first ``p + 1`` knots are zero, so the arguments that are
not zero are the ``i - 1`` knots ``s_1, \dots, s_{i-1}`` with ``s_j = t_{p+1+j}``. This is the break ``x_j``,
or the last break ``a`` for ``j > L``. The numbers
``\mathsf e_{i,d} = \mathsf e_d(s_1, \dots, s_{i-1})`` follow from

```math
\mathsf e_{1,0} = 1, \qquad \mathsf e_{1,d} = 0 \quad (d > 0), \qquad
\mathsf e_{i+1,d} = \mathsf e_{i,d} + s_i\,\mathsf e_{i,d-1} .
```

All terms are positive or zero, so this recursion has no cancellation. ``\mathsf e_{i,d}`` is zero for
``i \le d`` and positive for ``i > d``. It does not decrease with ``i``, so the entry ``i = p + 1`` is the
largest one. The code divides by it, and the binomial coefficient drops out. Let ``A_m`` be the matrix with
the entries ``\mathsf e_{i,d}/\mathsf e_{p+1,d}``, with the rows ``i = 1, \dots, p + 1`` and one column for
each ``d = m, m + 2, \dots \le p``.

**An orthonormal basis.** Let ``A_m = QU`` with orthonormal columns of ``Q`` and an invertible triangular
matrix ``U``. The columns of

```math
E = \begin{pmatrix} Q & 0 \\ 0 & I\end{pmatrix},
```

with an identity matrix of the size ``n_\rho - p - 1 = L - 1``, are an orthonormal basis of the coefficients
of the regular radial factors of the mode ``m``.

*Proof.* The first entry of column ``d`` of ``A_m`` that is not zero is in row ``d + 1``, so the columns are
independent, and ``U`` is invertible. In the first cell ``\hat u = \sum_{i \le p+1}c_iB_i``, and these splines
are a basis of the polynomials there. ``\hat u`` is regular if and only if it is a combination of the
admissible powers in this cell, that is, if and only if ``(c_1, \dots, c_{p+1})`` is a combination of the
columns of ``A_m``. The other coefficients are free. ∎

For ``m > p`` there is no power, and ``A_m`` and ``Q`` have no column. The number of columns of ``E`` agrees
with `prop:mode-matrix`. ``E`` has at most ``(p + 1)(\lfloor p/2\rfloor + 1) + L - 1`` entries that are not
zero, and the code stores it as a sparse matrix.

## The boundary

**Corollary** (`cor:axis-boundary`). A fixed boundary value ``\hat u(a) = r`` is the condition
``c_{n_\rho} = r``. It is independent of the conditions at the axis if the mesh has two cells or more, or if
``m \le p``. For one cell and ``m > p`` it contradicts them, unless ``r = 0``.

*Proof.* With two cells, the last spline is zero near the axis. The last column of ``\mathsf D`` is then
zero, and the new condition is the last unit vector. With one cell ``\hat u`` is a polynomial. For
``m \le p`` the function ``\rho^m`` satisfies the conditions at the axis and has ``\hat u(a) \ne 0``, so the
new condition does not follow from the others. For ``m > p`` only ``\hat u = 0`` satisfies them. ∎

The basis ``E`` and a point ``c_0`` with this boundary value are then:

- **Two cells or more.** ``c_{n_\rho}`` is one of the free coefficients. The code leaves out the last column of
  ``E`` and takes ``c_0 = (0, \dots, 0, r)``.
- **One cell, ``m \le p``.** Each column of ``A_m`` ends with 1. A combination of the columns ends with 0 if and
  only if its factors have the sum 0, and then it is a combination of the differences of neighbouring
  columns. The code factorises the matrix of these differences in place of ``A_m``. ``c_0`` is ``r`` times the
  first column of ``A_m``, the function ``r(\rho/a)^m``.
- **One cell, ``m > p``.** ``E`` has no column, and ``c_0 = 0``. The code refuses ``r \ne 0``.

## The affine space

**Proposition** (`prop:affine`). Let ``R`` be a matrix with independent rows, the columns of ``E`` an
orthonormal basis of its null space, and ``c_0`` a vector with ``Rc_0 = b``. Then ``y \mapsto c_0 + Ey`` is a
bijection onto the solutions of ``Rc = b``, and ``c \mapsto E^{\mathsf T}(c - c_0)`` inverts it.

*Proof.* ``R(c_0 + Ey) = b``. If ``Rc = b``, then ``c - c_0`` is in the null space, so it is ``Ey`` for one
``y``. ``E^{\mathsf T}E = I`` gives ``y = E^{\mathsf T}(c - c_0)``. ∎

`FunctionSpacesBase` calls this an `AffineSpace`, and its manual has the other maps. Here ``R`` holds the rows
of ``\mathsf D`` for the orders in ``\mathcal O_m`` and, with a boundary, the last unit vector, and ``b`` is
``(0, \dots, 0, r)``, or 0 without a boundary. For one cell and ``m > p`` the rows of ``\mathsf D`` are enough.
``E`` and ``c_0`` are those of the two sections above, and ``c_0 = 0`` without a boundary. The matrices of all
modes are the blocks of one block diagonal matrix.

## Round-off

The columns of ``A_m`` all end with their largest entry, 1. If the cells grow quickly from the axis, the other
entries of the high powers are small, and the columns are nearly parallel. A factorisation in the number
type of the basis then gives orthonormal columns whose range is not that of ``A_m``. The error of the range
is at most of the size ``\kappa\varepsilon``, with the condition number ``\kappa`` of ``A_m``.

In the Euclidean norm ``\kappa = \|A_m\|\,\|U^{-1}\|``, because ``A_m = QU``. The table has the largest value
of this product in the maximum norm, which differs from ``\kappa`` by a factor of at most ``p + 1``. The values
of ``\kappa`` below are computed in the same way. The second number is the largest distance of
a column of ``Q`` to the range of ``A_m``, for a factorisation in `Float64`, in units of
``\varepsilon = 2^{-52}``. Each largest value is over the modes ``m \le p``, and all values are rounded. The
distances are orders of magnitude only: they are round-off values, and they change with the way in which
the matrix is formed and factorised.

| breaks | ``p = 3`` | ``p = 5`` | ``p = 7`` |
|:--|--:|--:|--:|
| 50 equal cells | 5; 0.5 | 34; 7 | 220; 40 |
| ``(i/50)^2``, ``i = 0, \dots, 50`` | 7; 2 | 75; 10 | 980; 160 |
| ``0, 10^{-4}, \frac14, 1`` | 12; 3 | 48; 8 | 180; 16 |
| ``0, 10^{-7}, 10^{-6}, \dots, 1`` | 22; 5 | ``3\cdot10^4``; 2000 | ``4\cdot10^9``; ``7\cdot10^7`` |

On the last mesh with ``p = 7``, the space would hold coefficients with a distance of about ``10^{-8}`` to those
of the regular functions. In `Float32` this distance is 0.97.

The code therefore computes ``A_m`` and ``Q`` with at least 256 bits, and with twice the bits of the number
type if this is more, and rounds the result. With 256 bits, the distances of the table are below
``0.2\,\varepsilon``. The precision is enough as long as ``\kappa\,2^{-256}`` is below ``\varepsilon``,
for `Float64` up to ``\kappa \approx 10^{61}``. ``\kappa`` grows with the ratio of neighbouring cells, with the
degree and with the number of graded cells, so the limit depends on all three. Two examples in `Float64`
exceed it:

- ``p = 5`` and the breaks ``0, 10^{-300}, 10^{-250}, \dots, 1``, with ``\kappa \approx 10^{200}``.
- ``p = 9`` and the breaks ``0, 10^{-30}, 10^{-25}, \dots, 1``, with ``\kappa \approx 5\cdot10^{65}``. Columns of
  ``E`` have a distance of up to about ``3000\,\varepsilon`` to the regular functions. The powers are still in
  the space, with a distance of at most ``0.6\,\varepsilon``. With ``p = 8`` on this mesh, or with ``p = 9``
  and the breaks from ``10^{-25}``, both distances are below ``\varepsilon``.

A null space that is computed from the rows of ``\mathsf D`` has a larger error. The rows are nearly dependent
on a graded mesh, also after each one is divided by its largest entry. In `Float64`, with ``p = 7`` and the
breaks ``0, 10^{-4}, \frac14, 1``, it loses the constant function: the relative distance of its coefficients
to the computed space is 0.62. The residual of each condition is small all the same, so a test of the
residuals does not show the loss. The tests measure the distance of the powers to the space, and that of
the space to the powers.

## Accuracy

Let ``\hat u`` be the radial factor of a smooth function, with ``m \ge 0``. The conditions do not lower the
order ``p + 1`` of the splines.

*Proof.* Let ``q`` be the Taylor polynomial of ``\hat u`` at 0 of degree ``p``. The function is smooth, so ``q``
holds admissible powers only, and it is a regular element of ``\mathcal S``. The rest ``\hat u - q`` is at
most ``C\rho^{p+1}``. Approximate it by a spline ``s`` with the error ``O(h^{p+1})``, where ``h`` is the
largest cell width and each coefficient is bounded by a constant times the largest value of the rest near
the support of its spline. Such approximations exist; this is quoted. The first ``p + 1`` coefficients are
then ``O(h^{p+1})``. Set them to zero. This changes ``s`` by ``O(h^{p+1})``, and the new spline is zero in the
first cell, so all its derivatives at 0 vanish. So ``q`` plus the new spline is regular and has the error
``O(h^{p+1})``. ∎

For ``m > p`` this includes the loss in the first cell, where the function is zero and ``\rho^m`` is not.

## What is proved, measured and assumed

| statement | state |
|:--|:--|
| smooth in the first cell, independence, dimensions | proved above; the tests check the conditions and the dimensions for the degrees 2, 3 and 5 and one, two and four cells |
| coefficients of the powers, basis ``E`` | derived above from the identity of Marsden; the tests compare them with a fit of the powers on four graded meshes, for the degrees 3, 5 and 7 |
| boundary | proved above; tested for the degrees 2, 3 and 5 and one, two and four cells |
| round-off | an estimate, and measured for the meshes that the section names |
| order ``p + 1`` | proved above, with a quoted result for splines |
| other radii than the first cell | the function has the continuity of the splines at the breaks |
