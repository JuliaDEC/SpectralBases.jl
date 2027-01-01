# The Fourier modes

This page belongs to [`FourierBasis`](@ref), [`DoubleFourierBasis`](@ref) and [`modes`](@ref).

A code such as `prop:modes` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*. The note is not public.

## The space

The functions are finite Fourier sums on the torus of the angles ``(\theta, \zeta)``, with the period
``2\pi/N_f`` in ``\zeta``. ``N_f`` is the number of field periods, `nfp`. The phase of a mode is

```math
\varphi_{mn} = m\theta - nN_f\zeta = k\cdot(\theta,\zeta), \qquad k = (m, -nN_f).
```

**Definition** (`def:modes`). Let ``\mathcal I \subset \mathbb Z^2`` be finite with
``(0,0) \in \mathcal I`` and ``-\mathcal I = \mathcal I``. The space ``\mathcal F`` is spanned by
``c_{mn} = \cos\varphi_{mn}`` and ``s_{mn} = \sin\varphi_{mn}`` with ``(m,n) \in \mathcal I``. The
rectangular table has ``|m| \le M`` and ``|n| \le N``, and the elliptic one
``(m/M)^2 + (n/N)^2 \le 1``.

The code tests the elliptic condition in the integers, as ``(mN)^2 + (nM)^2 \le (MN)^2``. The modes on the
edge, such as ``(M, 0)``, are thus in the table for every ``M`` and ``N``.

The pairs ``(m,n)`` and ``(-m,-n)`` give the same functions up to a sign. One of each two is enough, and
the code takes those with ``m > 0``, and with ``m = 0``, ``n \ge 0``. Let ``\mathcal I^+`` be this half of
the table.

## Orthogonality

Let ``\langle f, g\rangle = \frac{1}{4\pi^2}\int_0^{2\pi}\!\int_0^{2\pi} fg\,\mathrm d\theta\,\mathrm d\zeta``.

**Proposition** (`prop:modes`). The functions ``c_{mn}`` with ``(m,n) \in \mathcal I^+`` and ``s_{mn}`` with
``(m,n) \in \mathcal I^+ \setminus \{(0,0)\}`` are an orthogonal basis of ``\mathcal F``. The norms are
``\langle c_{00}, c_{00}\rangle = 1`` and ``\langle c_{mn}, c_{mn}\rangle = \langle s_{mn}, s_{mn}\rangle = \frac12``
for the others. The dimension is ``2|\mathcal I^+| - 1 = |\mathcal I|``.

*Proof.* The functions span ``\mathcal F``, because ``c_{-m,-n} = c_{mn}``, ``s_{-m,-n} = -s_{mn}`` and
``s_{00} = 0``. The products are

```math
\begin{aligned}
c_{mn}c_{m'n'} &= \tfrac12\bigl(\cos(\varphi_{mn} - \varphi_{m'n'}) + \cos(\varphi_{mn} + \varphi_{m'n'})\bigr),\\
s_{mn}s_{m'n'} &= \tfrac12\bigl(\cos(\varphi_{mn} - \varphi_{m'n'}) - \cos(\varphi_{mn} + \varphi_{m'n'})\bigr),\\
s_{mn}c_{m'n'} &= \tfrac12\bigl(\sin(\varphi_{mn} - \varphi_{m'n'}) + \sin(\varphi_{mn} + \varphi_{m'n'})\bigr).
\end{aligned}
```

The mean of ``\cos(a\theta - bN_f\zeta)`` is 1 for ``(a,b) = (0,0)`` and 0 for other integers, and the mean
of the sine is always 0. For two pairs in ``\mathcal I^+`` the difference is zero only if the pairs are
equal, and the sum only if both are zero. So only the products of a function with itself have a mean that
is not zero. It is ``\frac12``, and ``\frac12 + \frac12 = 1`` for ``c_{00}``. Orthogonal functions that are
not zero are independent. ``\mathcal I`` is the union of ``\mathcal I^+`` and ``-\mathcal I^+``, which
share only ``(0,0)``, so it has ``2|\mathcal I^+| - 1`` elements. ∎

For the rectangular table ``|\mathcal I^+| = N + 1 + M(2N + 1)``. A table with both signs of ``n`` for
``m = 0`` would hold some functions twice, and its mass matrix would be singular.

For one angle the same statements hold with ``m = 0``, the phase ``nN_f\zeta`` and ``0 \le n \le N``.

## Derivatives

**Proposition** (`prop:mode-slopes`). For ``f = \sum_{\mathcal I^+}(a_{mn}c_{mn} + b_{mn}s_{mn})``,

```math
f_\theta = \sum_{\mathcal I^+} m\,(b_{mn}c_{mn} - a_{mn}s_{mn}), \qquad
f_\zeta = \sum_{\mathcal I^+} nN_f\,(a_{mn}s_{mn} - b_{mn}c_{mn}).
```

*Proof.* ``\partial_\theta\varphi_{mn} = m`` and ``\partial_\zeta\varphi_{mn} = -nN_f``. ∎

A derivative thus multiplies a mode with an entry of ``k`` and exchanges the cosine and the sine. Write
``F_k`` for a function of the basis and ``F_k'`` for its derivative in the phase:
``F_k' = -\sin`` for a cosine and ``\cos`` for a sine. Since ``F_k'' = -F_k``, the derivative of the orders
``d = (d_1, d_2)`` is

```math
\partial^d F_k = k_1^{d_1}k_2^{d_2}\,(-1)^{\lfloor |d|/2\rfloor}
\begin{cases} F_k, & |d| \text{ even},\\ F_k', & |d| \text{ odd}, \end{cases}
\qquad |d| = d_1 + d_2, \quad 0^0 = 1 .
```

The table stores the two matrices of ``F_k`` and ``F_k'`` at the points, and the code evaluates this
formula for every order.

## Parity

**Proposition** (`prop:parity`). Let ``(\sigma f)(\theta, \zeta) = f(-\theta, -\zeta)``. The space is the
orthogonal sum of the even functions, with the cosines as a basis, and the odd functions, with the sines as
a basis. A first derivative in an angle exchanges the two spaces.

*Proof.* The phase changes its sign under ``\sigma``, the cosine is even and the sine is odd. The sum is
orthogonal by `prop:modes`, and the derivatives follow from `prop:mode-slopes`. ∎

For the double Fourier basis, stellarator symmetry is thus a choice of functions. It needs no linear
condition on the coefficients.

## Accuracy

Let ``f`` be a function on the torus with the Fourier coefficients ``\hat f_{mn}``, whose absolute values
have a finite sum. The best approximation in the mean square is the part of the Fourier series in the
table, by the orthogonality. Its error is at most the sum of the other ``|\hat f_{mn}|`` at every point. If
``f`` has ``r`` continuous derivatives in each angle, then ``r`` partial integrations give
``|\hat f_{mn}| \le C\max(|m|, |n|)^{-r}``, so the sum falls at least like ``\min(M,N)^{2-r}`` for
``r > 2``. For an analytic function the coefficients, and with them the error, fall exponentially. The
order is limited for a function with a kink or a jump.

The evaluation has the round-off of the phase: ``\varphi`` is a sum of products of the size
``|k|\,|x|``, so the error of a function value is of the size ``|k|\,|x|\,\varepsilon``. Angles of a few periods
are harmless, and angles of a million periods are not.

## What is proved, measured and assumed

| statement | state |
|:--|:--|
| basis, norms and dimension | proved above; tests integrate the products with an exact rule |
| derivatives of all orders | proved above; tests compare them with the definition in a higher precision |
| parity | proved above; tests check the functions of each parity |
| decay of the error | proved above for ``r > 2`` derivatives; quoted for analytic functions |
| round-off | an estimate |
