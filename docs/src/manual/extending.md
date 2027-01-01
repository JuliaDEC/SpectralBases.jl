# Extending the package

The package defines no interface of its own. Its bases implement `AbstractFieldBasis` and
`AbstractBasisTable` of `FunctionSpacesBase`, whose manual states the contract and has a complete small
basis. Code that is written for this contract runs with the bases here and with any other.

## The shared test

`FunctionSpacesBase.interface_violations` tests a table against the contract. It returns an empty vector
for a correct table:

```@example extending
using FunctionSpacesBase, SpectralBases

basis = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 1; nfp = 3))
table = tabulate(basis, ([0.1, 0.8], [0.3, 2.0], [0.0, 1.0]))
FunctionSpacesBase.interface_violations(table, ((0, 0, 0), (1, 0, 0), (0, 1, 1)))
```

## A preconditioner per mode

A preconditioner needs more than the contract gives: the radial factor of each mode. Three parts are made
for it, and no other field of a type is public:

| part | gives |
|:--|:--|
| the ranges of [`regular_space`](@ref) | the unknowns of each mode |
| [`modes`](@ref) | the wave numbers of each mode |
| [`SpectralBases.radial_matrix`](@ref) | the splines and their derivatives at the radial points |

As an example, take the energy

```math
W = \frac12\int_0^1\!\!\int_0^{2\pi}\!\!\int_0^{2\pi}
\bigl(f^2 + f_\rho^2 + f_\theta^2 + f_\zeta^2\bigr)\,\frac{\mathrm d\theta\,\mathrm d\zeta}{4\pi^2}\,\mathrm d\rho .
```

The modes are orthogonal, so its Hessian has one block per mode. With the mean square ``s`` of the mode, 1
for the constant and ``\frac12`` otherwise, the block is

```math
H_k = s \int_0^1 \bigl((1 + |k|^2)\,B_iB_j + B_i'B_j'\bigr)\,\mathrm d\rho .
```

The function makes the block for the unknowns from the radial points and weights of the table:

```@example extending
using LinearAlgebra

function hessian_block(space, blocks, basis, table, weights, i)
    (; k) = modes(basis)[i]
    s = iszero(collect(k)) ? 1 : 1 / 2
    B, B′ = SpectralBases.radial_matrix(table, 0), SpectralBases.radial_matrix(table, 1)
    w = Diagonal(s * weights)
    H = (1 + sum(abs2, k)) * B' * w * B + B′' * w * B′
    # The columns of E that belong to the unknowns of the mode, as profiles.
    n = first(nbasis(basis))
    unit(j) = [l == j for l in 1:FunctionSpacesBase.nunknowns(space)]
    E = stack(reshape(FunctionSpacesBase.embed(space, unit(j)), nbasis(basis))[:, i]
              for j in blocks[i])
    return E' * H * E
end
nothing # hide
```

To test the block, apply the Hessian of the discrete energy to an unknown of the same mode. The evaluation,
a product with the weights and the transpose give it for all modes at once. The midpoint rule serves here.
It has equal weights in the angles:

```@example extending
nρ, nθ, nζ = 40, 8, 6
points = ((range(1, 2nρ - 1, nρ)) / 2nρ, 2π * (0:(nθ - 1)) / nθ, 2π * (0:(nζ - 1)) / (3nζ))
table = tabulate(basis, points)
space, blocks = regular_space(basis)

function hessian(v)
    ops = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    u = map(_ -> zeros(size(table)), ops)
    eval_and_derivs!(u, table, FunctionSpacesBase.embed(space, v), ops)
    c̄ = zeros(ndofs(basis))
    assemble_dual!(c̄, table, u ./ (nρ * nθ * nζ), ops)
    return FunctionSpacesBase.restrict(space, c̄)
end

i = findfirst(==((k = (1, -3), sine = false)), modes(basis))
H = hessian_block(space, blocks, basis, table, fill(1 / nρ, nρ), i)
v = zeros(FunctionSpacesBase.nunknowns(space))
v[blocks[i]] = [1.0, 2.0, 3.0]
w = hessian(v)
w[blocks[i]] ≈ H * [1.0, 2.0, 3.0], norm(w) ≈ norm(w[blocks[i]])
```

The second result says that the other blocks get nothing. A preconditioner factorises each block once, and
solves with it in each step.
