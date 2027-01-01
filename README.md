# SpectralBases

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaDEC.github.io/SpectralBases.jl/dev/)
[![Build Status](https://github.com/JuliaDEC/SpectralBases.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/SpectralBases.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://github.com/JuliaDEC/SpectralBases.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/SpectralBases.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaDEC/SpectralBases.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaDEC/SpectralBases.jl)

Spectral bases for functions on periodic and toroidal domains in Julia: Fourier series in one and
two angles, and their products with splines in the radius.

- `FourierBasis` and `DoubleFourierBasis`: cosines and sines, with a choice of the parity and of the table
  of modes.
- `SplineFourierBasis`: B-splines in the radius times Fourier functions in the two angles of a solid torus.
- `regular_space`: the functions of this basis that are smooth at the axis, with or without fixed boundary
  values.
- Methods of `prolong!`, which writes a function into a finer basis.

The bases implement the interface of
[FunctionSpacesBase](https://github.com/JuliaDEC/FunctionSpacesBase.jl).

```julia
using FunctionSpacesBase, SpectralBases

angular = DoubleFourierBasis(2, 1; nfp = 5, parity = :cosine)
basis = SplineFourierBasis([0, 0.25, 0.5, 1], 3, angular)
space, blocks = regular_space(basis)

# The function of some unknowns, and its derivative in ζ, on a grid of 3 × 2 × 1 points.
c = FunctionSpacesBase.extend(space, ones(FunctionSpacesBase.nunknowns(space)))
table = tabulate(basis, ([0.1, 0.5, 1.0], [0.3, 2.0], [0.7]))
u, u_ζ = zeros(size(table)), zeros(size(table))
eval_and_derivs!((u, u_ζ), table, c, ((0, 0, 0), (0, 0, 1)))
```

The [documentation](https://JuliaDEC.github.io/SpectralBases.jl/dev/) has a manual and the mathematics of
the methods.

The package requires Julia 1.13. It is under construction and is not registered.
