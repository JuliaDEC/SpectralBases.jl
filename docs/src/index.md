# SpectralBases

```@docs
SpectralBases
```

The package holds three things:

- **Fourier bases** of one and of two angles, with a choice of the parity and of the table of modes.
  See [Fourier bases](manual/fourier.md).
- **Splines times Fourier functions**, a basis for functions on a solid torus with the radius ``\rho``
  and the angles ``\theta`` and ``\zeta``. See
  [Splines times Fourier functions](manual/spline_fourier.md).
- **The functions that are smooth at the axis** ``\rho = 0``, with or without fixed values at the
  boundary, as an affine space of coefficients. See
  [Regular functions and fixed boundaries](manual/regular_functions.md).

The bases implement the interface of `FunctionSpacesBase`: `tabulate` makes a table at given points,
`eval_and_derivs!` evaluates a function and its derivatives, `assemble_dual!` applies the transpose, and
`prolong!` takes coefficients to a finer basis. The package exports none of these names, so a program
loads both packages:

```julia
using FunctionSpacesBase, SpectralBases
```

The manual starts with a [first example](manual/first_example.md). The mathematical half derives what the
code evaluates: [the Fourier modes](mathematics/fourier.md),
[the splines and the evaluation](mathematics/spline_fourier.md),
[the conditions at the axis](mathematics/regular_space.md) and
[the prolongation](mathematics/prolongation.md). The [reference](reference.md) holds the docstrings of all
public names.
