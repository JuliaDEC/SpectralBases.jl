# Reference

```@meta
CurrentModule = SpectralBases
```

## Bases

```@docs
FourierBasis
DoubleFourierBasis
SplineFourierBasis
modes
```

## Tables

The tables have no public type. They implement `AbstractBasisTable` of `FunctionSpacesBase`.
`radial_matrix` is public and not exported.

```@docs
SpectralBases.radial_matrix
```

## Regular functions

```@docs
regular_space
```

## Prolongation

`prolong!` is a function of `FunctionSpacesBase`, and this package adds methods for its bases.

```@docs
prolong!
```

## Functions of FunctionSpacesBase

The bases and their tables have methods of these functions. The documentation of `FunctionSpacesBase` has
their docstrings.

| function | for a basis | for its table |
|:--|:--|:--|
| `eltype` | the number type | the number type |
| `ndofs` | the number of coefficients | the same |
| `nbasis` | the same, or `(splines, modes)` for a spline–Fourier basis | — |
| `size` | — | the shape of an array of values |
| `tabulate` | makes the table at the points | — |
| `eval_and_derivs!` | — | values and derivatives of a function |
| `assemble_dual!` | — | the transpose, added to a vector of coefficients |
