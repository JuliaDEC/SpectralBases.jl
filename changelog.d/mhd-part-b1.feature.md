- **`FourierBasis` and `DoubleFourierBasis` are Fourier bases of one and of two angles.** They take the
  largest mode numbers, the number of field periods, the parity (cosines, sines or both) and a rectangular
  or an elliptic table of modes. `modes` lists the phase numbers and the kind of each function in the order of
  the coefficients. The tables serve derivatives of every order.
- **`SplineFourierBasis` is the basis of B-splines in the radius times Fourier functions in the two angles.**
  It implements the interface of `FunctionSpacesBase`: `tabulate`, `eval_and_derivs!` and `assemble_dual!`.
  `SpectralBases.radial_matrix` gives the splines at the radial points, for a preconditioner per mode.
- **`regular_space` gives the functions that are smooth at the axis, as an `AffineSpace`.** A second argument
  fixes the value of each mode at the boundary. The result includes the range of unknowns of each mode. The
  space is computed in extended precision, for radial meshes that are graded towards the axis, and its matrix is
  sparse.
- **`prolong!` has methods for nested Fourier and spline–Fourier bases.** A pair that is not nested throws an
  `ArgumentError`.
- **The documentation has a manual and a mathematical half.** The manual has runnable examples. The
  mathematical half derives the modes, the conditions at the axis and the prolongation.
- **The package requires Julia 1.13 and has its first dependencies.** These are `FunctionSpacesBase`,
  `SimpleSplines`, `LinearAlgebra` and `SparseArrays`. `FunctionSpacesBase` is not registered, and
  `[sources]` in `Project.toml` takes it from its repository.
