"""
Spectral bases for functions on periodic and toroidal domains in Julia: Fourier series in one and
two angles, and their products with splines in the radius.
"""
module SpectralBases

using Base.Checked: checked_mul
using FunctionSpacesBase: AbstractBasisTable, AbstractFieldBasis, degree
using LinearAlgebra: Diagonal, mul!, rmul!
using SimpleSplines: BSplineBasis, GeneralMesh, breakpoints, evaluate_all, mesh
import FunctionSpacesBase: assemble_dual!, eval_and_derivs!, nbasis, ndofs, tabulate

export FourierBasis, DoubleFourierBasis, SplineFourierBasis, modes
public radial_matrix

include("fourier.jl")
include("spline_fourier.jl")

end
