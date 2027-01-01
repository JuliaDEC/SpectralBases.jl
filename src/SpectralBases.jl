"""
Spectral bases for functions on periodic and toroidal domains in Julia: Fourier series in one and
two angles, and their products with splines in the radius.
"""
module SpectralBases

using Base.Checked: checked_mul
using FunctionSpacesBase: AbstractBasisTable, AbstractFieldBasis, AffineSpace, degree, nodes
using LinearAlgebra: Diagonal, I, lu, mul!, qr, rmul!
using SimpleSplines: BSplineBasis, GeneralMesh, breakpoints, evaluate_all, mesh
using SparseArrays: blockdiag, sparse
import FunctionSpacesBase: assemble_dual!, eval_and_derivs!, nbasis, ndofs, prolong!,
                           tabulate

export FourierBasis, DoubleFourierBasis, SplineFourierBasis, modes, regular_space
public radial_matrix

include("fourier.jl")
include("spline_fourier.jl")
include("regular_space.jl")
include("prolongation.jl")

end
