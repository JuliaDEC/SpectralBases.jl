"""
Spectral bases for functions on periodic and toroidal domains in Julia: Fourier series in one and
two angles, and their products with splines in the radius.
"""
module SpectralBases

using Base.Checked: checked_mul
using FunctionSpacesBase: AbstractBasisTable, AbstractFieldBasis
using LinearAlgebra: Diagonal, mul!
import FunctionSpacesBase: assemble_dual!, eval_and_derivs!, nbasis, ndofs, tabulate

export FourierBasis, DoubleFourierBasis, modes

include("fourier.jl")

end
