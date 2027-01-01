using Documenter
using SpectralBases
using Test

DocMeta.setdocmeta!(
    SpectralBases, :DocTestSetup, :(using SpectralBases); recursive = true)

doctest(SpectralBases)
