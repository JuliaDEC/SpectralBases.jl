using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Fourier bases" include("fourier.jl")
    @safetestset "Splines times Fourier functions" include("spline_fourier.jl")
    @safetestset "Regular functions at the axis" include("regular_space.jl")
    @safetestset "Prolongation" include("prolongation.jl")
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
end
if "doctests" in GROUPS
    @safetestset "Doctests" include("quality/doctests.jl")
end
