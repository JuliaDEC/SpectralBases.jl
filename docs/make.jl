using SpectralBases
using Documenter

DocMeta.setdocmeta!(
    SpectralBases, :DocTestSetup, :(using SpectralBases); recursive = true)

makedocs(;
    modules = [SpectralBases],
    authors = "Michael Kraus",
    repo = Remotes.GitHub("JuliaDEC", "SpectralBases.jl"),
    sitename = "SpectralBases.jl",
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaDEC.github.io/SpectralBases.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "First example" => "manual/first_example.md",
            "Fourier bases" => "manual/fourier.md",
            "Splines times Fourier functions" => "manual/spline_fourier.md",
            "Regular functions and fixed boundaries" => "manual/regular_functions.md",
            "Prolongation" => "manual/prolongation.md",
            "Extending the package" => "manual/extending.md",
            "Conventions" => "manual/conventions.md"
        ],
        "Mathematics" => [
            "The Fourier modes" => "mathematics/fourier.md",
            "Splines and the evaluation" => "mathematics/spline_fourier.md",
            "The conditions at the axis" => "mathematics/regular_space.md",
            "The prolongation" => "mathematics/prolongation.md"
        ],
        "Reference" => "reference.md"
    ]
)

deploydocs(;
    repo = "github.com/JuliaDEC/SpectralBases.jl",
    devbranch = "main"
)
