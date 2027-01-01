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
    pages = ["Home" => "index.md"]
)

deploydocs(;
    repo = "github.com/JuliaDEC/SpectralBases.jl",
    devbranch = "main"
)
