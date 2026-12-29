using Documenter, DopplerTomography

makedocs(;
    sitename = "DopplerTomography.jl",
    authors = "Paul Barrett and contributors",
    modules = [DopplerTomography],
    checkdocs = :exports,
    format = Documenter.HTML(;
        canonical = "https://barrettp.github.io/DopplerTomography.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Guide" => "guide.md",
        "Spectra from FITS files" => "fits.md",
        "A real example: WZ Sge" => "wzsge.md",
        "Reference" => "api.md",
    ],
)

deploydocs(; repo = "github.com/barrettp/DopplerTomography.jl", devbranch = "main")
