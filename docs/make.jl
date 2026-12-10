using Documenter, AirfoilTools

makedocs(
    sitename = "AirfoilTools.jl",
    authors = "Carlo Brunelli",
    modules = [AirfoilTools.AirfoilCore, AirfoilTools.AirfoilCST, AirfoilTools.AirfoilRBF],
    checkdocs = :exports,
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://carlodev.github.io/AirfoilTools.jl",
        assets = ["assets/favicon.ico"],
        sidebar_sitename = false,   # assets/logo.svg and assets/logo-dark.svg show the name
    ),
    pages = [
        "Home" => "index.md",
        "Airfoil points" => "airfoils.md",
        "CST airfoils" => "cst.md",
        "RBF morphing" => "rbf.md",
        "Design interface" => "designs.md",
        "API reference" => "api.md",
    ],
)

deploydocs(
    repo = "github.com/carlodev/AirfoilTools.jl",
    devbranch = "master",
    push_preview = true,
)
