using Documenter, Elitzur

makedocs(
    sitename = "Elitzur.jl",
    modules = [Elitzur, Elitzur.ZenoCore, Elitzur.ZenoMetrology, Elitzur.ZenoOptimizer, Elitzur.ZenoPhaseDiagram, Elitzur.ZenoImaging2D, Elitzur.ZenoReporting],
    checkdocs = :exports,
    pages = ["Home" => "index.md"],
)

deploydocs(
    repo = "github.com/umuttanhediyeler/Elitzur.jl.git",
    devbranch = "main",
    push_preview = true,
)
