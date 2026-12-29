using Documenter, Elitzur
makedocs(
    checkdocs = :exports,; sitename="Elitzur.jl", modules=[Elitzur], pages=["Home" => "index.md"])
