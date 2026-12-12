using DeltaRCM
using Documenter

DocMeta.setdocmeta!(DeltaRCM, :DocTestSetup, :(using DeltaRCM); recursive=true)

# The page for the browser is built by `web/build.jl` (which needs Julia 1.14) into `src/wasm`. Without it there is nothing to link to, which is what a local build
# of the docs does (the HTML is copied from `web`, so that the links work, and the WebAssembly is missing): but on CI a missing page is a failed build, not one that is quietly left out of the website.
const WEB_FILES = [joinpath("wasm", f) for f in ("index.html", "build/deltarcm.wasm")]
web_missing = filter(f -> !isfile(joinpath(@__DIR__, "src", f)), WEB_FILES)
if get(ENV, "CI", "false") == "true" && !isempty(web_missing)
    error("the page for the browser was not built: missing ", join(web_missing, ", "), " in docs/src (see docs/web/build.jl)")
end
if !isempty(web_missing)   # (a local build)
    mkpath(joinpath(@__DIR__, "src", "wasm"))
    for f in ("index.html",)
        cp(joinpath(@__DIR__, "web", f), joinpath(@__DIR__, "src", "wasm", f); force=true)
    end
end

makedocs(;
    modules=[DeltaRCM],
    authors="C. Brenhin Keller <cbkeller@dartmouth.edu> and contributors",
    sitename="DeltaRCM.jl",
    checkdocs=:exports,
    format=Documenter.HTML(;
        canonical="https://brenhinkeller.github.io/DeltaRCM.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Guide" => "guide.md",
        "Output and checkpoints" => "output.md",
        "Customization" => "customization.md",
        "Differences from pyDeltaRCM" => "differences.md",
        "In the browser" => "browser.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/brenhinkeller/DeltaRCM.jl",
    devbranch="main",
    # (one commit on `gh-pages`: the WebAssembly of the page for the browser is several hundred KB, and each deploy would otherwise keep a copy of it in the history)
    forcepush=true,
)
