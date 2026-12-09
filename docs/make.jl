using Documenter
using DocumenterCitations
# using DocumenterMermaid

using CarboKitten

bib = CitationBibliography(joinpath(@__DIR__, "src", "ref.bib"))
# makedocs(; plugins=[bib], ...)

include("component_graphs.jl")

module Entangled
using DataStructures: DefaultDict

function transpile_md(src)
    counts = DefaultDict(0)
    Channel{String}() do ch
        for line in src
            if (m = match(r"( *)``` *{[^#}]*#([a-zA-Z0-9\-_]+)[^}]*\}", line)) !== nothing
                term = counts[m[2]] == 0 ? "≣" : "⊞"
                put!(ch, "$(m[1])```@raw html")
                put!(ch, "$(m[1])<div class=\"noweb-label\">⪡" * m[2] * "⪢" * term * "</div>")
                put!(ch, "$(m[1])```")
                put!(ch, line)
                counts[m[1]] += 1
            elseif (m = match(r"``` *{[^}]*file=([a-zA-Z0-9\-_\.\/\\]+)[^}]*}", line)) !== nothing
                put!(ch, "```@raw html")
                put!(ch, "<div class=\"noweb-label\">file:<i>" * m[1] * "</i></div>")
                put!(ch, "```")
                put!(ch, line)
            else
                put!(ch, line)
            end
        end
    end
end

function transpile_file(srcdir, file, target_path)
    mkpath(joinpath(target_path, dirname(file)))
    content = open(readlines, joinpath(srcdir, file), "r")
    open(joinpath(target_path, file), "w") do fout
        join(fout, transpile_md(content), "\n")
    end
end
end

function copydir(src, dst)
    for (path, subdir, files) in walkdir(src)
        mkpath(joinpath(dst, subdir...))
        for f in files
            cp(joinpath(path, subdir..., f), joinpath(dst, subdir..., f))
        end
    end
end

function get_source_files()
    home = joinpath(@__DIR__, "src")
    is_markdown(path) = splitext(path)[2] == ".md"
    files_in_dir(d, _, fs) = (relpath(joinpath(d, f), home) for f in filter(is_markdown, fs))
    Iterators.flatten(Iterators.map(
        splat(files_in_dir), walkdir(home))) |> collect
end

sources = get_source_files()
path = joinpath(@__DIR__, "transpiled")
rm(path; force=true, recursive=true)
mkpath(path)
Entangled.transpile_file.(joinpath(@__DIR__, "src"), sources, path)
run(`touch $(joinpath(path, "first_tutorial.md"))`)
copydir(joinpath(@__DIR__, "src/fig"), joinpath(path, "fig"))
mkpath(joinpath(path, "assets"))
cp(joinpath(@__DIR__, "..", "CONTRIBUTING.md"), joinpath(path, "CONTRIBUTING.md"))
cp(joinpath(@__DIR__, "src", "fig", "logo.svg"), joinpath(path, "assets", "logo.svg"))

makedocs(
    source=path,
    modules=[CarboKitten],
    sitename="CarboKitten",
    # repo=Remotes.GitHub("MindTheGap-ERC", "CarboKitten"),
    pages=[
        "Introduction" => "index.md",
        "Getting started" => "getting-started.md",
        "User Manual" => [
            "Input Methods" => "input-methods.md",
            "Production" => "production/production.md",
            "Analysis and Visualization" => "analysis.md",
            "Data Export" => "data-export.md",
            "Visualization" => "visualization/overview.md",
            "Trouble shooting and diagnostics" => "debugging.md"
        ],
        "Models" => [
            "Bosscher and Schlager 1992" => "bosscher-1992.md",
            "Model with CA and Production" => "models/ca-with-production.md",
            # "With Denudation" => "ca-prod-with-denudation.md",
            "ALCAPS" => "models/alcap.md",
            "Model without CA" => "models/without-ca.md"
        ],
        "Examples" => [
            "Tutorial (Pluto notebook)" => "first_tutorial.md",
            "Tabular Sea Levels" => "cases/tabular-sea-level.md",
            "Variable Subsidence" => "cases/variable-subsidence.md",
            "Facies Classification" => "cases/classification.md",
            "Initial Topography" => "initial-topography.md",
        ],
        "Production Models" => [
            "Benthic Production" => "production/benthic.md",
            "Pelagic Production" => "production/pelagic.md",
            "Interpolation" => "production/interpolated.md",
            "Modifiers" => "production/modifiers.md"
        ],
        "Interface" => [
            "Wave fields" => "wavefield.md",
            "Facies Classification" => "facies-classification.md",
        ],
        "Input & Output" => [
            "Data API" => "output/abstract.md",
            "Data Implementation" => "output/data.md",
            "HDF5 Reader" => "output/h5reader.md",
            "HDF5 Writer" => "output/h5writer.md",
            "Output to Memory" => "output/memory-writer.md",
            "Post-processing" => "output/post-processing.md",
        ],
        "Visualizations" => [
            "Profiles" => "visualization/profiles.md",
            "Fence Diagram" => "visualization/fence-diagrams.md",
            "Horizontal Maps" => "visualization/horizontal-maps.md",
            "Topography" => "visualization/topography.md",
            "Other" => "visualization.md",
        ],
        "Developer" => [
            "CONTRIBUTING.md",
            "architecture.md",
        ],
        "Model Components" => [
            "Components" => "components/components.md",
            "Tags" => "components/tag.md",
            "Boxes" => "components/boxes.md",
            "Time" => "components/time.md",
            "Output" => "components/output.md",
            "Facies" => "components/facies.md",
            "Cellular Automata" => "components/cellular-automata.md",
            "Water Depth" => "components/waterdepth.md",
            "Production" => "components/production.md",
            "Sediment Buffers" => "components/sediment_buffer.md",
            "Active Layer Transport" => "active-layer-transport.md",
            "Onshore Transport" => "onshore-transport.md",
        ],
        "Denudation" => [
            "Denudation" => "denudation/denudation.md",
            "Empirical Denudation" => "denudation/empirical.md",
            "Chemical Dissolution" => "denudation/chemical.md",
            "Physical Erosion" => "denudation/physical_erosion.md"
        ],
        "Algorithms" => [
            "Overview" => "algorithms/overview.md",
            "Unitful" => "unitful.md",
            "Stencils" => "stencils.md",
            "Utility" => "utility.md",
            "Finite Difference" => "algorithms/finite-difference-transport.md",
            "Range Finder" => "algorithms/range_finder.md",
            "Nested Sequence Enumeration" => "algorithms/enumerate_seq.md",
            "Skeleton" => "algorithms/skeleton.md",
            "Stratigraphic Column" => "algorithms/stratigraphic_column.md",
            "Copying Stack" => "algorithms/copying_stack.md",
            "Circular Stack" => "algorithms/circular_stack.md",
        ],
        "API Documentation" => "api.md",
        "References" => "references.md"
    ],
    plugins=[bib])

cp(joinpath(@__DIR__, "notebooks/first_tutorial.html"), joinpath(@__DIR__, "build/first_tutorial/index.html"), force=true)

deploydocs(
    repo="github.com/MindTheGap-ERC/CarboKitten.jl",
    versions=["stable" => "v^", "v#.#", "dev" => "dev"],
)
