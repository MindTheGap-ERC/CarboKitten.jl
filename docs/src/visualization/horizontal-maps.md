# Horizontal Maps

Horizontal maps provide two complementary views of
the spatial distribution of sediment composition:

- A time slice displays sediment deposited during
  a selected output interval.
- A horizontal section samples the preserved
  stratigraphy at a specified elevation.

Both views support categorical colouring by dominant
facies and continuous colouring by the proportion of
a selected facies.

Cells containing no sediment are left transparent.

## Examples

The standard ALCAP simulation illustrates the difference
between a time slice and a horizontal section through
the preserved carbonate platform.

The horizontal section at -50 m reveals the lateral
distribution of carbonate factories at a common elevation.
The time slice at approximately 0.5 Myr instead shows
sediment deposited during a selected output interval,
irrespective of its final stratigraphic position.

Both representations can be coloured by dominant factory
or by the proportion of a selected factory.

![Horizontal section — dominant factory](../fig/horizontal_map_cat.png)

![Horizontal section — factory proportion](../fig/horizontal_map_fraction.png)

![Time slice — dominant factory](../fig/time_map_cat.png)

![Time slice — factory proportion](../fig/time_map_fraction.png)

``` {.julia .task file=examples/visualization/horizontal_maps.jl}
#| creates:
#|   - docs/src/_fig/horizontal_map_cat.png
#|   - docs/src/_fig/horizontal_map_fraction.png
#|   - docs/src/_fig/time_map_cat.png
#|   - docs/src/_fig/time_map_fraction.png
#| requires: data/output/alcap-example.h5
#| collect: figures

module Script

using CairoMakie
using Unitful
using CarboKitten
using CarboKitten.Output.Abstract: load, load_volume
using CarboKitten.Output.Storage: time_axis
using CarboKitten.Visualization: facies_map

function main()
    load("data/output/alcap-example.h5") do bundle
        pack = load_volume(bundle, :topography)

        labels = ["Euphotic", "Oligophotic", "Aphotic"]

        time_index = argmin(
            abs.(time_axis(pack) .- 0.5u"Myr"))

        # Horizontal section: dominant factory
        fig = facies_map(pack;
            elevation=-50.0u"m",
            color_by=:facies,
            labels=labels)

        save("docs/src/_fig/horizontal_map_cat.png", fig)

        # Horizontal section: factory proportion
        fig = facies_map(pack;
            elevation=-50.0u"m",
            color_by=:facies_fraction,
            facies=2,
            colormap=:viridis)

        save("docs/src/_fig/horizontal_map_fraction.png", fig)

        # Time slice: dominant factory
        fig = facies_map(pack;
            time_index=time_index,
            color_by=:facies,
            labels=labels)

        save("docs/src/_fig/time_map_cat.png", fig)

        # Time slice: factory proportion
        fig = facies_map(pack;
            time_index=time_index,
            color_by=:facies_fraction,
            facies=2,
            colormap=:viridis)

        save("docs/src/_fig/time_map_fraction.png", fig)
    end
end

end

Script.main()
```

Horizontal sections and time slices provide complementary
information for geological interpretation. The former
preserve the spatial relationships within the final
stratigraphic architecture, while the latter illustrate
the distribution of deposition at a selected model time.

The proportion maps also reveal compositional variations
that may not be visible when displaying only the
dominant factory.

## Implementation

The visualization uses the existing Data API to
retrieve sediment composition and spatial coordinates.
Horizontal sections are extracted using
`horizontal_section`, while time slices are obtained
directly from `deposition`.

``` {.julia file=ext/HorizontalMaps.jl}
module HorizontalMaps

import CarboKitten.Visualization: facies_map, facies_map!,
    _facies_fraction

using CarboKitten.Utility: in_units_of

using CarboKitten.Output.Abstract:
    AbstractBundle, load, load_volume

using CarboKitten.Output.Storage:
    Header, DataVolume, Pack, PackVolume,
    deposition, horizontal_section,
    x_axis, y_axis, time_axis, n_facies

using CarboKitten.Output.MemoryWriter: MemoryOutput

using Makie
using Unitful

function facies_map!(ax::Axis, p::PackVolume;
                     elevation=nothing,
                     time_index::Union{Nothing,Integer}=nothing,
                     color_by::Symbol=:facies,
                     facies::Union{Nothing,Integer}=nothing,
                     colormap=nothing)

    if (elevation === nothing) == (time_index === nothing)
        throw(ArgumentError(
            "Specify exactly one of elevation or time_index."))
    end

    section = if elevation !== nothing
        horizontal_section(p, elevation)
    else
        selectdim(deposition(p), 4, time_index)
    end

    n_f = n_facies(p)

    if color_by === :facies
        color_function = col ->
            iszero(sum(col)) ? NaN : Float64(argmax(col))

        if colormap === nothing && n_f > length(Makie.wong_colors())
            throw(ArgumentError(
                "Specify a custom colormap for $(n_f) facies."))
        end

        cmap = colormap === nothing ?
            cgrad(Makie.wong_colors()[1:n_f],
                  n_f, categorical=true) :
            cgrad(colormap, n_f, categorical=true)

        colorrange = (0.5, n_f + 0.5)

    elseif color_by === :facies_fraction
        facies === nothing && throw(ArgumentError(
            "Specify facies when color_by=:facies_fraction."))

        1 <= facies <= n_f || throw(ArgumentError(
            "Facies index must be between 1 and $(n_f)."))

        color_function = col -> _facies_fraction(col, facies)

        cmap = colormap === nothing ? :viridis : colormap
        colorrange = (0.0, 1.0)

    else
        throw(ArgumentError(
            "color_by must be :facies or :facies_fraction."))
    end

    values = color_function.(
        eachslice(section, dims=(2, 3)))

    x = x_axis(p) |> in_units_of(u"km")
    y = y_axis(p) |> in_units_of(u"km")

    ax.xlabel = "x [km]"
    ax.ylabel = "y [km]"
    ax.aspect = DataAspect()

    ax.title = elevation !== nothing ?
        "Horizontal section at $(uconvert(u"m", elevation))" :
        "Deposition at $(time_axis(p)[time_index])"

    return heatmap!(ax, x, y, values;
        colormap=cmap,
        colorrange=colorrange,
        nan_color=:transparent,
        interpolate=false)
end

facies_map!(ax::Axis, header::Header,
            data::DataVolume; kwargs...) =
    facies_map!(ax, Pack(header, data); kwargs...)

function facies_map(p::PackVolume;
                    size::Tuple{Int,Int}=(1000, 600),
                    color_by::Symbol=:facies,
                    facies::Union{Nothing,Integer}=nothing,
                    labels=nothing,
                    kwargs...)

    fig = Figure(size=size)
    ax = Axis(fig[1, 1])

    plt = facies_map!(ax, p;
        color_by=color_by,
        facies=facies,
        kwargs...)

    if color_by === :facies
        n_f = n_facies(p)

        names = labels === nothing ?
            ["Facies $(i)" for i in 1:n_f] : labels

        length(names) == n_f || throw(ArgumentError(
            "Provide one label for each facies."))

        Colorbar(fig[1, 2], plt;
            ticks=(collect(1:n_f), names),
            label="Dominant facies")

    elseif color_by === :facies_fraction
        Colorbar(fig[1, 2], plt;
            label="Proportion of facies $(facies)")
    end

    return fig
end

facies_map(header::Header, data::DataVolume; kwargs...) =
    facies_map(Pack(header, data); kwargs...)

facies_map(bundle::AbstractBundle,
           group::Union{Symbol,AbstractString}; kwargs...) =
    facies_map(load_volume(bundle, Symbol(group)); kwargs...)

function facies_map(filename::AbstractString,
                    group::Union{Symbol,AbstractString};
                    kwargs...)
    load(filename) do bundle
        facies_map(bundle, group; kwargs...)
    end
end

facies_map(output::MemoryOutput,
           group::Union{Symbol,AbstractString}; kwargs...) =
    facies_map(load(output), group; kwargs...)

end # module
```