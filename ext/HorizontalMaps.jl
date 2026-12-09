# ~/~ begin <<docs/src/visualization/horizontal-maps.md#ext/HorizontalMaps.jl>>[init]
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
# ~/~ end
