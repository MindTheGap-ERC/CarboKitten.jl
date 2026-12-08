# ~/~ begin <<docs/src/visualization/horizontal-maps.md#examples/visualization/horizontal_maps.jl>>[init]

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
# ~/~ end
