# Classifying depositional facies

CarboKitten tracks sediment by **production facies**: the carbonate factory that produced it. In the [ALCAP example](../models/alcap.md) these are the euphotic, oligophotic and aphotic factories. Field geologists, on the other hand, describe rocks in terms of **depositional facies** like grainstone, packstone, wackestone and mudstone, which reflect both the sediment composition and the energy of the environment in which it was deposited.

In this example we use the [Facies Classification](../facies-classification.md) module to translate the output of the ALCAP example into depositional facies. The classification is done entirely in post-processing: we read the output of a finished run, and assign each deposited block to a depositional facies, based on

- the fraction of each production facies in the block,
- the water depth at the time of deposition,
- the wave energy flux at that depth, computed from an Airy wave field (see [Wave fields](../wavefield.md)).

![Fence diagram — production facies](../fig/alcap-example_fence_production.png)

![Fence diagram — classified facies](../fig/alcap-example_fence_classified.png)

## Prerequisites

This example reads `data/output/alcap-example.h5`, which is produced by running the ALCAP example (`examples/model/alcap/run.jl`).

## Wave field

We define a wave field with a single component: a swell of 1.5 m amplitude and an 8 s period. The classification uses this wave field to compute the energy flux at the water depth of each deposited block.

``` {.julia #classification-wave-field}
const WAVE_FIELD = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
])
```

The wave energy thresholds in the classification rules are expressed as the energy flux at a reference depth.

``` {.julia #classification-wave-field}
const E_HIGH = energy_flux(WAVE_FIELD, 10.0u"m")
const E_MID  = energy_flux(WAVE_FIELD, 25.0u"m")
```

![Wave energy flux as a function of depth](../fig/alcap-example_wave_energy.png)

Before choosing thresholds, it is worth looking at how the energy flux depends on depth. The energy flux $(1/8) \rho g H^2 c_g$ is the rate at which wave energy is transported towards the coast. Without dissipation it is conserved while waves shoal: the wave height grows as the group velocity decreases. As a result, the energy flux is nearly constant (around 20 kW/m for this wave field) from deep water to about 10 m depth, and only drops off steeply in the surf zone, where depth-limited breaking sets in. The maximum lies around 20 m, so in this case `E_MID` is in fact slightly larger than `E_HIGH`, and both wave energy rules below only fire in a narrow depth window, roughly 10 to 25 m.

!!! note "Choosing a proxy for wave energy"

    The energy flux is a measure of how much wave energy reaches the coast, not of how strongly the sea floor is agitated. The latter decreases with depth, as the orbital motion of the water decays. Keep this in mind when setting `wave_energy_range` thresholds: a threshold on energy flux does not separate shallow from deep water.

## Classification rules

Each `FaciesRule` constrains the production-facies fractions, the water depth and the wave energy flux. Rules are evaluated in order, and the first rule that matches determines the class. Blocks that match none of the rules end up in a fallback class, which we label "unclassified".

``` {.julia #classification-rules}
# Production facies: 1 = euphotic, 2 = oligophotic, 3 = aphotic
const RULES = [
    # Grainstone: shallow, wave-agitated, euphotic-dominated
    FaciesRule(
        name               = "grainstone",
        sediment_fractions = Dict(1 => (0.5, 1.0)),
        depth_range        = (0.0u"m",  20.0u"m"),
        wave_energy_range  = (E_HIGH, Inf*u"W/m")),

    # Packstone: moderate energy, euphotic/oligophotic mix
    FaciesRule(
        name               = "packstone",
        sediment_fractions = Dict(1 => (0.2, 0.8)),
        depth_range        = (0.0u"m",  40.0u"m"),
        wave_energy_range  = (E_MID, Inf*u"W/m")),

    # Wackestone: low energy, oligophotic-dominated
    FaciesRule(
        name               = "wackestone",
        sediment_fractions = Dict(2 => (0.3, 1.0)),
        depth_range        = (5.0u"m",  80.0u"m")),

    # Mudstone: deep, aphotic-dominated
    FaciesRule(
        name        = "mudstone",
        depth_range = (10.0u"m", Inf*u"m")),
    # Index 5 = fallback (unclassified)
]

const RULE_LABELS = [[r.name for r in RULES]; "unclassified"]
const PRODUCTION_LABELS = ["euphotic", "oligophotic", "aphotic"]
```

The classification itself is a single call. We read the `:topography` volume from the output file, and pass it to `reclassify_data` together with the rules and the wave field. The result is a `Pack` with the same layout as the input, only now with five (classified) facies instead of three (production) facies. This means we can plot it with the same visualization routines as regular model output.

``` {.julia #classification-classify}
vol = load_volume(INPUT_FILE, :topography)
classified = reclassify_data(vol, RULES; wave_field=WAVE_FIELD)
```

If you want to keep the classified output for later, use `save_classified(filename, classified)`. The resulting file can be read with `load_volume`.

## Results

We show both the production facies and the classified facies in a fence diagram, cutting the volume along three sections at fixed $x$ and three sections at fixed $y$.

``` {.julia #classification-plot}
const X_SLICES = [10, 30, 50]
const Y_SLICES = [2.0u"km", 4.0u"km", 6.0u"km"]

function fence_figure(pack, title, labels)
    fig = Figure(size=(1400, 800))
    ax  = Axis3(fig[1, 1])
    ax.azimuth   = -π/3
    ax.elevation =  π/8
    fence_diagram!(ax, pack;
        x_slices            = X_SLICES,
        y_slices            = Y_SLICES,
        show_unconformities = 10,
        show_coeval_lines   = true,
        show_sealevel       = true,
        color_by            = :facies)
    ax.title = title

    colors = Makie.wong_colors()[1:length(labels)]
    Legend(fig[1, 2], [PolyElement(color=c) for c in colors], labels, "Facies")
    return fig
end

function wave_energy_figure()
    depth = range(0.5, 100.0, length=400) .* u"m"
    flux = [energy_flux(WAVE_FIELD, d) for d in depth]

    active = depth[flux .>= E_HIGH]

    fig = Figure(size=(800, 400))
    ax = Axis(fig[1, 1]; xlabel="water depth [m]", ylabel="energy flux [kW/m]")
    vspan!(ax, first(active) |> in_units_of(u"m"), last(active) |> in_units_of(u"m");
           color=(:orange, 0.2), label="flux ≥ E_HIGH")
    lines!(ax, depth |> in_units_of(u"m"), flux |> in_units_of(u"kW/m");
           color=:black, label="energy flux")
    hlines!(ax, E_HIGH |> in_units_of(u"kW/m"); color=:red, linestyle=:dash, label="E_HIGH (10 m)")
    hlines!(ax, E_MID |> in_units_of(u"kW/m"); color=:blue, linestyle=:dot, label="E_MID (25 m)")
    axislegend(ax; position=:rb)
    return fig
end
```

In the production facies (top figure) the platform top consists of a mix of euphotic and oligophotic sediment, while the slope is dominated by aphotic sediment. In the classified diagram (bottom figure), the slope is classified as wackestone, grading into mudstone with depth. The platform top, however, is almost entirely unclassified. About a third of all sediment in this run is deposited in less than 5 m of water. That is too shallow for the wackestone and mudstone rules, and the wave energy flux there is below `E_HIGH` and `E_MID` (see above), so the grainstone and packstone rules do not match either. Grainstone and packstone together account for less than one percent of the sediment, in the narrow 10 to 25 m window where the energy flux exceeds the thresholds.

This shows that the rules, as given here, are a starting point rather than a calibrated classification. To get a meaningful result on the platform top, the thresholds need to be adapted to the wave field (or a different energy proxy should be used), and there should be a rule covering shallow water deposits.

## Script

``` {.julia .task file=examples/model/alcap/classify.jl}
#| requires:
#|      - data/output/alcap-example.h5
#|      - src/FaciesClassification.jl
#| creates:
#|      - docs/src/_fig/alcap-example_fence_production.png
#|      - docs/src/_fig/alcap-example_fence_classified.png
#|      - docs/src/_fig/alcap-example_wave_energy.png
#| collect: figures

module ClassifyScript

using GLMakie
using Unitful
using CarboKitten
using CarboKitten.Visualization: fence_diagram!
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux
using CarboKitten.FaciesClassification: FaciesRule, reclassify_data

const INPUT_FILE = "data/output/alcap-example.h5"
const FIG_PATH = "docs/src/_fig"

<<classification-wave-field>>
<<classification-rules>>
<<classification-plot>>

function main()
    <<classification-classify>>

    mkpath(FIG_PATH)
    save(joinpath(FIG_PATH, "alcap-example_wave_energy.png"), wave_energy_figure())
    save(joinpath(FIG_PATH, "alcap-example_fence_production.png"),
         fence_figure(vol, "Production facies", PRODUCTION_LABELS))
    save(joinpath(FIG_PATH, "alcap-example_fence_classified.png"),
         fence_figure(classified, "Classified facies", RULE_LABELS))
end

end  # module ClassifyScript

ClassifyScript.main()
```
