# ~/~ begin <<docs/src/cases/classification.md#examples/model/alcap/classify.jl>>[init]

module ClassifyScript

using GLMakie
using Unitful
using CarboKitten
using CarboKitten.Visualization: fence_diagram!
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux
using CarboKitten.FaciesClassification: FaciesRule, reclassify_data

const INPUT_FILE = "data/output/alcap-example.h5"
const FIG_PATH = "docs/src/_fig"

# ~/~ begin <<docs/src/cases/classification.md#classification-wave-field>>[init]
const WAVE_FIELD = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
])
# ~/~ end
# ~/~ begin <<docs/src/cases/classification.md#classification-wave-field>>[1]
const E_HIGH = energy_flux(WAVE_FIELD, 10.0u"m")
const E_MID  = energy_flux(WAVE_FIELD, 25.0u"m")
# ~/~ end
# ~/~ begin <<docs/src/cases/classification.md#classification-rules>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/cases/classification.md#classification-plot>>[init]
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
# ~/~ end

function main()
    # ~/~ begin <<docs/src/cases/classification.md#classification-classify>>[init]
    vol = load_volume(INPUT_FILE, :topography)
    classified = reclassify_data(vol, RULES; wave_field=WAVE_FIELD)
    # ~/~ end

    mkpath(FIG_PATH)
    save(joinpath(FIG_PATH, "alcap-example_wave_energy.png"), wave_energy_figure())
    save(joinpath(FIG_PATH, "alcap-example_fence_production.png"),
         fence_figure(vol, "Production facies", PRODUCTION_LABELS))
    save(joinpath(FIG_PATH, "alcap-example_fence_classified.png"),
         fence_figure(classified, "Classified facies", RULE_LABELS))
end

end  # module ClassifyScript

ClassifyScript.main()
# ~/~ end
