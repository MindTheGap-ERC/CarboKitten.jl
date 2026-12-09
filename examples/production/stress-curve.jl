# ~/~ begin <<docs/src/production/modifiers.md#examples/production/stress-curve.jl>>[init]

module ProductionStressCurve

using CarboKitten
using CarboKitten.Production: BenthicProduction, ProductionBoost, production_profile
using CairoMakie
using CarboKitten: Box
using Unitful: ustrip

const TAG = "production-stress"

# ~/~ begin <<docs/src/production/modifiers.md#production-stress-facies>>[init]
const STAGES = [0.3u"Myr", 0.5u"Myr", 0.7u"Myr"]

base_production = BenthicProduction(
    maximum_growth_rate = 500.0u"m/Myr",
    extinction_coefficient = 0.8u"m^-1",
    saturation_intensity = 60.0u"W/m^2"
)

modified_production = base_production *
    ProductionBoost(0.25, (0.3u"Myr", 0.5u"Myr")) *
    ProductionBoost(0.65, (0.5002u"Myr", 0.7u"Myr"))

euphotic_facies = ALCAP.Facies(
    viability_range = (4, 10),
    activation_range = (6, 10),
    production = modified_production,
    transport_coefficient = 50.0u"m/yr",
    name = "euphotic"
)
# ~/~ end
# ~/~ begin <<docs/src/production/modifiers.md#production-stress-input>>[init]
const INPUT = ALCAP.Input(
    tag = TAG,
    box = Box{Coast}(grid_size=(100, 50), phys_scale=150.0u"m"),
    time = TimeProperties(
        Δt = 0.0002u"Myr",
        steps = 5000),
    output = Dict(
        :topography => OutputSpec(slice=(:, :), write_interval=10),
        :profile => OutputSpec(slice=(:, 25), write_interval=1)),
    ca_interval = 1,
    initial_topography = (x, y) -> -x / 300.0,
    sea_level = t -> 4.0u"m" * sin(2π * t / 0.2u"Myr"),
    subsidence_rate = 50.0u"m/Myr",
    disintegration_rate = 50.0u"m/Myr",
    lithification_time = 100.0u"yr",
    insolation = 400.0u"W/m^2",
    sediment_buffer_size = 50,
    depositional_resolution = 0.5u"m",
    facies = [euphotic_facies, ALCAP.Example.FACIES[2:3]...])
# ~/~ end

function main()
    f = production_profile(INPUT, modified_production)
    fig = Figure(size=(1000, 500))

    water_depth = (0.0:0.1:30.0)u"m"
    ax1 = Axis(fig[1, 1], yreversed=true, ylabel="water depth [m]",
               xlabel="production [m/Myr]", title="production by stage")
    for (label, t, style) in [("normal (0–0.3 Myr)", 0.1u"Myr", :solid),
                              ("stress (0.3–0.5 Myr)", 0.4u"Myr", :dot),
                              ("recovery (0.5–0.7 Myr)", 0.6u"Myr", :dash)]
        p = [f(t, w) for w in water_depth]
        lines!(ax1, p |> in_units_of(u"m/Myr"), water_depth |> in_units_of(u"m"),
               label=label, color=:black, linestyle=style, linewidth=2)
    end
    axislegend(ax1, position=:rb)

    times = (0.0:0.0002:1.0)u"Myr"
    ax2 = Axis(fig[1, 2], xlabel="time [Myr]", ylabel="production [m/Myr]",
               title="production through time")
    for (w, c) in [(2.0u"m", :black), (5.0u"m", :gray40), (10.0u"m", :gray70)]
        p = [f(t, w) for t in times]
        lines!(ax2, times |> in_units_of(u"Myr"), p |> in_units_of(u"m/Myr"),
               label="$(ustrip(u"m", w)) m", color=c, linewidth=2)
    end
    vlines!(ax2, STAGES |> in_units_of(u"Myr"), color=:gray, linestyle=:dot)
    axislegend(ax2, "water depth", position=:rc)

    save("docs/src/_fig/production-stress-curve.png", fig)
end

end

ProductionStressCurve.main()
# ~/~ end
