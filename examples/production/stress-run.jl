# ~/~ begin <<docs/src/production/modifiers.md#examples/production/stress-run.jl>>[init]

module ProductionStressRun

using CarboKitten
using CarboKitten.Production: BenthicProduction, ProductionBoost

const PATH = "data/output"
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
    mkpath(PATH)
    run_model(Model{ALCAP}, INPUT, joinpath(PATH, "$(TAG).h5"))
end

end

ProductionStressRun.main()
# ~/~ end
