# ~/~ begin <<docs/src/denudation/empirical.md#examples/model/denudation_coupled/empirical_run.jl>>[init]

module Script


using Unitful
using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: EmpiricalDenudation
using CarboKitten.Production

using CarboKitten: Box, TimeProperties, OutputSpec, run_model, Model

# ~/~ begin <<docs/src/denudation/empirical.md#empirical-example>>[init]
const EMP_INPUT = record_type(:Input, ALCAP, EmpiricalDenudation)
const EMP_Facies = record_type(:Facies, ALCAP, EmpiricalDenudation)
# ~/~ end

const FACIES = [
    EMP_Facies(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr"
        ),
    EMP_Facies(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr"
        ),
    EMP_Facies(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr"
        )
]

const PATH = "data/output"
const TAG = "empirical_denudation"

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

const INPUT = EMP_INPUT(
        tag=TAG,
        box=Box{Coast}(grid_size=(100, 50), phys_scale=150.0u"m"),
        time=TimeProperties(
            Δt=0.0002u"Myr",
            steps=5000),
        output=Dict(
            :topography => OutputSpec(slice=(:,:), write_interval=10),
            :profile => OutputSpec(slice=(:, 25), write_interval=1)),
        ca_interval=1,
        initial_topography=(x, y) -> -x / 300.0,
        sea_level=t -> AMPLITUDE * sin(2π * t / PERIOD),
        subsidence_rate=20.0u"m/Myr",
        disintegration_rate=500.0u"m/Myr",
        insolation=400.0u"W/m^2",
        sediment_buffer_size=50,
        depositional_resolution=0.5u"m",
        lithification_time=100.0u"yr",
        facies=FACIES,
        precip=1.0u"m/yr"
    )

function main()
    run_model(Model{ALCAP}, INPUT, "$(PATH)/$(TAG).h5")
end
end

Script.main()

# ~/~ end
