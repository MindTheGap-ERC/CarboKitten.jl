# ~/~ begin <<docs/src/denudation/denudation.md#examples/model/denudation_coupled/dissolution_run.jl>>[init]

module Script

using Unitful
using CarboKitten

using CarboKitten.Components: ChemicalDissolution
using CarboKitten.Production

# ~/~ begin <<docs/src/denudation/denudation.md#chem-diss-example>>[init]
using CarboKitten.Components.Common: record_type

const INPUT = record_type(:Input, ALCAP, ChemicalDissolution)
const FACIES = record_type(:Facies, ALCAP, ChemicalDissolution)
# ~/~ end

# ~/~ begin <<docs/src/denudation/denudation.md#chem-diss-facies>>[init]
const example_facies = [
    FACIES(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        ),
    FACIES(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        ),
    FACIES(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        )
]
# ~/~ end

# ~/~ begin <<docs/src/denudation/denudation.md#chem-diss-input>>[init]
const PATH = "data/output"
const TAG = "chemical_dissolution"

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

const example_input = INPUT(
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
        facies=example_facies,
        temp=293.0u"K",
        precip=1.0u"m/yr",
        pco2=10^(-2.5) * u"atm",
        reactionrate=2e-3u"m/yr"
    )
# ~/~ end

function main()
    run_model(Model{ALCAP}, example_input, "$(PATH)/$(TAG).h5")
end
end

Script.main()
# ~/~ end
