module Script

using Unitful
using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: ChemicalDissolution
using CarboKitten.Production

using CarboKitten.Models: WithDenudation as WDn
using CarboKitten.Export: data_export, CSV, read_slice
using CarboKitten: Box, TimeProperties, OutputSpec, run_model, Model

include("denudation_param_config.jl")
using .DenudationParamConfig


const PATH = "data/output"
const TAG = "denudation"
const SURF = [10u"m^2/m^3", 10u"m^2/m^3", 10u"m^2/m^3"]
const DENS = [2730u"kg/m^3", 2730u"kg/m^3", 2730u"kg/m^3"]
const INF = [0.5, 0.5, 0.5]

const INPUT = record_type(:Input, WDn, ChemicalDissolution)
const CD_Facies = record_type(:Facies, WDn, ChemicalDissolution)

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

facies(reactive_surface,mass_density,infiltration_coefficient) = [
    CD_Facies(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr",
        reactive_surface=reactive_surface[1],
        mass_density=mass_density[1],
        infiltration_coefficient=infiltration_coefficient[1],
        ),
    CD_Facies(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr",
        reactive_surface=reactive_surface[2],
        mass_density=mass_density[2],
        infiltration_coefficient=infiltration_coefficient[2],
        ),
    CD_Facies(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr",
        reactive_surface=reactive_surface[3],
        mass_density=mass_density[3],
        infiltration_coefficient=infiltration_coefficient[3],
        )
]

function main()

    input = INPUT(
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
        facies=facies(SURF, DENS, INF),
        temp=293.0u"K",
        precip=1.0u"m/yr",
        pco2=10^(-2.5) * u"atm",
        reactionrate=2e-3u"m/yr"
    )


    run_model(Model{WDn}, input, "$(PATH)/$(TAG).h5")
    header, profile = read_slice("$(PATH)/$(TAG).h5", :profile)
    columns = [profile[i] for i in 10:20:70]
    data_export(
        CSV(:sediment_accumulation_curve => "$(PATH)/$(TAG)_sac.csv",
            :age_depth_model => "$(PATH)/$(TAG)_adm.csv",
            :stratigraphic_column => "$(PATH)/$(TAG)_sc.csv",
            :water_depth => "$(PATH)/$(TAG)_wd.csv",
            :metadata => "$(PATH)/$(TAG).toml"),
         header,
         columns)
end
end

Script.main()
