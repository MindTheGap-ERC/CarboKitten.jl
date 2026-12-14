module Script


using Unitful
using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: PhysicalErosion
using CarboKitten.Production

using CarboKitten.Models: WithDenudation as WDn
using CarboKitten.Export: data_export, read_slice, CSV
using CarboKitten: Box, TimeProperties, OutputSpec, run_model, Model


const PE_INPUT = record_type(:Input, WDn, PhysicalErosion)
const PE_Facies = record_type(:Facies, WDn, PhysicalErosion)


facies(erodibility, infiltration_coefficient) = [
    PE_Facies(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr",
        infiltration_coefficient=infiltration_coefficient[1],
        erodibility=erodibility[1]
        ),
    PE_Facies(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr",
        infiltration_coefficient=infiltration_coefficient[2],
        erodibility=erodibility[2]
        ),
    PE_Facies(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr",
        infiltration_coefficient=infiltration_coefficient[3],
        erodibility=erodibility[3]
        )
]

function main()

    PATH = "data/output"
    TAG = "physical_erosion"

    PERIOD = 0.2u"Myr"
    AMPLITUDE = 20.0u"m"

    ERODIBILITY = [0.01u"m/yr", 0.01u"m/yr", 0.01u"m/yr"]
    INF = [0.5, 0.5, 0.5]

    INPUT = PE_INPUT(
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
        facies=facies(ERODIBILITY, INF)
    )


    run_model(Model{WDn}, INPUT, "$(PATH)/$(TAG).h5")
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
