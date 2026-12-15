# ~/~ begin <<docs/src/denudation/chemical.md#test/Components/ChemicalDissolutionSpec.jl>>[init]
module ChemicalDissolutionSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: ChemicalDissolution
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: slope_function, denudation, redistribution


@testset "Components/ChemicalDissolution" begin 
    # select the ChemicalDissolution component
    INPUT = record_type(:Input, ALCAP, ChemicalDissolution)
    FACIES = record_type(:Facies, ALCAP, ChemicalDissolution)

    test_facies = [
            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"
            )
        ]

    diss_test_input(sea_level; temp = 293.0u"K", precip = 1.0u"m/yr",
                    pco2 = 10^(-1.5)*u"atm",reactionrate = 2e-3u"m/yr") = 
                    INPUT(
                        tag="den_test",
                        box=Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km"),
                        time=TimeProperties(
                            Δt = 200.0u"yr",
                            steps = 10),
                        output=Dict(:profile => OutputSpec(slice=(:, 2), write_interval=1)),
                        ca_interval=1,
                        initial_topography=(x,y) -> -15.0u"m",
                        sea_level=sea_level, 
                        subsidence_rate=0.0u"m/Myr",
                        facies=test_facies,
                        insolation=400.0u"W/m^2",
                        temp=temp,
                        precip=precip,
                        pco2=pco2,
                        reactionrate=reactionrate)

    @testset "Dissolution CO2" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        water_depth_flat = -0.5 .* ones(5,5) .* u"m"

        # create test inputs
        HIGH_CO2 = diss_test_input(water_depth)
        LOW_CO2 = diss_test_input(water_depth, pco2=10^(-2.5)*u"atm")

        STATE_HCO2 = ALCAP.initial_state(HIGH_CO2)
        denudation_mass_HCO2 = denudation(HIGH_CO2)(STATE_HCO2, water_depth)

        STATE_LCO2 = ALCAP.initial_state(LOW_CO2)
        denudation_mass_LCO2 = denudation(LOW_CO2)(STATE_LCO2, water_depth)

        @test sum(denudation_mass_HCO2) > sum(denudation_mass_LCO2)


    end
end

end
# ~/~ end
