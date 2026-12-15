# ~/~ begin <<docs/src/denudation/empirical.md#test/Components/EmpiricalDenudationSpec.jl>>[init]
module EmpiricalDenudationSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: EmpiricalDenudation
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: slope_function, denudation, redistribution


@testset "Components/EmpiricalDendudation" begin 
    INPUT = record_type(:Input, ALCAP, EmpiricalDenudation)
    FACIES = record_type(:Facies, ALCAP, EmpiricalDenudation)

    test_facies = [
            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"
            )
        ]

    emp_test_input(sea_level; precip = 1.0u"m/yr") = 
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
                        precip=precip)

    @testset "EmpiricalDissolution" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        HIGH_precip = emp_test_input(water_depth)
        LOW_precip = emp_test_input(water_depth, precip=0.8u"m/yr")

        STATE_HP = ALCAP.initial_state(HIGH_precip)
        denudation_mass_HP = denudation(HIGH_precip)(STATE_HP, water_depth)

        STATE_LP = ALCAP.initial_state(LOW_precip)
        denudation_mass_LP = denudation(LOW_precip)(STATE_LP, water_depth)

        @test sum(denudation_mass_LP) < sum(denudation_mass_HP)

    end
end

end

# ~/~ end
