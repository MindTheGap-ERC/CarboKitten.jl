# ~/~ begin <<docs/src/denudation/denudation.md#test/Components/NoDenudationSpec.jl>>[init]
module NoDenudationSpec
using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common
using CarboKitten.Components.Denudation: denudation
using CarboKitten.Production: NoProduction

@testset "Components/NoDendudation" begin 

    test_facies = [
            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m"),

            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"),

            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"
            )
        ]

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"


        test_input = ALCAP.Input(
                        tag="den_test",
                        box=Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km"),
                        time=TimeProperties(
                            Δt = 200.0u"yr",
                            steps = 10),
                        output=Dict(:profile => OutputSpec(slice=(:, 2), write_interval=1)),
                        ca_interval=1,
                        initial_topography=(x,y) -> -15.0u"m",
                        sea_level=water_depth, 
                        subsidence_rate=0.0u"m/Myr",
                        facies=test_facies,
                        insolation=400.0u"W/m^2")




        STATE = ALCAP.initial_state(test_input)
        @test isnothing(denudation(test_input)(STATE, water_depth))

end

end
# ~/~ end
