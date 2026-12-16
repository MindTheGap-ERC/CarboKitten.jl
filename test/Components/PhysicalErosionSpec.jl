# ~/~ begin <<docs/src/denudation/physical_erosion.md#test/Components/PhysicalErosionSpec.jl>>[init]
module PhysicalErosionSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type, Amount
using CarboKitten.Components.SedimentBuffer: pop_sediment
using CarboKitten.Components: PhysicalErosion
using CarboKitten.Components.PhysicalErosion: redistribution_kernel, mass_erosion, total_mass_redistribution
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: denudation, redistribution


@testset "Components/PhysicalErosion" begin

    INPUT = record_type(:Input, ALCAP, PhysicalErosion)
    FACIES = record_type(:Facies, ALCAP, PhysicalErosion)

    test_facies = [
        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr",),

        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr",),

        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr")
    ]

    phys_test_input(sea_level) = 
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
                    insolation=400.0u"W/m^2")



    @testset "physicalErosion" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                    0.872733  0.208779  0.882917  0.550494   0.674066;
                    0.57987   0.619433  0.769506  0.593786   0.856186;
                    0.407728  0.469545  0.896348  0.473817   0.797112;
                    0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        water_depth_flat = -0.5 .* ones(5,5) .* u"m"

        INP_Slope = phys_test_input(water_depth)
        INP_flat = phys_test_input(water_depth_flat)

        STATE_slope = ALCAP.initial_state(INP_Slope)
        denudation_mass_slope = denudation(INP_Slope)(STATE_slope, water_depth)

        STATE_flat = ALCAP.initial_state(INP_flat)
        denudation_mass_flat = denudation(INP_flat)(STATE_flat, water_depth_flat)

        @test sum(denudation_mass_slope) > sum(denudation_mass_flat)
        @test sum(denudation_mass_flat) ≈ 0.0u"m"

        # redistribution
        denuded_sediment = Array{Amount, 3}(undef, 3, INP_Slope.box.grid_size...)
        denudation_mass_slope = denudation_mass_slope |>
                x -> min.(x, STATE_slope.sediment_thickness)

        pop_sediment(INP_Slope)(STATE_slope, denudation_mass_slope, denuded_sediment)
        redistribution_mass = redistribution(INP_Slope)(STATE_slope, water_depth, denuded_sediment)
        @test sum(denuded_sediment) ≈ sum(redistribution_mass)

    end

    @testset "step!_physical_erosion" begin

        input = phys_test_input(t -> -100.0u"m")

        state = ALCAP.initial_state(input)

        for j in axes(state.bathymetry, 2)
            state.bathymetry[:, j] .-= (j - 1) * 2.0u"m" + 0.1u"m" * randn()
        end
        initial_sediment = sum(state.sediment_thickness)
        initial_bedrock = state.bathymetry .- state.sediment_thickness

        test_frame = ALCAP.step!(input)(state)
        eroded = sum(test_frame.disintegration)

        @test eroded > 0.0u"m"
        @test sum(state.sediment_thickness) ≈ initial_sediment
        @test state.bathymetry .- state.sediment_thickness ≈ initial_bedrock

        # the mass should be conserved here
        @test sum(test_frame.deposition) ≈ eroded
    end

    @testset "redistribution kernel" begin
        WD = [ 0.0663001  0.115606  0.646196
               0.601523   0.130196  0.390821
               0.864734   0.902935  0.670354] .* u"m"

        WD_zeros = zeros(3,3) .* u"m"

        Redis_kernel_result = redistribution_kernel(WD, 1.0u"m")
        Redis_kernel_result_zeros = redistribution_kernel(WD_zeros, 1.0u"m")

        # test the normalization of the redist. kernel
        @test sum(Redis_kernel_result) == 1.0
        # test all zero waterdepth
        @test all(Redis_kernel_result_zeros .== zeros(3,3))

        BOX = Box{Periodic{2}}(grid_size=(3, 3), phys_scale=1.0u"km")
        DENU_MASS = 2*ones(4,4)

        # the mass redistributed around the cell should be the same as the mass loss in the cell
        @test mass_erosion(BOX, DENU_MASS, WD, CartesianIndex(2,2)) |> sum ≈ DENU_MASS[2,2]
    end

end
end

# ~/~ end
