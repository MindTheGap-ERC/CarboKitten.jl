module withoutCADenudationSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Models: WithoutCADenudation as WDn
using CarboKitten.Components: EmpiricalDenudation

@testset "Models/withoutCADenudation" begin
    INPUT = record_type(:Input, WDn, EmpiricalDenudation)
    FACIES = record_type(:Facies, WDn, EmpiricalDenudation)

    facies = [
	    FACIES(
        production=BenthicProduction(
            maximum_growth_rate = 500u"m/Myr",
            extinction_coefficient = 0.8u"m^-1",
            saturation_intensity = 60u"W/m^2"),
        initial_sediment = 5.0u"m"
        ),
	    FACIES(
        production=BenthicProduction(
            maximum_growth_rate = 400u"m/Myr",
            extinction_coefficient = 0.1u"m^-1",
            saturation_intensity = 60u"W/m^2"),
        initial_sediment = 5.0u"m"
        ),
	    FACIES(
        production=BenthicProduction(
            maximum_growth_rate = 100u"m/Myr",
            extinction_coefficient = 0.005u"m^-1",
            saturation_intensity = 60u"W/m^2"),
        initial_sediment = 5.0u"m"
        )]

    Input = INPUT(
		tag = "withoutCADenudation_test",
		box = Box{Coast}(grid_size=(1, 1), phys_scale=150.0u"m"),
		time = TimeProperties(
			Δt = 200.0u"yr",
			steps = 10),
        output = Dict(
            :full => OutputSpec(write_interval = 1)),
		initial_topography = (x, y) -> 0.0u"m",
		insolation = 400.0u"W/m^2",
		facies = facies,
        precip = 800.0u"mm/yr")

    OUT = run_model(Model{WDn}, Input, MemoryOutput(Input))
    
    
    @test all(size(OUT.data_volumes[:full].bathymetry) .== (1,1,11))
end
end