# ~/~ begin <<docs/src/output/post-processing.md#test/Output/PostProcessingSpec.jl>>[init]
module PostProcessingSpec

using CarboKitten
using CarboKitten.Output.Abstract: add_data_set, load, load_volume,
    write_deposition, write_disintegration
using CarboKitten.Output.MemoryWriter: MemoryOutput
using CarboKitten.Output.Storage: horizontal_section
using Unitful
using Test

const DummyFacies = [
    ALCAP.Facies(),
    ALCAP.Facies(initial_sediment=3.0u"m")]

const input = ALCAP.Input(
    tag="test",
    box=Box{Periodic{2}}(grid_size=(5, 1), phys_scale=5.0u"m"),
    time=TimeProperties(
        Δt=0.0001u"Myr",
        steps=10),
    output=Dict(
        :wi1 => OutputSpec(slice=(:,:), write_interval=1)),
    ca_interval=1,
    initial_topography=(x, y) -> -0.0u"m",
    sea_level = t -> 0.0u"m",
    subsidence_rate=0.0u"m/Myr",
    disintegration_rate=0.0u"m/Myr",
    insolation=0.0u"W/m^2",
    sediment_buffer_size=0,
    depositional_resolution=0.0u"m",
    facies=DummyFacies)

@testset "Horizontal sections" begin
    out = MemoryOutput(input)
    add_data_set(out, :wi1, input.output[:wi1])

    # Variable initial topography
    out.header.initial_topography[5, 1] = -1.0u"m"

    # Initial deposits
    lower = reshape([
        2.0 0.0 2.0 0.0 0.0
        0.0 1.0 0.0 0.0 2.0
    ], 2, 5, 1) .* u"m"

    write_deposition(out, :wi1, 1, lower)

    # Later deposits, following a hiatus
    upper = reshape([
        1.0 2.0 0.0 0.0 0.0
        3.0 0.0 0.0 0.0 0.0
    ], 2, 5, 1) .* u"m"

    write_deposition(out, :wi1, 3, upper)

    # Partial erosion of the third column
    erosion = zeros(size(lower)) .* u"m"
    erosion[1, 3, 1] = 1.0u"m"

    write_disintegration(out, :wi1, 4, erosion)

    pack = load_volume(load(out), :wi1)

    @testset "Section dimensions" begin
        @test size(horizontal_section(pack, 0.5u"m")) ==
            (2, 5, 1)
    end

    @testset "Preserved sediment composition" begin
        section = horizontal_section(pack, 0.5u"m")

        expected = [
            2.0 0.0 1.0 0.0 0.0
            0.0 1.0 0.0 0.0 2.0
        ] .* u"m"

        @test section[:, :, 1] == expected
    end

    @testset "Layer boundaries and hiatuses" begin
        section = horizontal_section(pack, 2.0u"m")

        @test section[:, 1, 1] == [1.0, 3.0] .* u"m"
        @test section[:, 2, 1] == [2.0, 0.0] .* u"m"
    end

    @testset "Erosion and empty cells" begin
        section = horizontal_section(pack, 1.5u"m")

        @test all(iszero, section[:, 3, 1])
        @test all(iszero, section[:, 4, 1])
    end

    @testset "Variable initial topography" begin
        section = horizontal_section(pack, -0.5u"m")

        @test all(iszero, section[:, 1:4, :])
        @test section[:, 5, 1] == [0.0, 2.0] .* u"m"
    end

    @testset "Outside preserved stratigraphy" begin
        @test all(iszero, horizontal_section(pack, -2.0u"m"))
        @test all(iszero, horizontal_section(pack, 6.0u"m"))
    end

    @testset "Unit conversion and wrappers" begin
        @test horizontal_section(pack, 200.0u"cm") ==
            horizontal_section(pack, 2.0u"m")

        @test horizontal_section(
            pack.header, pack.data, 2.0u"m"
        ) == horizontal_section(pack, 2.0u"m")
    end
end

end
# ~/~ end
