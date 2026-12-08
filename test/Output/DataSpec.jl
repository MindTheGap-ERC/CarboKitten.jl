# ~/~ begin <<docs/src/output/memory-writer.md#test/Output/DataSpec.jl>>[init]
module OutputDataSpec
using CarboKitten
using CarboKitten.Output.Abstract: frame_writer, add_data_set, Frame
using CarboKitten.Output.MemoryWriter: MemoryOutput
using CarboKitten.Output.Storage: horizontal_section
using CarboKitten.Output.Abstract: load, load_volume,
    write_deposition, write_disintegration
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
        :wi1 => OutputSpec(slice=(:,:), write_interval=1),
        :wi2 => OutputSpec(slice=(:,:), write_interval=2),
        :wi3 => OutputSpec(slice=(:,:), write_interval=3),
        :wi4 => OutputSpec(slice=(:,:), write_interval=4)),
    ca_interval=1,
    initial_topography=(x, y) -> -0.0u"m",
    sea_level = t -> 0.0u"m",
    subsidence_rate=0.0u"m/Myr",
    disintegration_rate=0.0u"m/Myr",
    insolation=0.0u"W/m^2",
    sediment_buffer_size=0,
    depositional_resolution=0.0u"m",
    facies=DummyFacies)

@testset "OutputData" begin

    out = MemoryOutput(input)
    write_frame = frame_writer(input, out)

    for (k, v) in input.output
        add_data_set(out, k, v)
    end

    # create a frame of ones to be the deposition etc. each time step
    dummy_data = ones(Float64, 1, 5, 1) * u"m"
    inc = Frame(
        production = dummy_data,
        deposition = dummy_data,
        disintegration = dummy_data
    )

    write_frame(1, ALCAP.initial_frame(input))
    for t = 1:input.time.steps
        write_frame(t+1, inc)
    end

    @testset "size of output array" begin
        @test size(out.data_volumes[:wi1].deposition)[4] == 10 + 1
        @test size(out.data_volumes[:wi2].deposition)[4] == 5 + 1
        @test size(out.data_volumes[:wi3].deposition)[4] == 3 + 1
        @test size(out.data_volumes[:wi4].deposition)[4] == 2 + 1
    end

    @testset "frame written only every write_interval" begin
        @test all(out.data_volumes[:wi1].deposition[1,:,:,2:end] .≈ out.data_volumes[:wi1].write_interval*1.0u"m")
        @test all(out.data_volumes[:wi2].deposition[1,:,:,2:end] .≈ out.data_volumes[:wi2].write_interval*1.0u"m")
        @test all(out.data_volumes[:wi3].deposition[1,:,:,2:end] .≈ out.data_volumes[:wi3].write_interval*1.0u"m")
        @test all(out.data_volumes[:wi4].deposition[1,:,:,2:end] .≈ out.data_volumes[:wi4].write_interval*1.0u"m")
    end

    @testset "initial sediment frame is left empty when undefined" begin
        @test all(out.data_volumes[:wi1].deposition[1,:,:,1] .≈ 0.0u"m")
        @test all(out.data_volumes[:wi2].deposition[1,:,:,1] .≈ 0.0u"m")
        @test all(out.data_volumes[:wi3].deposition[1,:,:,1] .≈ 0.0u"m")
        @test all(out.data_volumes[:wi4].deposition[1,:,:,1] .≈ 0.0u"m")
    end

    @testset "initial sediment frame is present when defined" begin
        @test all(out.data_volumes[:wi1].deposition[2,:,:,1] .≈ 3.0u"m")
        @test all(out.data_volumes[:wi2].deposition[2,:,:,1] .≈ 3.0u"m")
        @test all(out.data_volumes[:wi3].deposition[2,:,:,1] .≈ 3.0u"m")
        @test all(out.data_volumes[:wi4].deposition[2,:,:,1] .≈ 3.0u"m")
    end

end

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
