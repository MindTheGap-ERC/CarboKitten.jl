# Post-processing

The functions on this page derive new quantities from model output through the [Data API](abstract.md), working on a `Pack` of header and data. They are all part of the `CarboKitten.Output.Storage` module (see [Data Implementation](data.md)).

## Stratigraphic column

The deposition and disintegration recorded in the output do not directly tell what sediment is preserved: material that was deposited may later be eroded. The stratigraphic column subtracts disintegration from deposition and then removes eroded sediment from the record, using the [Stratigraphic Column](../algorithms/stratigraphic_column.md) algorithm. The result has the same shape as the deposition data, `(facies, spatial..., time)`, and is cached in the `Data` object, since most other post-processing functions depend on it.

``` {.julia #post-processing}
"""
    stratigraphic_column(data)

Given a data set, compute the stratigraphic column. Result is memoised in
`data.stratigraphic_column` so repeated calls are free.
"""
function stratigraphic_column(data::Data{F, D}) where {F, D}
    if data.stratigraphic_column[] === nothing
        net_deposition = data.deposition .- data.disintegration
        for c in eachslice(net_deposition, dims=(1:D...,))
            stratigraphic_column!(c)
        end
        data.stratigraphic_column[] = net_deposition
    end
    return data.stratigraphic_column[]
end

stratigraphic_column(p::Pack{F, D}) where {F, D} = stratigraphic_column(p.data)
```

## Water depth

The water depth is the difference between sea level and the bathymetry at each location and output time. Where the sediment surface lies above sea level the water depth is negative, which indicates subaerial exposure.

``` {.julia #post-processing}
"""
    water_depth(pack)
    water_depth(header, data)

Compute the water depth function for the given data set.
"""
function water_depth(p::Pack{F, D}) where {F, D}
    sl = reshape(sea_level(p), (repeated(1, D-1)..., :))
    return sl .- bathymetry(p)
end

water_depth(header::Header, data::Data) = water_depth(Pack(header, data))
```

## Sediment thickness

The sediment thickness is the cumulative net deposition (deposition minus disintegration), summed over facies, at each moment in the run. This is the thickness as it was at each moment; unlike the stratigraphic column, it does not tell how much of that sediment survives to the end of the run.

``` {.julia #post-processing}
"""
    sediment_thickness(data)

Compute the sediment thickness at each moment in the run by taking the cumulative
sum of the net deposition (deposition - disintegration) at each moment.
"""
function sediment_thickness(data::Data{F, D}) where {F, D}
    net_deposition = dropdims(sum(data.deposition .- data.disintegration, dims=1), dims=1)
    for c in eachslice(net_deposition, dims=(1:D-1...,))
        for i in 2:length(c)
            c[i] += c[i-1]
        end
    end
    return net_deposition
end

sediment_thickness(p::Pack{F, D}) where {F, D} = sediment_thickness(p.data)
```

## Surface heights

The surface heights give the elevation of the sediment surface at each location and output time, relative to the reference frame at the end of the run. Starting from the bedrock (initial topography corrected for total subsidence), we add the cumulative preserved sediment from the stratigraphic column. The surface heights are what you need to draw time lines in a profile plot.

``` {.julia #post-processing}
"""
    surface_heights(pack)
    surface_heights(header, data)

Compute the sediment surface height at every `(spatial..., time)` cell,
accounting for subsidence and net deposition. Returns an array of shape
`(spatial..., n_t+1)` where the first time entry is the initial topography
minus total subsidence and subsequent entries accumulate the preserved
sediment column.

Works with `DataColumn`, `DataSlice`, and `DataVolume`.
"""
function surface_heights(p::Pack{F, D}) where {F, D}
    sc = stratigraphic_column(p)
    # Sum over the facies dimension (dim 1), yielding (spatial..., n_t)
    sc_sum = dropdims(sum(sc, dims=1), dims=1)
    # Cumulative sediment accumulation along the time axis (last dim)
    accumulated = cumsum(sc_sum, dims=ndims(sc_sum))
    n_t = size(sc_sum, ndims(sc_sum))
    h0 = bedrock(p)
    # Build result array: shape (spatial..., n_t+1)
    sz = (size(sc_sum)[1:end-1]..., n_t + 1)
    h = Array{eltype(h0)}(undef, sz...)
    selectdim(h, ndims(h), 1) .= h0
    selectdim(h, ndims(h), 2:n_t+1) .= h0 .+ accumulated
    return h
end

surface_heights(header::Header, data::Data) = surface_heights(Pack(header, data))
```

## Horizontal sections

A horizontal section samples the preserved stratigraphy at a specified elevation. Unlike a time slice, it may intersect deposits of different ages across the model domain.

The extraction uses `stratigraphic_column` and `surface_heights`, accounting for erosion and subsidence through the existing Data API. The resulting array has dimensions `(facies, x, y)`.

Layer intervals include their lower boundary and exclude their upper boundary. Cells outside the preserved sedimentary succession contain zero sediment.

``` {.julia #post-processing}
"""
    horizontal_section(pack::PackVolume, elevation)
    horizontal_section(header, data, elevation)

Extract sediment composition at a specified elevation
from the preserved stratigraphy.
"""
function horizontal_section(p::PackVolume, elevation)
    sc = stratigraphic_column(p)
    h = surface_heights(p)
    z = uconvert(u"m", elevation)

    section = zeros(eltype(sc), size(sc, 1),
                    size(sc, 2), size(sc, 3))

    for j in axes(section, 3), i in axes(section, 2)
        k = searchsortedlast(view(h, i, j, :), z)

        if 1 <= k <= size(sc, 4)
            @views section[:, i, j] .= sc[:, i, j, k]
        end
    end

    return section
end

horizontal_section(header::Header, data::DataVolume, elevation) =
    horizontal_section(Pack(header, data), elevation)
```

### Tests

The tests construct a small output in memory, with two facies on a $5 \times 1$ grid, and check the section at several elevations. The setup includes a hiatus, partial erosion of one column and variable initial topography.

``` {.julia file=test/Output/PostProcessingSpec.jl}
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
```
