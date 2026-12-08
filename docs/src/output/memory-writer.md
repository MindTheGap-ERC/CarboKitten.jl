# Output

There are two options for writing output: to HDF5 and memory. To write to an HDF5 file, you may run:

```julia
run_model(Model{M}, input, "my_hdf5_output.h5")
```

In cases where you don't want to write output immediately, you can output to memory:

```julia
result = run_model(Model{M}, input, new_output(MemoryOutput))
```

The `result` is of type `MemoryOutput` and contains a `header` field as well as
`data_volumes`, `data_slices` and `data_columns`, containing data sets for each
`OutputSpec` that you configured in `input.output`. Assuming the default, there will be
a `DataVolume` with name `:full`.

```julia
header, data = (result.header, result.data_volumes[:full])
```

Or, in case you write to HDF5:

```julia
header, data = read_volume("my_hdf5_output.h5", :full)
```

You can always subscript a `DataVolume` into `DataSlice` or `DataColumn`.

```julia
data[:, 25] isa DataSlice
data[40, 25] isa DataColumn
```

These can be used for subsequent visualization or CSV export.

## Full example

``` {.julia file=examples/autocycles.jl}
module AutoCycles

using CarboKitten
using CarboKitten.Models: WithoutCA as M
using CarboKitten.Visualization: profile_plot!

using Makie
using CarboKitten: Box

v_const(v_max) = _ -> (Vec2(v_max, 0.0u"m/yr"), Vec2(0.0u"1/yr", 0.0u"1/yr"))

function run()
    CarboKitten.init()

    facies = [
        M.Facies(
            production=BenthicProduction(
                maximum_growth_rate=100.0u"m/Myr",
                extinction_coefficient=0.8u"m^-1",
                saturation_intensity=60u"W/m^2"),
            transport_coefficient=100.0u"m/yr",
            wave_velocity=v_const(-5.0u"m/yr")),
        M.Facies(
            production=BenthicProduction(
                maximum_growth_rate=20.0u"m/Myr",
                extinction_coefficient=0.8u"m^-1",
                saturation_intensity=60u"W/m^2"),
            transport_coefficient=10.0u"m/yr",
            wave_velocity=v_const(0.0u"m/yr"))]


    input = M.Input(
        box=CarboKitten.Box{Coast}(grid_size=(500, 1), phys_scale=50.0u"m"),
        time=TimeProperties(
            Δt=20u"yr",
            steps=40000),

        output=Dict(
            :profile => OutputSpec(slice = (:, 1), write_interval = 40),
            :col1 => OutputSpec(slice = (100, 1)),
            :col2 => OutputSpec(slice = (200, 1)),
            :col3 => OutputSpec(slice = (300, 1)),
            :col4 => OutputSpec(slice = (400, 1))),

        initial_topography=(x, y) -> (15u"km" - x) / 300.0,
        sea_level=t -> 0.0u"m",

        subsidence_rate=50.0u"m/Myr",
        disintegration_rate=100.0u"m/Myr",
        lithification_time=50.0u"yr",

        insolation=400.0u"W/m^2",
        sediment_buffer_size=50,
        depositional_resolution=0.5u"m",
        facies=facies,

        transport_solver=Val{:forward_euler},
        intertidal_zone=0.0u"m")

    result = run_model(Model{M}, input, MemoryOutput(input))
end

function plot(result::MemoryOutput)
    header = result.header
    slice = result.data_slices[:profile]
    n_cols = length(result.data_columns)

	fig = Figure()
    ax1 = Axis(fig[1, 1:n_cols])

	x = header.axes.x
	t = header.axes.t

	plot = profile_plot!(ax1, header, slice; colorrange=(0.2, 1.0)) do x; x[1] / sum(x) end
    col_positions = [x[col.slice[1]] |> in_units_of(u"km") for col in values(result.data_columns)]
    vlines!(ax1, col_positions; color=:red)

    Colorbar(fig[1, n_cols+1], plot; label=L"f_1 / f_{\textrm{total}}")

    col_names = sort!(collect(keys(result.data_columns)))
    for (i, k) in enumerate(col_names)
        f1 = result.data_columns[k].deposition[1,:]
        f2 = result.data_columns[k].deposition[2,:]
        f_total = f1 .+ f2
        ax = Axis(fig[2, i], title=string(k) * " amount")
        lines!(ax, f1 |> in_units_of(u"m"), t |> in_units_of(u"Myr"); label="facies 1")
        lines!(ax, f2 |> in_units_of(u"m"), t |> in_units_of(u"Myr"); label="facies 2")
        lines!(ax, f_total |> in_units_of(u"m"), t |> in_units_of(u"Myr"); label="total", color=:black, linewidth=2)
        axislegend(ax)
    end

	fig
end

end
```

## Data Structures

## Memory Writer

Sometimes we don't want to write to HDF5, but just get a `DataVolume` directly.

``` {.julia file=src/Output/MemoryWriter.jl}
module MemoryWriter

using ..Abstract
using ..Storage

import ..Abstract:
    new_output, add_data_set, set_attribute, write_bathymetry,
    write_production, write_disintegration, write_deposition, write_active_layer,
    load, load_volume, load_slice, load_column, AbstractBundle, header
using ...Components.Common
using ...Components.WaterDepth: initial_topography, cumulative_subsidence
using ...CarboKitten: time_axis, box_axes, OutputSpec, AbstractOutput, AbstractInput, AbstractState

struct MemoryOutput <: AbstractOutput
    header::Header
    save_active_layer::Bool
    data_volumes::Dict{Symbol,DataVolume}
    data_slices::Dict{Symbol,DataSlice}
    data_columns::Dict{Symbol,DataColumn}
end

struct MemoryBundle <: AbstractBundle
    output::MemoryOutput
end

header(bundle::MemoryBundle) = bundle.output.header
Base.close(bundle::MemoryBundle) = nothing

load(m::MemoryOutput) = MemoryBundle(m)
load_volume(m::MemoryBundle, label::Symbol) = Pack(m.output.header, m.output.data_volumes[label])
load_slice(m::MemoryBundle, label::Symbol) = Pack(m.output.header, m.output.data_slices[label])
load_column(m::MemoryBundle, label::Symbol) = Pack(m.output.header, m.output.data_columns[label])

MemoryOutput(input::AbstractInput) = new_output(MemoryOutput, input)

function new_output(::Type{MemoryOutput}, input::Input) where {Input <: AbstractInput}
    t_axis = time_axis(input.time)
    x_axis, y_axis = box_axes(input.box)
    axes = Axes(x=x_axis, y=y_axis, t=t_axis)
    h0 = initial_topography(input)
    sl = input.sea_level.(t_axis)
    save_active_layer = hasproperty(input, :save_active_layer) ?
        input.save_active_layer : false

    header = Header(
        tag=input.tag,
        axes=axes,
        Δt=input.time.Δt,
        time_steps=input.time.steps,
        grid_size=input.box.grid_size,
        n_facies=length(input.facies),
        initial_topography=h0,
        sea_level=sl,
        subsidence_rate=input.subsidence_rate isa Quantity ? input.subsidence_rate : nothing,
        total_subsidence=cumulative_subsidence(input),
        data_sets=Dict(),
        attributes=Dict())

    return MemoryOutput(header, save_active_layer, Dict(), Dict(), Dict())
end

axis_size(::Colon, a::Int) = a
axis_size(::Int, _) = 1
axis_size(r::AbstractRange{Int}, _) = length(r)

function add_data_set(out::MemoryOutput, label::Symbol, spec::OutputSpec)
    h = DataHeader(data_kind(spec), spec.slice, spec.write_interval)
    out.header.data_sets[label] = h

    slice = spec.slice
    write_interval = spec.write_interval

    full_size = out.header.grid_size
    n_steps = div(out.header.time_steps, write_interval)
    n_facies = out.header.n_facies

    if h.kind == :volume
        size = axis_size.(slice, full_size)
        out.data_volumes[label] = DataVolume(
            slice, write_interval,
            zeros(Amount, n_facies, size..., n_steps + 1),
            zeros(Amount, n_facies, size..., n_steps + 1),
            zeros(Amount, n_facies, size..., n_steps + 1),
            zeros(Amount, size..., n_steps + 1),
            out.save_active_layer ? zeros(Amount, n_facies, size..., n_steps + 1) : nothing,
            nothing)  # stratigraphic_column
    elseif h.kind == :slice
        size = axis_size.(slice, full_size)
        slice_size = size[1] == 1 ? size[2] : size[1]
        out.data_slices[label] = DataSlice(
            slice, write_interval,
            zeros(Amount, n_facies, slice_size, n_steps + 1),
            zeros(Amount, n_facies, slice_size, n_steps + 1),
            zeros(Amount, n_facies, slice_size, n_steps + 1),
            zeros(Amount, slice_size, n_steps + 1),
            out.save_active_layer ? zeros(Amount, n_facies, slice_size, n_steps + 1) : nothing,
            nothing)  # stratigraphic_column
    elseif h.kind == :column
        out.data_columns[label] = DataColumn(
            slice, write_interval,
            zeros(Amount, n_facies, n_steps + 1),
            zeros(Amount, n_facies, n_steps + 1),
            zeros(Amount, n_facies, n_steps + 1),
            zeros(Amount, n_steps + 1),
            out.save_active_layer ? zeros(Amount, n_facies, n_steps + 1) : nothing,
            nothing)  # stratigraphic_column
    end
end

function set_attribute(out::MemoryOutput, name::String, value::Any)
    out.header.attributes[name] = value
end

write_bathymetry(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,0}) =
    out.data_columns[label].bathymetry[idx] = data[]
write_bathymetry(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,1}) =
    out.data_slices[label].bathymetry[:, idx] .= data
write_bathymetry(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,2}) =
    out.data_volumes[label].bathymetry[:, :, idx] .= data

write_active_layer(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,1}) =
    out.data_columns[label].active_layer[:, idx] .= data
write_active_layer(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,2}) =
    out.data_slices[label].active_layer[:, :, idx] .= data
write_active_layer(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,3}) =
    out.data_volumes[label].active_layer[:, :, :, idx] .= data

write_production(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,1}) =
    out.data_columns[label].production[:, idx] .+= data
write_production(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,2}) =
    out.data_slices[label].production[:, :, idx] .+= data
write_production(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,3}) =
    out.data_volumes[label].production[:, :, :, idx] .+= data

write_disintegration(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,1}) =
    out.data_columns[label].disintegration[:, idx] .+= data
write_disintegration(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,2}) =
    out.data_slices[label].disintegration[:, :, idx] .+= data
write_disintegration(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,3}) =
    out.data_volumes[label].disintegration[:, :, :, idx] .+= data

write_deposition(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,1}) =
    out.data_columns[label].deposition[:, idx] .+= data
write_deposition(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,2}) =
    out.data_slices[label].deposition[:, :, idx] .+= data
write_deposition(out::MemoryOutput, label::Symbol, idx::Int, data::AbstractArray{Amount,3}) =
    out.data_volumes[label].deposition[:, :, :, idx] .+= data

end
```

## Tests

```{.julia file=test/Output/DataSpec.jl}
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
```
