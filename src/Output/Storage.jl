# ~/~ begin <<docs/src/output/data.md#src/Output/Storage.jl>>[init]
module Storage

using Unitful
using .Iterators: repeated

import ...CarboKitten: time_axis, box_axes, OutputSpec, AbstractOutput, AbstractInput, AbstractState
import ..Abstract: AbstractBundle, header

using ...Algorithms.StratigraphicColumn: stratigraphic_column!

export Header, Data, DataVolume, DataSlice, DataColumn, Pack, Axes, DataHeader
export PackVolume, PackSlice, PackColumn
export data_kind, data_sets, data_volumes, data_slices, data_columns
export sediment_thickness, water_depth, surface_heights, stratigraphic_column
export horizontal_section

const Length = typeof(1.0u"m")
const Time = typeof(1.0u"Myr")
const Slice2 = NTuple{2,Union{Int,Colon,UnitRange{Int}}}
const Amount = typeof(1.0u"m")
const Sediment = typeof(1.0u"m")
const Rate = typeof(1.0u"m/Myr")

# ~/~ begin <<docs/src/output/data.md#slice-helpers>>[init]
count_ints(::Int, args...) = 1 + count_ints(args...)
count_ints(_, args...) = count_ints(args...)
count_ints() = 0

reduce_slice(s::Tuple{Colon,Colon}, x, y) = (x, y)
reduce_slice(s::Tuple{Int,Colon}, y::Int) = (s[1], y)
reduce_slice(s::Tuple{Colon,Int}, x::Int) = (x, s[2])
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#slice-helpers>>[1]
function parse_slice(s::AbstractString)
    if s == ":"
        return (:)
    end

    elements = split(s, ":")
    if length(elements) == 1
        return parse(Int, s)
    end

    a, b = elements
    return parse(Int, a):parse(Int, b)
end

parse_multi_slice(s::AbstractString) = Slice2(parse_slice.(split(s, ",")))

data_kind(::Int, ::Int) = :column
data_kind(::Int, _) = :slice
data_kind(_, ::Int) = :slice
data_kind(_, _) = :volume
data_kind(spec::OutputSpec) = data_kind(spec.slice...)
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-header>>[init]
@kwdef struct Axes
    x::Vector{Length}
    y::Vector{Length}
    t::Vector{Time}
end
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-header>>[1]
@kwdef struct DataHeader
    kind::Symbol
    slice::Slice2
    write_interval::Int
end
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-header>>[2]
@kwdef struct Header
    tag::String
    axes::Axes

    Δt::Time
    time_steps::Int
    grid_size::NTuple{2,Int}
    n_facies::Int

    initial_topography::Matrix{Amount}
    sea_level::Vector{Length}
    subsidence_rate::Union{Rate, Nothing} = nothing
    total_subsidence::Union{Matrix{Amount}, Nothing} = nothing
    data_sets::Dict{Symbol,DataHeader}
    attributes::Dict{String,Any} = Dict()
end

data_sets(header::Header) = header.data_sets
data_volumes(header::Header) = [s for (s, h) in header.data_sets if h.kind == :volume]
data_slices(header::Header) = [s for (s, h) in header.data_sets if h.kind == :slice]
data_columns(header::Header) = [s for (s, h) in header.data_sets if h.kind == :column]

x_axis(header::Header) = header.axes.x
y_axis(header::Header) = header.axes.y
time_axis(header::Header) = header.axes.t
sea_level(header::Header) = header.sea_level
n_facies(header::Header) = header.n_facies

"""
    total_subsidence(header)

Total amount of subsidence over the entire run. For time or space variable
subsidence this is a matrix with the subsidence for each grid cell. Older
output files only store a constant `subsidence_rate`, in which case the total
subsidence is computed from the duration of the run.
"""
total_subsidence(header::Header) =
    if header.total_subsidence !== nothing
        header.total_subsidence
    else
        (header.axes.t[end] - header.axes.t[1]) * header.subsidence_rate
    end

"""
    bedrock(header)

Height of the initial topography at the end of the run, i.e. corrected for
total subsidence.
"""
bedrock(header::Header) = header.initial_topography .- total_subsidence(header)

data_sets(bundle::AbstractBundle) = bundle |> header |> data_sets
data_volumes(bundle::AbstractBundle) = bundle |> header |> data_volumes
data_slices(bundle::AbstractBundle) = bundle |> header |> data_slices
data_columns(bundle::AbstractBundle) = bundle |> header |> data_columns
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-data>>[init]
@kwdef struct Data{F,D}
    slice::Slice2
    write_interval::Int
    # Julia doesn't allow to say Array{Amount,D+1} here
    disintegration::Array{Amount,F}
    production::Array{Amount,F}
    deposition::Array{Amount,F}
    bathymetry::Array{Amount,D}
    active_layer::Union{Array{Amount,F}, Nothing} = nothing
    stratigraphic_column::Ref{Union{Array{Amount,F}, Nothing}} = nothing
end

const DataVolume = Data{4,3}
const DataSlice = Data{3,2}
const DataColumn = Data{2,1}

disintegration(v::Data) = v.disintegration
production(v::Data) = v.production
deposition(v::Data) = v.deposition
active_layer(v::Data) = v.active_layer
bathymetry(v::Data) = v.bathymetry
write_interval(v::Data) = v.write_interval
slice(v::Data) = v.slice
net_deposition(v::Data) = v.deposition .- v.disintegration
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-data>>[1]
Base.getindex(v::Data{F,D}, args...) where {F,D} =
    let k = count_ints(args...)
        Data{F - k,D - k}(
            reduce_slice(v.slice, args...),
            v.write_interval,
            v.disintegration[:, args..., :],
            v.production[:, args..., :],
            v.deposition[:, args..., :],
            v.bathymetry[args..., :],
            v.active_layer == nothing ? nothing : v.active_layer[:, args..., :],
            nothing)  # stratigraphic_column: reset so it is recomputed for the slice
    end
# ~/~ end
# ~/~ begin <<docs/src/output/data.md#data-pack>>[init]
struct Pack{F, D}
    header::Header
    data::Data{F, D}
end

bathymetry(v::Pack) = bathymetry(v.data)
production(v::Pack) = production(v.data)
deposition(v::Pack) = deposition(v.data)
active_layer(v::Pack) = active_layer(v.data)
disintegration(v::Pack) = disintegration(v.data)
net_deposition(v::Pack) = net_deposition(v.data)
write_interval(v::Pack) = write_interval(v.data)
slice(v::Pack) = slice(v.data)

const PackVolume = Pack{4,3}
const PackSlice = Pack{3,2}
const PackColumn = Pack{2,1}

Base.getindex(p::Pack, args...) = Pack(p.header, getindex(p.data, args...))

header(p::Pack) = p.header
n_facies(p::Pack) = n_facies(p.header)

"""
    time_axis(pack)

Times at which the data in `pack` was written, i.e. the time axis of the
header, sampled at the write interval of the data set.
"""
time_axis(p::Pack) = time_axis(p.header)[1:write_interval(p):end]

"""
    write_time_step(pack)

Time between two consecutive writes in `pack`.
"""
write_time_step(p::Pack) = p.header.Δt * write_interval(p)

"""
    x_axis(pack), y_axis(pack)

The x and y coordinates covered by `pack`. For an axis along which the data
set was sliced at a fixed index, this returns a single coordinate.
"""
x_axis(p::Pack) = x_axis(p.header)[slice(p)[1]]
y_axis(p::Pack) = y_axis(p.header)[slice(p)[2]]

"""
    section_axis(pack::PackSlice)

The spatial coordinates along which a `DataSlice` runs: the y axis for a
section at fixed x, the x axis otherwise.
"""
section_axis(p::PackSlice) = slice(p)[1] isa Int ? y_axis(p) : x_axis(p)

"""
    sea_level(pack)

Sea level at each write of `pack`.
"""
sea_level(p::Pack) = sea_level(p.header)[1:write_interval(p):end]

"""
    bedrock(pack)

Initial topography covered by `pack`, corrected for total subsidence.
"""
bedrock(p::Pack) = bedrock(p.header)[slice(p)...]
# ~/~ end

# ~/~ begin <<docs/src/output/post-processing.md#post-processing>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/output/post-processing.md#post-processing>>[1]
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
# ~/~ end
# ~/~ begin <<docs/src/output/post-processing.md#post-processing>>[2]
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
# ~/~ end
# ~/~ begin <<docs/src/output/post-processing.md#post-processing>>[3]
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
# ~/~ end
# ~/~ begin <<docs/src/output/post-processing.md#post-processing>>[4]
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
# ~/~ end

end
# ~/~ end
