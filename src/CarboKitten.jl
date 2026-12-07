module CarboKitten

using TerminalLoggers: TerminalLogger
using Logging
using Unitful
using ModuleMixins.Procedural: Composite

"""
    default_logger(io::IO=stderr)

Logger used for CarboKitten output. On an interactive terminal this is a
`TerminalLogger`, which renders progress bars. Otherwise (e.g. when output is
piped or written to a file) a plain `ConsoleLogger` is used, which drops
progress records and does not emit ANSI escape codes for them.
"""
default_logger(io::IO=stderr) =
    io isa Base.TTY ? TerminalLogger(io, right_justify=80) : ConsoleLogger(io)

function init()
    global_logger(default_logger())
    @info """
    # Welcome to CarboKitten!
    """
end

struct Model{M} end
function run_model end
function get_logger end

abstract type AbstractBox{BT} end
abstract type AbstractOutput end

# Components contribute parts to the `Input`, `State` and `Facies` records of a
# model. The records themselves are `Composite`s of those parts.
abstract type InputPart end
abstract type StatePart end
abstract type FaciesPart end

const AbstractInput = Composite{<:Tuple{Vararg{InputPart}}}
const AbstractState = Composite{<:Tuple{Vararg{StatePart}}}
const AbstractFacies = Composite{<:Tuple{Vararg{FaciesPart}}}

const Slice2 = NTuple{2,Union{Int,Colon,UnitRange{Int}}}

@kwdef struct OutputSpec
    slice::Slice2 = (:, :)
    write_interval::Int = 1
end

"""
    Box{BoundaryType}(grid_size, phys_scale)

Stores the spatial properties of the simulation grid, where `grid_size` is a tuple of two integers and `phys_scale` is a `Quantity` of dimension `Length`.
"""
@kwdef struct Box{BT} <: AbstractBox{BT}
    grid_size::NTuple{2,Int}
    phys_scale::typeof(1.0u"m")
end

"""
    box_axes(box::Box)

Return the `x` and `y` components of the box grid in meters. The grid starts at
`0.0u"m"` and runs to `(box.grid_size .- 1) .* box.phys_scale`.
"""
function box_axes(box::Box)
    y_axis = (0:(box.grid_size[2]-1)) .* box.phys_scale
    x_axis = (0:(box.grid_size[1]-1)) .* box.phys_scale
    return x_axis, y_axis
end

abstract type AbstractTimeProperties end

"""
    TimeProperties(t0, Δt, steps)

Stores properties of the time integration. Here, `t0` and `Δt` should be a
`Quantity`, `steps` is the number of integration steps.
"""
@kwdef struct TimeProperties <: AbstractTimeProperties
    t0::typeof(1.0u"Myr") = 0.0u"Myr"
    Δt::typeof(1.0u"Myr")
    steps::Int
end

n_writes(time::TimeProperties) = time.steps

"""
    n_steps(input)

Returns the number of steps from a given input.
"""
function n_steps end


"""
    time_axis(time::TimeProperties)

Retrieve the time values for which output was/will be written. Returns a range.
"""
time_axis(time::TimeProperties) = (0:n_writes(time)) .* time.Δt .+ time.t0


module Algorithms
include("./Algorithms/RangeFinder.jl")
import .RangeFinder: find_ranges
include("./Algorithms/EnumerateSeq.jl")
import .EnumerateSeq: enumerate_seq
include("./Algorithms/StratigraphicColumn.jl")
import .StratigraphicColumn: stratigraphic_column!
include("./Algorithms/Skeleton.jl")
import .Skeleton: skeleton
include("./Algorithms/Romberg.jl")
import .Romberg: romberg
include("./Algorithms/CopyingBuffers.jl")
include("./Algorithms/CircularBuffers.jl")
end

include("./BoundaryTrait.jl")
using .BoundaryTrait: Boundary, Coast, Periodic, Reflected
include("./Boxes.jl")
include("./Config.jl")
include("./Stencil.jl")
include("./SedimentBuffers.jl")
include("./Utility.jl")
include("./DataSets.jl")
include("./Production.jl")
include("./WaveField.jl")


include("./RunModel.jl")

include("./Denudation.jl")

module Transport
include("./Transport/ActiveLayer.jl")
include("./Transport/DifferentialOperators.jl")
include("./Transport/Solvers.jl")
include("./Transport/Advection.jl")
end

function set_attribute end

include("./Components.jl")

module Output

include("./Output/Abstract.jl")
include("./Output/Storage.jl")
include("./Output/RunModel.jl")
include("./Output/H5Writer.jl")
include("./Output/H5Reader.jl")
include("./Output/MemoryWriter.jl")

using .Abstract: Frame, frame_writer, state_writer
export Frame, frame_writer, state_writer

using .Abstract: load, load_volume, load_slice, load_column
using .Storage: water_depth, stratigraphic_column, sediment_thickness, surface_heights,
    production, deposition, disintegration, active_layer, bathymetry,
    net_deposition, write_interval, slice, time_axis, write_time_step, x_axis, y_axis,
    section_axis, sea_level, bedrock, total_subsidence, n_facies,
    Pack, PackVolume, PackSlice, PackColumn

end

module Models
using ModuleMixins: @compose
using CarboKitten.Components.Common
using CarboKitten.Components

include("./Models/BS92.jl")
include("./Models/CAP.jl")
include("./Models/ALCAP.jl")
include("./Models/WithDenudation.jl")
include("./Models/WithoutCA.jl")
include("./Models/WithoutCADenudation.jl")
end

include("./Export.jl")
include("./Visualization.jl")
include("./Testing.jl")
include("./FaciesClassification.jl")

using .Components.Common: in_units_of, @u_str
using .Output.Abstract: new_output, load, load_volume, load_slice, load_column
using .Output.Storage: water_depth, stratigraphic_column
using .Output.MemoryWriter: MemoryOutput
using .Models: BS92, CAP, ALCAP
using .Production: BenthicProduction, PelagicProduction, InterpolatedProduction, ProductionBoost
using .Components.WaterDepth: TimeVariableSubsidenceRate, SpaceTimeVariableSubsidenceRate
using GeometryBasics: Vec2
using .WaveField
using .FaciesClassification: FaciesRule, classify_block, reclassify_data

export run_model, Box, box_axes, TimeProperties, time_axis,
    Model, BS92, CAP, ALCAP, in_units_of, @u_str,
    AbstractBox, Boundary, Coast, Periodic, Reflected,
    Vec2, OutputSpec, MemoryOutput, new_output, n_steps,
    BenthicProduction, PelagicProduction, InterpolatedProduction, ProductionBoost,
    water_depth, stratigraphic_column, load, load_volume, load_slice, load_column,
    TimeVariableSubsidenceRate, SpaceTimeVariableSubsidenceRate,
    FaciesRule, classify_block, reclassify_data

end # module CarboKitten
