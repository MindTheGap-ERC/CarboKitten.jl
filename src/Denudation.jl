module Denudation

export AbstractDenudation, denudator, redistributor

using ModuleMixins.Procedural: component
using ..CarboKitten: AbstractInput

"""

AbstractDenudation

Role for components that implement a denudation model.

"""
abstract type AbstractDenudation end

"""
    denudation(input)

Computes the denudation for a single time-step, given denudation parameters `param` and a simulation state `state`. `param` should have a `DenudationType` type and `state` should contain the `height` property and `sealevel`.

Returns denudation mass in units of meters.
"""
function denudator end

"""
    redistribution(input)

Takes `state`, `water_depth` in meters and `denudation_mass` as a 3D array (facies, x and y coordinates) in units of meters.
"""
function redistributor end

denudator(input::AbstractInput, args...) = 
    denudator(component(input, AbstractDenudation), args...)
redistributor(input::AbstractInput, args...) =
    redistributor(component(input, AbstractDenudation), args...)

end
