module Denudation

export AbstractDenudation, denudation, redistribution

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
function denudation end

"""
    redistribution(input)

Takes `state`, `water_depth` in meters and `denudation_mass` as a 3D array (facies, x and y coordinates) in units of meters.
"""
function redistribution end

denudation(input::AbstractInput) = 
    denudation(component(input, AbstractDenudation))
redistribution(input::AbstractInput) =
    redistribution(component(input, AbstractDenudation))

end
