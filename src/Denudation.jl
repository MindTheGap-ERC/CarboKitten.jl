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
    denudator(input)

Computes the denudation for a single time-step.

Returns function that takes state, water_depth, which computes the denudation for a single time-step.
"""
function denudator end

"""
    redistributor(input)

Returns function that takes state, water_depth, denudation_mass, which computes the resdistribution of denuded sediment into neighbouring cells for a single timestep.
"""
function redistributor end

denudator(input::AbstractInput, args...) = 
    denudator(component(input, AbstractDenudation), args...)
redistributor(input::AbstractInput, args...) =
    redistributor(component(input, AbstractDenudation), args...)

end
