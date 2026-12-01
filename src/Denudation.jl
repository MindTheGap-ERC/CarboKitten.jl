module Denudation

export AbstractDenudation, denudation, redistribution

using ModuleMixins.Procedural: component
using ..CarboKitten: AbstractInput

"""

AbstractDenudation

Role for components that implement a denudation model.

"""
abstract type AbstractDenudation end


function denudation end


function redistribution end

denudation(input::AbstractInput, args...) = 
    denudation(component(input, AbstractDenudation), args...)

redistribution(input::AbstractInput, args...) =
    redistribution(component(input, AbstractDenudation), args...)

end
