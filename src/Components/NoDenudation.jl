# ~/~ begin <<docs/src/denudation/denudation.md#src/Components/NoDenudation.jl>>[init]
@component module NoDenudation
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudation, redistribution

import ModuleMixins.Procedural: default_implementation

struct Input <: InputPart end

struct Facies <: FaciesPart end

function denudation(input::Input)
    return function(state::AbstractState, water_depth)
        return nothing
    end
end

function redistribution(input::Input)
    return function (state::AbstractState, water_depth, denuded_sediment)
        return nothing
    end
end


default_implementation(::Type{AbstractDenudation}) = NoDenudation

end
# ~/~ end
