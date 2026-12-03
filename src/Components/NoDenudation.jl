# ~/~ begin <<docs/src/denudation/denudation.md#src/Components/NoDenudation.jl>>[init]
@component module NoDenudation
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudator, redistributor

import ModuleMixins.Procedural: default_implementation

struct Input <: InputPart end

struct Facies <: FaciesPart end

function denudator(input::Input, dt, box, facies)
    return function(state::AbstractState, water_depth)
        return nothing
    end
end

function redistributor(input::Input, box)
    return function (state::AbstractState, water_depth, denuded_sediment)
        return nothing
    end
end


default_implementation(::Type{AbstractDenudation}) = NoDenudation

end
# ~/~ end
