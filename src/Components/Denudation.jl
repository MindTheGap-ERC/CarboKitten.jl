# ~/~ begin <<docs/src/denudation/denudation.md#src/Components/Denudation.jl>>[init]
@component module Denudation
    @mixin Boxes, WaterDepth, SedimentBuffer, FaciesBase
    @requires AbstractDenudation

    using ..Common
    using CarboKitten.BoundaryTrait
    using CarboKitten.Stencil: stencil
    using ...Denudation: AbstractDenudation, denudator, redistributor
    using ...SedimentBuffers: peek_sediment

    export slope_kernel, slope_function, dominant_facies, denudation, redistribution

    # ~/~ begin <<docs/src/denudation/denudation.md#denudation-slope>>[init]
    function slope_kernel(w::AbstractMatrix, cellsize)
        dzdx = (-w[1, 1] - 2 * w[2, 1] - w[3, 1] + w[1, 3] + 2 * w[2, 3] + w[3, 3]) / (8 * cellsize)
        dzdy = (-w[1, 1] - 2 * w[1, 2] - w[1, 3] + w[3, 1] + 2 * w[3, 2] + w[1, 1]) / (8 * cellsize)
    
        if abs(w[2, 2]) <= min.(abs.(w)...)
            return 0.0
        else
            atan(sqrt(dzdx^2 + dzdy^2)) * (180 / π)
        end
    end
    # ~/~ end
    # ~/~ begin <<docs/src/denudation/denudation.md#denudation-slope>>[1]
    # remove the input here?
    function slope_function(input::AbstractInput, box::Box{BT}) where {BT<:Boundary}
        return stencil(typeof(1.0u"m"), Float64, BT, (3, 3), slope_kernel) 
    end
    # ~/~ end

    # ~/~ begin <<docs/src/denudation/denudation.md#denudation-dominant-facies>>[init]
    function dominant_facies(state::AbstractState, i::CartesianIndex, peek_depth::Float64)
        # look at top of the sediment buffer column, first two cells of buffer
        buffer_facies = peek_sediment(state, i, peek_depth)
        max_f = findmax(buffer_facies)
    
        # we shouldn't be calling this function with an empty sediment buffer
        if max_f[1]==0.0 || isnan(max_f[1])
            @error "maximum facies value is $(max_f[1]), cannot find dominant facies if there's no sediment in buffer"
        else 
            return max_f[2]
        end
    end
    # ~/~ end

    function denudation(input::AbstractInput)
        return denudator(input, input.time.Δt, input.box, input.facies)
    end

    function redistribution(input::AbstractInput)
        # maybe we can restructure to not need box?
        return redistributor(input, input.box)
    end

end
# ~/~ end
