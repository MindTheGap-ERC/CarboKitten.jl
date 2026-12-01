# ~/~ begin <<docs/src/denudation/denudation.md#src/Denudation/Abstract.jl>>[init]
module Abstract

using ...BoundaryTrait: Boundary
using CarboKitten: Box
using ...SedimentBuffers: peek_sediment

using Unitful

abstract type DenudationType end


"""
    denudation(box, param, state)


Computes the denudation for a single time-step, given denudation parameters `param` and a simulation state `state`. `param` should have a `DenudationType` type and `state` should contain the `height` property and `sealevel`.

Returns denudation mass in units of meters.
"""
function denudation(input)

    function (state, water_depth, slope)
        # this logic isn't required, just let it return nothing!
        if denudation(input.box, input.denudation, water_depth, slope, input.facies, state) !== nothing
        return denudation(input.box, input.denudation, water_depth, slope, input.facies, state) .* input.time.Δt # this needs to move into the actual functions!
        else
        return nothing
        end
    end
end

"""
    denudation(box::Box, param::DenudationType, water_depth, slope, facies)

Computes the amount of denudation. This function is called on a pixel by pixel basis, so all arguments can be assumed to be scalar. The `param` argument should be of a subtype of `DenudationType` containing all the input parameters for this specific denudation model.
"""
function denudation(box::Box, param::DenudationType, water_depth, slope, facies, state)
    error("Abstract `denudation` function called.")
end

"""
    redistribution()

Takes `state`, `water_depth` in meters and `denudation_mass` as a 3D array (facies, x and y coordinates) in units of meters.
"""
function redistribution(input)
    function (state, water_depth, denudation_mass)
        return redistribution(input.box, input.denudation, denudation_mass, water_depth)
    end
end

function redistribution(box::Box, param::DenudationType, denudation_mass, water_depth)
    error("Abstract `redistribution` function called.")
end



end  # module
# ~/~ end
