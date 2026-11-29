# ~/~ begin <<docs/src/denudation/empirical.md#src/Denudation/EmpiricalDenudationMod.jl>>[init]
module EmpiricalDenudationMod

import ..Abstract: DenudationType, denudation, redistribution
using ...Boxes: Box
using CarboKitten.SedimentStack: peek_sediment

using Unitful
export slope_kernel
# ~/~ begin <<docs/src/denudation/empirical.md#empirical-denudation>>[init]
function empirical_denudation(precip::Float64, slope::Any)
    local a = 38.6
    local b = 141.1
    local c = 2.5
    local d = 2.6
    # precipitation is given in m/yr, the fit uses mm/yr
    local P = precip * 1000
    local p_term = a * P / (b + P)
    local s_term = c * slope / (d + slope)
    (p_term + s_term + p_term * s_term) * u"m/Myr"
end
# ~/~ end
# ~/~ begin <<docs/src/denudation/empirical.md#empirical-denudation>>[1]
@kwdef struct EmpiricalDenudation <: DenudationType
    precip::typeof(1.0u"m/yr")
end
# ~/~ end
# ~/~ begin <<docs/src/denudation/empirical.md#empirical-denudation>>[2]
function slope_kernel(w::Any, cellsize::Float64)
    dzdx = (-w[1, 1] - 2 * w[2, 1] - w[3, 1] + w[1, 3] + 2 * w[2, 3] + w[3, 3]) / (8 * cellsize)
    dzdy = (-w[1, 1] - 2 * w[1, 2] - w[1, 3] + w[3, 1] + 2 * w[3, 2] + w[3, 3]) / (8 * cellsize)

    if abs(w[2, 2]) <= min.(abs.(w)...)
        return 0.0
    else
        atan(sqrt(dzdx^2 + dzdy^2)) * (180 / π)
    end
end
# ~/~ end

function denudation(::Box, p::EmpiricalDenudation, water_depth, slope, facies, state)
    precip = p.precip ./ u"m/yr"
    denudation_rate = zeros(typeof(1.0u"m/Myr"), size(slope)...)

    for idx in CartesianIndices(state.sediment_thickness)
        # empirical has no facies dependence
        if water_depth[idx] <= 0 && state.sediment_thickness[idx] > 0.0u"m"
            denudation_rate[idx] = empirical_denudation.(precip, slope[idx])
        end
    end
    return denudation_rate
end

function redistribution(::Box, p::EmpiricalDenudation, denudation_mass, water_depth)
    return nothing
end

end
# ~/~ end
