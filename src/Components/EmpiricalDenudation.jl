# ~/~ begin <<docs/src/denudation/empirical.md#src/Components/EmpiricalDenudation.jl>>[init]
@component module EmpiricalDenudation
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudation, redistribution
using ..Denudation: slope_function

using CarboKitten: Box

using Unitful

@kwdef struct Input <: InputPart
    precip::typeof(1.0u"m/yr")
end

struct Facies <: FaciesPart end

# ~/~ begin <<docs/src/denudation/empirical.md#empirical-denudation>>[init]
function empirical_denudation(precip, slope)
    local a = 9.1363
    local b = -0.008519u"yr/mm"
    local c = 580.51u"mm/yr"
    local d = 9.0156
    local e = -0.1245
    local f = 4.91086
    (a ./ (1 .+ exp.(b .* ((precip|>u"mm/yr") .- c)))) .* (d ./ (1 .+ exp.(e .* (slope .- f)))) .* u"m/Myr"
end

# ~/~ end

function denudation(input::Input)
    precip = input.precip
    slopefn = slope_function(input, input.box)
    dx = input.box.phys_scale
    dt = input.time.Δt

    slope = Array{Float64}(undef, input.box.grid_size...)
    denudation_rate = zeros(typeof(1.0u"m/Myr"), input.box.grid_size...)

    return function(state::AbstractState, water_depth)
        slopefn(water_depth, slope, dx)

        for idx in CartesianIndices(state.sediment_thickness)
            # empirical has no facies dependence
            if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
                denudation_rate[idx] = empirical_denudation.(precip, slope[idx])
            end
        end
        return denudation_rate.*dt
    end
end

"""
function denudation(::Box, p::EmpiricalDenudation, water_depth, slope, facies, state)
    precip = p.precip
    denudation_rate = zeros(typeof(1.0u"m/Myr"), size(slope)...)

    for idx in CartesianIndices(state.sediment_thickness)
        # empirical has no facies dependence
        if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
            denudation_rate[idx] = empirical_denudation.(precip, slope[idx])
        end
    end
    return denudation_rate
end
"""

function redistribution(input::Input)
    return function (state::AbstractState, water_depth, denuded_sediment)
        return nothing
    end
end

end
# ~/~ end
