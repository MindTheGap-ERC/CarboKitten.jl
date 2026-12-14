# ~/~ begin <<docs/src/denudation/empirical.md#src/Components/EmpiricalDenudation.jl>>[init]
@component module EmpiricalDenudation
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudator, redistributor
using ..Denudation: slope_function
import ..Common: write_header

using CarboKitten: Box

using Unitful

@kwdef struct Input <: InputPart
    precip::typeof(1.0u"m/yr")
end

struct Facies <: FaciesPart end

# ~/~ begin <<docs/src/denudation/empirical.md#empirical-denudation>>[init]
function empirical_denudation(precip, slope)
    local a = 9.1363
    local b = -0.008519
    local c = 580.51
    local d = 9.0156
    local e = -0.1245
    local f = 4.91086
    (a ./ (1 .+ exp.(b .* ((precip|>in_units_of(u"mm/yr")) .- c)))) .* (d ./ (1 .+ exp.(e .* (slope .- f)))) .* u"m/Myr"
end

# ~/~ end

function denudator(input::Input, dt, box, facies)
    precip = input.precip
    slopefn = slope_function(box)
    dx = box.phys_scale
    denudation_rate = zeros(typeof(1.0u"m/Myr"), box.grid_size...)

    slope = Array{Float64}(undef, box.grid_size...)

    return function(state::AbstractState, water_depth)
        slopefn(water_depth, slope, dx)

        for idx in CartesianIndices(state.sediment_thickness)
            # empirical has no facies dependence
            if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
                denudation_rate[idx] = empirical_denudation(precip, slope[idx])
            else
                denudation_rate[idx] = 0.0u"m/Myr"
            end
        end
        return denudation_rate.*dt
    end
end


function redistributor(input::Input, box)
    return function (state::AbstractState, water_depth, denuded_sediment)
        return nothing
    end
end

function write_header(::Input, input::AbstractInput, output::AbstractOutput)
    set_attribute(output, "precip", input.precip |> in_units_of(u"m/yr"))
end

end
# ~/~ end
