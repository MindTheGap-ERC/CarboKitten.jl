# Physical erosion and sediment redistribution

## Rationale

This approach not only considers the amount of materials that have been physically removed, but also how the eroded materials are being distributed to the neighboring regions depending on slopes on each direction. 

## Physical erosion

The equations used to estimate how much material could one cell provide to the neighboring topographically lower cells is described below. The equation is found in [tucker_channel-hillslope_2001](@cite). We choose this equation mainly because it specifically deals with bedrock substrates instead of loose sediments. In the equation, $k_v$ is erodibility, and the default value is 0.0023 according to the paper. $(1 - I_f)$ indicates run-off generated in one cell and slope is the slope calculated based on [ArcGis: how slope works](https://pro.arcgis.com/en/pro-app/latest/tool-reference/spatial-analyst/how-slope-works.htm). Note that the algorithms to calculate slope does not work on enclosed depressions.

$$D_{phys} = -k_v \times (1 - I_f)^{1/3} |\nabla h|^{2/3}$$

This equation for the physical dedundation rate, $D_{phys}$ is implemented in  code as follows:
``` {.julia #physical-erosion}
function physical_erosion(slope::Real, inf::Real, erodibility::Unitful.Velocity)
    erodibility .* (1 - inf) .^ (1 / 3) .* slope .^ (2 / 3)
end
```
and the output of this function for a range of slope angles is plotted here:

![Erodability as function of slope](../fig/PhysicalSlope.png)

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/denudation/physical-test.jl}
#| requires: examples/denudation/physical-test.jl
#| creates: docs/src/_fig/PhysicalSlope.png
#| collect: figures
module PhysicalSpec

using CairoMakie
using CarboKitten.Denudation.EmpiricalDenudationMod: slope_kernel
using CarboKitten.Denudation.PhysicalErosionMod: physical_erosion, redistribution_kernel
using CarboKitten.Stencil: Boundary, Periodic, offset_value, offset_index, stencil
using CarboKitten.BoundaryTrait
import CarboKitten: Box

const inf = 0.5
const erodibility = 0.0025

function main()
    SLOPE = collect(1:0.2:30)
    DEN_MASS = Vector{Float64}(undef,size(SLOPE))

    for i in eachindex(SLOPE)
        DEN_MASS[i] = physical_erosion(SLOPE[i],inf,erodibility)
    end

    w = 10 .* [ 0.0663001  0.115606  0.646196
    0.601523   0.130196  0.390821
    0.864734   0.902935  0.670354]

    fig = Figure()
    ax = Axis(fig[1,1],xlabel="Slope (degrees)", ylabel="Denudation rates (m/Myr)")
    lines!(ax,SLOPE,DEN_MASS)
    save("docs/src/_fig/PhysicalSlope.png",fig)
end

end

PhysicalSpec.main()
```
```@raw html
</details>
```

## Redistribution of sediments

The redistribution of sediments after physical erosion is based on [van_de_wiel_embedding_2007](@cite): the eroded sediments calculated using the above equation are distributed to the neighboring 8 cells according to the slopes (defined as elevation differences/horizontal differences) towards each direction. The details of calculating the amount of sediments of one cell received are presented in the following section.

## Implementation

``` {.julia file=src/Components/PhysicalErosion.jl}
@component module PhysicalErosion
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudator, redistributor
using ..Denudation: dominant_facies, slope_function
import ..Common: write_header

using ...Stencil: Boundary, offset_value, offset_index
using ...BoundaryTrait

using CarboKitten: Box

using Unitful

@kwdef struct Input <: InputPart
    peek_depth::Float64 = 2.0
end

@kwdef struct Facies <: FaciesPart
    infiltration_coefficient::Float64 #infiltration coeff
    erodibility::typeof(1.0u"m/yr")
end

const Amount = typeof(1.0u"m")

<<physical-erosion>>

function redistribution_kernel(w::AbstractArray, cellsize)
    s = zeros(Float64, (3, 3))
    s[1, 1] = (w[1, 1] - w[2, 2]) / cellsize
    s[1, 2] = (w[1, 2] - w[2, 2]) / cellsize / sqrt(2)
    s[1, 3] = (w[1, 3] - w[2, 2]) / cellsize
    s[2, 1] = (w[2, 1] - w[2, 2]) / cellsize / sqrt(2)
    s[2, 2] = (w[2, 2] - w[2, 2]) / cellsize
    s[2, 3] = (w[2, 3] - w[2, 2]) / cellsize / sqrt(2)
    s[3, 1] = (w[3, 1] - w[2, 2]) / cellsize
    s[3, 2] = (w[3, 2] - w[2, 2]) / cellsize / sqrt(2)
    s[3, 3] = (w[3, 3] - w[2, 2]) / cellsize

    s[s.<0.0] .= 0.0
    sumslope = sum(s)

    if sumslope == 0.0
        return zeros(Float64, (3, 3))
    else
        return s ./ sumslope
    end
end

# is this a stencil operation? why not using stencil
function mass_erosion(box::Box{BT}, denudation_mass, water_depth, i::CartesianIndex) where {BT<:Boundary{2}}
    wd = zeros(typeof(1.0u"m"), 3, 3)
    for (k, Δi) in enumerate(CartesianIndices((-1:1, -1:1)))
        wd[k] = offset_value(BT, water_depth, i, Δi)
    end
    cell_size = box.phys_scale

    return (redistribution_kernel(wd, cell_size) .* denudation_mass[i])
end

function total_mass_redistribution(box::Box{BT}, denudation_mass, water_depth, mass) where {BT<:Boundary{2}}
        for i in CartesianIndices(mass)
            redis = mass_erosion(box, denudation_mass, water_depth, i)

            for subidx in CartesianIndices((-1:1, -1:1))
                target = offset_index(BT, size(water_depth), i, subidx)
                if target === nothing
                    continue
                end
                mass[target] += redis[2+subidx[1], 2+subidx[2]]
            end
        end
    return mass

end

function total_mass_redistribution(box::Box{BT}, water_depth, denudation_mass) where {BT<:Boundary{2}}
    mass = zeros(Amount, length(denudation_mass[:,1,1]), box.grid_size...)
    @views for f in 1:length(denudation_mass[:,1,1])
        total_mass_redistribution(box, denudation_mass[f,:,:], water_depth, mass[f,:,:])
    end
    return mass

end


function denudator(input::Input, dt, box, facies)
    dx = box.phys_scale
    slopefn = slope_function(box)
    peek_depth = input.peek_depth

    slope = Array{Float64}(undef, box.grid_size...)
    denudation_rate = zeros(typeof(1.0u"m/Myr"), box.grid_size...)

    return function(state::AbstractState, water_depth)
        slopefn(water_depth, slope, dx)

        for idx in CartesianIndices(state.sediment_thickness)
            if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
                f = dominant_facies(state, idx, peek_depth)
                denudation_rate[idx] = physical_erosion(slope[idx], facies[f].infiltration_coefficient, facies[f].erodibility)
            end
        end
        return denudation_rate.*dt
    end
end

"""
function denudation(::Box, p::PhysicalErosion, water_depth, slope, facies, state)
    denudation_rate = zeros(typeof(1.0u"m/Myr"), size(state.sediment_thickness)...)

    for idx in CartesianIndices(state.sediment_thickness)
        if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
            f = dominant_facies(state, idx, peek_depth)
            denudation_rate[idx] = physical_erosion(slope[idx], facies[f].infiltration_coefficient, facies[f].erodibility)
        end
    end

    return denudation_rate
end
"""
function redistributor(input::Input, box)

    return function (state::AbstractState, water_depth, denudation_mass)
        return total_mass_redistribution(box, water_depth, denudation_mass)
    end
end

function write_header(::Input, input::AbstractInput, output::AbstractOutput)
    for (i, f) in enumerate(input.facies)
        set_attribute(output, "facies$(i)/erodibility", f.erodibility |> in_units_of(u"m/yr"))
        set_attribute(output, "facies$(i)/infiltration_coefficient", f.infiltration_coefficient)
    end
end

end
```

## Result example
The resultant figure of physical erosion is presented below:
![Physical erosion example barrel plot](../fig/physical_barrel_location_25.png)

We can clearly see the sediments were removed as their thickness decreases with each regression cycle.
