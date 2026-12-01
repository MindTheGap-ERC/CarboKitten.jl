# Empirical denudation

## Rationale

Chlorine (Cl) isotopes are an emerging tool to decipher the denudation rates (chemical dissolution + physical erosion) in carbonate-dominated areas. In this approach, we are not trying to determine the amount of denudation in a process-based way. Instead, we assume the denudation rates measured by Cl isotopes from modern karst regions can be trasnferred to exposed carbonate plotform, and we use regression approach to approximate the denudation rates.

Research based on the karst region and carbonate platform terrace suggested that the denudation rates are mainly controlled by precipitation and slopes, although the debates about which factor is more important is still ongoing ([yang_combined_2020](@cite), [thomas_limited_2018](@cite)). In general, the precipitation mainly controls the chemical dissolution while the slope mainly controls the physical erosion. In addition, the type of carbonates may also play an important role ([krklec_long-term_2022](@cite)), but given this feature is poorly studied we will not take this into consideration it for now. We have checked and compiled the denudation rates (mm/kyr), and along with precipitation and slopes these serve as a starting point to create a function relating denudation rates (mm/kyr) to precipitation and slopes. This is an empirical relationship and has a relatively large uncertainty in terms of fitting.

![Precipitation and denudation](../fig/Precipitation-Denudation.svg)

*Fig 1. The relationship between MAP (mean precipitation per year, mm/y) and denudation rates (mm/ky)*

![Slope denudation data](../fig/Slope-Denudation.svg)

*Fig 2. The relationship between the slope and the denudation rates (mm/ky)*

We can see that both the slope and precipitation increase the denudation rates (despite large uncertainty), and that it reaches a 'steady state' after a certain point.

Therefore, we could use the function form of $D = P \times  S$, where $D$ is the denudation rate, $P$ parameterizes the effects of precipitation and $S$ the effects of slope. By doing so, we can consider both effects. Such formula structure is similar to RUSLE (Revised Universal Soil Loss Equation) model, a widely used Landscape Evolution Model (LEM) (e.g., [thapa_spatial_2020](@cite)). We use [sigmoidal function](https://en.wikipedia.org/wiki/Sigmoid_function) to approximate the influence of $P$ or $S$ on $D$, by fitting the function with the observed data and rendering parameters `a`, `b`, `c`, `d`, `e`, `f`. These are impleted as `empirical_denudation`. 

``` {.julia #empirical-denudation}
function empirical_denudation(precip, slope)
    local a = 9.1363
    local b = -0.008519u"yr/mm"
    local c = 580.51u"mm/yr"
    local d = 9.0156
    local e = -0.1245
    local f = 4.91086
    (a ./ (1 .+ exp.(b .* ((precip|>u"mm/yr") .- c)))) .* (d ./ (1 .+ exp.(e .* (slope .- f)))) .* u"m/Myr"
end

```
This produces the following curve for denudation rate as a function of precipitation
![Empirical denudation as function of precipitation](../fig/EmpiricalPrecipitation.png)
*Fig 3. An instance of the function showing denudation rates increases with precipitation.*

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia file=examples/denudation/empirical-test.jl}
#| requires: examples/denudation/empirical-test.jl
#| creates: docs/src/_fig/EmpiricalPrecipitation.png
#| collect: figures

module EmpiricalSpec
using CairoMakie

using CarboKitten
using Unitful

using CarboKitten.Denudation.EmpiricalDenudationMod: empirical_denudation, slope_kernel

const slope = 30

function main()
    precip = collect(0.4:0.01:2.0)

    result = Vector{typeof(1.0u"m/yr")}(undef,size(precip))

    for i in eachindex(precip)
        result[i] = empirical_denudation(precip[i],slope)
    end

    fig = Figure()
    ax = Axis(fig[1,1],xlabel="Precipitation (m/yr)", ylabel="Denudation rates (m/Myr)")
    lines!(ax,precip,result)
    save("docs/src/_fig/EmpiricalPrecipitation.png",fig)
end

end

EmpiricalSpec.main()
```
```@raw html
</details>
```


TODO: mention slope calculation.

Note that this mode only considers the destruction of mass and does not apply any redistribution of mass.

``` {.julia file=src/Components/EmpiricalDenudation.jl}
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

<<empirical-denudation>>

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
```

## Result example
The resultant figures of empirical denudation are presented below:
![CEmpirical example barrel plot](../fig/empirical_barrel_location_25.png)

We can clearly see the sediments were removed as their thickness decreases with each regression cycle.
