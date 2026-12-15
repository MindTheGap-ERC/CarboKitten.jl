# Empirical denudation

```component-dag
CarboKitten.Components.EmpiricalDenudation
```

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
    local b = -0.008519
    local c = 580.51
    local d = 9.0156
    local e = -0.1245
    local f = 4.91086
    (a ./ (1 .+ exp.(b .* ((precip|>in_units_of(u"mm/yr")) .- c)))) .* (d ./ (1 .+ exp.(e .* (slope .- f)))) .* u"m/Myr"
end

```
This produces the following curve for denudation rate as a function of precipitation
![Empirical denudation as function of precipitation](../fig/EmpiricalPrecipitation.png)
*Fig 3. An instance of the function showing denudation rates increases with precipitation.*

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia file=examples/denudation/empirical-parameters.jl}
#| requires: examples/denudation/empirical-parameters.jl
#| creates: docs/src/_fig/EmpiricalPrecipitation.png
#| collect: figures

module EmpiricalParamPlot
using CairoMakie

using CarboKitten
using Unitful

using CarboKitten.Components.EmpiricalDenudation: empirical_denudation
using CarboKitten.Components.Denudation: slope_kernel
using CarboKitten.Components.Common: in_units_of

const slope = 30

function main()
    precip = collect(0.4:0.01:2.0) .*u"m/yr"

    result = Vector{typeof(1.0u"m/yr")}(undef, size(precip))

    for i in eachindex(precip)
        result[i] = empirical_denudation(precip[i], slope)
    end

    fig = Figure()
    ax = Axis(fig[1,1], xlabel="Precipitation (m/yr)", ylabel="Denudation rates (m/Myr)")
    lines!(ax, precip|>in_units_of(u"m/yr"), result|>in_units_of(u"m/Myr"))
    save("docs/src/_fig/EmpiricalPrecipitation.png" ,fig)
end

end

EmpiricalParamPlot.main()
```
```@raw html
</details>
```

Note that this mode only considers the destruction of mass and does not apply any redistribution of mass.

## Implementation

``` {.julia file=src/Components/EmpiricalDenudation.jl}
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

<<empirical-denudation>>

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
```

## Example 

As with the example for the `ChemicalDissolution` type, to use the `EmpiricalDenudation` type, we compose an `Input` and `Facies` record from the Model we wish to use (`ALCAP`) and the chosen denudation type (`EmpiricalDenudation`):

```{.julia #empirical-example}
const EMP_INPUT = record_type(:Input, ALCAP, EmpiricalDenudation)
const EMP_Facies = record_type(:Facies, ALCAP, EmpiricalDenudation)
```

The rest of the example is then very similar to before, the empirical model requires no additional `Facies` parameters and only the `precip` parameter in the `Input`, so we can construct the input and run the model in the usual way:
```{.julia .task file=examples/model/denudation_coupled/empirical_run.jl}
#| requires: src/Models/ALCAP.jl
#| creates: data/output/empirical_denudation.h5

module Script


using Unitful
using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: EmpiricalDenudation
using CarboKitten.Production

using CarboKitten: Box, TimeProperties, OutputSpec, run_model, Model

<<empirical-example>>

const FACIES = [
    EMP_Facies(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr"
        ),
    EMP_Facies(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr"
        ),
    EMP_Facies(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr"
        )
]

const PATH = "data/output"
const TAG = "empirical_denudation"

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

const INPUT = EMP_INPUT(
        tag=TAG,
        box=Box{Coast}(grid_size=(100, 50), phys_scale=150.0u"m"),
        time=TimeProperties(
            Δt=0.0002u"Myr",
            steps=5000),
        output=Dict(
            :topography => OutputSpec(slice=(:,:), write_interval=10),
            :profile => OutputSpec(slice=(:, 25), write_interval=1)),
        ca_interval=1,
        initial_topography=(x, y) -> -x / 300.0,
        sea_level=t -> AMPLITUDE * sin(2π * t / PERIOD),
        subsidence_rate=20.0u"m/Myr",
        disintegration_rate=500.0u"m/Myr",
        insolation=400.0u"W/m^2",
        sediment_buffer_size=50,
        depositional_resolution=0.5u"m",
        lithification_time=100.0u"yr",
        facies=FACIES,
        precip=1.0u"m/yr"
    )

function main()
    run_model(Model{ALCAP}, INPUT, "$(PATH)/$(TAG).h5")
end
end

Script.main()

```


The results of this example are shown here in the barrel plot and summary shown below.  We can clearly see the sediments were removed as their thickness decreases with each regression cycle.

![Empirical example barrel plot](../fig/empirical_denudation_barrel_location_25.png)

![Empirical summary plot](../fig/empirical_denudation_summary.png)

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/model/denudation_coupled/empirical_plot.jl}
#| creates: docs/src/_fig/empirical_denudation_summary.png
#|          docs/src/_fig/empirical_denudation_barrel_location_25.png
#| requires: data/output/empirical_denudation.h5
#|           examples/model/denudation_coupled/denudation_plot.jl
#| collect: figures

using CairoMakie
using CarboKitten.Visualization: summary_plot
using CarboKitten.Export: read_slice

using Unitful

include("denudation_plot.jl")
using .DenudationPlot: plot_barrel


const den_type = "empirical_denudation"
const save_path = "docs/src/_fig"

const HDF5_file = "data/output/$(den_type).h5"

header, data = read_slice(HDF5_file, :profile)

const location = 25

save("$(save_path)/$(den_type)_barrel_location_$(location).png", plot_barrel(header, data, location))
save("docs/src/_fig/$(den_type)_summary.png", summary_plot(HDF5_file))

```
```@raw html
</details>
```

## Tests

The following test sets up a simple model state and verifies that the denudation rate is higher for higher precipitation:

```{.julia file=test/Components/EmpiricalDenudationSpec.jl}
module EmpiricalDenudationSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: EmpiricalDenudation
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: slope_function, denudation, redistribution


@testset "Components/EmpiricalDendudation" begin 
    INPUT = record_type(:Input, ALCAP, EmpiricalDenudation)
    FACIES = record_type(:Facies, ALCAP, EmpiricalDenudation)

    test_facies = [
            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"
            )
        ]

    emp_test_input(sea_level; precip = 1.0u"m/yr") = 
                    INPUT(
                        tag="den_test",
                        box=Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km"),
                        time=TimeProperties(
                            Δt = 200.0u"yr",
                            steps = 10),
                        output=Dict(:profile => OutputSpec(slice=(:, 2), write_interval=1)),
                        ca_interval=1,
                        initial_topography=(x,y) -> -15.0u"m",
                        sea_level=sea_level, 
                        subsidence_rate=0.0u"m/Myr",
                        facies=test_facies,
                        insolation=400.0u"W/m^2",
                        precip=precip)

    @testset "EmpiricalDissolution" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        HIGH_precip = emp_test_input(water_depth)
        LOW_precip = emp_test_input(water_depth, precip=0.8u"m/yr")

        STATE_HP = ALCAP.initial_state(HIGH_precip)
        denudation_mass_HP = denudation(HIGH_precip)(STATE_HP, water_depth)

        STATE_LP = ALCAP.initial_state(LOW_precip)
        denudation_mass_LP = denudation(LOW_precip)(STATE_LP, water_depth)

        @test sum(denudation_mass_LP) < sum(denudation_mass_HP)

    end
end

end

```
