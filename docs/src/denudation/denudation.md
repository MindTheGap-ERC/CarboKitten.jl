# Denudation

In CarboKitten denudation refers to the erosion of sediment above the sea level.  There are three different ways of calculating the denudation rates available:

1. [Physical Erosion](physical_erosion.md)
2. [Chemical Dissolution](chemical.md)
3. [Empirical Denudation](empirical.md)

These different methods are implemented as [Components](../components/components.md) and can be used with either the ALCAP model or the WithoutCA model.  Each of the denudation methods adds some new arguments to `Input` or `Facies` or both, see the sections on each type for a description of what each denudation type requires.

## How to use?

To demonstrate how to include denduation in a model run, here we will show an example using the `ChemicalDissolution` denudation model.

The default ALCAP model uses no denudation, to select a different denudation type, we compose the `Input` and `Facies` structs using our choice of denudation model as follows:

```{.julia #chem-diss-example}
using CarboKitten.Components.Common: record_type

const INPUT = record_type(:Input, ALCAP, ChemicalDissolution)
const FACIES = record_type(:Facies, ALCAP, ChemicalDissolution)
```

We can then set up our model in the same way as usual, but now using our newly composed `INPUT` and `FACIES` structs, instead of the default `ALCAP` ones.  For the `FACIES` the chemical dissolution denudation model requires three new facies parameters: `reactive_surface`, `mass_density` and `infiltration_coefficient`:

```{.julia #chem-diss-facies}
const example_facies = [
    FACIES(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        ),
    FACIES(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        ),
    FACIES(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr",
        reactive_surface=10.0u"m^2/m^3",
        mass_density=2730.0u"kg/m^3",
        infiltration_coefficient=0.5,
        )
]
```

It also requires four new parameters in the `INPUT` struct: `temp`, `precip`, `pco2` and `reactionrate`.  Here we also specify a sinusoidal sea level curve, so that we are likely to get periods where the platform is exposed and denudation can occur:

```{.julia #chem-diss-input}
const PATH = "data/output"
const TAG = "chemical_dissolution"

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

const example_input = INPUT(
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
        facies=example_facies,
        temp=293.0u"K",
        precip=1.0u"m/yr",
        pco2=10^(-2.5) * u"atm",
        reactionrate=2e-3u"m/yr"
    )
```

We can then run the model in the same way as the default ALCAP model:

``` {.julia .task file=examples/model/denudation_coupled/dissolution_run.jl}
#| requires: src/Models/ALCAP.jl
#| creates: data/output/chemical_dissolution.h5

module Script

using Unitful
using CarboKitten

using CarboKitten.Components: ChemicalDissolution
using CarboKitten.Production

<<chem-diss-example>>

<<chem-diss-facies>>

<<chem-diss-input>>

function main()
    run_model(Model{ALCAP}, example_input, "$(PATH)/$(TAG).h5")
end
end

Script.main()
```
We can plot a summary,

![Summary ALCAP with ChemicalDissolution](../fig/chemical_dissolution_summary.png)

and also a barrel plot, where we see the erosion of sediment at each point where the platform is exposed:

![Barrel plot ALCAP with ChemicalDissolution](../fig/chemical_dissolution_barrel_location_25.png)


```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/model/denudation_coupled/dissolution_plot.jl}
#| creates: docs/src/_fig/chemical_dissolution_summary.png
#|          docs/src/_fig/chemical_dissolution_barrel_location_25.png
#| requires: data/output/chemical_dissolution.h5
#|           examples/model/denudation_coupled/denudation_plot.jl
#| collect: figures

using CairoMakie
using CarboKitten.Visualization: summary_plot
using CarboKitten.Export: read_slice

using Unitful

include("denudation_plot.jl")
using .DenudationPlot: plot_barrel


const den_type = "chemical_dissolution"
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

Examples for the `EmpiricalDenduation` and `PhysicalErosion` denudation implementations can be found in the specific sections, the only differences with this example are the required parameters in `Input` and `Facies`.


## Denudation Component

Deundation is implemented as a role, meaning that each different type of denudation is created as a Component and must provide an implementation of the `denudator` and `redistributor` functions, which the general `Denudation` component then applies in the general `denudation` and `redistribution` functions.  The `Denudation` component also contains functions that are required by more than one of the denudation types:

### Slope

Both the `PhysicalErosion` and `Empirical` denudation models depend in some way on the local slope at a cell (see the sections on each of the methods for specifics).  This is calculated from the `water_depth` (as the inverse of height) in the surrounding 8 cells following the same method used in [ArcGis: how slope works](https://pro.arcgis.com/en/pro-app/latest/tool-reference/spatial-analyst/how-slope-works.htm).  The function `slope_kernel` implements this:

```{.julia #denudation-slope}
function slope_kernel(w::AbstractMatrix, cellsize)
    dzdx = (-w[1, 1] - 2 * w[2, 1] - w[3, 1] + w[1, 3] + 2 * w[2, 3] + w[3, 3]) / (8 * cellsize)
    dzdy = (-w[1, 1] - 2 * w[1, 2] - w[1, 3] + w[3, 1] + 2 * w[3, 2] + w[3, 3]) / (8 * cellsize)

    if abs(w[2, 2]) <= min.(abs.(w)...)
        return 0.0
    else
        atan(sqrt(dzdx^2 + dzdy^2)) * (180.0 / π)
    end
end
```

`slope_function` then returns a `stencil` operation that can then be used to apply this to the whole water depth array:

```{.julia #denudation-slope}
function slope_function(box::Box{BT}) where {BT<:Boundary}
    return stencil(typeof(1.0u"m"), Float64, BT, (3, 3), slope_kernel) 
end
```

### Dominant facies

In the `ChemicalDissolution` and `PhysicalErosion` models there are some parameters that are defined for each facies, e.g. the `infiltration_coefficient` or the `mass_density`, therefore when we apply denudation we need to know which facies is dominant in the material we are denudating, in order to use the correct facies' values for such parameters.  This is found by the `dominant_facies` function, which 'peeks' at the top of of the sediment buffer and returns the index of the most abundant facies:

```{.julia #denudation-dominant-facies}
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
```


### Implementation

```{.julia file=src/Components/Denudation.jl}
@component module Denudation
    @mixin Boxes, WaterDepth, SedimentBuffer, FaciesBase
    @requires AbstractDenudation

    using ..Common
    using CarboKitten.BoundaryTrait
    using CarboKitten.Stencil: stencil
    using ...Denudation: AbstractDenudation, denudator, redistributor
    using ...SedimentBuffers: peek_sediment

    export slope_kernel, slope_function, dominant_facies, denudation, redistribution

    <<denudation-slope>>

    <<denudation-dominant-facies>>

    function denudation(input::AbstractInput)
        return denudator(input, input.time.Δt, input.box, input.facies)
    end

    function redistribution(input::AbstractInput)
        return redistributor(input, input.box)
    end

end
```

## No Denudation

The default denudation model is `NoDenudation`, which does not apply denudation.

```{.julia file=src/Components/NoDenudation.jl}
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
```

## Tests

### Denudation Component

```{.julia file=test/Components/DenudationSpec.jl}
module DenudationSpec
using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common
using CarboKitten.Components.SedimentBuffer: push_sediment!
using CarboKitten.Components: Denudation as D
using CarboKitten.Components.Denudation: dominant_facies, slope_kernel, slope_function



@testset "Components/Denudation" begin 
    @testset "dominant_facies" begin
        state = record_type(:State, D)(
            step=0,
            bathymetry=zeros(Height, 3,3),
            sediment_thickness=zeros(Height, 3,3),
            sediment_buffer = zeros(Float64,10,3,3,3)
        )
        some_sed = zeros(Float64,3,3,3)
        some_sed[1,:,:] .+= 1.0
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 1    

        some_sed[2,:,:] .+= 2.0 
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 2

        some_sed[3,:,:] .+= 3.0 
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 3

        # if there's no maximum, takes the first index
        same_sed = ones(Float64,3,3,3)
        push_sediment!(state, same_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 1

    end

    @testset "slope_kernel" begin

        dx = 1.0u"m"

        flat = ones(3,3).*u"m"
        @test slope_kernel(flat, dx) ≈ 0.0

        cons_x = [ 5.0  4.0  3.0;
                   5.0  4.0  3.0;
                   5.0  4.0  3.0].*u"m"
        @test slope_kernel(cons_x, dx) ≈ 45.0

        cons_y = [ 5.0  5.0  5.0;
                   4.0  4.0  4.0;
                   3.0  3.0  3.0].*u"m"
        @test slope_kernel(cons_y, dx) ≈ 45.0

        cons_xy = [5.0  4.0  3.0;
                   6.0  5.0  4.0;
                   7.0  6.0  5.0].*u"m"
        @test slope_kernel(cons_xy, dx) ≈ atan(sqrt(2.0)) * (180.0 / π)

        # smaller step
        @test slope_kernel(cons_x, 0.5u"m") ≈ atan(2.0) * (180.0 / π)

        # local minimum
        loc_min = [ 5.0  5.0  6.0;
                   5.0  1.0  3.0;
                   18.0  7.0  8.0].*u"m"
        @test slope_kernel(loc_min, dx) ≈ 0.0

    end

    @testset "slope_function" begin
        test_box = Box{Periodic{2}}(grid_size=(5,5), phys_scale=1.0u"m")

        wd_flat = ones(5,5).*u"m"

        slope_fn = slope_function(test_box)
        slope = Array{Float64}(undef, test_box.grid_size...)

        slope_fn(wd_flat, slope, test_box.phys_scale)

        @test all(slope .≈ 0.0)

        wd_cons_x =[ 5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;].*u"m"

        slope_fn(wd_cons_x, slope, test_box.phys_scale)

        # edges won't be the same bc. of periodic conditions
        @test all(slope[2:end-1,2:end-1] .≈ 45.0)


    end

end

end
```

### NoDenudation Component

```{.julia file=test/Components/NoDenudationSpec.jl}
module NoDenudationSpec
using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common
using CarboKitten.Components.Denudation: denudation
using CarboKitten.Production: NoProduction

@testset "Components/NoDendudation" begin 

    test_facies = [
            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m"),

            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"),

            ALCAP.Facies(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m"
            )
        ]

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"


        test_input = ALCAP.Input(
                        tag="den_test",
                        box=Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km"),
                        time=TimeProperties(
                            Δt = 200.0u"yr",
                            steps = 10),
                        output=Dict(:profile => OutputSpec(slice=(:, 2), write_interval=1)),
                        ca_interval=1,
                        initial_topography=(x,y) -> -15.0u"m",
                        sea_level=water_depth, 
                        subsidence_rate=0.0u"m/Myr",
                        facies=test_facies,
                        insolation=400.0u"W/m^2")




        STATE = ALCAP.initial_state(test_input)
        @test isnothing(denudation(test_input)(STATE, water_depth))

end

end
```
