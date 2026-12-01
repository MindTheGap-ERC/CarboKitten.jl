# Denudation

Denudation can be applied according to three approaches: modelling physical erosion, modelling chemical dissolution and estimating total denudation rates based on chlorine (Cl) isotope data.

1. [Physical Erosion](physical_erosion.md)
2. [Chemical Dissolution](chemical.md)
3. [Empirical Denudation](empirical.md)

## How to use?

In CarboKitten, you choose which type of the three approaches you apply. Please see the examples to do this.

In the `examples/model/denudation_coupled/` folder of the repository, you find `dissolution_run.jl`, `empirical_run.jl`,`physical_run.jl` for chemical dissolution, empirical denudation or physical denudation, respectively. These files use the sine curve as sea level curve input. The following values of the denudation approach argument are possible:

- `NoDenudation` means no erosion and is used for debugging only.
- `Dissolution` means chemical dissolution. The default input parameters are: Temperature = 273K, precipitation = 1000 mm/yr, atmospheric $CO_2$ partial pressure = $10^{-1.5}*$ ATM, and reaction rate = 0.002 m/yr.
- `PhysicalErosion` means physical erosion and sediments redistribution. The default parameters is erodability = 0.001 m/yr.
- `EmpiricalDenudation` means total denudation calculated based on empirical relationship by Cl isotope observations. The default input parameter is: precipitation = 1000 mm/yr.

You can change your denudation approach in `const DENUDATION`.

After running the examples, it is recommended to use `denudation_plot.jl` to visualize the sediment accumulation curve and the associated stratigraphic columns. You can change two `const` in the `denudation_plot.jl` as you wish.

## Common features

There are some functions/properties that appear in several of the dendudation models.

### Slope

Both the `PhysicalErosion` and `Empirical` denudation models depend in some way on the local slope at a cell (see the sections on each of the methods for specifics).  This is calculated from the `water_depth` (as the inverse of height) in the surrounding 8 cells following the same method used in [ArcGis: how slope works](https://pro.arcgis.com/en/pro-app/latest/tool-reference/spatial-analyst/how-slope-works.htm).  The function `slope_kernel` implements this:

```{.julia #denudation-slope}
function slope_kernel(w::AbstractMatrix, cellsize)
    dzdx = (-w[1, 1] - 2 * w[2, 1] - w[3, 1] + w[1, 3] + 2 * w[2, 3] + w[3, 3]) / (8 * cellsize)
    dzdy = (-w[1, 1] - 2 * w[1, 2] - w[1, 3] + w[3, 1] + 2 * w[3, 2] + w[1, 1]) / (8 * cellsize)

    if abs(w[2, 2]) <= min.(abs.(w)...)
        return 0.0
    else
        atan(sqrt(dzdx^2 + dzdy^2)) * (180 / π)
    end
end
```

`slope_function` then returns a `stencil` operation that can then be used to apply this to the water depth array:

```{.julia #denudation-slope}
function slope_function(input::AbstractInput, box::Box{BT}) where {BT<:Boundary}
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


## Denudation Component

```{.julia file=src/Components/Denudation.jl}
@component module Denudation
    @mixin Boxes, WaterDepth, SedimentBuffer, FaciesBase
    @requires AbstractDenudation

    using ..Common
    using CarboKitten.BoundaryTrait
    using CarboKitten.Stencil: stencil
    using ...Denudation: AbstractDenudation, denudation, redistribution
    using ...SedimentBuffers: peek_sediment

    export slope_kernel, slope_function, dominant_facies

    <<denudation-slope>>

    <<denudation-dominant-facies>>

end
```


## Tests for three modes of denudation

In this module, 7 tests are implemented.

Test 1:

```julia
@test sum(denudation_mass_LOW_T) < sum(denudation_mass_HIGH_T)
```

This means that higher temperature would dissolve faster than the colder scenario. It tests the Dissolution mode.

Test2:

```julia
@test sum(denudation_mass_LOW_P) < sum(denudation_mass_HIGH_P)
```

This means more humid scenario has higher denudation rates than the arid scenario. This tests emperical denudation mode.

Test 3:

```julia
@test sum(denudation_mass_phys) > sum(denudation_mass_phys_flat)
```

This means more topography has higher denudation rates than the flatter topography. This tests physical erosion.

Test 4:

```julia
@test sum(denudation_mass_phys) ≈ sum(redistribution_mass)
```

This means in physical erosion mode, the total amount of eroded material = the total amount of redistributed material. In this case, boundary condition of 'Periodic has been used.

Test 5 to 7 are regression tests: the outputs from the module is similar to the values calculated by calculator.

## API

The denudation models all follow the same API.

```{.julia file=src/Denudation/Abstract.jl}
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
```

### No Denudation

```{.julia file=src/Denudation/NoDenudationMod.jl}
"""
    module NoDenudation

Doesn't do any denudation: used for testing purposes.
"""
module NoDenudationMod

import ..Abstract: DenudationType, denudation, redistribution
using CarboKitten: Box
using Unitful

struct NoDenudation <: DenudationType end

function denudation(box::Box, p::NoDenudation, water_depth::Any, slope, facies, state)
    return nothing
end

function redistribution(box::Box, p::NoDenudation, denudation_mass, water_depth)
    return nothing
end

end
```
