# Physical erosion and sediment redistribution

```component-dag
CarboKitten.Components.PhysicalErosion
```

## Rationale

This approach not only considers the amount of materials that have been physically removed, but also how the eroded materials are being distributed to the neighboring regions depending on slopes on each direction. 

## Physical erosion

The equations used to estimate how much material could one cell provide to the neighboring topographically lower cells is described below. The equation is found in [tucker_channel-hillslope_2001](@cite). We choose this equation mainly because it specifically deals with bedrock substrates instead of loose sediments. In the equation, $k_v$ is erodibility, and the default value is 0.0023 according to the paper. $(1 - I_f)$ indicates run-off generated in one cell and slope is the slope calculated based on [ArcGis: how slope works](https://pro.arcgis.com/en/pro-app/latest/tool-reference/spatial-analyst/how-slope-works.htm). Note that the algorithms to calculate slope does not work on enclosed depressions.

$$D_{phys} = -k_v \times (1 - I_f)^{1/3} |\nabla h|^{2/3}$$

This equation for the physical dedundation rate, $D_{phys}$ is implemented in  code as follows:
``` {.julia #physical-erosion}
function physical_erosion(slope::Real, inf::Real, erodibility::Unitful.Velocity)
    erodibility .* (1 - inf) .^ (1 / 3) .* slope .^ (2 / 3) # returns in m/yr! Should erodibility be in m/Myr instead??
end
```
and the output of this function for a range of slope angles is plotted here:

![Erodability as function of slope](../fig/PhysicalSlope.png)

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/denudation/physical-parameters.jl}
#| requires: examples/denudation/physical-parameters.jl
#| creates: docs/src/_fig/PhysicalSlope.png
#| collect: figures
module PhysicalParameters

using CairoMakie
using Unitful
using CarboKitten.Components.PhysicalErosion: physical_erosion
using CarboKitten.Components.Common: in_units_of

const inf = 0.5
const erodibility = 0.0025u"m/yr"

function main()
    SLOPE = collect(1:0.2:30)

    DEN_MASS = [physical_erosion(s, inf, erodibility) for s in SLOPE]

    fig = Figure()
    ax = Axis(fig[1,1], xlabel="Slope (degrees)", ylabel="Denudation rates (m/Myr)")
    lines!(ax, SLOPE, DEN_MASS|>in_units_of(u"m/Myr"))
    save("docs/src/_fig/PhysicalSlope.png", fig)
end
end

PhysicalParameters.main()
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
            else
                denudation_rate[idx] = 0.0u"m/Myr"
            end
        end
        return denudation_rate.*dt
    end
end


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

## Example

As with the example for the `ChemicalDissolution` type, to use the `PhysicalErosion` type, we compose an `Input` and `Facies` record from the Model we wish to use (`ALCAP`) and the chosen denudation type (`PhysicalErosion`):

```{.julia #phys-example}
const PE_INPUT = record_type(:Input, ALCAP, PhysicalErosion)
const PE_Facies = record_type(:Facies, ALCAP, PhysicalErosion)
```

We then construct our input and run the model as usual, the physical denudation type requires the additional `Facies` parameters `infiltration_coefficient` and `erodibility` but no additional parameters in the `Input`:
```{.julia .task file=examples/model/denudation_coupled/physical_run.jl}
#| requires: src/Models/ALCAP.jl
#| creates: data/output/physical_erosion.h5

module Script

using Unitful
using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: PhysicalErosion
using CarboKitten.Production

<<phys-example>>


const FACIES = [
    PE_Facies(
        production=Production.EXAMPLE[:euphotic],
        name="euphotic",
        transport_coefficient=50.0u"m/yr",
        infiltration_coefficient=0.5,
        erodibility=0.01u"m/yr"
        ),
    PE_Facies(
        production=Production.EXAMPLE[:oligophotic],
        name="oligophotic",
        transport_coefficient=30.0u"m/yr",
        infiltration_coefficient=0.5,
        erodibility=0.01u"m/yr"
        ),
    PE_Facies(
        production=Production.EXAMPLE[:aphotic],
        name="aphotic",
        transport_coefficient=10.0u"m/yr",
        infiltration_coefficient=0.5,
        erodibility=0.01u"m/yr"
        )
]

const PATH = "data/output"
const TAG = "physical_erosion"

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 20.0u"m"

const INPUT = PE_INPUT(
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
        facies=FACIES)


function main()
    run_model(Model{ALCAP}, INPUT, "$(PATH)/$(TAG).h5")
end
end

Script.main()
```

The results of this example are shown here in the barrel plot and summary shown below.  We can clearly see the sediments were removed as their thickness decreases with each regression cycle.

![Empirical example barrel plot](../fig/physical_erosion_barrel_location_25.png)

![Empirical summary plot](../fig/physical_erosion_summary.png)

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/model/denudation_coupled/physical_plot.jl}
#| creates: docs/src/_fig/physical_erosion_summary.png
#|          docs/src/_fig/physical_erosion_barrel_location_25.png
#| requires: data/output/physical_erosion.h5
#|           examples/model/denudation_coupled/denudation_plot.jl
#| collect: figures

using CairoMakie
using CarboKitten.Visualization: summary_plot
using CarboKitten.Export: read_slice

using Unitful

include("denudation_plot.jl")
using .DenudationPlot: plot_barrel


const den_type = "physical_erosion"
const save_path = "docs/src/_fig"

const HDF5_file = "data/output/$(den_type).h5"

header, data = read_slice(HDF5_file, :profile)

const location = 25

save("$(save_path)/$(den_type)_barrel_location_$(location).png", plot_barrel(header, data, location))
save("docs/src/_fig/$(den_type)_summary.png", summary_plot(HDF5_file))
```

```
```@raw html
</details>
```

## Tests

The following tests verify that physical erosion only occurs when the slope is non-zero, and that the redistibuted mass is the same as the denuded mass (i.e. mass is conserved):

```{.julia file=test/Components/PhysicalErosionSpec.jl}
module PhysicalErosionSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type, Amount
using CarboKitten.Components.SedimentBuffer: pop_sediment
using CarboKitten.Components: PhysicalErosion
using CarboKitten.Components.PhysicalErosion: redistribution_kernel, mass_erosion, total_mass_redistribution
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: denudation, redistribution


@testset "Components/PhysicalErosion" begin

    INPUT = record_type(:Input, ALCAP, PhysicalErosion)
    FACIES = record_type(:Facies, ALCAP, PhysicalErosion)

    test_facies = [
        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr",),

        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr",),

        FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            initial_sediment=2.0u"m",
            infiltration_coefficient= 0.5,
            erodibility = 0.03u"m/yr")
    ]

    phys_test_input(sea_level) = 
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
                    insolation=400.0u"W/m^2")



    @testset "physicalErosion" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                    0.872733  0.208779  0.882917  0.550494   0.674066;
                    0.57987   0.619433  0.769506  0.593786   0.856186;
                    0.407728  0.469545  0.896348  0.473817   0.797112;
                    0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        water_depth_flat = -0.5 .* ones(5,5) .* u"m"

        INP_Slope = phys_test_input(water_depth)
        INP_flat = phys_test_input(water_depth_flat)

        STATE_slope = ALCAP.initial_state(INP_Slope)
        denudation_mass_slope = denudation(INP_Slope)(STATE_slope, water_depth)

        STATE_flat = ALCAP.initial_state(INP_flat)
        denudation_mass_flat = denudation(INP_flat)(STATE_flat, water_depth_flat)

        @test sum(denudation_mass_slope) > sum(denudation_mass_flat)
        @test sum(denudation_mass_flat) ≈ 0.0u"m"

        # redistribution
        denuded_sediment = Array{Amount, 3}(undef, 3, INP_Slope.box.grid_size...)
        denudation_mass_slope = denudation_mass_slope |>
                x -> min.(x, STATE_slope.sediment_thickness)

        pop_sediment(INP_Slope)(STATE_slope, denudation_mass_slope, denuded_sediment)
        redistribution_mass = redistribution(INP_Slope)(STATE_slope, water_depth, denuded_sediment)
        @test sum(denuded_sediment) ≈ sum(redistribution_mass)

    end

    @testset "step!_physical_erosion" begin

        input = phys_test_input(t -> -100.0u"m")

        state = ALCAP.initial_state(input)

        for j in axes(state.bathymetry, 2)
            state.bathymetry[:, j] .-= (j - 1) * 2.0u"m" + 0.1u"m" * randn()
        end
        initial_sediment = sum(state.sediment_thickness)
        initial_bedrock = state.bathymetry .- state.sediment_thickness

        test_frame = ALCAP.step!(input)(state)
        eroded = sum(test_frame.disintegration)

        @test eroded > 0.0u"m"
        @test sum(state.sediment_thickness) ≈ initial_sediment
        @test state.bathymetry .- state.sediment_thickness ≈ initial_bedrock

        # the mass should be conserved here
        @test sum(test_frame.deposition) ≈ eroded
    end

    @testset "redistribution kernel" begin
        WD = [ 0.0663001  0.115606  0.646196
               0.601523   0.130196  0.390821
               0.864734   0.902935  0.670354] .* u"m"

        WD_zeros = zeros(3,3) .* u"m"

        Redis_kernel_result = redistribution_kernel(WD, 1.0u"m")
        Redis_kernel_result_zeros = redistribution_kernel(WD_zeros, 1.0u"m")

        # test the normalization of the redist. kernel
        @test sum(Redis_kernel_result) == 1.0
        # test all zero waterdepth
        @test all(Redis_kernel_result_zeros .== zeros(3,3))

        BOX = Box{Periodic{2}}(grid_size=(3, 3), phys_scale=1.0u"km")
        DENU_MASS = 2*ones(4,4)

        # the mass redistributed around the cell should be the same as the mass loss in the cell
        @test mass_erosion(BOX, DENU_MASS, WD, CartesianIndex(2,2)) |> sum ≈ DENU_MASS[2,2]
    end

end
end

```
