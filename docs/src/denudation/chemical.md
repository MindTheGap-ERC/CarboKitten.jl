# Chemical dissolution

```component-dag
CarboKitten.Components.ChemicalDissolution
```

## Example usage

The main [Denudation](denudation.md#how-to-use) section shows an example usage of the `ChemicalDissolution` model.  It adds the following parameters to the `Input` struct:
- `precip`: precipitation in m/yr
- `temp`: Temperature in K
- `pco2`: CO2 
- `reactionrate`:

It also adds the following parameters to the `Facies` struct:
- `transport_coefficient`:
- `reactive_surface`:
- `infiltration_coefficient`:

The barrel plot shows the result of the example script:
![Chemical Dissolution example barrel plot](../fig/chemical_dissolution_barrel_location_25.png)

We can clearly see the sediments were removed as the thickness of sediments decrease at each regression cycle.

## Rationale

The details could be found in paper by [Kaufmann2001](@cite).

Limestone is made of $CaCO_3$, and it is easily dissolved. Limestone's dissolution mainly depends on precipitation (rainfall) and temperature. The paper used equation 1 to quantify this process.

$$\frac{dh}{dt} = 0.001\ \kappa_c\ {{q_i} \over {A_i}}$$

Herein $dh/dt$ is the chemical weathering rate and the unit is in m/s.
Other parameters are defined as: $q_i$ is the discharge of water at a certain cell. $A_i$ is the surface area of the cell. If we assume there would be no surface water on land, $q_i$ reduces to precipitation – evaporation. For example, we can set it to 400 mm/y for demonstration purposes. Therefore equation 1 could be reduced to Equation 2.

$$\frac{dh}{dt} = 0.001\ \kappa_c\  I$$

Where $I$ is runoff (mm/yr). The parameter $\kappa_c$ is dimensionless and should be described by equation 3:

$$\kappa_c = 40\times 1000\ \frac{[Ca^{2+}]_{eq}}{\rho}$$

Parameter ρ is the density of calcite, and we choose 2700 $kg/m^3$ here for the default value. $[Ca^{2+}]_{eq}$ is defined in equation 4:

$$[Ca^{2+}]_{eq} = {{(PCO_2\ (K_1\ K_C\ K_H)} \over {(4\ K_2\times \gamma Ca\ (\gamma HCO_3)^2)^{(1/3)}}}$$

Mass balance coefficients $K_1$, $K_2$, $K_C$, $K_H$ depend on temperature. $_PCO_2$ is assumed to be between $10^{-1.5} ATM$ to $10^{-3.5} ATM$.

Other parameters can be found in the following table by [Kaufmann2001](@cite).

| Parameter                 | Description              | Unit                  | Value                                                                      |
|-----------------|-----------------|-----------------|----------------------|
| *T*                       | Absolute temperature     | \[°K\]                | Tc + 273.16                                                                |
| *I*                       | Ion activity             | \[-\]                 | 0.1                                                                        |
| $A^*$                     | Debye-Hückel coefficient | \[-\]                 | $-0.4883 + 8.074 \times 10^{-4}T_c$                                             |
| $B^*$                     | Debye-Hückel coefficient | \[-\]                 | $-0.3241 + 1.600 \times 10^{-4}T_c$                                             |
| $log \gamma Ca\dagger$    | Activity coefficient     | \[-\]                 | $-4A\sqrt{I}(1 + 5.0 x 10^{-8}B\sqrt{I})$                                  |
| $log \gamma HCO_3\dagger$ | Activity coefficient     | \[-\]                 | $-1A\sqrt{I}/(1 + 5.4 x 10^{-8}B\sqrt{I})$                                 |
| $log K_1\ddagger$         | Mass balance coefficient | \[ $mol L^{-1}$ \]         | $-356.3094 - 0.06091964T + 21834.37/T + 126.8339logT - 1684915/T^2$ |
| $log K_2\ddagger$         | Mass balance coefficient | \[ $mol L^{-1}$ \]         | $-107.8871 - 0.03252849T + 5151.79/T + 38.92561logT - 563713.9/T^2$ |
| $log K_c\ddagger$         | Mass balance coefficient | \[ $mol^2 L^{-2}$ \]      | $-171.9065 - 0.077993T + 2839.319/T + 71.595logT$                      |
| $log K_H\ddagger$         | Mass balance coefficient | \[ $mol L^{-1} atm^{-1}$ \] | $108.3865 + 0.01985076T - 6919.53/T - 40.45154logT + 669365/T^2$    |

These parameters are calculated from temperature using the `karst_denudation_parameters` function:

``` {.julia #karst-parameter-function}
function karst_denudation_parameters(temp)
    A = -0.4883 + 8.074 * 0.0001 * (temp/u"K" - 273.0)
    B = -0.3241 + 1.6 * 0.0001 * (temp/u"K" - 273.0)
    IA = 0.1 # ion activity
    # M is mol/L
    (K1=10^(-356.3094 - (0.06091964u"K^-1" * temp) + (21834.37u"K" / temp) + (126.8339 * log10(temp/u"K")) - (1684915u"K^2" / (temp^2)))*u"M",
        K2=10^(-107.881 - 0.03252849u"K^-1" * temp + 5151.79u"K"  / temp + 38.92561 * log10(temp/u"K") - 563713.9u"K^2"/ (temp^2))*u"M",
        KC=10^(-171.9065 - 0.077993u"K^-1" * temp + 2839.319u"K" / temp + 71.595 * log10(temp/u"K"))*u"M^2",
        KH=10^(108.3865 + 0.01985076u"K^-1" * temp - 6919.53u"K" / temp - 40.4515 * log10(temp/u"K") + 669365u"K^2"  / (temp^2))*u"M/atm",
        activity_Ca=10^(-4A * sqrt(IA) / (1 + 10^(-8) * B * sqrt(IA))),
        activity_Alk=10^(-A * sqrt(IA) / (1 + 5.4 * 10^(-8) * B * sqrt(IA))))
end
```
The output of this function for the $K_H$ parameter is plotted below for a range of input temperatures

![KH as function of temperature](../fig/KHTemp.png)

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/denudation/dissolution-parameters.jl}
#| requires: examples/denudation/dissolution-parameters.jl
#| creates:
#|   - docs/src/_fig/KHTemp.png
#|   - docs/src/_fig/Equilibrium_Concs.png
#|   - docs/src/_fig/DissolutionExample.png
#| collect: figures

module DissolutionParameters
using CairoMakie
using Unitful
using CarboKitten.Components.ChemicalDissolution: equilibrium, dissolution, karst_denudation_parameters, Facies, Input
using CarboKitten: Box, Periodic
using CarboKitten.Components.Common: in_units_of


const BOX = Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km")


const FACIES = Facies(infiltration_coefficient = 0.5,
mass_density = 2.73u"kg/m^3",
reactive_surface = 1000u"m^2/m^3")

const DIS = Input(temp = 285.0u"K",
precip  = 1.0u"m/yr",
pco2 = 10^(-1.5)*u"atm",
reactionrate = 0.1u"m/yr")


const WD = -10 .* [ 0.0663001  0.115606  0.646196
0.601523   0.130196  0.390821
0.864734   0.902935  0.670354] .*u"m"

function main()
    temp = collect(293:0.5:303) .* u"K"

    Para_result = [karst_denudation_parameters(t) for t in temp]
    Para_result_KH = [x.KH for x in Para_result]


    Eq_result = [equilibrium(t, DIS.pco2, DIS.precip, FACIES) for t in temp]
    Eq_result_concs = [x.concentration for x in Eq_result]

    Dis_result = [dissolution(t, DIS.precip, DIS.pco2, DIS.reactionrate, WD[1],FACIES) for t in temp]


    Dis_result_wd = [dissolution(temp[1], DIS.precip, DIS.pco2, DIS.reactionrate, wd, FACIES) for wd in WD]


    fig1 = Figure()
    ax1 = Axis(fig1[1,1],xlabel="Temp (K)", ylabel=" concentration (mol/L)")
    lines!(ax1,temp|>in_units_of(u"K"), Eq_result_concs|>in_units_of(u"M"))
    save("docs/src/_fig/Equilibrium_Concs.png",fig1)

    fig2 = Figure()
    ax2 = Axis(fig2[1,1],xlabel="Temp (K)", ylabel="KH")
    lines!(ax2,temp|>in_units_of(u"K"),Para_result_KH|>in_units_of(u"M/atm"))
    save("docs/src/_fig/KHTemp.png",fig2)

    fig3 = Figure()
    ax3 = Axis(fig3[1,1],xlabel="Temp (K)", ylabel="Denudation rates (m/Myr)")
    lines!(ax3,temp|>in_units_of(u"K"),Dis_result|>in_units_of(u"m/Myr"))

    ax4 = Axis(fig3[1,2],xlabel="Water Depth (m)", ylabel="Denudation rates (m/Myr)")
    scatter!(ax4, reshape(WD|>in_units_of(u"m"),9), reshape(Dis_result_wd|>in_units_of(u"m/Myr"),9))
    fig3
    save("docs/src/_fig/DissolutionExample.png",fig3)
end
end

DissolutionParameters.main()
```
```@raw html
</details>
```

The $[Ca^{2+}]_{eq}$ parameter is calculated from temperature using the ```equilibrium``` function:

``` {.julia #karst-equilibrium-function}
function equilibrium(temp, pco2, precip, facies)
    p = karst_denudation_parameters(temp)
    mass_density = facies.mass_density
    eq_c = (pco2 .* (p.K1 * p.KC * p.KH) ./ (4 * p.K2 * p.activity_Ca .* (p.activity_Alk)^2)) .^ (1 / 3)
    eq_d = precip .* facies.infiltration_coefficient * 40u"kg/m^3/M" * 1000 .* eq_c ./ mass_density |> u"m/Myr"
    (concentration=eq_c, denudation=eq_d)
end
```
The values of $[Ca^{2+}]_{eq}$ are calculated in ```equilibrium``` for a range of temperatures:
![KH as function of temperature](../fig/Equilibrium_Concs.png)

The above discussion is true only if the percolated fluid is saturated (in terms of Ca) when leaving the platform. However, in some cases, the fluid is not saturated when they leave the platform, the dissolved amount is thus lower than the scenario described above.

The following articles describe this: [gabrovsek_concepts_2009](@cite) and [kaufmann_calcite_2007](@cite)

Ideally, a reactive transport model (RTMs) is sufficiently accurate to solve this prolem, but employing RTMs needs more computational resources. So herein, the author simplify the process and assumed the dissolution rates of rocks depend on the depth. This is a reasonable assumption, because the deeper the solution penetrates, the more concentrated it becomes. This assumption does not consider diffusion in this chapter.

The dissolution rate of carbonate follows linear rate laws of:

$$F = \alpha (c_{eq}-c(z))$$

The rate law is a common expression way to describe the kinetics of certain chemical reactions [see Rate Laws](https://en.wikipedia.org/wiki/Rate_equation).

$F$ is the dissolution rate, $\alpha$ is constant (kinetic co-efficient), $c_{eq}$ is the concentration in fluid when equilibrium is reached (i.e., no more dissolution, which is $[Ca^{2+}]_{eq}$ in Chapter 1), $c(z)$ is the current concentrationion at depth $z$ in the fluid. This equation then expands to

$$I\ {\rm d}c = \alpha (c_{eq}-c(z)) L\ {\rm d}z$$

This equation employs mass balance and indicates that the concentration increase in the infiltrated water equals the dissolution of rocks in the thickness of $dz$. $L$ is the specific length of fractures/porosities (units: $m/m^2$). I.e., this term defines the relative reactive surface of the subsurface rocks, or how much surface is actually undergoing dissolution. This parameter is difficult to obtain in the fields but feel free to adjust it to see how the results would change. 

However, to solve this equation we still need to know $c(z)$.

If assuming the initial percolating water has $c(0) = 0$, then we could get the following equation (as $c$ is related to depth):

$$c(z) = c_{eq}\ (1 - e^{(-z/\lambda)})$$

Herein, $ \lambda = {{I} \over {\alpha L}} $.

Therefore,

$$D_{\rm average} = (I\times \frac{c_{eq}}{\rho})\ (1 – (\frac{\lambda}{z_0})\ (1 – e^{(\frac{-z_0}{\lambda})}))$$

α used in the default setting are $\alpha = 2·10^{−6}$ or $3.5·10^{−7}$ cm/s (for temp at 298K). This is indeed a controversial parameter. Please feel free to try different values and see what happens.

These equations are implemented as ```dissolution``` function:

``` {.julia #karst-dissolution-function}
function dissolution(temp, precip, pco2, alpha, water_depth, facies)
    reactive_surface =  facies.reactive_surface
    # what is the factor 100 for?  is is conversion m to cm?
    λ = precip * 100 .* facies.infiltration_coefficient ./ (alpha .* reactive_surface)
    eq = equilibrium(temp, pco2, precip, facies) # pass ceq Deq from the last function
    eq.denudation .* (1 - (λ ./ -water_depth) .* (1 - exp.(water_depth ./ λ)))
end
```
The dedudation rates calculated from this function for varying temperature and water depth are plotted here:

![Dissolution as function of temperature and water depth](../fig/DissolutionExample.png)

## Implementation

``` {.julia file=src/Components/ChemicalDissolution.jl}
@component module ChemicalDissolution
@mixin Boxes, FaciesBase, WaterDepth
@implements AbstractDenudation

using ..Common
using ...Denudation: AbstractDenudation
import ...Denudation: denudator, redistributor
using ..Denudation: dominant_facies
import ..Common: write_header

using CarboKitten: Box


using Unitful

@kwdef struct Input <: InputPart
    temp::typeof(1.0u"K")
    precip::typeof(1.0u"m/yr")
    pco2::typeof(1.0u"atm")
    reactionrate::typeof(1.0u"m/yr")
    peek_depth::Float64 = 2.0 # should this be just the height above SL of rock?
end

@kwdef struct Facies <: FaciesPart
    reactive_surface::typeof(1.0u"m^2/m^3") #reactive surface
    mass_density::typeof(1.0u"kg/m^3") #density of different carb factory
    infiltration_coefficient::Float64 #infiltration coeff
end

<<karst-parameter-function>>

#calculate ceq and Deq, Kaufman 2002
<<karst-equilibrium-function>>

<<karst-dissolution-function>>

function denudator(input::Input, dt, box, facies)
    temp = input.temp
    precip = input.precip
    pco2 = input.pco2
    reactionrate = input.reactionrate
    peek_depth = input.peek_depth
    denudation_rate = zeros(typeof(1.0u"m/Myr"), box.grid_size...)

    # we should do the karst_params and most of the equilibrium calc out here
    # they don't depend on anything that changes in time?

    return function(state::AbstractState, water_depth)
        for idx in CartesianIndices(state.sediment_thickness)
            # only apply denudation if exposed and sediment is present
            if water_depth[idx] <= 0.0u"m" && state.sediment_thickness[idx] > 0.0u"m"
                f = dominant_facies(state, idx, peek_depth)
                denudation_rate[idx] = dissolution(temp, precip, pco2, reactionrate, water_depth[idx], facies[f])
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
    set_attribute(output, "temp", input.temp |> in_units_of(u"K"))
    set_attribute(output, "precip", input.precip |> in_units_of(u"m/yr"))
    set_attribute(output, "pco2", input.pco2 |> in_units_of(u"atm"))
    set_attribute(output, "reactionrate", input.reactionrate |> in_units_of(u"m/yr"))

    # and the facies part
    for (i, f) in enumerate(input.facies)
        set_attribute(output, "facies$(i)/reactive_surface", f.reactive_surface |> in_units_of(u"m^2/m^3"))
        set_attribute(output, "facies$(i)/mass_density", f.mass_density|> in_units_of(u"kg/m^3"))
        set_attribute(output, "facies$(i)/infiltration_coefficient", f.infiltration_coefficient)
    end
end

end
```

### Tests

The following test sets up a simple model state and verifies that the denudation rate is higher for a higher CO2 concentration:

```{.julia file=test/Components/ChemicalDissolutionSpec.jl}
module ChemicalDissolutionSpec

using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common: record_type
using CarboKitten.Components: ChemicalDissolution
using CarboKitten.Production: NoProduction
using CarboKitten.Components.Denudation: slope_function, denudation, redistribution


@testset "Components/ChemicalDissolution" begin 
    # select the ChemicalDissolution component
    INPUT = record_type(:Input, ALCAP, ChemicalDissolution)
    FACIES = record_type(:Facies, ALCAP, ChemicalDissolution)

    test_facies = [
            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient=50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"),

            FACIES(viability_range = (4, 10),
            activation_range = (6, 10),
            production = NoProduction(),
            transport_coefficient= 50u"m/yr",
            reactive_surface = 1000u"m^2/m^3",
            mass_density = 2730u"kg/m^3",
            infiltration_coefficient= 0.5,
            initial_sediment=2.0u"m"
            )
        ]

    diss_test_input(sea_level; temp = 293.0u"K", precip = 1.0u"m/yr",
                    pco2 = 10^(-1.5)*u"atm",reactionrate = 2e-3u"m/yr") = 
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
                        temp=temp,
                        precip=precip,
                        pco2=pco2,
                        reactionrate=reactionrate)

    @testset "Dissolution CO2" begin

        water_depth = -100 .* [ 0.989943  0.48076   0.518983  0.997996   0.895681;
                        0.872733  0.208779  0.882917  0.550494   0.674066;
                        0.57987   0.619433  0.769506  0.593786   0.856186;
                        0.407728  0.469545  0.896348  0.473817   0.797112;
                        0.610194  0.921632  0.322729  0.0103646  0.691191].*u"m"

        water_depth_flat = -0.5 .* ones(5,5) .* u"m"

        # create test inputs
        HIGH_CO2 = diss_test_input(water_depth)
        LOW_CO2 = diss_test_input(water_depth, pco2=10^(-2.5)*u"atm")

        STATE_HCO2 = ALCAP.initial_state(HIGH_CO2)
        denudation_mass_HCO2 = denudation(HIGH_CO2)(STATE_HCO2, water_depth)

        STATE_LCO2 = ALCAP.initial_state(LOW_CO2)
        denudation_mass_LCO2 = denudation(LOW_CO2)(STATE_LCO2, water_depth)

        @test sum(denudation_mass_HCO2) > sum(denudation_mass_LCO2)


    end
end

end
```

