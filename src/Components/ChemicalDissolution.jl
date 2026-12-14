# ~/~ begin <<docs/src/denudation/chemical.md#src/Components/ChemicalDissolution.jl>>[init]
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

# ~/~ begin <<docs/src/denudation/chemical.md#karst-parameter-function>>[init]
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
# ~/~ end

#calculate ceq and Deq, Kaufman 2002
# ~/~ begin <<docs/src/denudation/chemical.md#karst-equilibrium-function>>[init]
function equilibrium(temp, pco2, precip, facies)
    p = karst_denudation_parameters(temp)
    mass_density = facies.mass_density
    eq_c = (pco2 .* (p.K1 * p.KC * p.KH) ./ (4 * p.K2 * p.activity_Ca .* (p.activity_Alk)^2)) .^ (1 / 3)
    eq_d = precip .* facies.infiltration_coefficient * 40u"kg/m^3/M" * 1000 .* eq_c ./ mass_density |> u"m/Myr"
    (concentration=eq_c, denudation=eq_d)
end
# ~/~ end

# ~/~ begin <<docs/src/denudation/chemical.md#karst-dissolution-function>>[init]
function dissolution(temp, precip, pco2, alpha, water_depth, facies)
    reactive_surface =  facies.reactive_surface
    # what is the factor 100 for?  is is conversion m to cm?
    λ = precip * 100 .* facies.infiltration_coefficient ./ (alpha .* reactive_surface)
    eq = equilibrium(temp, pco2, precip, facies) # pass ceq Deq from the last function
    eq.denudation .* (1 - (λ ./ -water_depth) .* (1 - exp.(water_depth ./ λ)))
end
# ~/~ end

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
# ~/~ end
