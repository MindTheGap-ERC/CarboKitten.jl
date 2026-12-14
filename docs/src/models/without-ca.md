# Model without CA

The following model is similar to the ALCAP model, with the exception that production is not managed by the cellular automaton, rather each facies produces in all grid cells according to their own production curves.

```component-dag
CarboKitten.Models.WithoutCA
```

``` {.julia file=src/Models/WithoutCA.jl}
module WithoutCA
import ModuleMixins.Procedural: requires
import ..Tag, ..Diagnostics, ..Output, ..Production, ..ActiveLayer, ..Denudation, ..InitialSediment

using ..Common
using ..FaciesBase: n_facies
using ..SedimentBuffer: push_sediment, pop_sediment
using ..ActiveLayer: lithification_factor
using ..Denudation: denudation, redistribution
using ..Production: uniform_production
using ..TimeIntegration
using ..WaterDepth
using ...Output: Frame

# The model composes the records of its components. These are defined in the
# model module itself, so `requires` is defined first, instead of using
# `@component`, which defines it at the end of the module.
requires(::Val{WithoutCA}) = (Tag, Diagnostics, Output, Production, ActiveLayer, Denudation, InitialSediment)
const Input = record_type(:Input, WithoutCA)
const State = record_type(:State, WithoutCA)
const Facies = record_type(:Facies, WithoutCA)

export Input, Facies

initial_state(input::AbstractInput) = Common.initial_state(input)

function initial_frame(input::AbstractInput)
    dep = stack(InitialSediment.initial_sediment(input.box, f) for f in input.facies; dims=1)
    return Frame(production=zeros(Sediment,size(dep)),
                  disintegration=zeros(Sediment,size(dep)),
                  deposition=dep)
end

function step!(input::AbstractInput)
    disintegrate! = ActiveLayer.disintegrator(input)
    transport! = ActiveLayer.transporter(input)
    produce = uniform_production(input)
    denudate = denudation(input)
    redistribute = redistribution(input)
    local_water_depth = water_depth(input)
    pf = lithification_factor(input)
    deposit = Array{Amount, 3}(undef, n_facies(input), input.box.grid_size...)
    dtf = input.disintegration_transfer
    push! = push_sediment(input)
    pop! = pop_sediment(input)
    subside! = subsider(input)

    denuded_sediment = Array{Amount, 3}(undef, n_facies(input), input.box.grid_size...)


    function (state::AbstractState)
        wd = local_water_depth(state)
        p = produce(state, wd)
        d = disintegrate!(state)

        state.active_layer .+= p
        state.active_layer .+= dtf(d)
        transport!(state)

        deposit .= pf .* state.active_layer
        push!(state, deposit)
        state.active_layer .-= deposit

        # denudation and redistribution 
        denudation_mass = denudate(state, wd)
        if denudation_mass !== nothing
            denudation_mass = denudation_mass |>
                x -> min.(x, state.sediment_thickness)
            pop!(state, denudation_mass, denuded_sediment)

            d .+= denuded_sediment

            redistribution_mass = redistribute(state, wd, denuded_sediment)
            if redistribution_mass !== nothing
                # redistribution returns a 3D facies array in meters
                push!(state, redistribution_mass)
                deposit .+= redistribution_mass
            end
        end

        subside!(state)
        state.step += 1

        return Frame(
            production=p,
            disintegration=d,
            deposition=deposit)
    end
end

end
```
