# Model with CA, Production and Active Layer transport (ALCAP)

The following **S**edimentation model includes the Burgess 2013 **C**ellular **A**utomaton, Bosscher & Schlager 1992 **P**roduction curves and an **A**ctive **L**ayer transport model, based on Paola 1992, henceforth ALCAP.

![Result from alternative input](../fig/alcaps-alternative.png)

## Example Input

The following is a complete example input.

``` {.julia #alcap-example-input}
const TAG = "alcap-example"

const FACIES = [
    ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = BenthicProduction(
            maximum_growth_rate=500u"m/Myr",
            extinction_coefficient=0.8u"m^-1",
            saturation_intensity=60u"W/m^2"),
        transport_coefficient=50.0u"m/yr",
        name="euphotic"),
    ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = BenthicProduction(
            maximum_growth_rate=400u"m/Myr",
            extinction_coefficient=0.1u"m^-1",
            saturation_intensity=60u"W/m^2"),
        transport_coefficient=25.0u"m/yr",
        name="oligophotic"),
    ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = BenthicProduction(
            maximum_growth_rate=100u"m/Myr",
            extinction_coefficient=0.005u"m^-1",
            saturation_intensity=60u"W/m^2"),
        transport_coefficient=12.5u"m/yr",
        name="aphotic")
]

const PERIOD = 0.2u"Myr"
const AMPLITUDE = 4.0u"m"

const INPUT = ALCAP.Input(
    tag="$TAG",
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
    subsidence_rate=50.0u"m/Myr",
    disintegration_rate=50.0u"m/Myr",
    lithification_time=100.0u"yr",
    insolation=400.0u"W/m^2",
    sediment_buffer_size=50,
    depositional_resolution=0.5u"m",
    facies=FACIES)
```

``` {.julia .task file=examples/model/alcap/run.jl}
#| requires: src/Models/ALCAP.jl
#| creates: data/output/alcap-example.h5

module Script

using Unitful
using CarboKitten
using CarboKitten.Export: read_slice, data_export, CSV

const PATH = "data/output"

<<alcap-example-input>>

function main()
    run_model(Model{ALCAP}, INPUT, "$(PATH)/$(TAG).h5")
    header, profile = read_slice("$(PATH)/$(TAG).h5", :profile)
    columns = [profile[i] for i in 10:20:70]
    data_export(
        CSV(:sediment_accumulation_curve => "$(PATH)/$(TAG)_sac.csv",
            :age_depth_model => "$(PATH)/$(TAG)_adm.csv",
            :stratigraphic_column => "$(PATH)/$(TAG)_sc.csv",
            :water_depth => "$(PATH)/$(TAG)_wd.csv",
            :metadata => "$(PATH)/$(TAG).toml"),
         header,
         columns)
end

end

Script.main()
```

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/model/alcap/plot.jl}
#| creates: docs/src/_fig/alcaps-alternative.png
#| requires: data/output/alcap-example.h5
#| collect: figures

using GLMakie
using CarboKitten.Visualization

GLMakie.activate!()

save("docs/src/_fig/alcaps-alternative.png", summary_plot("data/output/alcap-example.h5"))
```

```@raw html
</details>
```

## Modular Implementation

```component-dag
CarboKitten.Models.ALCAP
```

``` {.julia file=src/Models/ALCAP/Example.jl}
module Example

using Unitful
using ..ALCAP: ALCAP
using CarboKitten.Production: BenthicProduction
using CarboKitten: Box, Coast, TimeProperties
using CarboKitten: OutputSpec

<<alcap-example-input>>

end
```

``` {.julia file=src/Models/ALCAP.jl}
module ALCAP
import ModuleMixins.Procedural: requires
import ..Tag, ..Output, ..CAProduction, ..CAFeedback, ..ActiveLayer, ..InitialSediment, ..Denudation, ..Diagnostics

using ..Common
using ..FaciesBase: n_facies
using ..SedimentBuffer: push_sediment, pop_sediment
using ..ActiveLayer: lithification_factor
using ..Denudation: denudation, redistribution
import ..CellularAutomaton
using ..CAProduction: production
using ..TimeIntegration
using ..WaterDepth
using ...Output: Frame

# The model composes the records of its components. These are defined in the
# model module itself, so `requires` is defined first, instead of using
# `@component`, which defines it at the end of the module.
requires(::Val{ALCAP}) = (Tag, Output, CAProduction, CAFeedback, ActiveLayer, InitialSediment, Denudation, Diagnostics)
const Input = record_type(:Input, ALCAP)
const State = record_type(:State, ALCAP)
const Facies = record_type(:Facies, ALCAP)

export Input, Facies, BenthicProduction, PelagicProduction

# The state is composed of the same components as the input, so ALCAP can also
# run with, for instance, `record_type(:Input, ALCAP, CircularSedimentBuffer)`.
initial_state(input::AbstractInput) = Common.initial_state(input)

function initial_frame(input::AbstractInput)
    dep = stack(InitialSediment.initial_sediment(input.box, f) for f in input.facies; dims=1)
    return Frame(production=zeros(Sediment,size(dep)),
                  disintegration=zeros(Sediment,size(dep)),
                  deposition=dep)
end

function step!(input::AbstractInput)
    step_ca! = CellularAutomaton.step!(input)
    subside! = subsider(input)
    disintegrate! = ActiveLayer.disintegrator(input)
    produce = production(input)
    kill_unproductivity! = CAFeedback.ca_feedback(input)
    transport! = ActiveLayer.transporter(input)
    denudate = denudation(input)
    redistribute = redistribution(input)
    local_water_depth = water_depth(input)
    na = [CartesianIndex()]
    pf = lithification_factor(input)
    deposit = Array{Amount, 3}(undef, n_facies(input), input.box.grid_size...)
    dtf = input.disintegration_transfer
    debug = input.diagnostics
    push! = push_sediment(input)
    pop! = pop_sediment(input)

    denuded_sediment = Array{Amount, 3}(undef, n_facies(input), input.box.grid_size...)

    function (state::AbstractState)
        if debug
            @debug "step: " state.step
            @debug "   current active layer ambitus: " extrema(state.active_layer)
        end

        if mod(state.step, input.ca_interval) == 0
            step_ca!(state)
        end

        wd = local_water_depth(state)
        p = produce(state, wd)
        kill_unproductivity!(state.ca, p)
        d = disintegrate!(state)

        state.active_layer .+= p
        state.active_layer .+= dtf(d)

        if debug
            @debug "   post-production ambitus: " extrema(state.active_layer)
        end

        transport!(state)

        if debug
            @debug "   post-transport ambitus: " extrema(state.active_layer)
        end

        deposit .= pf .* state.active_layer
        push!(state, deposit)
        state.active_layer .-= deposit

        # subaerial: denudation and redistribution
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

include("ALCAP/Example.jl")

end
```

## Allocations

The step function preallocates all of its buffers, so running a step should not allocate memory proportional to the grid size. This matters for performance in general, and in particular for multi-threading, since garbage collection pauses all threads. The few bytes that remain are small view headers, independent of the grid size.

``` {.julia file=test/Models/ALCAPSpec.jl}
module ALCAPSpec

using Test
using CarboKitten
using CarboKitten.Models: ALCAP

@testset "Models/ALCAP/allocations" begin
    input = ALCAP.Example.INPUT
    state = ALCAP.initial_state(input)
    step! = ALCAP.step!(input)
    for _ in 1:5
        step!(state)
    end
    @test (@allocated step!(state)) < 1024
end

end
```

## API

```@autodocs
Modules = [CarboKitten.Models.ALCAP]
```
