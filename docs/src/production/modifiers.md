# Production Modifiers

Instead of a separate `production_modifiers` list on `Input`, time-varying
behaviour is expressed by wrapping any production spec in `MultiplyProduction`.
This implements the modifier pattern as an `AbstractProduction -> AbstractProduction`
transformation, keeping all production logic self-contained in the facies
definition.

### `MultiplyProduction`

```julia
using CarboKitten.Production: MultiplyProduction, BenthicProduction

# Reef growth halved between 0.5 and 1.0 Myr
facies = ALCAP.Facies(
    production = MultiplyProduction(
        BenthicProduction(
            maximum_growth_rate = 500u"m/Myr",
            extinction_coefficient = 0.8u"m^-1",
            saturation_intensity = 60u"W/m^2"),
        0.5;
        t_range = (0.5u"Myr", 1.0u"Myr")))
```

Modifiers compose by nesting:

```julia
MultiplyProduction(
    MultiplyProduction(base_prod, 0.5; t_range=(0u"Myr", 0.3u"Myr")),
    2.0;
    t_range=(0.8u"Myr", 1.0u"Myr"))
```

Parameters:

- `base` — any `AbstractProduction` to wrap.
- `factor::Float64` — multiplicative scaling factor.
- `t_range` — `:` (always active) or a `(t_lo, t_hi)` tuple in time units.

`MultiplyProduction` delegates `is_benthic`, `is_pelagic`, and `is_interpolated`
to its `base`, so CA participation is correctly inherited.

### How it works

`production_profile(input, p::MultiplyProduction)` calls
`production_profile(input, p.base)` and wraps the result:

``` {.julia #multiply-production-profile}
function production_profile(input::AbstractInput, p::MultiplyProduction)
    base_profile = production_profile(input, p.base)
    return function(t, w)
        f = p.t_range isa Colon || (p.t_range[1] <= t <= p.t_range[2]) ? p.factor : 1.0
        return base_profile(t, w) * f
    end
end
```

Because modifiers are baked into the production closure, `uniform_production`
and `CAProduction` contain no modifier-related code — they simply call
`capped_production(profile, t, wd, dt)`.

``` {.julia #multiply-production}
# =============================================================================
# Time-window modifier — AbstractProduction transformer
# =============================================================================

const _ProdTime     = typeof(1.0u"Myr")
const _ProdTimeSpec = Union{Colon, Tuple{_ProdTime,_ProdTime}}

"""
    MultiplyProduction(base, factor; t_range=:)

Wraps `base::AbstractProduction`, multiplying its output by `factor` during
`t_range`. Outside `t_range` the base production is unchanged.

This implements the modifier pattern as `AbstractProduction -> AbstractProduction`:
modifiers compose directly in the production spec rather than in a separate
`production_modifiers` list on `Input`.
"""
@kwdef struct MultiplyProduction <: AbstractProduction
    base::AbstractProduction
    factor::Float64
    t_range::_ProdTimeSpec = (:)
end

MultiplyProduction(base, factor::Real; kwargs...) =
    MultiplyProduction(; base=base, factor=Float64(factor), kwargs...)

is_benthic(p::MultiplyProduction)      = is_benthic(p.base)
is_pelagic(p::MultiplyProduction)      = is_pelagic(p.base)
is_interpolated(p::MultiplyProduction) = is_interpolated(p.base)
```

### `ProductionBoost`

`ProductionBoost` provides a convenient interface for
composing time-dependent production modifiers.

#### Example: environmental stress and carbonate production recovery

Carbonate production may vary through time in response
to environmental changes that are not explicitly
represented by the underlying production model. For
instance, thermal stress may temporarily reduce the
productivity of sensitive shallow-water carbonate
producers, followed by a period of ecological recovery.

Using the euphotic factory of the standard ALCAP
example, we prescribe three successive production
stages over a simulation lasting 1 Myr:

| Stage | Simulation time (Myr) | Production multiplier |
| :--- | :--- | ---: |
| Normal production | 0–0.3 | 1.00 |
| Environmental stress | 0.3–0.5 | 0.25 |
| Partial recovery | 0.5–0.7 | 0.65 |
| Full recovery | 0.7–1.0 | 1.00 |

``` {.julia #production-stress-facies}
const STAGES = [0.3u"Myr", 0.5u"Myr", 0.7u"Myr"]

base_production = BenthicProduction(
    maximum_growth_rate = 500.0u"m/Myr",
    extinction_coefficient = 0.8u"m^-1",
    saturation_intensity = 60.0u"W/m^2"
)

modified_production = base_production *
    ProductionBoost(0.25, (0.3u"Myr", 0.5u"Myr")) *
    ProductionBoost(0.65, (0.5002u"Myr", 0.7u"Myr"))

euphotic_facies = ALCAP.Facies(
    viability_range = (4, 10),
    activation_range = (6, 10),
    production = modified_production,
    transport_coefficient = 50.0u"m/yr",
    name = "euphotic"
)
```

The time windows are inclusive. The second modifier
therefore starts one simulation time step (0.0002 Myr)
after the end of the first window to avoid overlapping
multipliers.

To investigate the effect of this disturbance, the
euphotic factory in the standard ALCAP configuration
is replaced by `euphotic_facies`, while retaining
the original oligophotic and aphotic factories and
all other model parameters.

``` {.julia #production-stress-input}
const INPUT = ALCAP.Input(
    tag = TAG,
    box = Box{Coast}(grid_size=(100, 50), phys_scale=150.0u"m"),
    time = TimeProperties(
        Δt = 0.0002u"Myr",
        steps = 5000),
    output = Dict(
        :topography => OutputSpec(slice=(:, :), write_interval=10),
        :profile => OutputSpec(slice=(:, 25), write_interval=1)),
    ca_interval = 1,
    initial_topography = (x, y) -> -x / 300.0,
    sea_level = t -> 4.0u"m" * sin(2π * t / 0.2u"Myr"),
    subsidence_rate = 50.0u"m/Myr",
    disintegration_rate = 50.0u"m/Myr",
    lithification_time = 100.0u"yr",
    insolation = 400.0u"W/m^2",
    sediment_buffer_size = 50,
    depositional_resolution = 0.5u"m",
    facies = [euphotic_facies, ALCAP.Example.FACIES[2:3]...])
```

The modifiers scale the potential production rate
without changing its underlying dependence on water
depth, as shown in the figure below. The left panel
shows the production–depth curve of the euphotic factory
in each stage; the right panel shows the production
rate through time at a few fixed water depths.

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/production/stress-curve.jl}
#| creates: docs/src/_fig/production-stress-curve.png
#| requires: src/Production/Modifiers.jl
#| collect: figures

module ProductionStressCurve

using CarboKitten
using CarboKitten.Production: BenthicProduction, ProductionBoost, production_profile
using CairoMakie
using CarboKitten: Box
using Unitful: ustrip

const TAG = "production-stress"

<<production-stress-facies>>
<<production-stress-input>>

function main()
    f = production_profile(INPUT, modified_production)
    fig = Figure(size=(1000, 500))

    water_depth = (0.0:0.1:30.0)u"m"
    ax1 = Axis(fig[1, 1], yreversed=true, ylabel="water depth [m]",
               xlabel="production [m/Myr]", title="production by stage")
    for (label, t, style) in [("normal (0–0.3 Myr)", 0.1u"Myr", :solid),
                              ("stress (0.3–0.5 Myr)", 0.4u"Myr", :dot),
                              ("recovery (0.5–0.7 Myr)", 0.6u"Myr", :dash)]
        p = [f(t, w) for w in water_depth]
        lines!(ax1, p |> in_units_of(u"m/Myr"), water_depth |> in_units_of(u"m"),
               label=label, color=:black, linestyle=style, linewidth=2)
    end
    axislegend(ax1, position=:rb)

    times = (0.0:0.0002:1.0)u"Myr"
    ax2 = Axis(fig[1, 2], xlabel="time [Myr]", ylabel="production [m/Myr]",
               title="production through time")
    for (w, c) in [(2.0u"m", :black), (5.0u"m", :gray40), (10.0u"m", :gray70)]
        p = [f(t, w) for t in times]
        lines!(ax2, times |> in_units_of(u"Myr"), p |> in_units_of(u"m/Myr"),
               label="$(ustrip(u"m", w)) m", color=c, linewidth=2)
    end
    vlines!(ax2, STAGES |> in_units_of(u"Myr"), color=:gray, linestyle=:dot)
    axislegend(ax2, "water depth", position=:rc)

    save("docs/src/_fig/production-stress-curve.png", fig)
end

end

ProductionStressCurve.main()
```

```@raw html
</details>
```

![Production of the stressed euphotic factory](../fig/production-stress-curve.png)

Reduced carbonate production may allow accommodation to
increase, potentially affecting subsequent platform development
even after the original production potential has been restored.
To see this, we run the ALCAP model with the modified euphotic
factory.

``` {.julia .task file=examples/production/stress-run.jl}
#| creates: data/output/production-stress.h5
#| requires: src/Production/Modifiers.jl

module ProductionStressRun

using CarboKitten
using CarboKitten.Production: BenthicProduction, ProductionBoost

const PATH = "data/output"
const TAG = "production-stress"

<<production-stress-facies>>
<<production-stress-input>>

function main()
    mkpath(PATH)
    run_model(Model{ALCAP}, INPUT, joinpath(PATH, "$(TAG).h5"))
end

end

ProductionStressRun.main()
```

The resulting sediment profile is shown below, compared with
the unmodified [ALCAP example](../models/alcap.md). The thick
black lines are isochrones at the boundaries of the production
stages (0.3, 0.5 and 0.7 Myr).

```@raw html
<details><summary>Plotting code</summary>
```

``` {.julia .task file=examples/production/stress-plot.jl}
#| creates: docs/src/_fig/production-stress-profile.png
#| requires:
#|   - data/output/production-stress.h5
#|   - data/output/alcap-example.h5
#| collect: figures

module ProductionStressPlot

using CarboKitten
using CarboKitten.Visualization: sediment_profile!, coeval_lines!
using CairoMakie

const STAGES = [0.3u"Myr", 0.5u"Myr", 0.7u"Myr"]

function plot_profile!(ax, filename, title)
    load(filename) do bundle
        p = load_slice(bundle, :profile)
        sediment_profile!(ax, p; show_coeval_lines=false)
        coeval_lines!(ax, p, STAGES; color=:black, linewidth=3)
    end
    ax.title = title
end

function main()
    fig = Figure(size=(1000, 900))
    ax1 = Axis(fig[1, 1])
    plot_profile!(ax1, "data/output/production-stress.h5",
                  "production stress (euphotic ×0.25 at 0.3–0.5 Myr, ×0.65 at 0.5–0.7 Myr)")
    ax2 = Axis(fig[2, 1])
    plot_profile!(ax2, "data/output/alcap-example.h5", "reference (no modifiers)")
    linkaxes!(ax1, ax2)
    save("docs/src/_fig/production-stress-profile.png", fig)
end

end

ProductionStressPlot.main()
```

```@raw html
</details>
```

![Sediment profile with production stress](../fig/production-stress-profile.png)

On the platform top, the interval deposited during the stress
stage (between the middle and lowest isochrones) is noticeably
thinner than in the reference run, and is dominated by the
oligophotic facies rather than the euphotic one. The
accommodation that was left unfilled is made up during the
recovery stages, so that the interval between 0.5 and 0.7 Myr
is thicker than in the reference run, and the top of the
platform ends up at the same level.

The prescribed durations and multipliers are illustrative
and are not calibrated against a specific geological event.

The implementation is smaller than the use case:

``` {.julia #production-boost}
@kwdef struct ProductionBoost
    factor::Float64
    t_range::_ProdTimeSpec = (:)
end

Base.:*(p::AbstractProduction, b::ProductionBoost) = MultiplyProduction(p, b.factor, b.t_range)
```

``` {.julia file=src/Production/Modifiers.jl}
module Modifiers
    using Unitful

    import ..Abstract: AbstractInput, AbstractProduction, production_profile, is_benthic, is_pelagic, is_interpolated

    <<multiply-production>>
    <<multiply-production-profile>>
    <<production-boost>>
end
```
