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

```julia
using Unitful
using CarboKitten
using CarboKitten.Production: BenthicProduction, ProductionBoost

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
can be replaced by `euphotic_facies`, while retaining
the original oligophotic and aphotic factories and
all other model parameters.

The modifiers scale the potential production rate
without changing its underlying dependence on water
depth. Reduced carbonate production may allow
accommodation to increase, potentially affecting
subsequent platform development even after the original
production potential has been restored.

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
