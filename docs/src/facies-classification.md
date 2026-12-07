# Post-Deposition Facies Classification

CarboKitten models record deposition in terms of **production facies** that reflect the biological or abiotic source of the sediment (e.g. euphotic, oligophotic, aphotic carbonate).  In practice, stratigraphers classify sediment packages into **depositional facies** (wackestone, packstone,
grainstone, …) based on observable proxies: sediment composition, palaeo-water depth, and wave energy.

![Fence diagram — factories](./fig/alcap-example_fence_production.png)
![Fence diagram — facies](./fig/alcap-example_fence_classified.png)

The `FaciesClassification` module provides a lightweight, non-invasive workflow
that performs this second classification step entirely in post-processing, on
the `Pack` objects returned by `load_volume`, `load_slice` and `load_column`
(or equivalently a `Header` and `Data` pair).  No model, component, or output
writer is modified.

Wave energy is computed using the physically consistent Airy wave theory
formulation provided by the `WaveField` module (see [Wave Field](wavefield.md)).
The same `AiryWaveField` used to drive sediment transport during the run is
passed to `reclassify_data` at classification time.

## Design overview

```
                        ┌──────────────────────────────┐
  run_model  ──────────▶│  Pack  (production facies)    │
                        │  data.bathymetry              │
                        └────────────┬─────────────────┘
                                     │ reclassify_data(rules; wave_field)
                        ┌────────────▼─────────────────┐
                        │  Pack  (classified facies)    │──▶ fence_diagram
                        └──────────────────────────────┘     sediment_profile …
```

The input `Pack` carries `n_prod` production facies; the output carries
`n_class = length(rules) + 1` classified facies (the last slot is always the
fallback for blocks matching no rule).  Because the return type is the same
`Pack{F,D}` (or `Data{F,D}`) type, **all existing visualisation routines work
without modification**.

## API reference

```@docs
CarboKitten.FaciesClassification
CarboKitten.FaciesClassification.FaciesRule
CarboKitten.FaciesClassification.classify_block
CarboKitten.FaciesClassification.reclassify_data
CarboKitten.FaciesClassification.reclassify_volume
CarboKitten.FaciesClassification.save_classified
```

### Water depth

`reclassify_data` obtains water depth through `Output.Storage.water_depth(pack)`,
which computes `sea_level(t) - bathymetry(x, y, t)`.  Since every output data set
records the bathymetry at each write, this is exact for any kind of subsidence,
including time- and space-variable subsidence.

### Wave energy

Wave energy flux at each cell is computed as `WaveField.energy_flux(wave_field,
wd)` in W/m.  This is the same quantity as in the `WaveField` module —
`(1/8) ρ g H_eff² c_g` summed over all wave components — with depth-limited
breaking applied.  If no wave field is supplied, wave energy is `0 W/m`
everywhere and `wave_energy_range` rules never fire.

## FaciesRule

``` {.julia #facies-rule}
"""
    FaciesRule(; name, sediment_fractions, depth_range, wave_energy_range)

A single rule for post-depositional facies classification.

## Fields
- `name::String` — label assigned to blocks that match this rule.
- `sediment_fractions::Union{Nothing, Dict{Int,NTuple{2,Float64}}}` —
  optional per-production-facies fraction constraints.  Keys are 1-based
  production-facies indices; values are `(lo, hi)` with `0 ≤ lo ≤ hi ≤ 1`.
  All listed constraints must be satisfied simultaneously.  `nothing` means
  no constraint on sediment proportion.
- `depth_range::NTuple{2,<:Quantity}` — `(min_depth, max_depth)` water-depth
  window in metres.  Bounds are inclusive.  Use `(-Inf*u"m", Inf*u"m")` to
  leave depth unconstrained.
- `wave_energy_range::NTuple{2,<:Quantity}` — `(lo, hi)` for Airy wave energy
  flux in W/m, from `WaveField.energy_flux`.  Use `(0.0u"W/m", Inf*u"W/m")`
  to leave wave energy unconstrained.

Rules are evaluated in order; first match wins.  Unmatched blocks go to the
fallback class at index `length(rules) + 1`.
"""
@kwdef struct FaciesRule
    name::String
    sediment_fractions::Union{Nothing,Dict{Int,NTuple{2,Float64}}} = nothing
    depth_range::NTuple{2,<:Quantity}       = (-Inf * u"m",   Inf * u"m")
    wave_energy_range::NTuple{2,<:Quantity} = (0.0  * u"W/m", Inf * u"W/m")
end
```

## classify_block

``` {.julia #classify-block}
"""
    classify_block(rules, fractions, depth, wave_energy) -> Int

Classify a single deposited block against an ordered list of `FaciesRule`s.

Returns the 1-based index of the first matching rule, or `length(rules) + 1`
(fallback) when no rule matches.
"""
function classify_block(rules::AbstractVector{FaciesRule},
                        fractions::AbstractVector{<:Real},
                        depth::Quantity,
                        wave_energy::Quantity)::Int
    for (i, rule) in enumerate(rules)
        depth < rule.depth_range[1] && continue
        depth > rule.depth_range[2] && continue
        wave_energy < rule.wave_energy_range[1] && continue
        wave_energy > rule.wave_energy_range[2] && continue
        if rule.sediment_fractions !== nothing
            ok = true
            for (fid, (lo, hi)) in rule.sediment_fractions
                frac = length(fractions) >= fid ? fractions[fid] : 0.0
                if !(lo <= frac <= hi)
                    ok = false
                    break
                end
            end
            ok || continue
        end
        return i
    end
    return length(rules) + 1
end
```

## reclassify_data

The header of the classified data is a copy of the original, with the number
of facies replaced and the names of the classified facies added to the
attributes.

``` {.julia #reclassify-data}
"""
    reclassify_data(pack, rules; wave_field=nothing) -> Pack
    reclassify_data(header, data, rules; wave_field=nothing) -> (Header, Data)

Reclassify CarboKitten output using an ordered vector of `FaciesRule`s.

`wave_field::Union{AiryWaveField, Nothing}` — the same wave field used during
the model run.  `WaveField.energy_flux(wave_field, wd)` is called at each cell
to obtain the wave energy in W/m.  When `nothing`, wave energy is `0 W/m`
everywhere.

Water depth is computed from the bathymetry stored with the data, so it is
correct for spatially variable subsidence.

Returns a `Pack` (or `(header, data)` tuple) with the same `Data{F,D}` type,
fully compatible with all existing visualisation routines.
"""
function reclassify_data(pack::Pack{F,D},
                         rules::AbstractVector{FaciesRule};
                         wave_field::Union{AiryWaveField,Nothing}=nothing) where {F,D}
    header, data = pack.header, pack.data
    n_prod  = size(data.deposition, 1)    # original production-facies count
    n_class = length(rules) + 1           # classified facies + fallback
    dep_sz  = size(data.deposition)
    sp_size = dep_sz[2:end-1]             # (): column, (nx,): slice, (nx,ny): volume
    n_t     = dep_sz[end]

    # --- allocate output arrays (same element type / units as input) ---
    zero_like(a) = zeros(eltype(a), n_class, sp_size..., n_t)
    dep_out  = zero_like(data.deposition)
    prod_out = zero_like(data.production)
    dis_out  = zero_like(data.disintegration)

    wd_array = water_depth(pack)   # shape (spatial..., n_t)
    zero_energy = 0.0u"W/m"

    # --- iterate over every spatial cell and time step ---
    for t_idx in 1:n_t
        for sp_idx in CartesianIndices(sp_size)
            wd_val = wd_array[sp_idx, t_idx]

            dep_col  = @view data.deposition[:,     sp_idx, t_idx]
            prod_col = @view data.production[:,     sp_idx, t_idx]
            dis_col  = @view data.disintegration[:, sp_idx, t_idx]

            total_dep = sum(dep_col)
            fractions = if total_dep > zero(eltype(dep_col))
                ustrip.(dep_col ./ total_dep)
            else
                zeros(Float64, n_prod)
            end

            we  = wave_field !== nothing ? energy_flux(wave_field, wd_val) : zero_energy
            cls = classify_block(rules, fractions, wd_val, we)

            dep_out[cls,  sp_idx, t_idx] += total_dep
            prod_out[cls, sp_idx, t_idx] += sum(prod_col)
            dis_out[cls,  sp_idx, t_idx] += sum(dis_col)
        end
    end

    # --- build new header: copy all fields, replacing facies information ---
    header_fields = (; (f => getfield(header, f) for f in fieldnames(Header))...)
    new_header = Header(; merge(header_fields, (
        n_facies   = n_class,
        attributes = merge(header.attributes,
                           Dict("facies_classification" => true,
                                "classified_facies" =>
                                    [[r.name for r in rules]; "fallback"])),
    ))...)

    new_data = Data{F,D}(
        slice          = data.slice,
        write_interval = data.write_interval,
        disintegration = dis_out,
        production     = prod_out,
        deposition     = dep_out,
        bathymetry     = data.bathymetry,
        active_layer   = nothing)

    return Pack(new_header, new_data)
end

function reclassify_data(header::Header,
                         data::Data,
                         rules::AbstractVector{FaciesRule};
                         wave_field::Union{AiryWaveField,Nothing}=nothing)
    p = reclassify_data(Pack(header, data), rules; wave_field=wave_field)
    return p.header, p.data
end
```

## reclassify_volume

``` {.julia #reclassify-volume}
"""
    reclassify_volume(pack, rules; wave_field=nothing) -> PackVolume
    reclassify_volume(header, vol, rules; wave_field=nothing) -> (Header, DataVolume)

Convenience wrapper: reclassify a full volume into depositional
environments.  Identical to calling `reclassify_data` on the volume directly.
"""
reclassify_volume(pack::PackVolume, rules::AbstractVector{FaciesRule};
                  wave_field::Union{AiryWaveField,Nothing}=nothing) =
    reclassify_data(pack, rules; wave_field=wave_field)

reclassify_volume(header::Header, vol::DataVolume, rules::AbstractVector{FaciesRule};
                  wave_field::Union{AiryWaveField,Nothing}=nothing) =
    reclassify_data(header, vol, rules; wave_field=wave_field)
```

## save_classified

The classified data is written in the same layout as the `H5Writer` uses:
facies arrays have shape `(n_facies, nx, ny, n_t)` and the bathymetry
`(nx, ny, n_t)`, where a sliced-out axis is kept with size one.

``` {.julia #save-classified}
"""
    save_classified(filename, pack; group=:classified)
    save_classified(filename, header, data; group=:classified)

Write classified data to HDF5 in the same layout as a standard CarboKitten
output file, so it can be read back with `load_volume`, `load_slice` or
`load_column`.

# Arguments
- `filename` — output path; created or overwritten.
- `pack` (or `header` and `data`) — classified data from `reclassify_data`.
- `group` — HDF5 group name. Defaults to `:classified`.
"""
function save_classified(filename::AbstractString,
                         pack::Pack;
                         group::Symbol = :classified)
    header, data = pack.header, pack.data
    in_m(a) = ustrip.(u"m", a)

    axis_size(::Colon, n) = n
    axis_size(::Int, _) = 1
    axis_size(r::AbstractRange{Int}, _) = length(r)

    slice_str(::Colon) = ":"
    slice_str(i::Int) = string(i)
    slice_str(r::AbstractRange{Int}) = "$(first(r)):$(last(r))"

    n_facies = header.n_facies
    sp_size  = axis_size.(data.slice, header.grid_size)
    n_t      = size(data.deposition)[end]
    facies_array(a) = reshape(in_m(a), n_facies, sp_size..., n_t)

    h5open(filename, "w") do fid
        grp_in = create_group(fid, "input")
        grp_in["x"] = in_m(header.axes.x)
        grp_in["y"] = in_m(header.axes.y)
        grp_in["t"] = ustrip.(u"Myr", header.axes.t)
        grp_in["initial_topography"] = in_m(header.initial_topography)
        grp_in["sea_level"] = in_m(header.sea_level)
        if header.total_subsidence !== nothing
            grp_in["total_subsidence"] = in_m(header.total_subsidence)
        end

        a = HDF5.attributes(grp_in)
        a["tag"] = header.tag
        a["delta_t"] = ustrip(u"Myr", header.Δt)
        a["time_steps"] = header.time_steps
        a["n_facies"] = n_facies
        if header.subsidence_rate !== nothing
            a["subsidence_rate"] = ustrip(u"m/Myr", header.subsidence_rate)
        end
        if haskey(header.attributes, "classified_facies")
            a["classified_facies"] = join(header.attributes["classified_facies"], ",")
        end

        grp = create_group(fid, string(group))
        ag = HDF5.attributes(grp)
        ag["write_interval"] = data.write_interval
        ag["slice"] = join(slice_str.(data.slice), ",")

        grp["production"] = facies_array(data.production)
        grp["disintegration"] = facies_array(data.disintegration)
        grp["deposition"] = facies_array(data.deposition)
        grp["bathymetry"] = reshape(in_m(data.bathymetry), sp_size..., n_t)
    end

    @info "Classified output saved -> $filename  (group=$group, n_facies=$n_facies)"
    return filename
end

save_classified(filename::AbstractString, header::Header, data::Data;
                group::Symbol = :classified) =
    save_classified(filename, Pack(header, data); group=group)
```

## User-facing example

```julia
using CarboKitten
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux
using CarboKitten.FaciesClassification: FaciesRule, reclassify_data, save_classified
using Unitful

wf = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
    AiryWaveComponent(amplitude=0.5u"m", period=5.0u"s", direction=π/4),
])

for d in [5.0, 10.0, 20.0, 50.0]
    @info "E at $(d)m = $(energy_flux(wf, d*u\"m\"))"
end

vol = load_volume("output/run.h5", :topography)

rules = [
    FaciesRule(
        name               = "grainstone",
        sediment_fractions = Dict(1 => (0.5, 1.0)),
        depth_range        = (0.0u"m",  20.0u"m"),
        wave_energy_range  = (500.0u"W/m", Inf*u"W/m")),
    FaciesRule(
        name               = "packstone",
        sediment_fractions = Dict(1 => (0.2, 0.8)),
        depth_range        = (0.0u"m",  40.0u"m")),
    FaciesRule(
        name               = "wackestone",
        sediment_fractions = Dict(2 => (0.3, 1.0)),
        depth_range        = (5.0u"m",  80.0u"m")),
    FaciesRule(
        name        = "mudstone",
        depth_range = (10.0u"m", Inf*u"m")),
]

classified = reclassify_data(vol, rules; wave_field=wf)
save_classified("output/run-classified.h5", classified)
```

A complete example, producing the fence diagrams at the top of this page, is
discussed in [Classifying depositional facies](cases/classification.md).

## Setting wave energy thresholds

The energy flux is conserved while waves shoal, until they start to break, so
it depends only weakly on depth outside the surf zone.  For a single component
with 1.5 m amplitude and 8 s period:

| Depth | Energy flux |
|-------|-------------|
| 1 m   | ~2.3 kW/m   |
| 2 m   | ~12 kW/m    |
| 5 m   | ~17 kW/m    |
| 10 m  | ~20 kW/m    |
| 20 m  | ~21 kW/m    |
| 50 m  | ~18 kW/m    |
| 100 m | ~18 kW/m    |

Always inspect `energy_flux(wave_field, depth)` for your own wave field before
choosing thresholds.

## Limitations

- All production at one cell in one time step is collapsed to a single
  classified-facies bucket.  Intra-timestep mixing is not resolved.
- `active_layer` is not reclassified (set to `nothing`).
- Wave energy is evaluated at the *palaeo-water depth* of the deposited block.

## Source file

``` {.julia file=src/FaciesClassification.jl}
"""
    FaciesClassification

Rule-based post-depositional reclassification of production facies into
depositional facies, based on sediment composition, water depth and wave energy.
"""
module FaciesClassification

using Unitful
using HDF5
using ..Output.Storage: Data, DataVolume, Header, Pack, PackVolume, water_depth
using ..WaveField: AiryWaveField, energy_flux

export FaciesRule, classify_block, reclassify_data, reclassify_volume, save_classified

<<facies-rule>>

<<classify-block>>

<<reclassify-data>>

<<reclassify-volume>>

<<save-classified>>

end  # module FaciesClassification
```

## Test specification

``` {.julia file=test/FaciesClassificationSpec.jl}
module FaciesClassificationSpec

using Test
using Unitful
using CarboKitten
using CarboKitten.FaciesClassification: FaciesRule, classify_block, reclassify_data, save_classified
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux
using CarboKitten.Output.Storage: Header, Axes, DataSlice, Pack, water_depth
using CarboKitten.Output.H5Reader: read_slice

const Amount = typeof(1.0u"m")

function _make_header(n_facies::Int; nx=4, n_t=3,
                      sea_level_m=10.0, subsidence=0.0u"m/Myr")
    t = collect(0.0:0.2:(n_t-1)*0.2) * u"Myr"

    Header(
        tag                = "test",
        axes               = Axes(
            x = collect(0.0:150.0:(nx-1)*150.0) * u"m",
            y = [0.0u"m"],
            t = t),
        Δt                 = 0.2u"Myr",
        time_steps         = n_t,
        grid_size          = (nx, 1),
        n_facies           = n_facies,
        initial_topography = zeros(Amount, nx, 1),
        sea_level          = fill(sea_level_m * u"m", n_t),
        subsidence_rate    = subsidence,
        data_sets          = Dict(),
        attributes         = Dict())
end

function _make_slice(n_f, nx, n_t;
                     deposition = zeros(Amount, n_f, nx, n_t),
                     bathymetry = zeros(Amount, nx, n_t))
    DataSlice(
        slice          = (:, 1),
        write_interval = 1,
        disintegration = zeros(Amount, n_f, nx, n_t),
        production     = zeros(Amount, n_f, nx, n_t),
        deposition     = deposition,
        bathymetry     = bathymetry)
end

const TEST_WAVE = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0)])

@testset "FaciesClassification/energy_flux sanity" begin
    E_shallow = energy_flux(TEST_WAVE, 5.0u"m")
    E_deep    = energy_flux(TEST_WAVE, 50.0u"m")

    @test E_shallow > 0.0u"W/m"
    @test E_deep > 0.0u"W/m"
    @test unit(E_shallow) == u"W/m"
    @test unit(E_deep) == u"W/m"
    @test energy_flux(TEST_WAVE, 0.0u"m") == 0.0u"W/m"
end

@testset "FaciesClassification/classify_block - depth gate" begin
    rules = [
        FaciesRule(name="shallow", depth_range=(0.0u"m", 5.0u"m")),
        FaciesRule(name="mid", depth_range=(5.0u"m", 30.0u"m")),
        FaciesRule(name="deep", depth_range=(30.0u"m", 200.0u"m")),
    ]

    we = 0.0u"W/m"

    @test classify_block(rules, [1.0], 2.0u"m", we) == 1
    @test classify_block(rules, [1.0], 5.0u"m", we) == 1
    @test classify_block(rules, [1.0], 15.0u"m", we) == 2
    @test classify_block(rules, [1.0], 100.0u"m", we) == 3
    @test classify_block(rules, [1.0], 500.0u"m", we) == 4
end

@testset "FaciesClassification/classify_block - fraction gate" begin
    rules = [
        FaciesRule(name="euphotic_dom",
                   sediment_fractions=Dict(1 => (0.6, 1.0)),
                   depth_range=(-Inf*u"m", Inf*u"m")),
        FaciesRule(name="mixed",
                   depth_range=(-Inf*u"m", Inf*u"m")),
    ]

    we = 0.0u"W/m"

    @test classify_block(rules, [0.8, 0.2], 5.0u"m", we) == 1
    @test classify_block(rules, [0.3, 0.7], 5.0u"m", we) == 2
    @test classify_block(rules, [0.0, 0.0], 5.0u"m", we) == 2
end

@testset "FaciesClassification/classify_block - wave energy gate" begin
    E_high = 1000.0u"W/m"
    E_low = 100.0u"W/m"
    threshold = 500.0u"W/m"

    rules = [
        FaciesRule(name="high_energy", wave_energy_range=(threshold, Inf*u"W/m")),
        FaciesRule(name="low_energy", wave_energy_range=(0.0u"W/m", threshold)),
    ]

    @test classify_block(rules, [1.0], 5.0u"m", E_high) == 1
    @test classify_block(rules, [1.0], 5.0u"m", E_low) == 2
end

@testset "FaciesClassification/classify_block - combined gates" begin
    E_hi = 1000.0u"W/m"
    E_lo = 100.0u"W/m"
    E_ref = 500.0u"W/m"

    rules = [
        FaciesRule(name="grainstone",
                   sediment_fractions=Dict(1 => (0.5, 1.0)),
                   depth_range=(0.0u"m", 15.0u"m"),
                   wave_energy_range=(E_ref, Inf*u"W/m")),
        FaciesRule(name="wackestone",
                   depth_range=(0.0u"m", Inf*u"m")),
    ]

    @test classify_block(rules, [0.7, 0.3], 5.0u"m", E_hi) == 1
    @test classify_block(rules, [0.7, 0.3], 25.0u"m", E_hi) == 2
    @test classify_block(rules, [0.7, 0.3], 5.0u"m", E_lo) == 2
    @test classify_block(rules, [0.3, 0.7], 5.0u"m", E_hi) == 2
end

@testset "FaciesClassification/reclassify_data - shape" begin
    n_f, nx, n_t = 3, 4, 5

    header = _make_header(n_f; nx=nx, n_t=n_t)
    data = _make_slice(n_f, nx, n_t)

    rules = [
        FaciesRule(name="A", depth_range=(-Inf*u"m", Inf*u"m")),
        FaciesRule(name="B", depth_range=(-Inf*u"m", Inf*u"m")),
    ]

    new_header, new_data = reclassify_data(header, data, rules)

    @test new_header.n_facies == 3
    @test size(new_data.deposition, 1) == 3
    @test size(new_data.deposition, 2) == nx
    @test size(new_data.deposition, 3) == n_t
    @test new_data.bathymetry === data.bathymetry
    @test new_header.attributes["classified_facies"] == ["A", "B", "fallback"]
    @test new_header.sea_level == header.sea_level
    @test new_header.subsidence_rate == header.subsidence_rate
end

@testset "FaciesClassification/reclassify_data - Pack interface" begin
    n_f, nx, n_t = 2, 3, 2

    header = _make_header(n_f; nx=nx, n_t=n_t)
    data = _make_slice(n_f, nx, n_t; deposition=fill(1.0u"m", n_f, nx, n_t))

    rules = [FaciesRule(name="all")]
    p = reclassify_data(Pack(header, data), rules)

    @test p isa Pack
    @test p.header.n_facies == 2
    @test all(p.data.deposition[1, :, :] .≈ 2.0u"m")
end

@testset "FaciesClassification/reclassify_data - bucket routing" begin
    n_f, nx, n_t = 2, 2, 2

    header = _make_header(n_f; nx=nx, n_t=n_t)

    dep = zeros(Amount, n_f, nx, n_t)
    dep[1, 1, :] .= 1.0u"m"
    dep[2, 2, :] .= 1.0u"m"

    data = _make_slice(n_f, nx, n_t; deposition=dep)

    rules = [
        FaciesRule(name="f1_dom",
                   sediment_fractions=Dict(1 => (0.9, 1.0)),
                   depth_range=(-Inf*u"m", Inf*u"m")),
        FaciesRule(name="f2_dom",
                   sediment_fractions=Dict(2 => (0.9, 1.0)),
                   depth_range=(-Inf*u"m", Inf*u"m")),
    ]

    _, new_data = reclassify_data(header, data, rules)

    @test all(new_data.deposition[1, 1, :] .≈ 1.0u"m")
    @test all(new_data.deposition[2, 2, :] .≈ 1.0u"m")
end

@testset "FaciesClassification/reclassify_data - mass conservation" begin
    n_f, nx, n_t = 3, 3, 4

    header = _make_header(n_f; nx=nx, n_t=n_t)

    dep = fill(0.25u"m", n_f, nx, n_t)
    data = _make_slice(n_f, nx, n_t; deposition=dep)

    rules = [FaciesRule(name="all", depth_range=(-Inf*u"m", Inf*u"m"))]

    _, new_data = reclassify_data(header, data, rules)

    orig_total = dropdims(sum(dep, dims=1), dims=1)
    new_total = dropdims(sum(new_data.deposition, dims=1), dims=1)

    @test all(new_total .≈ orig_total)
end

@testset "FaciesClassification/reclassify_data - AiryWaveField routing" begin
    n_f, nx, n_t = 1, 1, 1

    header = _make_header(n_f; nx=nx, n_t=n_t, sea_level_m=10.0)

    dep = fill(1.0u"m", n_f, nx, n_t)
    data = _make_slice(n_f, nx, n_t; deposition=dep)

    E_at_10 = energy_flux(TEST_WAVE, 10.0u"m")
    threshold = E_at_10 / 2

    rules = [
        FaciesRule(name="wave_active",
                   wave_energy_range=(threshold, Inf*u"W/m"),
                   depth_range=(-Inf*u"m", Inf*u"m")),
        FaciesRule(name="wave_quiet",
                   depth_range=(-Inf*u"m", Inf*u"m")),
    ]

    _, new_data = reclassify_data(header, data, rules; wave_field=TEST_WAVE)

    @test all(new_data.deposition[1, :, :] .≈ 1.0u"m")
    @test all(new_data.deposition[2, :, :] .≈ 0.0u"m")
end

@testset "FaciesClassification/reclassify_data - no wave field fallthrough" begin
    n_f, nx, n_t = 1, 1, 1

    header = _make_header(n_f; nx=nx, n_t=n_t)

    dep = fill(1.0u"m", n_f, nx, n_t)
    data = _make_slice(n_f, nx, n_t; deposition=dep)

    rules = [
        FaciesRule(name="wave_only",
                   wave_energy_range=(1.0u"W/m", Inf*u"W/m"),
                   depth_range=(-Inf*u"m", Inf*u"m")),
        FaciesRule(name="catch_all",
                   depth_range=(-Inf*u"m", Inf*u"m")),
    ]

    _, new_data = reclassify_data(header, data, rules)

    @test all(new_data.deposition[1, :, :] .≈ 0.0u"m")
    @test all(new_data.deposition[2, :, :] .≈ 1.0u"m")
end

@testset "FaciesClassification/water_depth - from bathymetry" begin
    n_f, nx, n_t = 1, 3, 2

    header = _make_header(n_f; nx=nx, n_t=n_t, sea_level_m=10.0)
    data = _make_slice(n_f, nx, n_t; bathymetry=fill(3.0u"m", nx, n_t))

    @test all(water_depth(Pack(header, data)) .≈ 7.0u"m")
end

@testset "FaciesClassification/reclassify_data - spatially variable depth" begin
    n_f, nx, n_t = 1, 2, 1

    header = _make_header(n_f; nx=nx, n_t=n_t, sea_level_m=10.0)

    dep = fill(1.0u"m", n_f, nx, n_t)
    bathymetry = reshape([7.0u"m", -20.0u"m"], nx, n_t)   # depths 3 m and 30 m
    data = _make_slice(n_f, nx, n_t; deposition=dep, bathymetry=bathymetry)

    rules = [
        FaciesRule(name="shallow", depth_range=(0.0u"m", 5.0u"m")),
        FaciesRule(name="deep", depth_range=(5.0u"m", Inf*u"m")),
    ]

    _, new_data = reclassify_data(header, data, rules)

    @test new_data.deposition[:, 1, 1] ≈ [1.0, 0.0, 0.0]u"m"
    @test new_data.deposition[:, 2, 1] ≈ [0.0, 1.0, 0.0]u"m"
end

@testset "FaciesClassification/reclassify_data - fallback" begin
    n_f, nx, n_t = 1, 2, 1

    header = _make_header(n_f; nx=nx, n_t=n_t)

    dep = fill(1.0u"m", n_f, nx, n_t)
    data = _make_slice(n_f, nx, n_t; deposition=dep)

    rules = [
        FaciesRule(name="impossible", depth_range=(-100.0u"m", -50.0u"m")),
    ]

    _, new_data = reclassify_data(header, data, rules)

    @test all(new_data.deposition[1, :, :] .≈ 0.0u"m")
    @test all(new_data.deposition[2, :, :] .≈ 1.0u"m")
end

@testset "FaciesClassification/save_classified - round trip" begin
    n_f, nx, n_t = 2, 3, 2

    header = _make_header(n_f; nx=nx, n_t=n_t)
    dep = fill(0.5u"m", n_f, nx, n_t)
    data = _make_slice(n_f, nx, n_t; deposition=dep,
                       bathymetry=fill(-2.0u"m", nx, n_t))

    p = reclassify_data(Pack(header, data), [FaciesRule(name="all")])

    mktempdir() do dir
        filename = joinpath(dir, "classified.h5")
        save_classified(filename, p)
        h2, d2 = read_slice(filename, :classified)

        @test h2.n_facies == 2
        @test h2.sea_level ≈ header.sea_level
        @test d2.slice == data.slice
        @test d2.write_interval == data.write_interval
        @test d2.deposition ≈ p.data.deposition
        @test d2.bathymetry ≈ data.bathymetry
    end
end

@testset "FaciesClassification/non-invasive" begin
    @test !hasfield(CarboKitten.Components.FaciesBase.Facies, :classification_rules)
    @test !hasfield(CarboKitten.Models.ALCAP.Input, :classification_rules)
end

end  # module FaciesClassificationSpec
```
