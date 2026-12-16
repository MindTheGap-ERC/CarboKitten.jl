# Wave Field

The `WaveField` module extends CarboKitten's sediment transport capabilities using linear (Airy) wave theory. The `AiryWaveField` type computes near-bed orbital velocity profiles and wave energy flux from prescribed wave conditions. The `transport_velocity()` function converts the orbital velocity profile into an effective sediment transport velocity compatible with the existing `Facies.wave_velocity` interface, without requiring changes to the transport solver or active layer.

## Motivation

The original transport module represents wave action through a single depth-dependent velocity function `wave_velocity(h) -> (velocity, shear)`. While flexible, this approach requires the user to hand-craft a closure for each scenario. The `AiryWaveField` type automates this by computing physically consistent near-bed orbital velocities from standard wave parameters (amplitude, period, direction).

## Linear wave theory

Each wave component is defined by wave height $H$, period $T$ and propagation direction $\theta$. Phase offset $\varphi_0$ and attenuation are reserved for future developments and are not currently used in the calculations.

### Dispersion relation

Wavelength is computed dynamically at each grid cell using the full dispersion relation:

$$\omega^2 = g k \tanh(k h)$$

where $\omega = 2\pi/T$ is angular frequency, $k$ is wave number, $g$ is gravitational acceleration, and $h$ is local water depth. The equation is solved numerically using a Newton–Raphson iteration with the deep-water approximation $k_0 = \omega^2/g$ as initial guess. This formulation ensures correct behavior across deep, intermediate, and shallow water regimes.

### Depth-limited breaking

To prevent unrealistic growth in shallow water, wave height is limited by a breaker index formulation (McCowan criterion):

$$H_{\mathrm{eff}} = \min(H, \gamma_b \cdot h)$$

with $\gamma_b = 0.78$ by default, corresponding to the classical shallow-water breaking index. This prevents wave heights from exceeding approximately 78% of local water depth.

### Near-bed orbital velocity

The near-bed orbital velocity amplitude is:

$$u_b = \frac{\pi H_{\mathrm{eff}}}{T \sinh(k h)}$$

This expression decays rapidly with depth and approaches deep-water behavior for large $kh$.

![Near-bed orbital velocity vs depth](./fig/velocity_combination.png)

### Multi-directional superposition

Multiple wave components can be superposed. The total near-bed velocity vector is:

$$\mathbf{u}(h) = \sum_i u_{b,i}(h) \, \hat{\mathbf{d}}_i$$

where $\hat{\mathbf{d}}_i = (\cos\theta_i, \sin\theta_i)$ is the propagation direction of component $i$.

![Components combination](./fig/components_superimposition.png)
![Velocity combination](./fig/velocity_superimposition.png)

### Energy flux

Wave energy flux per unit crest length is:

$$E = \frac{1}{8} \rho g H_{\mathrm{eff}}^2 \, c_g$$

where group velocity $c_g = c \cdot n$ with phase velocity $c = \omega/k$ and the group velocity factor:

$$n = \frac{1}{2}\left(1 + \frac{2kh}{\sinh 2kh}\right)$$

## Effective sediment transport velocity

Near-bed orbital velocities describe oscillatory water motion and should not be used directly as net sediment transport velocities.

The effective transport velocity is defined as:

```math
\mathbf{v}_f(h) = V_{\max,f} \frac{\mathbf{u}(h)}{\max_h \|\mathbf{u}(h)\|}
```

where:

- $\mathbf{u}(h)$ is the resultant near-bed orbital velocity vector.
- $V_{\max,f}$ is the maximum effective sediment transport speed prescribed for facies $f$.

The maximum orbital velocity magnitude is estimated numerically when constructing the transport function.

This formulation preserves the depth-dependent variation and direction of the resultant wave field, while independently controlling the magnitude of sediment transport.

The approach follows the existing CarboKitten transport formulation, in which the amplitude of the transport velocity is prescribed by the user.

It represents a semi-empirical parameterisation rather than an explicit sediment transport law. Wave-induced transport direction is approximated by the resultant direction of the wave components. Normalising each wave field independently means that changes in wave conditions affect the relative transport profile and direction, but not the prescribed maximum transport speed.

The original orbital velocities and energy flux remain available for independent hydrodynamic diagnostics and post-depositional classification.

Numerical stability depends on the prescribed transport speed, spatial and temporal resolution, and model configuration.

## Usage

The `transport_velocity()` function provides a wave-derived alternative to manually defined `wave_velocity` closures. The user prescribes a maximum effective sediment transport speed, while the wave field determines the relative velocity profile and transport direction. Existing transport closures continue to work unchanged.

    using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, transport_velocity

    # Single dominant swell from the west
    wf = AiryWaveField(components=[
        AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
    ])

    # Multi-directional sea state
    wf = AiryWaveField(components=[
        AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
        AiryWaveComponent(amplitude=0.5u"m", period=5.0u"s", direction=π/4),
    ], breaker_index=0.78)

    # Plug into a facies definition
    facies = ALCAP.Facies(
        wave_velocity = transport_velocity(wf; max_speed=0.5u"m/yr"),
        transport_coefficient = 50.0u"m/yr",
        ...)

## Backward compatibility

The `Facies.wave_velocity` field retains its existing callable interface. Existing lambda-based closures and `v_const` helpers remain unchanged. The `AiryWaveField` callable also retains its original behaviour for hydrodynamic diagnostics. For sediment transport, the `transport_velocity()` wrapper should be used instead of passing an `AiryWaveField` directly to the transport solver.

## Implementation

``` {.julia file=src/WaveField.jl}
module WaveField

using Unitful
using GeometryBasics

export AiryWaveComponent, AiryWaveField, energy_flux, group_velocity, transport_velocity

# =============================================================================
# Types
# =============================================================================

"""
    AiryWaveComponent(; amplitude, period, direction, phase=0.0, attenuation=0.0u"m^-1")

A single monochromatic wave component:

- `amplitude` — wave height H (crest-to-trough) in meters.
- `period` — wave period T in seconds.
- `direction` — propagation angle θ in radians (0 = +x, π/2 = +y).
- `phase` — phase offset in radians (reserved for future use).
- `attenuation` — spatial decay coefficient in m⁻¹ (reserved for future use).
"""
@kwdef struct AiryWaveComponent
    amplitude::typeof(1.0u"m")       = 1.0u"m"
    period::typeof(1.0u"s")          = 10.0u"s"
    direction::Float64               = 0.0
    phase::Float64                   = 0.0
    attenuation::typeof(1.0u"m^-1")  = 0.0u"m^-1"
end

"""
    AiryWaveField(; components, breaker_index=0.78, gravity=9.81u"m/s^2", density=1025.0u"kg/m^3")

A superposition of `AiryWaveComponent`s. Calling `wf(water_depth)` returns the resultant near-bed orbital velocity vector and its depth derivative. Use `transport_velocity()` to construct a callable compatible with the `Facies.wave_velocity` interface.

- `breaker_index` — γ_b for depth-limited breaking (default 0.78).
- `gravity` — gravitational acceleration.
- `density` — water density (for energy flux diagnostics).
"""
@kwdef struct AiryWaveField
    components::Vector{AiryWaveComponent} = AiryWaveComponent[]
    breaker_index::Float64               = 0.78
    gravity::typeof(1.0u"m/s^2")         = 9.81u"m/s^2"
    density::typeof(1.0u"kg/m^3")        = 1025.0u"kg/m^3"
end

# =============================================================================
# Dispersion relation
# =============================================================================

"""
    solve_dispersion(ω, h, g; tol, maxiter) -> k

Solve ω² = g k tanh(k h) for wave number k using Newton–Raphson iteration,
starting from the deep-water approximation k₀ = ω²/g. All arguments are
plain Float64 in SI units.
"""
function solve_dispersion(ω::Float64, h::Float64, g::Float64;
                          tol::Float64=1e-8, maxiter::Int=50)
    h <= 0.0 && return 0.0
    k = ω^2 / g                        # deep-water initial guess
    for _ in 1:maxiter
        kh = k * h
        th = tanh(kh)
        f  = ω^2 - g * k * th
        df = -g * (th + k * h * (1.0 - th^2))
        abs(df) < 1e-30 && break
        dk = -f / df
        k += dk
        abs(dk) < tol * abs(k) && break
    end
    return max(k, 0.0)
end

# =============================================================================
# Per-component orbital velocity (all SI, no units)
# =============================================================================

"""
    _orbital_velocity(H, T, k, h, γ_b) -> (u_b, H_eff)

Near-bed orbital velocity amplitude and depth-limited wave height.
All arguments in SI (m, s), returns (m/s, m).
"""
function _orbital_velocity(H::Float64, T::Float64, k::Float64, h::Float64, γ_b::Float64)
    h <= 0.0 && return (0.0, 0.0)

    # Depth-limited breaking
    H_eff = min(H, γ_b * h)

    # u_b = π H / (T sinh(kh))
    kh = k * h
    sh = sinh(max(kh, 1e-10))
    u_b = π * H_eff / (T * sh)

    return (u_b, H_eff)
end

# =============================================================================
# Velocity vector at a given depth (SI, no units)
# =============================================================================

function _velocity_si(wf::AiryWaveField, h::Float64)
    g  = ustrip(u"m/s^2", wf.gravity)
    γ_b = wf.breaker_index
    vx = 0.0
    vy = 0.0

    for comp in wf.components
        H  = ustrip(u"m", comp.amplitude)
        T  = ustrip(u"s", comp.period)
        ω  = 2π / T
        k  = solve_dispersion(ω, h, g)
        u_b, _ = _orbital_velocity(H, T, k, h, γ_b)

        vx += u_b * cos(comp.direction)
        vy += u_b * sin(comp.direction)
    end

    return (vx, vy)
end

# =============================================================================
# Callable interface: (::AiryWaveField)(water_depth) -> (Vec2, Vec2)
# =============================================================================

"""
    (wf::AiryWaveField)(water_depth)

Evaluate the wave field at `water_depth`. Returns the resultant near-bed orbital velocity vector and its depth derivative in units of m/s and 1/s, respectively. The derivative is computed using finite differences.

Use `transport_velocity()` to construct an effective sediment transport function.
"""
function (wf::AiryWaveField)(water_depth)
    h = ustrip(u"m", water_depth)

    vx, vy = _velocity_si(wf, h)

    # Shear = dv/dh via central differences
    δ = max(abs(h) * 1e-4, 1e-4)
    vx_p, vy_p = _velocity_si(wf, h + δ)
    vx_m, vy_m = _velocity_si(wf, max(0.0, h - δ))
    sx = (vx_p - vx_m) / (2δ)
    sy = (vy_p - vy_m) / (2δ)

    return (Vec2(vx * u"m/s", vy * u"m/s"),
            Vec2(sx * u"s^-1", sy * u"s^-1"))
end

"""
    transport_velocity(wf::AiryWaveField; max_speed)

Construct an effective sediment transport velocity
from an Airy wave field.

The magnitude of the orbital velocity profile is
normalised to its estimated maximum, then scaled
to the prescribed maximum sediment transport speed.
The direction of the resultant wave field is preserved.

Returns a callable compatible with Facies.wave_velocity.
"""
function transport_velocity(wf::AiryWaveField; max_speed)
    V = ustrip(u"m/s", max_speed)

    isfinite(V) && V >= 0 || throw(ArgumentError(
        "max_speed must be finite and non-negative."))

    zero_transport = _ -> (
        Vec2(0.0u"m/yr", 0.0u"m/yr"),
        Vec2(0.0u"yr^-1", 0.0u"yr^-1")
    )

    iszero(V) && return zero_transport

    active = filter(c -> c.amplitude > 0u"m",
                    wf.components)

    isempty(active) && throw(ArgumentError(
        "Cannot normalise an inactive wave field."))

    # Include component breaking depths explicitly.
    breaking_depths = [
        ustrip(u"m", c.amplitude) / wf.breaker_index
        for c in active
    ]

    g = ustrip(u"m/s^2", wf.gravity)

    wavelengths = [
        g * ustrip(u"s", c.period)^2 / (2π)
        for c in active
    ]

    # Search across shallow, intermediate and deep water.
    h_min = minimum(breaking_depths) * 1e-4
    h_max = 10 * max(maximum(breaking_depths),
                     maximum(wavelengths))

    depths = sort!(unique!(vcat(
        exp.(range(log(h_min), log(h_max);
                   length=1024)),
        breaking_depths
    )))

    speed(h) = hypot(_velocity_si(wf, h)...)

    peak, i = findmax(speed.(depths))

    # Refine the estimated maximum.
    for _ in 1:3
        lo = depths[max(1, i-1)]
        hi = depths[min(length(depths), i+1)]

        depths = sort!(unique!(vcat(
            collect(range(lo, hi; length=33)),
            depths[i]
        )))

        peak, i = findmax(speed.(depths))
    end

    # Reference magnitude before directional cancellation.
    reference_peak = sum(
        first(_orbital_velocity(
            ustrip(u"m", c.amplitude),
            ustrip(u"s", c.period),
            solve_dispersion(
                2π / ustrip(u"s", c.period), h, g),
            h, wf.breaker_index))
        for (c, h) in zip(active, breaking_depths)
    )

    isfinite(peak) &&
        peak > sqrt(eps(Float64)) * reference_peak ||
        throw(ArgumentError(
            "Cannot normalise a near-zero resultant wave field."))

        factor = V / peak

        return h -> begin
            h <= 0u"m" && return zero_transport(h)

            v, s = wf(h)

            velocity = Vec2(
                uconvert(u"m/yr", factor * v[1]),
                uconvert(u"m/yr", factor * v[2])
            )

            shear = Vec2(
                uconvert(u"yr^-1", -factor * s[1]),
                uconvert(u"yr^-1", -factor * s[2])
            )

            return velocity, shear
        end
    end

# =============================================================================
# Diagnostics: group velocity and energy flux
# =============================================================================

"""
    group_velocity(comp, h, g) -> c_g  [m/s]

Group velocity from linear theory: c_g = c · n where
n = ½(1 + 2kh / sinh(2kh)) and c = ω/k.
"""
function group_velocity(comp::AiryWaveComponent, h_m::Float64, g::Float64)
    T  = ustrip(u"s", comp.period)
    ω  = 2π / T
    k  = solve_dispersion(ω, h_m, g)
    k <= 0.0 && return 0.0
    kh = k * h_m
    c  = ω / k
    n  = 0.5 * (1.0 + 2kh / sinh(max(2kh, 1e-10)))
    return c * n
end

"""
    energy_flux(wf::AiryWaveField, water_depth) -> E  [W/m]

Total wave energy flux per unit crest length from all components:
E = Σ (1/8) ρ g H_eff² c_g
"""
function energy_flux(wf::AiryWaveField, water_depth)
    h  = ustrip(u"m", water_depth)
    g  = ustrip(u"m/s^2", wf.gravity)
    ρ  = ustrip(u"kg/m^3", wf.density)
    γ_b = wf.breaker_index

    E = 0.0
    for comp in wf.components
        H  = ustrip(u"m", comp.amplitude)
        T  = ustrip(u"s", comp.period)
        ω  = 2π / T
        k  = solve_dispersion(ω, h, g)
        _, H_eff = _orbital_velocity(H, T, k, h, γ_b)
        c_g = group_velocity(comp, h, g)
        E += (1.0 / 8.0) * ρ * g * H_eff^2 * c_g
    end
    return E * u"W/m"
end

end
```

## Example: wave-induced sediment transport

This example illustrates the influence of wave-induced sediment transport on the depositional architecture of a synthetic carbonate platform. Two simulations are run over 0.2 Myr using identical initial topography, carbonate production, subsidence, sea-level variations and diffusion parameters.

The reference simulation includes diffusive transport only, while the second introduces directional sediment transport associated with a swell of 1.5 m wave height and 8 s period. The maximum effective sediment transport velocity is prescribed at 0.5 m/yr.

The resulting cross-sections illustrate how wave-induced sediment transport modifies sediment accumulation and platform geometry. The difference in final sediment thickness highlights a local increase of approximately 6.7 m near the platform margin, associated with a more pronounced basinward extension of the platform. Changes in bathymetry can subsequently influence carbonate production, so differences between the simulations reflect the coupled response of production and transport rather than sediment redistribution alone.

The prescribed maximum transport velocity is illustrative and does not constitute a hydrodynamically calibrated sediment transport rate.

![Carbonate platform development after 0.2 Myr: (a) without wave-induced transport, (b) with wave-induced transport and (c) difference in final sediment thickness (wave simulation minus reference).](./fig/wave_transport_comparison.png)

```{.julia .task file=examples/wavefield/airy_test.jl}
#| creates:
#|   - data/output/airy-wave-test-0.0.h5
#|   - data/output/airy-wave-test-0.5.h5
#|   - docs/src/_fig/wave_transport_comparison.png
#| collect: figures
module AiryTest

using Unitful
using CarboKitten
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux, transport_velocity
using CairoMakie: Figure, Axis, linkxaxes!, linkyaxes!, lines!, hlines!, save
using CarboKitten.Output.H5Reader: load_slice
using CarboKitten.Output.Storage: sediment_thickness, section_axis
using CarboKitten.Visualization: sediment_profile!

# ── 1. Basic sanity: single swell ──────────────────────────────────────

wf = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
])

# Evaluate at several depths
for h in [5.0, 10.0, 20.0, 50.0, 100.0]
    v, s = wf(h * u"m")
    E = energy_flux(wf, h * u"m")
    println("h=$(h)m  v=$(v)  shear=$(s)  E=$(E)")
end

# ── 2. Compare deep-water and depth-limited orbital velocities ──

v_deep, _  = wf(50.0u"m")
v_shallow, _ = wf(0.5u"m")
println("\nDeep velocity: $(v_deep)")
println("Shallow velocity (depth-limited): $(v_shallow)")

# ── 3. Multi-directional sea state ─────────────────────────────────────

wf2 = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
    AiryWaveComponent(amplitude=0.5u"m", period=5.0u"s", direction=π/4),
    AiryWaveComponent(amplitude=0.3u"m", period=12.0u"s", direction=-π/6),
])

v, s = wf2(10.0u"m")
println("\nMulti-directional at 10m: v=$(v)  shear=$(s)")

# ── 4. Plug into ALCAP facies (backward compat demo) ───────────────────
function run_example(max_speed)
    speed = ustrip(u"m/yr", max_speed)
    tag = "airy-wave-test-$(speed)"

input = ALCAP.Input(
    tag = tag,
    box = Box{Coast}(grid_size=(50, 25), phys_scale=150.0u"m"),
    time = TimeProperties(Δt=0.0002u"Myr", steps=1000),
    output = Dict(
        :profile => OutputSpec(slice=(:, 13), write_interval=10)),
    ca_interval = 1,
    ca_random_seed = 0,
    initial_topography = (x, y) -> -x / 300.0,
    sea_level = t -> 4.0u"m" * sin(2π * t / 0.2u"Myr"),
    subsidence_rate = 50.0u"m/Myr",
    disintegration_rate = 50.0u"m/Myr",
    lithification_time = 100.0u"yr",
    insolation = 400.0u"W/m^2",
    sediment_buffer_size = 50,
    depositional_resolution = 0.5u"m",
    facies = [ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = ALCAP.Example.FACIES[1].production,
        transport_coefficient = 50.0u"m/yr",
        wave_velocity = transport_velocity(wf; max_speed=max_speed),
        name = "airy-swell")])

mkpath("data/output")
filename = "data/output/$(tag).h5"
run_model(Model{ALCAP}, input, filename)
return filename

end

a = run_example(0.0u"m/yr")
b = run_example(0.5u"m/yr")

profile_a = load_slice(a, :profile)
profile_b = load_slice(b, :profile)

# Horizontal coordinates in kilometres
x = ustrip.(u"km", section_axis(profile_a))

# Final cumulative net sediment thickness in metres
ha = ustrip.(u"m", sediment_thickness(profile_a)[:, end])
hb = ustrip.(u"m", sediment_thickness(profile_b)[:, end])

# Thickness difference: wave simulation minus reference
delta_h = hb .- ha

@assert length(x) == length(ha) == length(hb)
@assert section_axis(profile_a) == section_axis(profile_b)

fig = Figure(size=(1000, 1050))

ax1 = Axis(fig[1, 1],
    title="(a) Without wave-induced transport")

ax2 = Axis(fig[2, 1],
    title="(b) With wave-induced transport (0.5 m/yr)")

ax3 = Axis(fig[3, 1],
    title="(c) Difference in final sediment thickness",
    xlabel="Distance (km)",
    ylabel="Thickness difference (m)")

sediment_profile!(ax1, profile_a)
sediment_profile!(ax2, profile_b)

ax1.title = "(a) Without wave-induced transport"
ax2.title = "(b) With wave-induced transport (0.5 m/yr)"
ax1.xlabel = "Distance (km)"
ax2.xlabel = "Distance (km)"
ax1.ylabel = "Elevation (m)"
ax2.ylabel = "Elevation (m)"

hlines!(ax3, [0.0]; color=:grey, linestyle=:dash)
lines!(ax3, x, delta_h; color=:steelblue, linewidth=2)

linkxaxes!(ax1, ax2, ax3)
linkyaxes!(ax1, ax2)

mkpath("docs/src/_fig")
save("docs/src/_fig/wave_transport_comparison.png", fig)

end
```

## Unit tests

```{.julia file=test/WaveFieldSpec.jl}
using Test
using Unitful
using CarboKitten.WaveField:
        AiryWaveField, AiryWaveComponent,
        transport_velocity
@testset "Effective wave transport" begin

    wf = AiryWaveField(components=[
        AiryWaveComponent(
            amplitude=1.5u"m",
            period=8.0u"s",
            direction=π/4)
    ])

    wv = transport_velocity(wf; max_speed=5.0u"m/yr")

    @testset "Maximum speed and direction" begin
        v, _ = wv((1.5/0.78)*u"m")
        @test isapprox(
            hypot(ustrip.(u"m/yr", v)...), 5.0;
            rtol=1e-6)

        for h in [1.0, 5.0, 10.0, 25.0, 50.0]
            v, s = wv(h*u"m")
            @test isapprox(v[1], v[2])
            @test hypot(ustrip.(u"m/yr", v)...) <= 5.00001

            dh = 1e-5u"m"
            vp, _ = wv(h*u"m" + dh)
            vm, _ = wv(h*u"m" - dh)

            @test isapprox(s, -(vp-vm)/(2dh);
                rtol=1e-5)
        end
    end

    @testset "Multidirectional transport" begin
        wf2 = AiryWaveField(components=[
            AiryWaveComponent(
                amplitude=1.5u"m", period=8.0u"s",
                direction=0.0),
            AiryWaveComponent(
                amplitude=0.5u"m", period=5.0u"s",
                direction=π/4),
            AiryWaveComponent(
                amplitude=0.3u"m", period=12.0u"s",
                direction=-π/6)
        ])

        wv2 = transport_velocity(wf2; max_speed=5.0u"m/yr")

        for h in [0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0]
            u, _ = wf2(h*u"m")
            v, _ = wv2(h*u"m")

            ux, uy = ustrip.(u"m/s", u)
            vx, vy = ustrip.(u"m/yr", v)

            @test isapprox(atan(uy, ux), atan(vy, vx);
                atol=1e-8)
            @test hypot(vx, vy) <= 5.00001
        end
    end

    @testset "Edge cases" begin
        for h in [-10.0, 0.0]
            v, s = wv(h*u"m")
            @test all(iszero, v)
            @test all(iszero, s)
        end

        wv0 = transport_velocity(wf; max_speed=0.0u"m/yr")
        v, s = wv0(10.0u"m")
        @test all(iszero, v)
        @test all(iszero, s)

        @test_throws ArgumentError transport_velocity(
            wf; max_speed=-1.0u"m/yr")

        opposed = AiryWaveField(components=[
            AiryWaveComponent(
                amplitude=1.5u"m", period=8.0u"s",
                direction=0.0),
            AiryWaveComponent(
                amplitude=1.5u"m", period=8.0u"s",
                direction=π)
        ])

        @test_throws ArgumentError transport_velocity(
            opposed; max_speed=5.0u"m/yr")
    end
end
```