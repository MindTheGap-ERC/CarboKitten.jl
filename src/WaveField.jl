# ~/~ begin <<docs/src/wavefield.md#src/WaveField.jl>>[init]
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
# ~/~ end
