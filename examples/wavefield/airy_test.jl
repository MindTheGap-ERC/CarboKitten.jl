# ~/~ begin <<docs/src/wavefield.md#examples/wavefield/airy_test.jl>>[init]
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
# ~/~ end
