# ~/~ begin <<docs/src/denudation/physical_erosion.md#examples/denudation/physical-parameters.jl>>[init]
module PhysicalParameters

using CairoMakie
using Unitful
using CarboKitten.Components.PhysicalErosion: physical_erosion
using CarboKitten.Components.Common: in_units_of

const inf = 0.5
const erodibility = 0.0025u"m/yr"

function main()
    SLOPE = collect(1:0.2:30)

    DEN_MASS = [physical_erosion(s, inf, erodibility) for s in SLOPE]

    fig = Figure()
    ax = Axis(fig[1,1], xlabel="Slope (degrees)", ylabel="Denudation rates (m/Myr)")
    lines!(ax, SLOPE, DEN_MASS|>in_units_of(u"m/Myr"))
    save("docs/src/_fig/PhysicalSlope.png", fig)
end
end

PhysicalParameters.main()
# ~/~ end
