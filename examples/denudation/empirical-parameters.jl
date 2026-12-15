# ~/~ begin <<docs/src/denudation/empirical.md#examples/denudation/empirical-parameters.jl>>[init]

module EmpiricalParamPlot
using CairoMakie

using CarboKitten
using Unitful

using CarboKitten.Components.EmpiricalDenudation: empirical_denudation
using CarboKitten.Components.Denudation: slope_kernel
using CarboKitten.Components.Common: in_units_of

const slope = 30

function main()
    precip = collect(0.4:0.01:2.0) .*u"m/yr"

    result = Vector{typeof(1.0u"m/yr")}(undef, size(precip))

    for i in eachindex(precip)
        result[i] = empirical_denudation(precip[i], slope)
    end

    fig = Figure()
    ax = Axis(fig[1,1], xlabel="Precipitation (m/yr)", ylabel="Denudation rates (m/Myr)")
    lines!(ax, precip|>in_units_of(u"m/yr"), result|>in_units_of(u"m/Myr"))
    save("docs/src/_fig/EmpiricalPrecipitation.png" ,fig)
end

end

EmpiricalParamPlot.main()
# ~/~ end
