# ~/~ begin <<docs/src/production/modifiers.md#examples/production/stress-plot.jl>>[init]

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
# ~/~ end
