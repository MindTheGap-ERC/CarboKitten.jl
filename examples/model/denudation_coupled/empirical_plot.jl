using CairoMakie
using CarboKitten.Visualization: sediment_profile, summary_plot, stratigraphic_column!
using CarboKitten.Export: read_slice, Header, DataSlice, read_column, DataColumn, sediment_thickness

using Unitful

include("denudation_plot.jl")
using .DenudationPlot: plot_barrel


const den_type = "empirical_denudation"
const save_path = "docs/src/_fig"

const HDF5_file = "data/output/$(den_type).h5"

header, data = read_slice(HDF5_file, :profile)

const location = 25

save("$(save_path)/$(den_type)_barrel_location_$(location).png", plot_barrel(header, data, location))
save("docs/src/_fig/$(den_type)_sediment_profile.png", sediment_profile(header, data))
save("docs/src/_fig/$(den_type)_summary.png", summary_plot(HDF5_file))