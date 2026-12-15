# ~/~ begin <<docs/src/denudation/chemical.md#examples/denudation/dissolution-parameters.jl>>[init]

module DissolutionParameters
using CairoMakie
using Unitful
using CarboKitten.Components.ChemicalDissolution: equilibrium, dissolution, karst_denudation_parameters, Facies, Input
using CarboKitten: Box, Periodic
using CarboKitten.Components.Common: in_units_of


const BOX = Box{Periodic{2}}(grid_size=(5, 5), phys_scale=1.0u"km")


const FACIES = Facies(infiltration_coefficient = 0.5,
mass_density = 2.73u"kg/m^3",
reactive_surface = 1000u"m^2/m^3")

const DIS = Input(temp = 285.0u"K",
precip  = 1.0u"m/yr",
pco2 = 10^(-1.5)*u"atm",
reactionrate = 0.1u"m/yr")


const WD = -10 .* [ 0.0663001  0.115606  0.646196
0.601523   0.130196  0.390821
0.864734   0.902935  0.670354] .*u"m"

function main()
    temp = collect(293:0.5:303) .* u"K"

    Para_result = [karst_denudation_parameters(t) for t in temp]
    Para_result_KH = [x.KH for x in Para_result]


    Eq_result = [equilibrium(t, DIS.pco2, DIS.precip, FACIES) for t in temp]
    Eq_result_concs = [x.concentration for x in Eq_result]

    Dis_result = [dissolution(t, DIS.precip, DIS.pco2, DIS.reactionrate, WD[1],FACIES) for t in temp]


    Dis_result_wd = [dissolution(temp[1], DIS.precip, DIS.pco2, DIS.reactionrate, wd, FACIES) for wd in WD]


    fig1 = Figure()
    ax1 = Axis(fig1[1,1],xlabel="Temp (K)", ylabel=" concentration (mol/L)")
    lines!(ax1,temp|>in_units_of(u"K"), Eq_result_concs|>in_units_of(u"M"))
    save("docs/src/_fig/Equilibrium_Concs.png",fig1)

    fig2 = Figure()
    ax2 = Axis(fig2[1,1],xlabel="Temp (K)", ylabel="KH")
    lines!(ax2,temp|>in_units_of(u"K"),Para_result_KH|>in_units_of(u"M/atm"))
    save("docs/src/_fig/KHTemp.png",fig2)

    fig3 = Figure()
    ax3 = Axis(fig3[1,1],xlabel="Temp (K)", ylabel="Denudation rates (m/Myr)")
    lines!(ax3,temp|>in_units_of(u"K"),Dis_result|>in_units_of(u"m/Myr"))

    ax4 = Axis(fig3[1,2],xlabel="Water Depth (m)", ylabel="Denudation rates (m/Myr)")
    scatter!(ax4, reshape(WD|>in_units_of(u"m"),9), reshape(Dis_result_wd|>in_units_of(u"m/Myr"),9))
    fig3
    save("docs/src/_fig/DissolutionExample.png",fig3)
end
end

DissolutionParameters.main()
# ~/~ end
