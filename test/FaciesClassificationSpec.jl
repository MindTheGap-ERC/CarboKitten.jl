# ~/~ begin <<docs/src/facies-classification.md#test/FaciesClassificationSpec.jl>>[init]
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
# ~/~ end
