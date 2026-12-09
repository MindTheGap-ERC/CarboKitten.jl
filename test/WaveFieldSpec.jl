# ~/~ begin <<docs/src/wavefield.md#test/WaveFieldSpec.jl>>[init]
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
# ~/~ end
