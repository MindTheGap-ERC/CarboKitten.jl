# ~/~ begin <<docs/src/denudation/denudation.md#test/Components/DenudationSpec.jl>>[init]
module DenudationSpec
using Test
using Unitful

using CarboKitten
using CarboKitten.Components.Common
using CarboKitten.Components.SedimentBuffer: push_sediment!
using CarboKitten.Components: Denudation as D
using CarboKitten.Components.Denudation: dominant_facies, slope_kernel, slope_function



@testset "Components/Denudation" begin 
    @testset "dominant_facies" begin
        state = record_type(:State, D)(
            step=0,
            bathymetry=zeros(Height, 3,3),
            sediment_thickness=zeros(Height, 3,3),
            sediment_buffer = zeros(Float64,10,3,3,3)
        )
        some_sed = zeros(Float64,3,3,3)
        some_sed[1,:,:] .+= 1.0
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 1    

        some_sed[2,:,:] .+= 2.0 
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 2

        some_sed[3,:,:] .+= 3.0 
        push_sediment!(state, some_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 3

        # if there's no maximum, takes the first index
        same_sed = ones(Float64,3,3,3)
        push_sediment!(state, same_sed)
        @test dominant_facies(state, CartesianIndex(1,1), 2.0) == 1

    end

    @testset "slope_kernel" begin

        dx = 1.0u"m"

        flat = ones(3,3).*u"m"
        @test slope_kernel(flat, dx) ≈ 0.0

        cons_x = [ 5.0  4.0  3.0;
                   5.0  4.0  3.0;
                   5.0  4.0  3.0].*u"m"
        @test slope_kernel(cons_x, dx) ≈ 45.0

        cons_y = [ 5.0  5.0  5.0;
                   4.0  4.0  4.0;
                   3.0  3.0  3.0].*u"m"
        @test slope_kernel(cons_y, dx) ≈ 45.0

        cons_xy = [5.0  4.0  3.0;
                   6.0  5.0  4.0;
                   7.0  6.0  5.0].*u"m"
        @test slope_kernel(cons_xy, dx) ≈ atan(sqrt(2.0)) * (180.0 / π)

        # smaller step
        @test slope_kernel(cons_x, 0.5u"m") ≈ atan(2.0) * (180.0 / π)

        # local minimum
        loc_min = [ 5.0  5.0  6.0;
                   5.0  1.0  3.0;
                   18.0  7.0  8.0].*u"m"
        @test slope_kernel(loc_min, dx) ≈ 0.0

    end

    @testset "slope_function" begin
        test_box = Box{Periodic{2}}(grid_size=(5,5), phys_scale=1.0u"m")

        wd_flat = ones(5,5).*u"m"

        slope_fn = slope_function(test_box)
        slope = Array{Float64}(undef, test_box.grid_size...)

        slope_fn(wd_flat, slope, test_box.phys_scale)

        @test all(slope .≈ 0.0)

        wd_cons_x =[ 5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;
                   5.0  4.0  3.0  2.0  1.0;].*u"m"

        slope_fn(wd_cons_x, slope, test_box.phys_scale)

        # edges won't be the same bc. of periodic conditions
        @test all(slope[2:end-1,2:end-1] .≈ 45.0)


    end

end

end
# ~/~ end
