println("\n" * "-"^60)
println("Testing 3D view factors for any size, place and orientation")
println("-"^60)

# View factors depend on shape only. Scaling, moving or rotating an enclosure must leave
# them unchanged, up to the rounding of the coordinates.

using RayTraceHeatTransfer
using LinearAlgebra
using Test

# ---- helpers -----------------------------------------------------------------

# corners and faces of a box of the given height with a 1 x 1 base
vi_box(height) = [0 0 0; 0 0 1; 0 1 0; 0 1 1; 1 0 0; 1 0 1; 1 1 0; 1 1 1] .* [1 1 height]
vi_box_faces() = [1 2 4 3; 5 6 8 7; 1 5 7 3; 2 6 8 4; 3 4 8 7; 1 2 6 5]

# rotation about the three axes, so that no face stays aligned with them
function vi_rotation()
    a, b, c = 0.3, 0.7, 1.1
    return [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1] *
           [cos(b) 0 sin(b); 0 1 0; -sin(b) 0 cos(b)] *
           [1 0 0; 0 cos(c) -sin(c); 0 sin(c) cos(c)]
end

# view factors between the elements of an enclosure with 3 x 3 elements per face
function vi_view_factors(points, faces)
    n = size(faces, 1)
    domain = ViewFactorDomain3D(points, faces, 3, zeros(n), fill(300.0, n), ones(n))
    domain(; verbose = false)
    return domain.F_raw
end

# ---- tests -------------------------------------------------------------------

@testset "Box of height $height" for height in (1.0, 0.1, 0.001)
    println("  box of height $height, scaled, moved and rotated")
    points = vi_box(height)
    reference = vi_view_factors(points, vi_box_faces())
    for size_factor in (1e-3, 1.0, 10.0, 1e3), distance in (0.0, 100.0),
        rotation in (Matrix(1.0I, 3, 3), vi_rotation())

        # the distance is measured in sizes of the box
        moved = (points * rotation' .+ distance) .* size_factor
        F = vi_view_factors(moved, vi_box_faces())
        @test maximum(abs, F .- reference) < 1e-8
    end
end

@testset "Pair of polygons and their areas" begin
    println("  a pair of polygons and their areas")
    # two unit squares facing each other at unit distance
    lower = [0.0 0.0 0.0; 1.0 0.0 0.0; 1.0 1.0 0.0; 0.0 1.0 0.0]
    upper = lower .+ [0.0 0.0 1.0]
    F_ref, _, _, _ = viewFactor3D(lower, upper)
    for size_factor in (1e-3, 1e3), distance in (0.0, 100.0)
        moved(polygon) = (polygon .+ distance) .* size_factor
        F_AB, F_BA, area_A, area_B = viewFactor3D(moved(lower), moved(upper))
        @test isapprox(F_AB, F_ref; rtol = 1e-10)
        @test isapprox(F_BA, F_ref; rtol = 1e-10)
        @test isapprox(area_A, size_factor^2; rtol = 1e-10)
        @test isapprox(area_B, size_factor^2; rtol = 1e-10)
    end
end

@testset "Small elements keep their four corners" begin
    println("  small elements keep their four corners")
    # edges far below a hundredth of a millimetre, in both 3D domains
    points = vi_box(1.0) .* 1e-6
    faces = vi_box_faces()
    inputs = (points, faces, 2, zeros(6), fill(300.0, 6), ones(6))
    for domain in (ViewFactorDomain3D(inputs...), RayTracingDomain3D_surfaces(inputs...))
        @test all(length(e.vertices) == 4 for e in elementFaces(domain))
        @test isapprox(sum(e.area for e in elementFaces(domain)), 6e-12; rtol = 1e-10)
    end
end

@testset "An enclosure that is not convex raises an error" begin
    println("  an enclosure that is not convex raises an error")
    outline = [0 0; 2 0; 2 1; 1 1; 1 2; 0 2.0]      # L-shaped floor plan
    points = [outline zeros(6); outline ones(6)]
    faces = [1 2 8 7; 2 3 9 8; 3 4 10 9; 4 5 11 10; 5 6 12 11; 6 1 7 12;
             1 2 3 4; 1 4 5 6; 7 8 9 10; 7 10 11 12]
    @test_throws "convex enclosure" vi_view_factors(points, faces)

    # a box whose roof is four triangles, with the middle moved down by `dent`
    dented_box(dent) = [vi_box(1.0); 0.5 0.5 1-dent]
    dented_faces = [1 2 4 3; 5 6 8 7; 1 5 6 2; 3 4 8 7; 1 3 7 5;
                    2 4 9 9; 4 8 9 9; 8 6 9 9; 6 2 9 9]
    # the row sums do not show the smaller dents
    for dent in (1e-1, 1e-2, 1e-3, 1e-5)
        @test_throws "convex enclosure" vi_view_factors(dented_box(dent), dented_faces)
    end
    # a flat roof and a roof that points outwards are convex
    for dent in (0.0, -1e-5, -0.1)
        @test size(vi_view_factors(dented_box(dent), dented_faces), 1) > 0
    end
end

println("3D view factors: unchanged by size, place and orientation")