println("\n" * "-"^60)
println("Testing 3D view factors between polygons of any shape")
println("-"^60)

# viewFactor3D takes planar polygons with any number of vertices, convex or not, in any
# order around the polygon.

using RayTraceHeatTransfer
using Test

# ---- helpers -----------------------------------------------------------------

# regular polygon with n vertices on the unit circle, at height z
function vp_regular(n, z, T = Float64)
    polygon = zeros(T, n, 3)
    for k in 1:n
        angle = T(2 * (k - 1)) / n
        polygon[k, :] = [cospi(angle), sinpi(angle), T(z)]
    end
    return polygon
end

# the n + 2 surfaces of a closed prism of unit height
function vp_prism(n, T = Float64)
    bottom = vp_regular(n, 0, T)
    top = vp_regular(n, 1, T)
    surfaces = [bottom, top]
    for k in 1:n
        next = mod1(k + 1, n)
        push!(surfaces, [bottom[[k, next], :]; top[[next, k], :]])
    end
    return surfaces
end

# sums of the view factors from every surface to all the others
function vp_row_sums(surfaces)
    n = length(surfaces)
    sums = zeros(eltype(surfaces[1]), n)
    for i in 1:n, j in i+1:n
        F_ij, F_ji, _, _ = viewFactor3D(surfaces[i], surfaces[j])
        sums[i] += F_ij
        sums[j] += F_ji
    end
    return sums
end

# L-shaped polygon at height z, and the two rectangles it consists of
vp_L(z) = [0.0 0.0 z; 2.0 0.0 z; 2.0 1.0 z; 1.0 1.0 z; 1.0 2.0 z; 0.0 2.0 z]
vp_L_parts(z) = ([0.0 0.0 z; 2.0 0.0 z; 2.0 1.0 z; 0.0 1.0 z],
                 [0.0 1.0 z; 1.0 1.0 z; 1.0 2.0 z; 0.0 2.0 z])

# wall beside the unit square, from height `low` to height 1
vp_wall(low) = [0.0 1.5 low; 1.0 1.5 low; 1.0 1.5 1.0; 0.0 1.5 1.0]
vp_square(z) = [0.0 0.0 z; 1.0 0.0 z; 1.0 1.0 z; 0.0 1.0 z]

# ---- tests -------------------------------------------------------------------

@testset "Closed prism with $n sides" for n in (5, 6, 8, 12)
    println("  closed prism with $n sides")
    @test all(isapprox.(vp_row_sums(vp_prism(n)), 1; atol = 1e-12))
    # the area of a regular polygon on the unit circle
    _, _, area, _ = viewFactor3D(vp_regular(n, 0), vp_regular(n, 1))
    @test isapprox(area, n * sinpi(2 / n) / 2; rtol = 1e-12)
end

@testset "Closed prism in BigFloat" begin
    println("  closed prism in BigFloat")
    @test all(isapprox.(vp_row_sums(vp_prism(5, BigFloat)), 1; atol = 1e-60))
end

@testset "Polygon that is not convex, from any first vertex" begin
    println("  polygon that is not convex, from any first vertex")
    # the heat exchanged by the parts adds up to that of the whole
    exchanged = 0.0
    for lower in vp_L_parts(0.0), upper in vp_L_parts(1.0)
        F, _, area, _ = viewFactor3D(lower, upper)
        exchanged += area * F
    end
    for shift in 0:5
        lower = circshift(vp_L(0.0), (shift, 0))
        F, _, area, _ = viewFactor3D(lower, vp_L(1.0))
        @test isapprox(area, 3; rtol = 1e-12)
        @test isapprox(area * F, exchanged; rtol = 1e-10)
    end
end

@testset "Extra vertex on an edge, from any first vertex" begin
    println("  extra vertex on an edge, from any first vertex")
    F_ref, _, _, _ = viewFactor3D(vp_square(0.0), vp_square(1.0))
    extra = [0.0 0.0 0.0; 0.5 0.0 0.0; 1.0 0.0 0.0; 1.0 1.0 0.0; 0.0 1.0 0.0]
    for shift in 0:4
        F, _, area, _ = viewFactor3D(circshift(extra, (shift, 0)), vp_square(1.0))
        @test isapprox(F, F_ref; rtol = 1e-10)
        @test isapprox(area, 1; rtol = 1e-12)
    end
end

@testset "Invalid pairs raise an error" begin
    println("  invalid pairs raise an error")
    square = vp_square(0.0)
    # touching the plane is fine, crossing it is not, whichever polygon comes first
    @test viewFactor3D(square, vp_wall(0.0))[1] > 0
    @test_throws "polygon 2 crosses" viewFactor3D(square, vp_wall(-0.5))
    @test_throws "polygon 1 crosses" viewFactor3D(vp_wall(-0.5), square)
    # one vertex lifted out of the plane
    bent = vp_regular(6, 0)
    bent[4, 3] = 0.1
    @test_throws "not coplanar" viewFactor3D(bent, vp_regular(6, 1))
end

println("3D view factors: correct for polygons of any shape")