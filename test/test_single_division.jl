println("\n" * "-"^60)
println("Testing regions with a single division")
println("-"^60)

# A region meshed with one division in a direction has a cell that is both the
# first and the last in that direction, so it must inherit both solid walls of
# its region. Single-cell regions are also what an imported mesh consists of.

using RayTraceHeatTransfer
using Test
using StaticArrays
using GeometryBasics

# ---- helpers -----------------------------------------------------------------

# one region with black walls and a medium in radiative equilibrium
function sd_region(vertices, solid, wall_temperatures, kappa)
    region = PolyVolume2D{Float64}(vertices, solid, 1, kappa, 0.0)
    region.T_in_w = wall_temperatures
    region.epsilon = ones(length(wall_temperatures))
    region.T_in_g = -1.0
    region.q_in_g = 0.0
    return region
end;

# the unit square as one region with nx x ny cells, bottom wall hot
function sd_square(nx, ny, kappa, t_hot)
    corners = SVector(Point2{Float64}(0, 0), Point2{Float64}(1, 0),
                      Point2{Float64}(1, 1), Point2{Float64}(0, 1))
    solid = SVector(true, true, true, true)
    region = sd_region(corners, solid, [t_hot, 0.0, 0.0, 0.0], kappa)
    return RayTracingDomain2D([region], [(nx, ny)]; verbose = false)
end;

# one triangle with three solid walls and a single division
function sd_triangle(kappa, t_hot)
    corners = SVector(Point2{Float64}(0, 0), Point2{Float64}(1, 0),
                      Point2{Float64}(0, 1))
    region = sd_region(corners, SVector(true, true, true), [t_hot, 0.0, 0.0], kappa)
    return RayTracingDomain2D([region], [(1, 1)]; verbose = false)
end;

# the unit square as n^2 regions of one quadrilateral cell each
function sd_flat_quads(n, kappa, t_hot)
    xs = collect(range(0.0, 1.0, length = n + 1))
    regions = PolyVolume2D{Float64}[]
    for j in 1:n, i in 1:n
        p1 = Point2{Float64}(xs[i], xs[j])
        p2 = Point2{Float64}(xs[i + 1], xs[j])
        p3 = Point2{Float64}(xs[i + 1], xs[j + 1])
        p4 = Point2{Float64}(xs[i], xs[j + 1])
        solid = SVector(j == 1, i == n, j == n, i == 1)   # bottom, right, top, left
        t_bottom = j == 1 ? t_hot : 0.0
        push!(regions, sd_region(SVector(p1, p2, p3, p4), solid,
                                 [t_bottom, 0.0, 0.0, 0.0], kappa))
    end
    return RayTracingDomain2D(regions, fill((1, 1), n * n); verbose = false)
end;

# every quadrilateral of sd_flat_quads split along its diagonal p1-p3
function sd_flat_triangles(n, kappa, t_hot)
    xs = collect(range(0.0, 1.0, length = n + 1))
    regions = PolyVolume2D{Float64}[]
    for j in 1:n, i in 1:n
        p1 = Point2{Float64}(xs[i], xs[j])
        p2 = Point2{Float64}(xs[i + 1], xs[j])
        p3 = Point2{Float64}(xs[i + 1], xs[j + 1])
        p4 = Point2{Float64}(xs[i], xs[j + 1])
        t_bottom = j == 1 ? t_hot : 0.0
        lower_solid = SVector(j == 1, i == n, false)      # bottom, right, diagonal
        upper_solid = SVector(false, j == n, i == 1)      # diagonal, top, left
        push!(regions, sd_region(SVector(p1, p2, p3), lower_solid,
                                 [t_bottom, 0.0, 0.0], kappa))
        push!(regions, sd_region(SVector(p1, p3, p4), upper_solid,
                                 [0.0, 0.0, 0.0], kappa))
    end
    return RayTracingDomain2D(regions, fill((1, 1), 2 * n * n); verbose = false)
end;

# rays of a :pathlength trace that were not recorded
function sd_lost_rays(domain, n_rays)
    domain(n_rays; method = :pathlength, verbose = false)
    return sum(domain.ray_counts) - RayTraceHeatTransfer.n_rays(domain.path_store)
end;

# solved gas temperature on the n x n grid of squares, averaged over the cells
# in each square
function sd_temperature_grid(domain, n, n_rays)
    domain(n_rays; method = :exchange, verbose = false)
    smooth!(domain; verbose = false)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    total = zeros(n, n)
    hits = zeros(Int, n, n)
    for region in domain.fine_mesh, cell in region
        i = clamp(floor(Int, cell.midPoint[1] * n) + 1, 1, n)
        j = clamp(floor(Int, cell.midPoint[2] * n) + 1, 1, n)
        total[i, j] += cell.T_g
        hits[i, j] += 1
    end
    return total ./ hits
end;

# ---- tests -------------------------------------------------------------------

@testset "Cells inherit every solid wall of their region" begin
    # an all-solid square with nx x ny cells has 2 nx + 2 ny solid cell walls
    for (nx, ny) in ((1, 1), (1, 3), (3, 1), (3, 3))
        domain = sd_square(nx, ny, 1.0, 1000.0)
        @test length(domain.surface_mapping) == 2 * nx + 2 * ny
    end
    @test length(sd_triangle(1.0, 1000.0).surface_mapping) == 3
    println("  solid walls inherited by the cells of single-division regions")
end

@testset "No rays lost on single-division regions" begin
    for (nx, ny) in ((1, 1), (1, 3), (3, 1))
        @test sd_lost_rays(sd_square(nx, ny, 1.0, 1000.0), 10^5) == 0
    end
    @test sd_lost_rays(sd_triangle(1.0, 1000.0), 10^5) == 0
    @test sd_lost_rays(sd_flat_quads(4, 1.0, 1000.0), 10^5) == 0
    @test sd_lost_rays(sd_flat_triangles(4, 1.0, 1000.0), 10^5) == 0
    println("  no rays lost in :pathlength traces")
end

@testset "Single-cell regions reproduce the structured build" begin
    n, n_rays = 8, 10^6
    reference = sd_temperature_grid(sd_square(n, n, 1.0, 1000.0), n, n_rays)
    quads = sd_temperature_grid(sd_flat_quads(n, 1.0, 1000.0), n, n_rays)
    triangles = sd_temperature_grid(sd_flat_triangles(n, 1.0, 1000.0), n, n_rays)
    d_quads = maximum(abs.(quads .- reference))
    d_triangles = maximum(abs.(triangles .- reference))
    println("  largest gas temperature difference from the structured build [K]: ",
            "quadrilaterals ", round(d_quads; digits = 3),
            ", triangles ", round(d_triangles; digits = 3))
    # a lost solid wall shifts temperatures by hundreds of kelvin
    @test d_quads < 25.0
    @test d_triangles < 25.0
end