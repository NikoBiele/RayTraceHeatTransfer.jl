println("\n" * "-"^60)
println("Testing 2D domains built from tables")
println("-"^60)

# RayTracingDomain2D(points, cells; walls, ...) builds a domain from the tables a
# mesher delivers. It must give the same domain as the constructor from regions,
# map every element back to its row, and refuse a mesh whose boundary is open.

using RayTraceHeatTransfer
using Test
using StaticArrays
using GeometryBasics

# ---- helpers -----------------------------------------------------------------

# the unit square as an n x n grid of points and quadrilateral cells
function td_grid(n)
    points = zeros((n + 1)^2, 2)
    for j in 1:n+1, i in 1:n+1
        p = (j - 1) * (n + 1) + i
        points[p, 1] = (i - 1) / n
        points[p, 2] = (j - 1) / n
    end
    cells = zeros(Int, n * n, 4)
    for j in 1:n, i in 1:n
        c = (j - 1) * n + i
        p = (j - 1) * (n + 1) + i
        cells[c, :] .= (p, p + 1, p + n + 2, p + n + 1)
    end
    return points, cells
end;

# the same grid as triangles; the lower triangle of every square is listed
# clockwise, so the constructor has to orient it
function td_triangles(n)
    points, quads = td_grid(n)
    cells = zeros(Int, 2 * n * n, 3)
    for q in 1:n*n
        p1, p2, p3, p4 = quads[q, :]
        cells[2 * q - 1, :] .= (p3, p2, p1)     # clockwise
        cells[2 * q, :] .= (p1, p3, p4)         # counter-clockwise
    end
    return points, cells
end;

# trace, smooth and solve; the gas temperature of every cell element
function td_gas_temperatures(domain, n_rays)
    domain(n_rays; verbose = false)
    smooth!(domain; verbose = false)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    return [cell.T_g for region in domain.fine_mesh for cell in region]
end;

# rays of a :pathlength trace that were not recorded
function td_lost_rays(domain, n_rays)
    domain(n_rays; method = :pathlength, verbose = false)
    return sum(domain.ray_counts) - RayTraceHeatTransfer.n_rays(domain.path_store)
end;

# distance from point m to the line through wall w
function td_distance_to_wall(domain, m, w)
    a = domain.points[domain.walls[w, 1], :]
    b = domain.points[domain.walls[w, 2], :]
    d = b .- a
    return abs(d[1] * (m[2] - a[2]) - d[2] * (m[1] - a[1])) / sqrt(d[1]^2 + d[2]^2)
end;

# ---- tests -------------------------------------------------------------------

@testset "Same domain as the constructor from regions" begin
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    walls = [1 2; 2 3; 3 4; 4 1]
    from_tables = RayTracingDomain2D(points, [1 2 3 4]; walls = walls, Ndiv = 5,
                                     kappa = 1.0, T_in_w = [1000.0, 0.0, 0.0, 0.0],
                                     verbose = false)

    corners = SVector(Point2{Float64}(0, 0), Point2{Float64}(1, 0),
                      Point2{Float64}(1, 1), Point2{Float64}(0, 1))
    region = PolyVolume2D{Float64}(corners, SVector(true, true, true, true), 1, 1.0, 0.0)
    region.T_in_w = [1000.0, 0.0, 0.0, 0.0]
    region.epsilon = ones(4)
    region.T_in_g = -1.0
    region.q_in_g = 0.0
    from_regions = RayTracingDomain2D([region], [(5, 5)]; verbose = false)

    T_tables = td_gas_temperatures(from_tables, 10^5)
    T_regions = td_gas_temperatures(from_regions, 10^5)
    @test from_tables.F_raw == from_regions.F_raw      # the same rays, element by element
    @test T_tables ≈ T_regions
    println("  tables and regions give the same exchange factors and temperatures")
end

@testset "Elements map back to their rows" begin
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    walls = [4 1; 1 2; 2 3; 3 4]                 # left, bottom, right, top
    T_walls = [400.0, 1000.0, 600.0, 800.0]
    domain = RayTracingDomain2D(points, [1 2 3 4]; walls = walls, Ndiv = 3,
                                kappa = 1.0, T_in_w = T_walls, verbose = false)
    parents = elementParents(domain)
    @test length(parents) == 12 + 9
    @test all(count(==(w), parents[1:12]) == 3 for w in 1:4)
    @test all(parents[13:end] .== 1)
    # every wall element lies on its wall and carries the temperature of that row
    for ((c, fine, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[c][fine]
        @test td_distance_to_wall(domain, element.wallMidPoints[wall], parents[s]) < 1e-12
        @test element.T_in_w[wall] == T_walls[parents[s]]
    end
    println("  wall elements carry the properties of their wall rows")

    # a domain built from regions has no tables to refer to
    corners = SVector(Point2{Float64}(0, 0), Point2{Float64}(1, 0),
                      Point2{Float64}(1, 1), Point2{Float64}(0, 1))
    region = PolyVolume2D{Float64}(corners, SVector(true, true, true, true), 1, 1.0, 0.0)
    from_regions = RayTracingDomain2D([region], [(2, 2)]; verbose = false)
    @test_throws "built from regions" elementParents(from_regions)
end

@testset "Topology of small meshes" begin
    # two quadrilaterals side by side: one shared edge, six boundary edges
    points = [0.0 0.0; 1.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 1.0; 0.0 1.0]
    domain = RayTracingDomain2D(points, [1 2 5 6; 2 3 4 5]; kappa = 1.0,
                                verbose = false)
    @test size(domain.walls) == (6, 2)
    @test elementParents(domain) == [1, 2, 3, 4, 5, 6, 1, 2] ||
          sort(elementParents(domain)[1:6]) == 1:6
    @test elementParents(domain)[7:8] == [1, 2]

    # a quadrilateral and two triangles in a table of four columns
    domain = RayTracingDomain2D(points, [1 2 5 6; 2 3 5 5; 3 4 5 5]; kappa = 1.0,
                                verbose = false)
    @test size(domain.walls) == (6, 2)
    @test length(elementParents(domain)) == 6 + 3

    # clockwise cells are oriented: every area is positive
    grid_points, triangles = td_triangles(3)
    domain = RayTracingDomain2D(grid_points, triangles; kappa = 1.0, verbose = false)
    @test all(domain.volumes .> 0)
    @test sum(domain.volumes) ≈ 1.0
    println("  shared edges, boundary edges and orientation found from the tables")
end

@testset "Boundary edges of a mesh" begin
    # two quadrilaterals side by side: six boundary edges, the shared one left out
    points = [0.0 0.0; 1.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 1.0; 0.0 1.0]
    cells = [1 2 5 6; 2 3 4 5]
    walls = boundaryEdges(points, cells)
    @test size(walls) == (6, 2)
    edges = Set(minmax(walls[w, 1], walls[w, 2]) for w in axes(walls, 1))
    @test edges == Set([(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 6)])

    # it is the table the constructor derives, in the same order
    derived = RayTracingDomain2D(points, cells; kappa = 1.0, verbose = false)
    @test derived.walls == walls

    # so a property set per row lands on the right walls: hot on the left half
    x = (points[walls[:, 1], 1] .+ points[walls[:, 2], 1]) ./ 2
    T_in_w = ifelse.(x .< 1.0, 1000.0, 300.0)
    domain = RayTracingDomain2D(points, cells; walls = walls, kappa = 1.0,
                                T_in_w = T_in_w, verbose = false)
    for ((c, fine, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[c][fine]
        if element.wallMidPoints[wall][1] < 1.0
            @test element.T_in_w[wall] == 1000.0
        else
            @test element.T_in_w[wall] == 300.0
        end
    end

    # the checks of the constructor apply here too
    square = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    @test_throws "at most two" boundaryEdges(square, [1 2 3 4; 1 2 3 4; 1 2 3 4])
    println("  boundaryEdges gives the wall table the constructor derives")
end

@testset "Flat meshes trace and solve" begin
    # isothermal walls: the gas must take the wall temperature, on any mesh
    for (points, cells) in (td_grid(4), td_triangles(4))
        domain = RayTracingDomain2D(points, cells; kappa = 1.0, T_in_w = 1000.0,
                                    verbose = false)
        @test size(domain.walls, 1) == 16
        @test elementParents(domain)[17:end] == 1:size(cells, 1)
        @test td_lost_rays(domain, 10^5) == 0
        T_gas = td_gas_temperatures(domain, 10^5)
        @test maximum(abs.(T_gas .- 1000.0)) < 1e-6
    end
    println("  single-cell meshes of quadrilaterals and triangles lose no rays")
end

@testset "A domain with a hole" begin
    # a 3 x 3 grid of cells with the middle one removed: the edges around the hole
    # belong to one cell only, so they must become walls like the outer ones
    points, all_cells = td_grid(3)
    cells = all_cells[[1, 2, 3, 4, 6, 7, 8, 9], :]
    hole_corners = all_cells[5, :]

    domain = RayTracingDomain2D(points, cells; Ndiv = 2, kappa = 1.0, T_in_w = 1000.0,
                                verbose = false)
    @test size(domain.walls, 1) == 12 + 4
    n_hole_walls = count(w -> domain.walls[w, 1] in hole_corners &&
                              domain.walls[w, 2] in hole_corners, axes(domain.walls, 1))
    @test n_hole_walls == 4
    @test domain.n_wall_elements == 2 * (12 + 4)
    @test sum(domain.volumes) ≈ 8 / 9

    # no ray leaves through the hole, and isothermal walls give isothermal gas
    @test td_lost_rays(domain, 10^5) == 0
    T_gas = td_gas_temperatures(domain, 10^5)
    @test maximum(abs.(T_gas .- 1000.0)) < 1e-6

    # a hot hole inside a cold enclosure: the gas lies between the two, and the
    # heat the hole gives off is the heat the outer walls take up
    on_hole(x, y) = max(abs(x - 0.5), abs(y - 0.5)) < 0.25
    wall_temperature(x, y) = on_hole(x, y) ? 1000.0 : 300.0
    domain = RayTracingDomain2D(points, cells; Ndiv = 2, kappa = 1.0,
                                T_in_w = wall_temperature, verbose = false)
    n_hot = 0
    for ((c, fine, wall), s) in domain.surface_mapping
        if domain.fine_mesh[c][fine].T_in_w[wall] == 1000.0
            n_hot += 1
        end
    end
    @test n_hot == 2 * 4
    T_gas = td_gas_temperatures(domain, 10^5)
    @test all(T -> 300.0 < T < 1000.0, T_gas)
    @test abs(sum(domain.Q)) < 1e-8 * sum(abs, domain.Q)
    println("  a mesh with a hole gets walls around the hole and loses no rays")
end

@testset "Spectral properties" begin
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    walls = [1 2; 2 3; 3 4; 4 1]
    domain = RayTracingDomain2D(points, [1 2 3 4]; walls = walls, Ndiv = 2,
                                kappa = [[0.1, 1.0, 5.0]], sigma_s = 0.5,
                                epsilon = [[1.0, 0.5, 0.2] for _ in 1:4],
                                verbose = false)
    @test domain.n_spectral_bins == 3
    cell = domain.fine_mesh[1][1]
    @test cell.kappa_g == [0.1, 1.0, 5.0]
    @test cell.sigma_s_g == [0.5, 0.5, 0.5]        # one value repeated per bin
    @test_throws "disagree on the number of bins" RayTracingDomain2D(
        points, [1 2 3 4]; walls = walls, kappa = [[0.1, 1.0]],
        epsilon = [[1.0, 0.5, 0.2] for _ in 1:4], verbose = false)
    println("  per-bin vectors set the number of spectral bins")
end

@testset "Meshes and inputs that are refused" begin
    square = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    two = [0.0 0.0; 1.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 1.0; 0.0 1.0]
    two_cells = [1 2 5 6; 2 3 4 5]
    two_walls = [1 2; 2 3; 3 4; 4 5; 5 6; 6 1]
    build(points, cells; kwargs...) =
        RayTracingDomain2D(points, cells; verbose = false, kwargs...)

    # a boundary edge without a wall
    @test_throws "the boundary is open" build(square, [1 2 3 4]; walls = [1 2; 2 3; 3 4])
    # a wall on an edge shared by two cells
    @test_throws "is not on the boundary" build(two, two_cells;
                                                walls = vcat(two_walls, [2 5]))
    # a wall that is no edge at all
    @test_throws "is not an edge of any cell" build(square, [1 2 3 4];
                                                    walls = [1 2; 2 3; 3 4; 4 1; 1 3])
    # the same wall twice
    @test_throws "are the same edge" build(square, [1 2 3 4];
                                           walls = [1 2; 2 3; 3 4; 4 1; 2 1])
    # an edge used by three cells
    @test_throws "at most two" build(square, [1 2 3 4; 1 2 3 4; 1 2 3 4])
    # a cell without area
    @test_throws "has zero area" build([0.0 0.0; 1.0 0.0; 2.0 0.0], [1 2 3])
    # a quadrilateral with an inward corner, at point 3
    arrowhead = [0.0 0.0; 2.0 0.0; 0.5 0.5; 0.0 2.0]
    @test_throws "is not convex" build(arrowhead, [1 2 3 4])
    # a straight corner is allowed: point 2 lies on the line from point 1 to point 3
    straight = [0.0 0.0; 1.0 0.0; 2.0 0.0; 1.0 1.0]
    @test size(build(straight, [1 2 3 4]).walls, 1) == 4
    # a point number outside the table
    @test_throws "refers to point" build(square, [1 2 3 5])

    # cells that meet along part of an edge: point 5 lies inside edge 3-4
    hanging = [0.0 0.0; 2.0 0.0; 2.0 1.0; 0.0 1.0; 1.0 1.0; 0.0 2.0; 1.0 2.0; 2.0 2.0]
    @test_throws "cells must share whole edges" build(hanging,
                                                      [1 2 3 4; 4 5 7 6; 5 3 8 7])
    # cells that meet but refer to different points at the same position
    unmerged = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 1.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 1.0]
    @test_throws "are at the same position" build(unmerged, [1 2 3 4; 5 6 7 8])

    # a property per wall needs the walls table, and one entry per row
    @test_throws "needs the `walls` table" build(square, [1 2 3 4];
                                                 T_in_w = [1000.0, 0.0, 0.0, 0.0])
    @test_throws "entries for" build(two, two_cells; kappa = [1.0, 2.0, 3.0])
    println("  open boundaries and inconsistent tables are refused with a message")
end