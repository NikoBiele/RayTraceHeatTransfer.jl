println("\n" * "-"^60)
println("Testing setConditions!")
println("-"^60)

# setConditions! changes the temperatures and heat sources of a domain that is
# already built. Solved again on the same exchange factors, the domain must give the
# result of a domain that was built with those conditions.

using RayTraceHeatTransfer
using Test

# ---- helpers -----------------------------------------------------------------

# the unit square as an n x n grid of points and quadrilateral cells
function sc_grid(n)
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

# ---- tests -------------------------------------------------------------------

@testset "Same result as a domain built with the conditions" begin
    points, cells = sc_grid(4)
    walls = boundaryEdges(points, cells)
    n_cell_rows = size(cells, 1)

    # mixed conditions per row: the left walls hot and the others adiabatic, the
    # first cells at a prescribed temperature, the last ones with a heat source
    x = (points[walls[:, 1], 1] .+ points[walls[:, 2], 1]) ./ 2
    T_w = ifelse.(x .< 0.5, 1000.0, -1.0)
    q_w = zeros(size(walls, 1))
    T_g = [c <= 4 ? 800.0 : -1.0 for c in 1:n_cell_rows]
    q_g = [c > 12 ? 50.0 : 0.0 for c in 1:n_cell_rows]

    # a domain with other conditions, traced, smoothed and solved once
    domain = RayTracingDomain2D(points, cells; walls = walls, kappa = 1.0,
                                T_in_w = 1000.0, verbose = false)
    domain(10^5; method = :pathlength, verbose = false)
    smooth!(domain; verbose = false)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    T_first = copy(domain.T)

    # the new conditions per element, through the row every element came from
    parents = elementParents(domain)
    wall_rows = parents[1:domain.n_wall_elements]
    cell_rows = parents[domain.n_wall_elements+1:end]
    returned = setConditions!(domain; T_in_w = T_w[wall_rows], q_in_w = q_w[wall_rows],
                              T_in_g = T_g[cell_rows], q_in_g = q_g[cell_rows])
    @test returned === domain
    @test domain.T == T_first                    # the solution waits for the next solve
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)

    # the reference is built with the conditions and solved on the same factors
    reference = RayTracingDomain2D(points, cells; walls = walls, kappa = 1.0,
                                   T_in_w = T_w, q_in_w = q_w, T_in_g = T_g,
                                   q_in_g = q_g, verbose = false)
    solveEquilibrium!(reference, domain.F_smooth; verbose = false)

    @test isapprox(domain.T, reference.T; rtol = 1e-12)
    @test isapprox(domain.Q, reference.Q; rtol = 1e-10)
    @test !isapprox(domain.T, T_first; rtol = 1e-3)     # the conditions did change it
    println("  a domain with changed conditions solves like one built with them")
end

@testset "One number, and keywords that are left out" begin
    points, cells = sc_grid(2)
    domain = RayTracingDomain2D(points, cells; kappa = 1.0, T_in_w = 1000.0,
                                verbose = false)
    setConditions!(domain; T_in_w = 700.0, q_in_g = 5.0)
    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        @test element.T_in_w[wall] == 700.0
        @test element.q_in_w[wall] == 0.0        # left out: as built
    end
    for ((region, cell), v) in domain.volume_mapping
        element = domain.fine_mesh[region][cell]
        @test element.q_in_g == 5.0
        @test element.T_in_g == -1.0             # left out: as built
    end
    println("  one number sets every element, and other conditions stay as built")
end

@testset "Inputs that are refused" begin
    points, cells = sc_grid(2)
    domain = RayTracingDomain2D(points, cells; kappa = 1.0, T_in_w = 1000.0,
                                verbose = false)
    @test_throws "entries for" setConditions!(domain; T_in_g = [800.0, 900.0])
    @test_throws "must be a number" setConditions!(domain; q_in_w = "hot")

    # nothing is written when one of the inputs is refused
    @test_throws "entries for" setConditions!(domain; T_in_w = 300.0,
                                              q_in_g = [1.0, 2.0, 3.0])
    for ((region, cell, wall), s) in domain.surface_mapping
        @test domain.fine_mesh[region][cell].T_in_w[wall] == 1000.0
    end
    println("  wrong lengths and types are refused before anything is changed")
end