println("\n" * "-"^60)
println("Testing properties given as functions of position")
println("-"^60)

# A property of RayTracingDomain2D(points, cells; ...) and a condition of
# setConditions! can be a function f(x, y). Every small cell and wall element must
# then get the value at its own midpoint, a heat source must be read as a density,
# and numbers and vectors must behave as before.

using RayTraceHeatTransfer
using Test

# ---- the case --------------------------------------------------------------------

pf_house() = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 3.0), (0.0, 2.0), (0.0, 0.0)];

# absorption [1/m]: a dense layer below y = 1 m, with a sharp step
function pf_kappa(x, y)
    if y < 1.0
        return 2.0
    end
    return 0.2
end;

# scattering [1/m]: a smooth profile
pf_sigma(x, y) = 0.1 + 0.05 * x;

# gas temperature [K]: prescribed in the left half, unknown in the right half
function pf_gas_temperature(x, y)
    if x < 1.0
        return 900.0 + 10.0 * y
    end
    return -1.0
end;

# heat release [W/m³]: a flame zone around the point (1.0, 0.8)
pf_release(x, y) = 1.0e5 * exp(-((x - 1.0)^2 + (y - 0.8)^2) / 0.1);

# wall emissivity, wall temperature [K] and wall heat flux [W/m²]
pf_epsilon(x, y) = 0.5 + 0.1 * x;
function pf_wall_temperature(x, y)
    if y < 1e-9
        return 1000.0
    end
    return 500.0
end;
pf_wall_flux(x, y) = 100.0 * (1.0 + y);

# a callable object that is not a function
struct PfRamp
    slope::Float64
end
(ramp::PfRamp)(x, y) = ramp.slope * y;

# ---- helpers ---------------------------------------------------------------------

# the small cells of a domain, in global order
pf_cells(domain) = [cell for region in domain.fine_mesh for cell in region];

# the point numbers of row r of a table of cells, each once
function pf_row(cells, r)
    numbers = Int[]
    for p in view(cells, r, :)
        if !(p in numbers)
            push!(numbers, p)
        end
    end
    return numbers
end;

# the midpoint (mean of the corners) and the area of row r
function pf_midpoint_and_area(points, cells, r)
    numbers = pf_row(cells, r)
    n = length(numbers)
    x = sum(points[p, 1] for p in numbers) / n
    y = sum(points[p, 2] for p in numbers) / n
    twice = 0.0
    for k in 1:n
        a = numbers[k]
        b = numbers[mod1(k + 1, n)]
        twice += points[a, 1] * points[b, 2] - points[b, 1] * points[a, 2]
    end
    return x, y, twice / 2
end;

# the house from blocks, divided with Ndiv, with every property as a function
function pf_domain(cell_size; direction = nothing)
    blocks = block_mesh(pf_house(); cell_size = cell_size, direction = direction)
    domain = RayTracingDomain2D(blocks.points, blocks.cells; Ndiv = blocks.divisions,
                                kappa = pf_kappa, sigma_s = pf_sigma,
                                T_in_g = pf_gas_temperature, q_in_g = pf_release,
                                epsilon = pf_epsilon, T_in_w = pf_wall_temperature,
                                q_in_w = pf_wall_flux, acceleration = false,
                                verbose = false)
    return blocks, domain
end;

# whether two numbers agree to rounding
pf_close(a, b) = isapprox(a, b; rtol = 1e-9, atol = 1e-9);

# ---- tests -----------------------------------------------------------------------

@testset "cells take the value at their own midpoint" begin
    # the same case built the long way: refined tables with one entry per cell
    blocks, domain = pf_domain(0.1)
    fine = refine_mesh(blocks.points, blocks.cells, blocks.divisions)
    n = size(fine.cells, 1)
    rows = [pf_midpoint_and_area(fine.points, fine.cells, r) for r in 1:n]
    reference = RayTracingDomain2D(fine.points, fine.cells;
                                   kappa = [pf_kappa(x, y) for (x, y, area) in rows],
                                   sigma_s = [pf_sigma(x, y) for (x, y, area) in rows],
                                   T_in_g = [pf_gas_temperature(x, y)
                                             for (x, y, area) in rows],
                                   q_in_g = [pf_release(x, y) * area
                                             for (x, y, area) in rows],
                                   acceleration = false, verbose = false)
    cells = pf_cells(domain)
    expected = pf_cells(reference)
    @test length(cells) == n
    @test all(pf_close(cells[r].kappa_g, expected[r].kappa_g) for r in 1:n)
    @test all(pf_close(cells[r].sigma_s_g, expected[r].sigma_s_g) for r in 1:n)
    @test all(pf_close(cells[r].T_in_g, expected[r].T_in_g) for r in 1:n)
    @test all(pf_close(cells[r].q_in_g, expected[r].q_in_g) for r in 1:n)
    # a step gives two values only: no cell took the value of its block
    @test sort(unique(cell.kappa_g for cell in cells)) == [0.2, 2.0]
    # prescribed and unknown temperatures mix in one function
    @test any(cell -> cell.T_in_g > 0, cells)
    @test any(cell -> cell.T_in_g < 0, cells)
    println("  ", n, " cells agree with vectors on the refined tables")
end

@testset "wall elements take the value at their own midpoint" begin
    blocks, domain = pf_domain(0.1)
    all_match = true
    hot_length = 0.0
    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        x, y = element.wallMidPoints[wall]
        length_here = element.area[wall]
        match = pf_close(element.epsilon[wall], pf_epsilon(x, y)) &&
                pf_close(element.T_in_w[wall], pf_wall_temperature(x, y)) &&
                pf_close(element.q_in_w[wall], pf_wall_flux(x, y) * length_here)
        all_match = all_match && match
        if element.T_in_w[wall] > 750.0
            hot_length += length_here
        end
    end
    @test all_match
    @test pf_close(hot_length, 2.0)             # the floor, and nothing else, is hot
    println("  ", length(domain.surface_mapping), " wall elements, the floor alone hot")
end

@testset "a heat source as a function is a density" begin
    # a uniform density gives the density times the area of the house, 5 m²
    blocks = block_mesh(pf_house(); cell_size = 0.1)
    uniform(x, y) = 300.0
    domain = RayTracingDomain2D(blocks.points, blocks.cells; Ndiv = blocks.divisions,
                                kappa = 1.0, q_in_g = uniform, q_in_w = uniform,
                                acceleration = false, verbose = false)
    @test pf_close(sum(cell.q_in_g for cell in pf_cells(domain)), 300.0 * 5.0)
    perimeter = 2.0 + 2.0 + 2.0 + 2 * sqrt(2.0)
    wall_total = 0.0
    for ((region, cell, wall), s) in domain.surface_mapping
        wall_total += domain.fine_mesh[region][cell].q_in_w[wall]
    end
    @test pf_close(wall_total, 300.0 * perimeter)

    # a number is still the total of every coarse cell, shared by volume
    as_number = RayTracingDomain2D(blocks.points, blocks.cells; Ndiv = blocks.divisions,
                                   kappa = 1.0, q_in_g = 300.0, acceleration = false,
                                   verbose = false)
    @test pf_close(sum(cell.q_in_g for cell in pf_cells(as_number)),
                   300.0 * size(blocks.cells, 1))
    println("  densities integrate to the totals; numbers stay totals")
end

@testset "one cell, a callable object and a spectral function" begin
    square = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    # with Ndiv = 1 the one element gets the value at the midpoint of the cell
    domain = RayTracingDomain2D(square, [1 2 3 4]; kappa = pf_sigma,
                                acceleration = false, verbose = false)
    @test pf_close(pf_cells(domain)[1].kappa_g, pf_sigma(0.5, 0.5))

    # a callable object works like a function
    domain = RayTracingDomain2D(square, [1 2 3 4]; Ndiv = 4, kappa = PfRamp(2.0),
                                acceleration = false, verbose = false)
    @test all(pf_close(cell.kappa_g, 2.0 * cell.midPoint[2]) for cell in pf_cells(domain))

    # a spectral function returns one value per bin
    two_bins(x, y) = [1.0, 2.0 + x]
    domain = RayTracingDomain2D(square, [1 2 3 4]; Ndiv = 4, kappa = two_bins,
                                acceleration = false, verbose = false)
    @test domain.n_spectral_bins == 2
    @test all(cell -> pf_close(cell.kappa_g[1], 1.0) &&
                      pf_close(cell.kappa_g[2], 2.0 + cell.midPoint[1]), pf_cells(domain))

    # without the walls table a vector per wall is refused, a function is not
    @test_throws "needs the `walls` table" RayTracingDomain2D(square, [1 2 3 4];
                                                              T_in_w = [1.0, 2.0, 3.0, 4.0],
                                                              verbose = false)
    domain = RayTracingDomain2D(square, [1 2 3 4]; Ndiv = 4, T_in_w = pf_wall_temperature,
                                acceleration = false, verbose = false)
    @test length(domain.surface_mapping) == 16
    println("  single cells, callable objects, spectral functions and derived walls")
end

@testset "setConditions! with functions" begin
    blocks = block_mesh(pf_house(); cell_size = 0.2)
    domain = RayTracingDomain2D(blocks.points, blocks.cells; Ndiv = blocks.divisions,
                                kappa = 1.0, acceleration = false, verbose = false)
    returned = setConditions!(domain; T_in_g = pf_gas_temperature, q_in_g = pf_release,
                              T_in_w = pf_wall_temperature, q_in_w = pf_wall_flux)
    @test returned === domain
    @test all(cell -> pf_close(cell.T_in_g, pf_gas_temperature(cell.midPoint...)) &&
                      pf_close(cell.q_in_g, pf_release(cell.midPoint...) * cell.volume),
              pf_cells(domain))
    walls_match = true
    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        x, y = element.wallMidPoints[wall]
        match = pf_close(element.T_in_w[wall], pf_wall_temperature(x, y)) &&
                pf_close(element.q_in_w[wall], pf_wall_flux(x, y) * element.area[wall])
        walls_match = walls_match && match
    end
    @test walls_match

    # a number is still the total of every element, and a keyword left out is kept
    setConditions!(domain; q_in_g = 5.0)
    @test all(cell -> cell.q_in_g == 5.0, pf_cells(domain))
    @test all(cell -> pf_close(cell.T_in_g, pf_gas_temperature(cell.midPoint...)),
              pf_cells(domain))
    # something that is neither a number, a vector nor callable is refused
    @test_throws "must be a number" setConditions!(domain; T_in_g = "hot")
    println("  functions, numbers and refused input")
end

@testset "the same functions on two grids" begin
    # the grid along the walls and at 45 degrees: the totals are a midpoint rule on
    # two different meshes, so they agree closely but not to rounding
    blocks_0, domain_0 = pf_domain(0.1)
    blocks_45, domain_45 = pf_domain(0.1; direction = 45.0)
    total_0 = sum(cell.q_in_g for cell in pf_cells(domain_0))
    total_45 = sum(cell.q_in_g for cell in pf_cells(domain_45))
    @test isapprox(total_0, total_45; rtol = 1e-2)
    @test blocks_0.cells != blocks_45.cells
    println("  the heat source totals of two grid directions agree within 1 %")
end