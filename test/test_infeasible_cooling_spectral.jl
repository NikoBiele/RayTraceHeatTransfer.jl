println("\n" * "-"^60)
println("Testing infeasible cooling (spectral solvers)")
println("-"^60)

# The spectral solvers must raise the same error as the grey ones when a prescribed source
# removes more power than an element absorbs, and keep the previous solution. The
# iterative ones converge for infeasible problems too, to a least-squares compromise, so
# the error comes from a check of the converged solution.

using RayTraceHeatTransfer
using SparseArrays
using Test

# ---- helpers -----------------------------------------------------------------

# Unit square with three walls at 1000 K, a top wall of unknown temperature, and gas in
# radiative equilibrium
function is_square(; kappa, sigma_s, epsilon, method, directional)
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    walls = [1 2; 2 3; 3 4; 4 1]                    # bottom, right, top, left
    domain = RayTracingDomain2D(points, [1 2 3 4]; walls = walls, Ndiv = 4,
        kappa = [kappa], sigma_s = [sigma_s], epsilon = fill(epsilon, 4),
        T_in_w = [1000.0, 1000.0, -1.0, 1000.0], verbose = false)
    domain.spectral_model = PlanckBands([1e-7, 2e-6, 5e-6, 1e-3])
    if directional
        domain.directional_model = AngularBins(4, 1)
    end
    domain(100_000; method = method, verbose = false)
    smooth!(domain; verbose = false)
    return domain
end

# Solve the square with the top wall cooled [W/m^2]
function is_solve_square!(domain, F, cooling)
    setConditions!(domain; q_in_w = (x, y) -> -cooling)
    return solveEquilibrium!(domain, F; verbose = false)
end

# The solution as it is stored in the elements
is_element_solution(domain) =
    [(copy(cell.T_w), cell.T_g, deepcopy(cell.j_w)) for cell in domain.fine_mesh[1]]

# Unit cube with five black walls at 1000 K and a sixth wall, cooled [W] over 1 m^2. The
# sixth wall sees only the others, so what it absorbs does not depend on the cooling.
function is_cube(epsilon, cooling)
    points = Float64.([0 0 0; 0 0 1; 0 1 0; 0 1 1; 1 0 0; 1 0 1; 1 1 0; 1 1 1])
    faces = [1 2 4 3; 5 6 8 7; 1 5 7 3; 2 6 8 4; 3 4 8 7; 1 2 6 5]
    q_in_w = [0.0, 0.0, 0.0, 0.0, 0.0, -cooling]
    T_in_w = [1000.0, 1000.0, 1000.0, 1000.0, 1000.0, -1.0]
    domain = ViewFactorDomain3D(points, faces, 2, q_in_w, T_in_w,
                                [fill([1.0, 1.0, 1.0], 5); [epsilon]])
    domain.spectral_model = PlanckBands([1e-7, 2e-6, 5e-6, 1e-3])
    domain(; verbose = false)
    return domain
end

# Exact power absorbed by the cooled wall of the cube [W]
function is_exact_absorbed(domain, epsilon)
    shares = zeros(3)
    RayTraceHeatTransfer.fill_bin_fractions!(shares, domain.spectral_model, 1000.0)
    return sum(epsilon .* shares) * RayTraceHeatTransfer.STEFAN_BOLTZMANN * 1000.0^4
end

# ---- tests -------------------------------------------------------------------

# solver, properties per bin, tracer, directional
is_cases = [
    (:spectral_direct, [1.0, 1.0, 1.0], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], :exchange, false),
    (:spectral_woodbury, [0.2, 1.0, 5.0], [1.0, 0.5, 0.1], [0.9, 0.5, 0.3], :pathlength,
     false),
    (:spectral_directional, [0.2, 1.0, 5.0], [1.0, 0.5, 0.1], [0.9, 0.5, 0.3], :pathlength,
     true)]

@testset "Cooled square, $(case[1])" for case in is_cases
    solver, kappa, sigma_s, epsilon, method, directional = case
    domain = is_square(kappa = kappa, sigma_s = sigma_s, epsilon = epsilon,
                       method = method, directional = directional)
    factors = Any[domain.F_smooth]
    if solver == :spectral_woodbury                 # it has a dense and a sparse path
        push!(factors, AbstractMatrix[sparse(F) for F in domain.F_smooth])
    end

    for F in factors
        # feasible cooling lowers the lowest temperature
        stats = is_solve_square!(domain, F, 0.0)
        @test stats.solver == solver
        @test isapprox(minimum(domain.T), 1000.0; rtol = 1e-8)
        is_solve_square!(domain, F, 1.0e4)
        @test 0.0 < minimum(domain.T) < 1000.0

        # an infeasible solve raises an error and keeps the previous solution
        T_before = copy(domain.T)
        elements_before = is_element_solution(domain)
        @test_throws "cooling is infeasible" is_solve_square!(domain, F, 8.0e4)
        @test domain.T == T_before
        @test is_element_solution(domain) == elements_before
    end
end

@testset "Cooled cube at its limit, epsilon = $epsilon" for epsilon in
        ([1.0, 1.0, 1.0], [0.9, 0.5, 0.3])
    limit = is_exact_absorbed(is_cube(epsilon, 0.0), epsilon)

    # just below the limit the wall is cold but the problem has a solution
    below = is_cube(epsilon, 0.9999 * limit)
    stats = solveEquilibrium!(below, below.F_raw; verbose = false)
    @test stats.converged
    @test 0.0 < minimum(below.T) < 200.0

    # just above the limit it has none
    above = is_cube(epsilon, 1.0001 * limit)
    @test_throws "cooling is infeasible" solveEquilibrium!(above, above.F_raw;
                                                           verbose = false)
end

println("Infeasible cooling, spectral: errors raised, feasible cases solved")