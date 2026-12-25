println("\n" * "-"^60)
println("Testing spectral solves that start from equal guesses")
println("-"^60)

# The first two sweeps of the iterative spectral solvers start from guesses. When the two
# guesses are equal, the sweeps agree without being converged, and the solvers must not
# stop there. The guesses are equal when every prescribed temperature is 0 K, and for
# some combinations of properties. In a converged solution the heat sources of all
# elements sum to zero, which an unconverged one does not satisfy.

using RayTraceHeatTransfer
using Test

# ---- helpers -----------------------------------------------------------------

# Unit square with gas of unknown temperature, traced and ready to solve
function cw_square(; kappa, sigma_s, epsilon, T_in_w, q_in_g, model, directional)
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    walls = [1 2; 2 3; 3 4; 4 1]                    # bottom, right, top, left
    domain = RayTracingDomain2D(points, [1 2 3 4]; walls = walls, Ndiv = 4,
        kappa = [kappa], sigma_s = [sigma_s], epsilon = fill(epsilon, 4),
        T_in_w = T_in_w, T_in_g = -1.0, q_in_g = q_in_g, verbose = false)
    domain.spectral_model = model
    if directional
        domain.directional_model = AngularBins(4, 1)
    end
    domain(100_000; method = :pathlength, verbose = false)
    smooth!(domain; verbose = false)
    return domain
end

# Unit cube with one heated wall and the others at the temperature T_cold
function cw_cube(T_cold, model)
    points = Float64.([0 0 0; 0 0 1; 0 1 0; 0 1 1; 1 0 0; 1 0 1; 1 1 0; 1 1 1])
    faces = [1 2 4 3; 5 6 8 7; 1 5 7 3; 2 6 8 4; 3 4 8 7; 1 2 6 5]
    q_in_w = [5.0e4, 0.0, 0.0, 0.0, 0.0, 0.0]
    T_in_w = [-1.0; fill(T_cold, 5)]
    domain = ViewFactorDomain3D(points, faces, 2, q_in_w, T_in_w,
                                fill([0.9, 0.5, 0.3], 6))
    domain.spectral_model = model
    domain(; verbose = false)
    return domain
end

# Net heat source of the whole domain relative to the sources, zero when converged
cw_imbalance(domain) = abs(sum(domain.Q)) / sum(abs, domain.Q)

# ---- tests -------------------------------------------------------------------

cw_bands = PlanckBands([1e-7, 2e-6, 5e-6, 1e-3])

@testset "Heat source, walls at 0 K, directional = $dir" for dir in (false, true)
    domain = cw_square(kappa = [0.2, 1.0, 5.0], sigma_s = [1.0, 1.0, 1.0],
                       epsilon = [0.9, 0.5, 0.3], T_in_w = 0.0, q_in_g = 1.0e5,
                       model = cw_bands, directional = dir)
    stats = solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    @test stats.converged
    @test cw_imbalance(domain) < 1e-8
    T_0 = copy(domain.T[domain.n_wall_elements+1:end])

    # walls at 1 K emit next to nothing, so they must give the same gas temperatures
    setConditions!(domain; T_in_w = 1.0)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    @test isapprox(T_0, domain.T[domain.n_wall_elements+1:end]; rtol = 1e-8)
end

@testset "Heated wall in a cube, other walls at 0 K" begin
    cold = cw_cube(0.0, cw_bands)
    stats = solveEquilibrium!(cold, cold.F_raw; verbose = false)
    @test stats.converged
    @test cw_imbalance(cold) < 1e-8

    nearly_cold = cw_cube(1.0, cw_bands)
    solveEquilibrium!(nearly_cold, nearly_cold.F_raw; verbose = false)
    @test isapprox(maximum(cold.T), maximum(nearly_cold.T); rtol = 1e-8)
end

@testset "Properties that make the guesses equal, kappa = $kappa" for kappa in (1.0, 1.5)
    domain = cw_square(kappa = [kappa, kappa], sigma_s = [1.0, 1.0], epsilon = [1.0, 1.0],
                       T_in_w = [1000.0, 500.0, 500.0, 500.0], q_in_g = 0.0,
                       model = ConstantWeights([0.3, 0.7]), directional = false)
    stats = solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    @test stats.converged
    @test cw_imbalance(domain) < 1e-8
    T_first = copy(domain.T)

    # nothing in the solve is random, so solving again gives exactly the same result
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    @test domain.T == T_first
end

println("Spectral cold walls: all solvers converge from equal guesses")