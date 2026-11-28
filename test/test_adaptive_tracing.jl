println("\n" * "-"^60)
println("Testing the adaptive tracer (trace_to_tolerance!)")
println("-"^60)

using Test
using RayTraceHeatTransfer
using RayTraceHeatTransfer: grey_element_data, grey_results, grey_response,
                            result_variances_and_gains, guided_ray_allocation,
                            get_T_in, get_T_current, STEFAN_BOLTZMANN
using GeometryBasics, StaticArrays

# Unit square with an absorbing grey gas in radiative equilibrium, meshed 5 x 5. The
# bottom wall is black at 1000 K and the top wall black at 500 K. The two side walls
# have the emissivity epsilon_side and the temperature T_side; a negative T_side makes
# them adiabatic.
function adaptive_cavity(epsilon_side, T_side)
    verts = SVector(Point2(0.0, 0.0), Point2(1.0, 0.0), Point2(1.0, 1.0), Point2(0.0, 1.0))
    face = PolyVolume2D{Float64}(verts, SVector(true, true, true, true), 1, 1.0, 0.0)
    face.epsilon = [1.0, epsilon_side, 1.0, epsilon_side]
    face.T_in_w = [1000.0, T_side, 500.0, T_side]
    face.q_in_w = zeros(4)
    face.T_in_g = -1.0
    face.q_in_g = 0.0
    return RayTracingDomain2D([face], [(5, 5)], verbose = false)
end

# Blackbody emissive powers that the solver found for the elements of unknown
# temperature, in global element order.
function adaptive_emissive_powers(mesh)
    unknown = get_T_in(mesh) .< 0
    return STEFAN_BOLTZMANN .* get_T_current(mesh)[unknown] .^ 4
end

# Root mean square difference of two vectors over the root mean square of the second.
function adaptive_difference(first, second)
    return sqrt(sum(abs2, first .- second) / sum(abs2, second))
end

@testset "Variance model" begin
    println("  model results against the solver, scaling with the rays, allocation")
    mesh = adaptive_cavity(0.5, -1.0)
    N = length(get_T_in(mesh))
    mesh(N * 2000; method = :exchange, verbose = false)
    smooth!(mesh; method = :ml, verbose = false)
    solveEquilibrium!(mesh, mesh.F_smooth; verbose = false)

    X, w, b, T, q = grey_element_data(mesh)
    results, beta = grey_results(X, w, b, T, q)
    @test isapprox(results[T .< 0], adaptive_emissive_powers(mesh); rtol = 1e-8)

    # twice the rays: half the variances and a quarter of the gains
    alpha = grey_response(X, w, b, T)
    rays = Float64.(mesh.ray_counts)
    variances, gains = result_variances_and_gains(alpha, beta, X, w, rays, ones(N))
    variances_twice, gains_twice = result_variances_and_gains(alpha, beta, X, w,
                                                              2 .* rays, ones(N))
    @test maximum(variances) > 0
    @test minimum(variances) >= -1e-8 * maximum(variances)
    @test minimum(gains) >= -1e-8 * maximum(gains)
    @test isapprox(variances_twice, variances ./ 2; rtol = 1e-8)
    @test isapprox(gains_twice, gains ./ 4; rtol = 1e-8)

    allocation = guided_ray_allocation(alpha, beta, X, w, T, mesh.ray_counts,
                                       sum(mesh.ray_counts))
    @test length(allocation) == N
    @test all(>(0), allocation)
    @test isapprox(sum(allocation), 1; atol = 1e-6)
end

@testset "Target reached with both samplers" begin
    println("  pseudorandom and Sobol rays, guided and equal, direct and limited growth")
    target = 0.005
    mesh = adaptive_cavity(1.0, 500.0)
    N = length(get_T_in(mesh))
    cap = N * 200_000

    # pseudorandom rays: the model is calibrated, the factors are one
    direct = trace_to_tolerance!(mesh; target = target, max_rays = cap,
                                 sampler = :random, seed = 1, verbose = false)
    @test direct.converged
    @test direct.smoothing_converged
    @test 2 <= direct.rounds <= 4
    @test direct.rays <= cap
    @test abs(sum(mesh.ray_counts) - direct.rays) <= 2 * N
    @test direct.emissive_power_error <= target
    @test direct.net_power_error <= target
    @test direct.emissive_power_factor == 1.0
    @test direct.net_power_factor == 1.0
    @test abs(mesh.energy_error) < 1e-4
    powers_direct = adaptive_emissive_powers(mesh)

    # limited growth: more rounds, the same solution within the noise
    limited = trace_to_tolerance!(mesh; target = target, max_rays = cap,
                                  sampler = :random, seed = 101, growth = 2,
                                  verbose = false)
    @test limited.converged
    @test limited.rounds > direct.rounds
    @test adaptive_difference(adaptive_emissive_powers(mesh), powers_direct) < 5 * target

    # equal rays instead of guided rays
    equal = trace_to_tolerance!(mesh; target = target, max_rays = cap,
                                sampler = :random, seed = 201, guided = false,
                                verbose = false)
    @test equal.converged
    @test adaptive_difference(adaptive_emissive_powers(mesh), powers_direct) < 5 * target

    # Sobol rays, the default sampler: factors at most one
    sobol = trace_to_tolerance!(mesh; target = target, max_rays = cap, verbose = false)
    @test sobol.converged
    @test sobol.rounds <= 4
    @test 0.1 <= sobol.emissive_power_factor <= 1.0
    @test 0.1 <= sobol.net_power_factor <= 1.0
    @test sobol.emissive_power_error <= target
    powers_sobol = adaptive_emissive_powers(mesh)
    @test adaptive_difference(powers_sobol, powers_direct) < 5 * target

    # the same call again replaces the trace and gives the same run
    again = trace_to_tolerance!(mesh; target = target, max_rays = cap, verbose = false)
    @test again.rays == sobol.rays
    @test again.rounds == sobol.rounds
    @test isapprox(adaptive_emissive_powers(mesh), powers_sobol; rtol = 1e-10)
end

@testset "Reflecting and adiabatic walls" begin
    println("  walls of unknown temperature: both samplers reach the target")
    target = 0.005
    mesh = adaptive_cavity(0.5, -1.0)
    N = length(get_T_in(mesh))
    cap = N * 200_000
    random = trace_to_tolerance!(mesh; target = target, max_rays = cap,
                                 sampler = :random, seed = 1, verbose = false)
    @test random.converged
    @test abs(mesh.energy_error) < 1e-4
    powers_random = adaptive_emissive_powers(mesh)
    sobol = trace_to_tolerance!(mesh; target = target, max_rays = cap, verbose = false)
    @test sobol.converged
    @test adaptive_difference(adaptive_emissive_powers(mesh), powers_random) < 5 * target
end

@testset "Ray cap" begin
    println("  a cap below the rays needed: warning, no convergence, solution kept")
    mesh = adaptive_cavity(1.0, 500.0)
    N = length(get_T_in(mesh))
    cap = N * 1000
    capped = @test_logs (:warn, r"without reaching the target") match_mode = :any begin
        trace_to_tolerance!(mesh; target = 1e-5, max_rays = cap, verbose = false)
    end
    @test !capped.converged
    @test capped.rays == cap
    @test capped.rounds == 2
    @test max(capped.emissive_power_error, capped.net_power_error) > 1e-5
    @test all(isfinite, adaptive_emissive_powers(mesh))
end

@testset "Rejected input" begin
    println("  target, margin, growth, a cap below the first round, no temperature")
    mesh = adaptive_cavity(1.0, 500.0)
    N = length(get_T_in(mesh))
    cap = N * 10_000
    @test_throws "target must be positive" trace_to_tolerance!(mesh; target = 0.0,
                                                               max_rays = cap,
                                                               verbose = false)
    @test_throws "margin must be at least 1" trace_to_tolerance!(mesh; target = 0.01,
                                                                 max_rays = cap,
                                                                 margin = 0.9,
                                                                 verbose = false)
    @test_throws "growth must be greater than 1" trace_to_tolerance!(mesh; target = 0.01,
                                                                     max_rays = cap,
                                                                     growth = 1,
                                                                     verbose = false)
    @test_throws "more than max_rays" trace_to_tolerance!(mesh; target = 0.01,
                                                          max_rays = N * 100,
                                                          verbose = false)

    # no element of prescribed temperature
    verts = SVector(Point2(0.0, 0.0), Point2(1.0, 0.0), Point2(1.0, 1.0), Point2(0.0, 1.0))
    face = PolyVolume2D{Float64}(verts, SVector(true, true, true, true), 1, 1.0, 0.0)
    face.epsilon = [1.0, 1.0, 1.0, 1.0]
    face.T_in_w = [-1.0, -1.0, -1.0, -1.0]
    face.q_in_w = zeros(4)
    face.T_in_g = -1.0
    face.q_in_g = 0.0
    adiabatic = RayTracingDomain2D([face], [(5, 5)], verbose = false)
    @test_throws "prescribed temperature" trace_to_tolerance!(adiabatic; target = 0.01,
                                                              max_rays = cap,
                                                              verbose = false)
end

println("✓ Adaptive tracer tests complete")