println("\n" * "-"^60)
println("Testing infeasible cooling (grey solvers)")
println("-"^60)

# An element cannot be cooled by more than it absorbs. The grey solvers must raise an
# error when a prescribed source asks for that, leave the previous solution as it was,
# and still solve every feasible case, right up to the limit.

using RayTraceHeatTransfer
using LinearAlgebra
using SparseArrays
using Test

# ---- helpers -----------------------------------------------------------------

# Two facing walls: wall 1 is black and emits 100, wall 2 has emissivity 0.5 and the
# source q. Wall 2 always absorbs 50, so q = -50 is the limit.
function ic_two_walls(q::P) where {P<:Real}
    F = P[0 1; 1 0]                                 # each wall sees only the other
    b = P[0, 0.5]                                   # reflectivities
    source_known = [false, true]                    # wall 2 has the prescribed source
    h = P[100, q]                                   # right-hand side
    coeff = P[0, 1]                                 # b for wall 1, 1 for wall 2
    j = (I - Diagonal(coeff) * permutedims(F)) \ h  # radiosities
    r = b .* (permutedims(F) * j)                   # reflected powers
    return j, r, h, source_known
end

ic_check(q) = RayTraceHeatTransfer.emissive_powers(ic_two_walls(q)..., 2)

# Unit cube with five black walls at 1000 K and a sixth wall of emissivity 0.5, cooled.
# The sixth wall sees only the others, so what it absorbs does not depend on the cooling.
function ic_cube(P, cooling)
    points = P.([0 0 0; 0 0 1; 0 1 0; 0 1 1; 1 0 0; 1 0 1; 1 1 0; 1 1 1])
    faces = [1 2 4 3; 5 6 8 7; 1 5 7 3; 2 6 8 4; 3 4 8 7; 1 2 6 5]
    q_in_w = P.([0, 0, 0, 0, 0, -cooling])
    T_in_w = P.([1000, 1000, 1000, 1000, 1000, -1])
    epsilon = P.([1, 1, 1, 1, 1, 0.5])
    domain = ViewFactorDomain3D(points, faces, 2, q_in_w, T_in_w, epsilon)
    domain(; verbose = false)
    return domain
end

# Exact temperature of the cooled wall of the cube, from emitted = absorbed - cooling
function ic_exact_temperature(P, cooling)
    absorbed = P(0.5) * RayTraceHeatTransfer.stefan_boltzmann(P) * P(1000)^4
    return P(1000) * ((absorbed - P(cooling)) / absorbed)^P(0.25)
end

# Unit square with three black walls at 1000 K, a top wall of emissivity 0.5 and unknown
# temperature, and gas in radiative equilibrium. A specular top wall selects the
# directional solver.
function ic_square(specular)
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    cells = [1 2 3 4]
    walls = [1 2; 2 3; 3 4; 4 1]                    # bottom, right, top, left
    if specular
        top = SpecularReflection(1.0)
    else
        top = DiffuseReflection()
    end
    domain = RayTracingDomain2D(points, cells; walls = walls, Ndiv = 6, kappa = 1.0,
        epsilon = [1.0, 1.0, 0.5, 1.0], T_in_w = [1000.0, 1000.0, -1.0, 1000.0],
        reflection = [DiffuseReflection(), DiffuseReflection(), top, DiffuseReflection()],
        verbose = false)
    if specular
        domain.directional_model = AngularBins(8, 2)
    end
    domain(200_000; method = :pathlength, verbose = false)
    smooth!(domain; verbose = false)
    return domain
end

# Solve the square with the top wall cooled [W/m^2]
function ic_solve_square!(domain, F, cooling)
    setConditions!(domain; q_in_w = (x, y) -> -cooling)
    return solveEquilibrium!(domain, F; verbose = false)
end

# Power absorbed by every element of the top wall [W/m^2], from its temperature
function ic_absorbed(domain, F, cooling)
    ic_solve_square!(domain, F, cooling)
    parents = elementParents(domain)[1:domain.n_wall_elements]
    top = findall(==(3), parents)
    return 0.5 * RayTraceHeatTransfer.STEFAN_BOLTZMANN .* domain.T[top] .^ 4 .+ cooling
end

# ---- tests -------------------------------------------------------------------

@testset "Emissive power check" begin
    # feasible, at the limit, and beyond it by no more than rounding
    @test ic_check(-30.0) ≈ [100.0, 20.0]
    @test ic_check(-50.0) ≈ [100.0, 0.0]
    @test ic_check(-50.0 - 1e-9)[2] == 0.0

    # infeasible with a positive radiosity, and with a negative one
    @test ic_two_walls(-70.0)[1][2] > 0
    @test_throws "cooling is infeasible" ic_check(-70.0)
    @test ic_two_walls(-120.0)[1][2] < 0
    @test_throws "cooling is infeasible" ic_check(-120.0)

    # the tolerance follows the precision
    @test_throws "cooling is infeasible" ic_check(big(-50.0) - big(1e-9))

    # results that no cooling can explain
    @test_throws "not finite" RayTraceHeatTransfer.emissive_powers(
        [100.0, NaN], [0.0, 0.0], [100.0, -30.0], [false, true], 2)
    @test_throws "none of them has a negative source" RayTraceHeatTransfer.emissive_powers(
        [100.0, 10.0], [0.0, 50.0], [100.0, 0.0], [false, true], 2)
end

@testset "Cooled cube against the exact temperature" begin
    for cooling in (0.0, 1.0e4, 2.8e4)
        domain = ic_cube(Float64, cooling)
        for F in (domain.F_raw, sparse(domain.F_raw))
            solveEquilibrium!(domain, F; verbose = false)
            exact = ic_exact_temperature(Float64, cooling)
            @test isapprox(minimum(domain.T), exact; rtol = 1e-11)
        end

        domain_big = ic_cube(BigFloat, cooling)
        solveEquilibrium!(domain_big, domain_big.F_raw; verbose = false)
        exact_big = ic_exact_temperature(BigFloat, cooling)
        @test isapprox(minimum(domain_big.T), exact_big; rtol = 1e-60)
    end

    domain = ic_cube(Float64, 4.0e4)
    for F in (domain.F_raw, sparse(domain.F_raw))
        @test_throws "cooling is infeasible" solveEquilibrium!(domain, F; verbose = false)
    end
end

@testset "Cooled square, specular = $specular" for specular in (false, true)
    domain = ic_square(specular)
    if specular
        factors = (domain.F_smooth,)                # the directional solver uses G_smooth
    else
        factors = (Matrix(domain.F_smooth), sparse(domain.F_smooth))
    end

    for F in factors
        # the problem is linear, so the absorbed power falls linearly with the cooling
        absorbed_0 = ic_absorbed(domain, F, 0.0)
        absorbed_1 = ic_absorbed(domain, F, 1.0e4)
        absorbed_2 = ic_absorbed(domain, F, 2.0e4)
        @test isapprox(absorbed_2, 2 .* absorbed_1 .- absorbed_0; rtol = 1e-8)

        # an infeasible solve raises an error and keeps the previous solution
        T_before = copy(domain.T)
        J_before = copy(domain.J)
        @test_throws "cooling is infeasible" ic_solve_square!(domain, F, 4.0e4)
        @test domain.T == T_before
        @test domain.J == J_before
    end
end

println("Infeasible cooling: errors raised, feasible cases solved")