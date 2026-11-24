println("\n" * "-"^60)
println("Testing the smoothing methods (:ml, :sk, :ap, :dykstra)")
println("-"^60)

using Test
using RayTraceHeatTransfer
using RayTraceHeatTransfer: predict_ap_rate, dykstra_rate_estimate, get_w, DualSolver
using GeometryBasics, StaticArrays
using LinearAlgebra

# Rectangular black cavity Wc x H with a grey gas; the two long side walls are
# the blind set, so Wc/H -> 0 with kappa*Wc -> 0 approaches the parallel-plate limit.
function smoothing_cavity(Wc, H, nx_h, nx_v, kappa)
    verts = SVector(Point2(0.0, 0.0), Point2(Wc, 0.0), Point2(Wc, H), Point2(0.0, H))
    face  = PolyVolume2D{Float64}(verts, SVector(true, true, true, true), 1, kappa, 0.0)
    face.epsilon = [1.0, 1.0, 1.0, 1.0]
    face.T_in_w  = [1000.0, 500.0, 500.0, 500.0]
    face.q_in_w  = zeros(4)
    face.T_in_g  = -1.0
    face.q_in_g  = 0.0
    return RayTracingDomain2D([face], [(nx_h, nx_v)], verbose = false)
end

# The matrix is finite, non-negative, has unit row sums and is reciprocal.
function check_feasible(F_in, w)
    F = Matrix(F_in)
    @test all(isfinite, F)
    @test minimum(F) >= 0
    @test maximum(abs.(sum(F, dims = 2) .- 1)) < 1e-12
    WF = Diagonal(w) * F
    @test norm(WF - WF') / norm(WF) < 1e-10
    return nothing
end

# True when every positive entry of the smoothed matrix sits where the trace
# has exchange in at least one direction.
function keeps_traced_pattern(F_smooth, F_raw)
    Fs = Matrix(F_smooth)
    Fr = Matrix(F_raw)
    N = size(Fs, 1)
    for j in 1:N, i in 1:N
        if Fs[i, j] > 0 && !(Fr[i, j] > 0 || Fr[j, i] > 0)
            return false
        end
    end
    return true
end

@testset "Every method lands on the feasible set" begin
    println("  ordinary cavity smoothed with :ml, :sk, :ap and :dykstra")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    w = get_w(mesh)
    F_raw = copy(mesh.F_raw)
    for method in (:ml, :sk, :ap, :dykstra)
        stats = smooth!(mesh; method = method, verbose = false)
        @test stats.method == method
        @test stats.converged[1]
        @test stats.iterations[1] >= 1
        @test stats.delta_raw[1] > stats.delta_smooth[1]
        @test stats.delta_smooth[1] < 1e-10
        check_feasible(mesh.F_smooth, w)
        @test mesh.F_raw == F_raw                              # the raw matrix survives
        if method == :dykstra
            @test stats.k_pcg_tot[1] >= stats.k_pcg_max[1] > 0
        else
            @test stats.k_pcg_tot[1] == 0 && stats.k_pcg_max[1] == 0
            @test keeps_traced_pattern(mesh.F_smooth, F_raw)
        end
    end
    @test_throws ErrorException smooth!(mesh; method = :op, verbose = false)
end

@testset "Default method and second-order agreement of :sk and :ap" begin
    println("  default is :ml; :sk and :ap differ by far less than either moves F_raw")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    stats = smooth!(mesh; verbose = false)
    @test stats.method == :ml
    smooth!(mesh; method = :sk, verbose = false)
    F_sk = Matrix(mesh.F_smooth)
    smooth!(mesh; method = :ap, verbose = false)
    F_ap = Matrix(mesh.F_smooth)
    moved = norm(F_sk - Matrix(mesh.F_raw))
    @test moved > 0
    @test norm(F_sk - F_ap) < 0.1 * moved
end

@testset "Three means agree under w-weighted rays" begin
    println("  rays cast in proportion to w: :ml, :sk and :ap agree to second order")
    probe = smoothing_cavity(2.0, 3.0, 4, 6, 0.2)
    w = get_w(probe)
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.2)
    mesh(4_000_000; ray_allocation = w, verbose = false)
    F_raw = Matrix(mesh.F_raw)
    smoothed = Dict{Symbol,Matrix{Float64}}()
    moved = Dict{Symbol,Float64}()
    for method in (:ml, :sk, :ap)
        stats = smooth!(mesh; method = method, verbose = false)
        @test stats.converged[1]
        smoothed[method] = Matrix(mesh.F_smooth)
        moved[method] = norm(smoothed[method] - F_raw)
        @test moved[method] > 0
    end
    # the smoothers differ from each other by far less than any of them moves F_raw
    smallest_move = minimum(values(moved))
    @test norm(smoothed[:ml] - smoothed[:sk]) < 0.1 * smallest_move
    @test norm(smoothed[:ml] - smoothed[:ap]) < 0.1 * smallest_move
    @test norm(smoothed[:sk] - smoothed[:ap]) < 0.1 * smallest_move
end

@testset "Ray counts and ray allocation" begin
    println("  recorded ray counts: uniform by default, proportional to user weights")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    w = get_w(mesh)
    N = length(w)
    @test length(mesh.ray_counts) == N
    @test all(==(mesh.ray_counts[1]), mesh.ray_counts)

    weighted = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    weighted(2_000_000; ray_allocation = w, verbose = false)
    @test length(weighted.ray_counts) == N
    expected = 2_000_000 .* w ./ sum(w)
    @test maximum(abs.(weighted.ray_counts ./ expected .- 1)) < 0.01
    stats = smooth!(weighted; verbose = false)
    @test stats.method == :ml
    @test stats.converged[1]
    check_feasible(weighted.F_smooth, w)

    # the pathlength tracer records its counts as well
    path = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    path(2_000_000; method = :pathlength, verbose = false)
    @test length(path.ray_counts) == N
    stats_path = smooth!(path; verbose = false)
    @test stats_path.converged[1]
    check_feasible(path.F_smooth, w)
end

@testset "Chaining two methods through F_raw" begin
    println("  :sk followed by :ml, with the raw matrix copied and restored")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    w = get_w(mesh)
    F_keep = copy(mesh.F_raw)
    smooth!(mesh; method = :sk, verbose = false)
    mesh.F_raw = mesh.F_smooth
    stats = smooth!(mesh; method = :ml, verbose = false)
    @test stats.converged[1]
    check_feasible(mesh.F_smooth, w)
    mesh.F_raw = F_keep
    @test mesh.F_raw == F_keep
end

@testset "Exponent of the mean scaling" begin
    println("  :ml with exponent: default is -1, every exponent lands on the feasible set")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    w = get_w(mesh)
    F_raw = copy(mesh.F_raw)
    smooth!(mesh; verbose = false)
    F_default = Matrix(mesh.F_smooth)
    smooth!(mesh; exponent = -1, verbose = false)
    @test Matrix(mesh.F_smooth) == F_default
    for exponent in (-1.5, 0, 0.5, 1)
        stats = smooth!(mesh; exponent = exponent, verbose = false)
        @test stats.converged[1]
        check_feasible(mesh.F_smooth, w)
        @test keeps_traced_pattern(mesh.F_smooth, F_raw)
    end
    @test_throws ErrorException smooth!(mesh; exponent = Inf, verbose = false)

    # a matrix that is already feasible comes back unchanged for every exponent,
    # whatever the ray counts
    F_feasible = Matrix(mesh.F_smooth)
    mesh.F_raw = mesh.F_smooth
    mesh.ray_counts = [1000 + 37 * i for i in 1:length(w)]
    for exponent in (-1.5, -1, 0, 0.5, 1)
        smooth!(mesh; exponent = exponent, verbose = false)
        @test norm(Matrix(mesh.F_smooth) - F_feasible) < 1e-9 * norm(F_feasible)
    end
end

@testset "Maximum likelihood with a negative multiplier" begin
    println("  counts whose estimate needs a negative multiplier: dense and sparse input")
    # Ray counts between four elements, the first with no self-exchange. With the
    # multipliers mu, X_ij = (C_ij + C_ji) / (mu_i + mu_j) is positive although mu_1 is
    # negative, and it is the maximum-likelihood estimate for the weights w = X 1.
    counts = [0 30 20 10; 25 40 15 20; 10 20 50 20; 15 10 25 50]
    n = vec(sum(counts, dims = 2))
    mu = [-0.5, 2.0, 3.0, 4.0]
    X = (counts .+ counts') ./ (mu .+ mu')
    w = vec(sum(X, dims = 2))
    F_expected = X ./ w
    F_raw = counts ./ n
    for F_in in (F_raw, RayTraceHeatTransfer.sparse(F_raw))
        F, steps, converged, delta =
            RayTraceHeatTransfer.maximum_likelihood(F_in, w, n; verbose = false)
        @test converged
        @test norm(Matrix(F) - F_expected) < 1e-10
        check_feasible(F, w)
    end
end

@testset "Thin slit: rate predictions and iteration caps" begin
    println("  thin slit (near parallel plates): slow rates predicted, caps reported")
    slit = smoothing_cavity(0.002, 10.0, 2, 40, 0.05)
    slit(2_000_000; verbose = false)
    @test predict_ap_rate(slit).rho_est > 0.99
    w = get_w(slit)
    w ./= minimum(w)
    rho_d = dykstra_rate_estimate(Matrix(slit.F_raw), DualSolver(w))
    @test 0.9 < rho_d < 1.0                                    # banded support

    # alternating projections warn before they start, and report the cap
    stats_ap = @test_logs((:warn, r"predicted to converge slowly"),
                          (:warn, r"max_iter = 50"), match_mode = :any,
                          smooth!(slit; method = :ap, max_iter = 50, verbose = false))
    @test stats_ap.iterations[1] == 50
    @test !stats_ap.converged[1]

    # the other methods give no a priori warning, only the cap
    stats_ml = @test_logs((:warn, r"reached max_iter = 1"), match_mode = :any,
                          smooth!(slit; method = :ml, max_iter = 1, verbose = false))
    @test stats_ml.iterations[1] == 1
    @test !stats_ml.converged[1]
end

@testset "Thin slit: Dykstra runs to its floor" begin
    println("  thin slit, sparse input densified, Dykstra to convergence")
    slit = smoothing_cavity(0.002, 10.0, 2, 40, 0.05)
    slit(2_000_000; verbose = false)
    stats = smooth!(slit; method = :dykstra, verbose = false)
    @test stats.iterations[1] > 1
    @test stats.k_pcg_tot[1] > stats.k_pcg_max[1]              # more than one round ran
    @test stats.converged[1]
    @test stats.delta_smooth[1] < 1e-12
    check_feasible(slit.F_smooth, get_w(slit))
end

@testset "Dykstra rate estimate on small supports" begin
    println("  rate estimate on a full and a diagonal-only support")
    w = [1.0, 2.0, 3.0, 4.0]
    dual = DualSolver(w)
    @test dykstra_rate_estimate(ones(4, 4), dual) == 0.0       # full support: no blind pair
    @test dykstra_rate_estimate(Matrix(1.0I, 4, 4), dual) > 0.5   # diagonal only: slow
end

@testset "Ordinary cavity: alternating projections predicted fast" begin
    println("  ordinary cavity: a priori rate far from the bipartite limit")
    mesh = smoothing_cavity(2.0, 3.0, 4, 6, 0.05)
    mesh(2_000_000; verbose = false)
    @test predict_ap_rate(mesh).rho_est < 0.95
end

@testset "3D: closed-form rate for a flat box, default smoothing" begin
    println("  1 x 1 x 0.1 box: predicted rate equals 1 - h/(1 + 2h), :ml converges")
    h = 0.1
    box_points = [0.0 0.0 0.0; 0.0 0.0 h; 0.0 1.0 0.0; 0.0 1.0 h;
                  1.0 0.0 0.0; 1.0 0.0 h; 1.0 1.0 0.0; 1.0 1.0 h]
    box_faces = [1 2 4 3; 5 6 8 7; 1 5 7 3; 2 6 8 4; 3 4 8 7; 1 2 6 5]
    box = RayTracingDomain3D_surfaces(box_points, box_faces, 3,
                                      [-1.0, -1.0, 0.0, 0.0, 0.0, 0.0],
                                      [1000.0, 0.0, -1.0, -1.0, -1.0, -1.0], ones(6))
    box(6 * 9 * 10_000; seeds = 1, verbose = false)
    pred = predict_ap_rate(box)
    @test pred.exact
    @test abs(pred.rho_est - (1 - h / (1 + 2 * h))) < 1e-12   # largest blind set: one face
    @test length(box.ray_counts) == size(box.F_raw, 1)
    stats = smooth!(box; verbose = false)
    @test stats.method == :ml
    @test stats.converged[1]
    check_feasible(box.F_smooth, get_w(box))
end

println("✓ Smoothing method tests passed")
