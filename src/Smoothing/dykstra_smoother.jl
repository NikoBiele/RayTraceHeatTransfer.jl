# Orthogonal projection and Dykstra's algorithm, with the distances to the
# feasible set that the projection provides.
#
# The feasible set C holds the matrices with unit row sums (conservation) and
# W F = F' W (reciprocity). In X = W F it is an affine set of symmetric matrices,
# and the orthogonal projection onto it (OP) is a rank-2 correction whose
# multipliers solve the dual system R lambda = b. The same dual system gives the
# exact distance of any matrix to C, delta_perp^2 = delta_R^2 + b' R^-1 b, and
# the certificates that bound it from one defect alone. Dykstra's algorithm
# alternates OP with clipping to the non-negative cone.

# ---------------- dual system: built once per mesh ----------------
# The dual matrix is R = Y + S with S = Diagonal(Y*1). Y is positive
# semidefinite (a Cauchy matrix) and S - Y is a graph Laplacian, so
# S <= R <= 2S in the Loewner order: preconditioned by S, the system has
# condition number at most 2 for every weight vector and every N.
struct DualSolver{T}
    Y::Matrix{T}        # reduced-mass weights (shared with OP)
    rowsum::Vector{T}   # Y*1, the diagonal of S
    dinv::Vector{T}     # row-sum preconditioner 1 ./ rowsum
end

function DualSolver(w::AbstractVector)
    Y = Y_mat(w)                                # threaded for N > 1000
    rowsum = vec(sum(Y, dims = 2))
    return DualSolver(Y, rowsum, 1 ./ rowsum)
end

Rmul!(y, S::DualSolver, v) = (mul!(y, Symmetric(S.Y, :U), v); @. y += S.rowsum * v; y)

function solve_R(S::DualSolver, b; rtol = 1e-14, maxiter = 200)
    x = zeros(eltype(b), length(b))
    bn = norm(b)
    bn == 0 && return x, 0                             # constraints already met exactly
    r = copy(b); z = S.dinv .* r; p = copy(z)
    rz = dot(r, z); Ap = similar(b)
    for it in 1:maxiter
        Rmul!(Ap, S, p)
        pAp = dot(p, Ap)
        pAp > 0 || return x, it                        # direction exhausted at rounding level
        alpha = rz / pAp
        @. x += alpha * p
        @. r -= alpha * Ap
        norm(r) ≤ rtol * bn && return x, it
        @. z = S.dinv * r
        rz_new = dot(r, z); beta = rz_new / rz
        @. p = z + beta * p
        rz = rz_new
    end
    @warn "solve_R: PCG reached maxiter = $maxiter, relative residual $(norm(r)/bn)"
    return x, maxiter
end

function Y_mat(w::AbstractVector)
    N = length(w)
    if N > 1000
        Y_matrix = zeros(N,N)
        Threads.@threads for i in 1:N
            w2_i = w[i] * w[i]
            for j in 1:N
                w2_j = w[j] * w[j]
                Y_matrix[i,j] = (w2_i*w2_j)/(w2_i+w2_j)   # reduced-mass weights
            end
        end
        return Y_matrix
    else
        w2 = w .^ 2
        Y_matrix  = (w2 * w2') ./ (w2 .+ w2')                        # reduced-mass weights
        return Y_matrix
    end
end

# ---------------- orthogonal projection and Dykstra ----------------
function Xbar_b(F::AbstractMatrix, w::AbstractVector, Y::AbstractMatrix)
    N = length(w)
    if N > 1000
        Xbar = zeros(N, N); b = zeros(N); inv_w = 1 ./ w
        Threads.@threads for i in 1:N
            inv_wi = inv_w[i]; bi = 0.0
            @inbounds for j in 1:N
                v = Y[i, j] * (inv_wi * F[i, j] + F[j, i] * inv_w[j])
                Xbar[i, j] = v; bi += v
            end
            b[i] = bi - w[i]
        end
        return Xbar, b
    else
        Z = Diagonal(1 ./ w) * F
        Xbar = Y .* (Z + Z')
        return Xbar, Xbar * ones(N) - w
    end
end

function orthogonal_projection(F_OP::AbstractMatrix, w::AbstractVector, dual::DualSolver)
    Xbar, b = Xbar_b(F_OP, w, dual.Y)
    lambda, iters = solve_R(dual, b)
    Xstar = Xbar - dual.Y .* (lambda .+ lambda')      # rank-2 correction, one temporary
    return Diagonal(1 ./ w) * Xstar, iters
end

# Norm of the row-sum defect of a matrix. For a reciprocal matrix it bounds the
# distance to the feasible set from both sides without a dual solve:
# defect / sqrt(N) <= delta_perp <= defect.
function conservation_defect(F::AbstractMatrix)
    return norm(vec(sum(F, dims = 2)) .- 1)
end

# Dykstra's algorithm on the feasible set and the non-negative cone: the
# orthogonal projection onto the feasible set (OP) alternated with clipping,
# with the correction increment P for the cone. It converges to the
# Frobenius-nearest non-negative feasible matrix. The working set is dense.
#
# Every clipped iterate is reciprocal, so its row-sum defect brackets its
# distance to the feasible set, defect / sqrt(N) <= delta_perp <= defect. The
# defect is read every round at the cost of the row sums; once its lower bound
# allows convergence, the exact distance is read every fifth round from one dual
# solve. The rounds run until the distance reaches sqrt(N) * 8 eps. With
# max_iter = nothing they also stop when the best measure has not improved by
# 0.1 % over 200 rounds, up to a last-resort ceiling; an integer max_iter is a
# hard cap.
#
# Returns the row-normalised matrix, the rounds performed, whether the target
# was reached, the exact distance of the returned matrix to the feasible set
# (one dual solve, after the rounds), and the total and per-round maximum of the
# PCG iterations in the dual solves.
function dykstra(F_raw::AbstractMatrix, w::AbstractVector;
                 max_iter::Union{Nothing,Int}=nothing, verbose::Bool=true)
    N = length(w)
    dual = DualSolver(w)                               # Y, row sums, preconditioner: once
    F = Matrix{Float64}(F_raw)
    P = zeros(N, N)
    guard = sqrt(N) * 8 * eps(Float64)
    ceiling = 20_000
    stall_window = 200
    stall_tol = 1e-3
    if max_iter === nothing
        k_limit = ceiling
    else
        k_limit = max_iter
    end
    if verbose
        rho_est = dykstra_rate_estimate(F, dual)
        println("Dykstra: dense, estimated rate ρ_D ≈ $(round(rho_est; sigdigits=4)) " *
                "from the traced support")
    end

    # The row-sum defect brackets the distance of a clipped iterate:
    # defect / sqrt(N) <= delta_perp <= defect. While the lower bound is above
    # the target the rounds cannot have converged, and the defect itself is the
    # measure. Below that, the exact distance decides, from one dual solve every
    # fifth round: unlike the defect, it is weighted by the equivalent areas and
    # reaches rounding level whatever their spread.
    solve_zone = sqrt(N) * guard
    k_pcg_tot = 0
    k_pcg_max = 0
    delta = Inf
    delta_prev = Inf
    k_prev = 0
    delta_best = Inf
    k_win = 0
    delta_win = Inf
    stalled = false
    k = 0
    while k < k_limit
        k += 1
        G, iters = orthogonal_projection(F, w, dual)
        k_pcg_tot += iters
        k_pcg_max = max(iters, k_pcg_max)
        F = max.(G + P, 0.0)
        defect = conservation_defect(F)
        measured = true
        if defect <= guard || defect > solve_zone
            delta = defect
        elseif k % 5 == 0 || k == k_limit
            delta = delta_perp(F, w; mode_indicator=:DYK, dual)
        else
            measured = false
        end
        if measured
            if verbose && k % 5 == 0
                println("Dykstra round $k ($iters PCG iterations): δ⟂ ≤ $delta")
            end
            if delta <= guard
                break
            end
            # measured rate and the rounds it implies, every 50 rounds: an estimate
            if k % 50 == 0
                if verbose && isfinite(delta_prev) && delta_prev > delta
                    rho_meas = (delta / delta_prev)^(1 / (k - k_prev))
                    k_left = ceil(Int, log(guard / delta) / log(rho_meas))
                    println("  measured ρ_D ≈ $(round(rho_meas; sigdigits=4)); " *
                            "estimated $k_left more rounds to the floor")
                end
                delta_prev = delta
                k_prev = k
            end
            # progress over the last stall_window rounds, on the best measure
            delta_best = min(delta_best, delta)
            if k - k_win >= stall_window
                if delta_best > delta_win * (1 - stall_tol)
                    stalled = true
                    break
                end
                k_win = k
                delta_win = delta_best
            end
        end
        P = G + P - F
    end
    converged = delta <= guard

    # exact closure; reciprocity stays at rounding level. The distance returned
    # is the exact one, of the normalised matrix.
    F ./= sum(F, dims = 2)
    delta_out = delta_perp(F, w; dual)
    if converged
        verbose && println("Dykstra converged at round $k (δ⟂ = $delta_out)")
    elseif stalled
        @warn "Dykstra stopped improving after $k rounds. Final: δ⟂ = $delta_out"
    elseif max_iter === nothing
        @warn "Dykstra reached its ceiling of $ceiling rounds while still converging. " *
              "Final: δ⟂ = $delta_out"
    else
        @warn "Dykstra reached max_iter = $max_iter. Final: δ⟂ = $delta_out"
    end
    return F, k, converged, delta_out, k_pcg_tot, k_pcg_max
end

# ---------------- distances and certificates ----------------
# convergence check
function delta_R(F::AbstractMatrix, w::Vector{T}) where T
    n = size(F, 1)
    d_squared = zero(T)
    @inbounds for i in 1:n
        w_i = w[i]
        for j in (i+1):n
            if F[i,j] > 1e-12 || F[j,i] > 1e-12
                w_j = w[j]
                x_ij = w_i * F[i,j]
                x_ji = F[j,i] * w_j
                diff = x_ij - x_ji
                d_squared += diff * diff / (w_i^2 + w_j^2)
            end
        end
    end
    return sqrt(d_squared)
end

# parallel convergence check
function delta_R_parallel(F::AbstractMatrix, w::Vector{T}) where T
    n = size(F, 1)
    d_squared = Threads.Atomic{T}(zero(T))
    Threads.@threads :dynamic for i in 1:n
        w_i = w[i]
        local_d_sum = zero(T)
        @inbounds for j in (i+1):n
            if F[i,j] > 1e-12 || F[j,i] > 1e-12
                w_j = w[j]
                x_ij = w_i * F[i,j]
                x_ji = F[j,i] * w_j
                diff = x_ij - x_ji
                local_d_sum += diff * diff / (w_i^2 + w_j^2)
            end
        end
        Threads.atomic_add!(d_squared, local_d_sum)
    end
    return sqrt(d_squared[])
end

# ---------------- raw reciprocity floor of the input (Lemma G.2 quantity) ----------------
@inline function _find_nz(F::SparseMatrixCSC, rows, i::Integer, j::Integer)
    r  = nzrange(F, j)
    lo = first(r); hi = last(r)
    @inbounds while lo <= hi
        m  = (lo + hi) >>> 1
        ri = rows[m]
        if ri == i
            return m
        elseif ri < i
            lo = m + 1
        else
            hi = m - 1
        end
    end
    return 0
end

function delta_R_raw(F::SparseMatrixCSC, w::AbstractVector)
    rows = rowvals(F)
    vals = nonzeros(F)
    n    = size(F, 2)
    T    = promote_type(eltype(vals), eltype(w))

    nt      = max(1, min(Threads.nthreads(), n))
    bounds  = round.(Int, range(1, n + 1; length = nt + 1))
    partial = zeros(T, nt)

    Threads.@threads for t in 1:nt
        s = zero(T)
        @inbounds for j in bounds[t]:(bounds[t+1] - 1)
            wj = w[j]
            for k in nzrange(F, j)
                i = rows[k]
                i == j && continue
                wi = w[i]
                if i < j
                    kt = _find_nz(F, rows, j, i)
                    d  = wi * vals[k] - (kt == 0 ? zero(T) : wj * vals[kt])
                else
                    _find_nz(F, rows, j, i) == 0 || continue
                    d = -(wi * vals[k])
                end
                s += d * d / (wi * wi + wj * wj)
            end
        end
        partial[t] = s
    end

    return sqrt(sum(partial))
end
delta_R_raw(F::AbstractMatrix, w::AbstractVector) =
    length(w) > 1000 ? delta_R_parallel(F, w) : delta_R(F, w)

function delta_perp(F::AbstractMatrix, w::AbstractVector;
                    mode_indicator::Union{Symbol,Nothing}=nothing,
                    dual::Union{Nothing,DualSolver}=nothing)
    N = length(w)
    if mode_indicator == :DYK                          # reciprocal iterate: δ_R = 0
        dual === nothing && (dual = DualSolver(w))
        b = w .* (vec(sum(F, dims = 2)) .- 1)
        lambda, _ = solve_R(dual, b)
        return sqrt(dot(b, lambda))
    end
    dR = delta_R_raw(F, w)
    mode_indicator == :AP && return dR                 # lower bound
    dual === nothing && (dual = DualSolver(w))
    _, b = Xbar_b(F, w, dual.Y)
    lambda, _ = solve_R(dual, b)
    return sqrt(dR^2 + dot(b, lambda))
end

function ap_distance_certificate(w::AbstractVector{<:Real};
                                 max_levels::Int = 64,
                                 bin_halfwidth::Real = 1e-3)
    N = length(w)
    a = sort!(unique(w))
    mu = if length(a) <= max_levels
        _mu_min_levels(a, _level_counts(w, a))               # exact
    elseif length(w) <= 2_000
        _mu_min_dense(w)                                     # exact, small N
    else                                                     # binned + margin
        ab, nb, dmax, dsum = _log_bin(w, bin_halfwidth)
        margin = 3 * (N * dmax + dsum) / 4                   # Weyl bound
        _mu_min_levels(ab, nb) - margin
    end
    mu = max(mu, 1.0)                                        # universal floor
    return sqrt(N / mu)
end

function _level_counts(w, a)
    n = zeros(Int, length(a))
    for wi in w
        n[searchsortedfirst(a, wi)] += 1
    end
    return n
end

# Largest eigenvalue of a symmetric matrix. eigmax uses LAPACK's syevr (MRRR),
# which some OpenBLAS builds abandon with an internal error even on small,
# well-conditioned matrices; syev (implicit QL/QR) is then used instead.
function _eigmax_symmetric(A::Symmetric)
    try
        return eigmax(A)
    catch e
        if e isa LinearAlgebra.LAPACKException
            return maximum(LinearAlgebra.LAPACK.syev!('N', 'U', Matrix(A)))
        end
        rethrow()
    end
end

function _mu_min_levels(a::AbstractVector{<:Real}, n::AbstractVector{<:Integer})
    L = length(a); N = sum(n)
    S = [a[l]^2 / (a[l]^2 + a[m]^2) for l in 1:L, m in 1:L]
    K = [a[l] * a[m] / (a[l]^2 + a[m]^2) for l in 1:L, m in 1:L]
    lam_within = S * n                       # eigenvalue per level, mult n_l - 1
    A = Symmetric(Diagonal(lam_within) - sqrt.(n * n') .* K)
    gmax = _eigmax_symmetric(A)
    for l in 1:L
        n[l] > 1 && (gmax = max(gmax, lam_within[l]))
    end
    return N - gmax
end

function _mu_min_dense(w::AbstractVector{<:Real})
    N = length(w)
    G = [-w[k] * w[l] / (w[k]^2 + w[l]^2) for k in 1:N, l in 1:N]
    for k in 1:N
        G[k, k] = sum(w[k]^2 / (w[k]^2 + w[j]^2) for j in 1:N if j != k)
    end
    return N - _eigmax_symmetric(Symmetric(G))
end

function _log_bin(w, t)
    lw = log.(w); lo = minimum(lw)
    nb = max(1, ceil(Int, (maximum(lw) - lo) / (2t)))
    bin = min.(nb, 1 .+ floor.(Int, (lw .- lo) ./ (2t)))
    s = zeros(nb); n = zeros(Int, nb)
    for (i, b) in enumerate(bin)
        s[b] += lw[i]; n[b] += 1
    end
    la = s ./ max.(n, 1)                       # bin means in log space
    d = abs.(lw .- la[bin])                    # per-element deviation
    keep = n .> 0
    return exp.(la[keep]), n[keep], maximum(d), sum(d)
end
