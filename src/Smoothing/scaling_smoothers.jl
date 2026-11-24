# Scaling smoothers: alternating projections (AP), symmetric Sinkhorn-Knopp (SK)
# and reversible maximum likelihood (ML).
#
# All three return a member of the same family: a symmetric non-negative matrix
# A, built from the traced exchange factors, is multiplied entrywise by a
# symmetric positive factor so that the result X has row sums w; F = W^-1 X.
#
#   AP   A = (W F + F' W) / 2,   factor = product over the iterations of
#                                (u_i + u_j) / 2             (arithmetic mean)
#   SK   A = (W F + F' W) / 2,   factor = x_i * x_j          (geometric mean)
#   ML   A = N F + F' N,         factor = 1 / (x_i + x_j)    (harmonic mean)
#
# with N = diag(ray counts). AP rescales the matrix itself every iteration and
# its iterates are row-stochastic, with the defect in reciprocity. SK and ML
# iterate on a vector and read A through one sweep per iteration, on the support
# of A; their iterates are reciprocal, with the defect in the row sums. ML is
# the maximum-likelihood estimate of a reversible transition matrix with
# stationary vector w for the traced counts (Trendelkamp-Schroer, Wu, Paul and
# Noe, arXiv:1507.05990, 2015). AP and SK agree to second order in the raw
# defect, and both agree with ML when the rays were cast in proportion to w.

# ---------------- alternating projections ----------------

function AP_convergence_check(w::AbstractVector, num_surfaces::Int)
    num_volumes = num_surfaces == length(w) ? 0 : length(w) - num_surfaces
    if num_volumes == 0
        w_max = maximum(w)
        w_sum = sum(w)
        check_passed = w_max < 0.5 * w_sum
        if !check_passed
            error("Smoothing convergence check failed: max surface w ($w_max) ≥ half of total w ($(w_sum/2));\n
                   The enclosure is physically impossible and smoothing convergence not possible.")
        end
    end
end

function build_X(F::SparseMatrixCSC, w::AbstractVector)
    X = Diagonal(w) * F                  # sparse, scales rows
    return 0.5*(X + X')  # sparse + sparse, O(nnz)
end

function build_X(F::Matrix{Float64}, w::Vector{Float64})
    N = size(F, 1)
    X = similar(F)
    @threads for j in 1:N
        wj = w[j]
        @inbounds @simd for i in 1:N
            X[i, j] = 0.5 * (w[i] * F[i, j] + wj * F[j, i])
        end
    end
    return X
end

# row sums and hunger vector of the current iterate
function hunger!(r::Vector{Float64}, u::Vector{Float64}, X::Matrix{Float64},
                 w::AbstractVector, e::Vector{Float64})
    mul!(r, Symmetric(X, :U), e)
    u .= w ./ r
end

function hunger!(r::Vector{Float64}, u::Vector{Float64}, X::SparseMatrixCSC,
                 w::AbstractVector, ::Vector{Float64})
    vals = nonzeros(X)
    @threads for j in 1:size(X, 1)                     # column sums = row sums
        s = 0.0
        @inbounds @simd for k in nzrange(X, j)
            s += vals[k]
        end
        r[j] = s; u[j] = w[j] / s
    end
    return u
end

# Hadamard scaling X_k -> X_{k+1}
function scale!(X::Matrix{Float64}, u::Vector{Float64})
    @threads for j in 1:size(X, 1)
        uj = u[j]
        @inbounds @simd for i in 1:size(X, 1)
            X[i, j] *= 0.5 * (u[i] + uj)
        end
    end
    return X
end

function scale!(X::SparseMatrixCSC, u::Vector{Float64})
    rows = rowvals(X); vals = nonzeros(X)
    @threads for j in 1:size(X, 1)
        uj = u[j]
        @inbounds @simd for k in nzrange(X, j)
            vals[k] *= 0.5 * (u[rows[k]] + uj)
        end
    end
    return X
end

delta_R_X(X::SparseMatrixCSC, w, u) = delta_R_X_sparse(X, w, u)
delta_R_X(X::Matrix{Float64}, w, u) = delta_R_X_dense(X, w, u)

# r is the current row-sum vector of X (from the last hunger! call); no recomputation
function recover_F(X::SparseMatrixCSC, r::Vector{Float64})
    rows = rowvals(X); vals = nonzeros(X)
    @threads for j in 1:size(X, 1)
        @inbounds @simd for k in nzrange(X, j)
            vals[k] /= r[rows[k]]
        end
    end
    return X
end
recover_F(X::Matrix{Float64}, r::Vector{Float64}) = X ./ r

function alternating_projections(F_AP::AbstractMatrix, w::AbstractVector,
                                 num_surfaces::Int;
                                 max_iter::Union{Nothing,Int}=nothing, verbose::Bool=true,
                                 nz_over_N::Real=length(w))

    AP_convergence_check(w, num_surfaces)
    mult = ap_distance_certificate(w)
    use_sparse = F_AP isa SparseMatrixCSC
    use_sparse || (F_AP = Matrix(F_AP))
    verbose && println("Alternating projection (AP): parallel, $(use_sparse ? "sparse" : "dense")")

    N = length(w)
    target = 8 * eps(Float64)
    guard  = sqrt(N / nz_over_N) * target              # floor-aware acceptance: 8·N/√nnz·ε, = 8ε when dense
    switch = 4 * guard
    max_stride = 52

    # Stopping. With max_iter = nothing AP runs until it converges, accepts its floor
    # or stops making progress, up to a last-resort ceiling; an explicit max_iter is a
    # hard cap. In both modes a run whose best defect has not improved by
    # stall_tol over stall_window iterations above the floor is stopped as stalled.
    ceiling      = 1_000_000
    stall_window = 1_000
    stall_tol    = 1e-3
    if max_iter === nothing
        k_limit = ceiling
    else
        k_limit = max_iter
    end

    delta_raw = delta_R_raw(F_AP, w)                   # defect of the input (MC-bounded)
    X_iter = build_X(F_AP, w)
    r = zeros(N); u = zeros(N); e = ones(N)
    hunger!(r, u, X_iter, w, e)                        # (X_0, u_0)
    delta = delta_R_X(X_iter, w, u)                    # defect of the iterate recovered from X_0
    if delta < target                                  # already converged, exit
        k_limit = 0
    end
    delta_init = delta; delta_best = delta
    verbose && println("  raw input: δ_R = $delta_raw;  after first reciprocity projection: $delta ≤ δ⟂ ≤ $(mult*delta)")

    k = 0; k_next = 0; c = 0; flat = 0
    k_prev = 0; delta_prev = delta; rho_est = 0.5; floor_accepted = false
    k_win = 0; delta_win = delta; stalled = false

    while k < k_limit && delta > target
        scale!(X_iter, u)                              # X_k -> X_{k+1}
        k += 1
        hunger!(r, u, X_iter, w, e)                    # (X_k, u_k), needed for the next step anyway
        if k >= k_next
            delta = delta_R_X(X_iter, w, u)            # δ_R of the current iterate, no lag
            c += 1
            if c >= 3
                rho_est = min(max((delta / delta_prev)^(1 / max(k - k_prev, 1)), 0.5), 0.9999)
                flat = delta >= delta_best * (1 - 1e-3) ? flat + 1 : 0
            end
            delta_best = min(delta_best, delta)
            if delta < guard && (rho_est > 0.99 || flat >= 3)
                floor_accepted = true
                verbose && println("  contraction exhausted at iteration $k (floor δ_R ≈ $delta)")
                break
            end
            # progress over the last stall_window iterations, measured on the best defect
            if k - k_win >= stall_window
                if delta_best > delta_win * (1 - stall_tol)
                    stalled = true
                    break
                end
                k_win, delta_win = k, delta_best
            end
            k_prev, delta_prev = k, delta
            if delta > switch
                stride = max(1, ceil(Int, log(delta / target) / log(1 / rho_est)))
                k_next = k + min(stride, max_stride)
            else
                k_next = k + 1
            end
            verbose && println("  iteration $k: $delta ≤ δ⟂ ≤ $(mult*delta)")
        end
    end
    converged = delta <= target || floor_accepted
    if converged
        verbose && println("Converged after $k iterations. Final: $delta ≤ δ⟂ ≤ $(mult*delta)")
    elseif stalled
        @warn "AP stopped improving above its floor after $k iterations. Final: $delta ≤ δ⟂ ≤ $(mult*delta).\n" *
              "The traced support may not admit reciprocity and closure together; more rays " *
              "(or, with a directional model, fewer direction bins) usually help."
    elseif max_iter === nothing
        @warn "AP reached its ceiling of $ceiling iterations while still converging. Final: $delta ≤ δ⟂ ≤ $(mult*delta)"
    else
        @warn "AP reached max_iter = $max_iter. Final: $delta ≤ δ⟂ ≤ $(mult*delta)"
    end
    if delta > max(delta_init, guard)
        @warn "Smoothing increased the distance to the target manifold; use F_raw instead of F_smooth."
    end
    return recover_F(X_iter, r), k, converged, (mult*delta)
end

function delta_R_X_sparse(X::SparseMatrixCSC, w::AbstractVector, u::Vector{Float64})
    N = size(X, 1)
    rows = rowvals(X); vals = nonzeros(X)
    nc = min(Threads.nthreads(), N)
    bounds = round.(Int, range(0, N, length = nc + 1))
    part = zeros(nc)
    @threads for c in 1:nc
        s = 0.0
        @inbounds for j in (bounds[c] + 1):bounds[c + 1]
            uj = u[j]; wj2 = w[j]^2
            @simd for k in nzrange(X, j)
                i = rows[k]
                if i < j
                    d = vals[k] * (u[i] - uj)
                    s += d * d / (w[i]^2 + wj2)
                end
            end
        end
        part[c] = s
    end
    return sqrt(sum(part))
end

function delta_R_X_dense(X::Matrix{Float64}, w::AbstractVector, u::Vector{Float64})
    N = size(X, 1)
    nc = min(4 * nthreads(), N)
    bounds = round.(Int, range(0, N, length = nc + 1))
    part = zeros(nc)
    @threads :dynamic for c in 1:nc
        s = 0.0
        @inbounds for j in (bounds[c] + 1):bounds[c + 1]
            uj = u[j]; wj2 = w[j]^2
            @simd for i in 1:(j - 1)
                d = X[i, j] * (u[i] - uj)
                s += d * d / (w[i]^2 + wj2)
            end
        end
        part[c] = s
    end
    return sqrt(sum(part))
end

# ---------------- Sinkhorn-Knopp and maximum likelihood ----------------

# Count-symmetrised data of the maximum-likelihood smoother,
# S_ij = n_i F_ij + n_j F_ji.
function count_symmetrised(F::SparseMatrixCSC, n::AbstractVector)
    C = Diagonal(n) * F                  # sparse, scales rows
    return C + C'                        # sparse + sparse, O(nnz)
end

function count_symmetrised(F::Matrix{Float64}, n::AbstractVector)
    N = size(F, 1)
    S = similar(F)
    @threads for j in 1:N
        nj = n[j]
        @inbounds @simd for i in 1:N
            S[i, j] = n[i] * F[i, j] + nj * F[j, i]
        end
    end
    return S
end

# Pair factors of the two scalings.
sk_factor(a, b) = a * b

# Row sums of X_ij = A_ij * factor(x_i, x_j). A is symmetric, so row j equals
# column j and every thread writes its own entries of r.
function scaled_row_sums!(r::Vector{Float64}, A::SparseMatrixCSC, x::Vector{Float64},
                          factor::FN) where {FN}
    rows = rowvals(A)
    vals = nonzeros(A)
    @threads for j in 1:size(A, 2)
        xj = x[j]
        s = 0.0
        @inbounds for k in nzrange(A, j)
            s += vals[k] * factor(x[rows[k]], xj)
        end
        r[j] = s
    end
    return r
end

function scaled_row_sums!(r::Vector{Float64}, A::Matrix{Float64}, x::Vector{Float64},
                          factor::FN) where {FN}
    N = size(A, 1)
    @threads for j in 1:N
        xj = x[j]
        s = 0.0
        @inbounds @simd for i in 1:N
            s += A[i, j] * factor(x[i], xj)
        end
        r[j] = s
    end
    return r
end

# Largest relative row-sum error of X against w: max_i |r_i / w_i - 1|, the
# largest conservation defect of F = W^-1 X.
function row_defect(r::Vector{Float64}, w::Vector{Float64})
    defect = 0.0
    @inbounds for i in eachindex(r)
        defect = max(defect, abs(r[i] / w[i] - 1))
    end
    return defect
end

# Exact row normalisation, in place.
function normalize_rows!(F::SparseMatrixCSC)
    rs = vec(sum(F, dims = 2))
    rows = rowvals(F)
    vals = nonzeros(F)
    @inbounds for k in eachindex(vals)
        vals[k] /= rs[rows[k]]
    end
    return F
end

function normalize_rows!(F::Matrix{Float64})
    F ./= sum(F, dims = 2)
    return F
end

# Exchange factors of the scaled matrix, F_ij = A_ij * factor(x_i, x_j) / w_i,
# with the rows normalised exactly: conservation holds to rounding and
# reciprocity is left at the level of the final row defect.
function scaled_exchange_factors(A::SparseMatrixCSC, x::Vector{Float64},
                                 factor::FN, w::Vector{Float64}) where {FN}
    F = copy(A)
    rows = rowvals(F)
    vals = nonzeros(F)
    @threads for j in 1:size(F, 2)
        xj = x[j]
        @inbounds for k in nzrange(F, j)
            i = rows[k]
            vals[k] *= factor(x[i], xj) / w[i]
        end
    end
    return normalize_rows!(F)
end

function scaled_exchange_factors(A::Matrix{Float64}, x::Vector{Float64},
                                 factor::FN, w::Vector{Float64}) where {FN}
    N = size(A, 1)
    F = similar(A)
    @threads for j in 1:N
        xj = x[j]
        @inbounds @simd for i in 1:N
            F[i, j] = A[i, j] * factor(x[i], xj) / w[i]
        end
    end
    return normalize_rows!(F)
end

# Fixed-point iteration shared by SK and ML: x_i <- x_i * (r_i / w_i)^exponent,
# with r the row sums of the scaled matrix, until the largest row defect
# max_i |r_i / w_i - 1| reaches sqrt(N) * 8 eps. Every iterate is reciprocal, so
# its distance to the feasible set is bounded by the row defect alone,
# delta_perp <= sqrt(N / mu_min) * defect (the conservation-defect certificate).
#
# With max_iter = nothing the iteration runs until it converges or stops making
# progress (the best defect falls by less than 0.1 % over 1 000 iterations), up
# to a last-resort ceiling; an integer max_iter is a hard cap.
#
# Returns the row-normalised exchange factors, the iterations performed,
# whether the target was reached, and a certified upper bound on the distance
# of the returned matrix to the feasible set.
function symmetric_scaling(A::AbstractMatrix, x::Vector{Float64}, w::Vector{Float64},
                           factor::FN, exponent::Float64, name::String;
                           max_iter::Union{Nothing,Int}, verbose::Bool) where {FN}
    N = length(w)
    mult = ap_distance_certificate(w)
    target = sqrt(N) * 8 * eps(Float64)
    ceiling = 1_000_000
    stall_window = 1_000
    stall_tol = 1e-3
    if max_iter === nothing
        k_limit = ceiling
    else
        k_limit = max_iter
    end
    if verbose
        if A isa SparseMatrixCSC
            println("$name scaling: parallel, sparse")
        else
            println("$name scaling: parallel, dense")
        end
    end

    r = zeros(N)
    scaled_row_sums!(r, A, x, factor)
    defect = row_defect(r, w)
    verbose && println("  start: δ⟂ ≤ $(mult * defect)")

    k = 0
    defect_best = defect
    k_win = 0
    defect_win = defect
    stalled = false
    while k < k_limit && defect > target
        @. x *= (r / w)^exponent
        k += 1
        scaled_row_sums!(r, A, x, factor)
        defect = row_defect(r, w)
        defect_best = min(defect_best, defect)
        # progress over the last stall_window iterations, on the best defect
        if k - k_win >= stall_window
            if defect_best > defect_win * (1 - stall_tol)
                stalled = true
                break
            end
            k_win = k
            defect_win = defect_best
        end
        if verbose && k % 100 == 0
            println("  iteration $k: δ⟂ ≤ $(mult * defect)")
        end
    end
    converged = defect <= target

    F = scaled_exchange_factors(A, x, factor, w)
    delta = mult * delta_R_raw(F, w)
    if converged
        verbose && println("Converged after $k iterations. Final: δ⟂ ≤ $delta")
    elseif stalled
        @warn "$name scaling stopped improving after $k iterations. " *
              "Final: δ⟂ ≤ $delta.\nThe traced support may not admit reciprocity " *
              "and closure together; more rays usually help."
    elseif max_iter === nothing
        @warn "$name scaling reached its ceiling of $ceiling iterations while still " *
              "converging. Final: δ⟂ ≤ $delta"
    else
        @warn "$name scaling reached max_iter = $max_iter. Final: δ⟂ ≤ $delta"
    end
    return F, k, converged, delta
end

# Every weight positive and every element coupled to at least one other entry;
# the scalings divide by both.
function check_scaling_input(row_sums::Vector{Float64}, w::Vector{Float64})
    all(w .> 0) || error("scaling smoothers need every weight w to be positive")
    i_empty = findfirst(<=(0), row_sums)
    if i_empty !== nothing
        error("element $i_empty has no traced exchange; scaling cannot give it a " *
              "row sum. Trace more rays.")
    end
    return nothing
end

# Symmetric Sinkhorn-Knopp smoothing: X = D H D with H = (W F + F' W) / 2 and
# D = diag(d) chosen so that X 1 = w. The start d_i = sqrt(w_i / (H 1)_i) is the
# exact solution when H already has row sums w.
function sinkhorn_knopp(F_raw::AbstractMatrix, w::AbstractVector;
                        max_iter::Union{Nothing,Int} = nothing, verbose::Bool = true)
    F = F_raw
    if !(F isa SparseMatrixCSC)
        F = Matrix{Float64}(F)
    end
    wv = collect(Float64, w)
    H = build_X(F, wv)
    row_sums = vec(sum(H, dims = 2))
    check_scaling_input(row_sums, wv)
    d = sqrt.(wv ./ row_sums)
    return symmetric_scaling(H, d, wv, sk_factor, -0.5, "Sinkhorn-Knopp";
                             max_iter = max_iter, verbose = verbose)
end