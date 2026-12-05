# Newton matrix of the row-sum equations of a mean scaling, K = T + Diagonal(T 1)
# with T the pair weights filled by newton_matrix!, applied without forming the
# sum. It is symmetric positive semidefinite, and singular only when the support
# of the data is bipartite.
struct ScalingNewtonMatrix{MT<:AbstractMatrix{Float64}}
    T::MT
    d::Vector{Float64}
end

Base.size(J::ScalingNewtonMatrix) = size(J.T)
Base.size(J::ScalingNewtonMatrix, i::Int) = size(J.T, i)
Base.eltype(::ScalingNewtonMatrix) = Float64

# Whether a product over this many stored entries is worth threading. Below the
# threshold, starting the threads costs more than they save; the value comes
# from timings at N = 165, 525 and 1845 on a 28-thread machine.
function threading_pays(n_entries::Int)
    return n_entries >= 250_000
end

# y = J v. T is symmetric, so row j equals column j and every thread gathers its
# own entry of y. Small matrices use the single-thread product.
function LinearAlgebra.mul!(y::AbstractVector,
                            J::ScalingNewtonMatrix{<:SparseMatrixCSC},
                            v::AbstractVector)
    T = J.T
    d = J.d
    if !threading_pays(nnz(T))
        mul!(y, T, v)
        @. y += d * v
        return y
    end
    rows = rowvals(T)
    vals = nonzeros(T)
    @threads for j in 1:size(T, 2)
        s = d[j] * v[j]
        @inbounds for k in nzrange(T, j)
            s += vals[k] * v[rows[k]]
        end
        y[j] = s
    end
    return y
end

function LinearAlgebra.mul!(y::AbstractVector,
                            J::ScalingNewtonMatrix{Matrix{Float64}},
                            v::AbstractVector)
    T = J.T
    d = J.d
    N = size(T, 1)
    if !threading_pays(length(T))
        mul!(y, T, v)
        @. y += d * v
        return y
    end
    @threads for j in 1:N
        s = d[j] * v[j]
        @inbounds @simd for i in 1:N
            s += T[i, j] * v[i]
        end
        y[j] = s
    end
    return y
end

# ---------------- pair means of the family of mean scalings ----------------

# A member of exponent p is X_ij = D_ij * m_p(a_i, a_j), with one positive vector
# a chosen so that X 1 = w. The solver works with the quantity that the power
# mean averages: b = a^p for p != 0, and b = log(a) for p = 0. Each pair mean
# below is m_p written in b. Each pair weight is m^(1 - p) / 2, the factor that
# multiplies D_ij in the Newton matrix.
harmonic_pair_mean(bi, bj) = 2 / (bi + bj)
harmonic_pair_weight(bi, bj) = 2 / (bi + bj)^2
geometric_pair_mean(bi, bj) = exp((bi + bj) / 2)
geometric_pair_weight(bi, bj) = exp((bi + bj) / 2) / 2
arithmetic_pair_mean(bi, bj) = (bi + bj) / 2
arithmetic_pair_weight(bi, bj) = 0.5

# Pair mean of a general exponent, m = ((b_i + b_j) / 2)^(1 / p). The mean exists
# for a positive pair sum. A pair off the support of the data may have a
# non-positive sum; its mean only multiplies a zero entry, and zero is returned
# so that no power of a non-positive number is taken.
struct PowerPairMean
    inv_p::Float64
end

function (m::PowerPairMean)(bi, bj)
    s = (bi + bj) / 2
    if s <= 0
        return zero(s)
    end
    return s^m.inv_p
end

# Pair weight of a general exponent, m^(1 - p) / 2 = ((b_i + b_j) / 2)^q / 2 with
# q = (1 - p) / p. Zero for a non-positive pair sum, as for the pair mean.
struct PowerPairWeight
    q::Float64
end

function (wt::PowerPairWeight)(bi, bj)
    s = (bi + bj) / 2
    if s <= 0
        return zero(s)
    end
    return s^wt.q / 2
end

# Pair mean and pair weight of exponent p. The harmonic (p = -1), geometric
# (p = 0) and arithmetic (p = 1) means have their own forms, which avoid a power
# in the inner loops.
function pair_mean_and_weight(p::Float64)
    if p == -1
        return harmonic_pair_mean, harmonic_pair_weight
    elseif p == 0
        return geometric_pair_mean, geometric_pair_weight
    elseif p == 1
        return arithmetic_pair_mean, arithmetic_pair_weight
    end
    return PowerPairMean(1 / p), PowerPairWeight((1 - p) / p)
end

# Start of the unknown b for rays per unit weight nu = n ./ w: the vector
# a = w ./ n, written in b. It is the exact solution for noise-free data under
# any ray allocation.
function start_unknown(nu::Vector{Float64}, p::Float64)
    if p == 0
        return -log.(nu)
    end
    return nu .^ (-p)
end

# Data of the member, D_ij = S_ij / ((nu_i + nu_j) * m_ij), with m the pair mean
# at the start b. S is overwritten and returned. At the start the member
# D_ij * m_ij is then the count-weighted average of the two traced estimates of
# an entry, for every exponent. For p = -1, D = S / 2.
function member_data!(S::SparseMatrixCSC, nu::Vector{Float64}, b::Vector{Float64},
                      pair_mean::FM) where {FM}
    rows = rowvals(S)
    vals = nonzeros(S)
    @threads for j in 1:size(S, 2)
        nuj = nu[j]
        bj = b[j]
        @inbounds for k in nzrange(S, j)
            i = rows[k]
            vals[k] /= (nu[i] + nuj) * pair_mean(b[i], bj)
        end
    end
    return S
end

function member_data!(S::Matrix{Float64}, nu::Vector{Float64}, b::Vector{Float64},
                      pair_mean::FM) where {FM}
    N = size(S, 1)
    @threads for j in 1:N
        nuj = nu[j]
        bj = b[j]
        @inbounds @simd for i in 1:N
            S[i, j] /= (nu[i] + nuj) * pair_mean(b[i], bj)
        end
    end
    return S
end

# ---------------- Newton's method ----------------

# Fill T_ij = D_ij * pair_weight(b_i, b_j) on the support of D, and its row sums
# d. T has the sparsity pattern of D. D is symmetric, so row j equals column j
# and every thread writes its own entries.
function newton_matrix!(T::SparseMatrixCSC, d::Vector{Float64}, D::SparseMatrixCSC,
                        b::Vector{Float64}, pair_weight::FW) where {FW}
    rows = rowvals(D)
    vals_D = nonzeros(D)
    vals_T = nonzeros(T)
    @threads for j in 1:size(D, 2)
        bj = b[j]
        s = 0.0
        @inbounds for k in nzrange(D, j)
            t = vals_D[k] * pair_weight(b[rows[k]], bj)
            vals_T[k] = t
            s += t
        end
        d[j] = s
    end
    return T
end

function newton_matrix!(T::Matrix{Float64}, d::Vector{Float64}, D::Matrix{Float64},
                        b::Vector{Float64}, pair_weight::FW) where {FW}
    N = size(D, 1)
    @threads for j in 1:N
        bj = b[j]
        s = 0.0
        @inbounds @simd for i in 1:N
            t = D[i, j] * pair_weight(b[i], bj)
            T[i, j] = t
            s += t
        end
        d[j] = s
    end
    return T
end

# Whether b_i + b_j is positive for every pair on the support of D.
function pair_sums_positive(D::SparseMatrixCSC, b::Vector{Float64})
    rows = rowvals(D)
    vals = nonzeros(D)
    @inbounds for j in 1:size(D, 2)
        bj = b[j]
        for k in nzrange(D, j)
            if vals[k] != 0 && b[rows[k]] + bj <= 0
                return false
            end
        end
    end
    return true
end

function pair_sums_positive(D::Matrix{Float64}, b::Vector{Float64})
    N = size(D, 1)
    @inbounds for j in 1:N
        bj = b[j]
        for i in 1:N
            if D[i, j] != 0 && b[i] + bj <= 0
                return false
            end
        end
    end
    return true
end

# Whether the unknown b lies in the domain of the pair mean of an exponent other
# than zero. The mean is a power of (b_i + b_j) / 2, so only the pair sums on the
# support of D must be positive, and single entries of b may be negative. For
# the harmonic mean this is the domain of the maximum-likelihood estimate, whose
# multipliers mu = b have no sign of their own.
function in_mean_domain(D::AbstractMatrix, b::Vector{Float64})
    return pair_sums_positive(D, b)
end

# Newton's method for the unknown b of a mean scaling, updated in place. Each
# step solves K db = r - w by conjugate gradients, with the diagonal of K as
# preconditioner, and updates b <- b - t * step_scale * db. The step length t is
# halved until the largest row defect falls and, when positive is set, b stays
# in the domain of the pair mean. Returns the steps taken, the row defect
# reached, and whether the iteration ended because a step could not be solved
# or accepted.
function newton_scaling!(b::Vector{Float64}, D::AbstractMatrix, w::Vector{Float64},
                         pair_mean::FM, pair_weight::FW, step_scale::Float64,
                         positive::Bool, target::Float64, max_steps::Int,
                         verbose::Bool) where {FM,FW}
    N = length(w)
    T = copy(D)
    d = zeros(N)
    r = zeros(N)
    r_trial = zeros(N)
    b_trial = zeros(N)
    scaled_row_sums!(r, D, b, pair_mean)
    defect = row_defect(r, w)
    steps = 0
    failed = false
    while defect > target && steps < max_steps
        newton_matrix!(T, d, D, b, pair_weight)
        K = ScalingNewtonMatrix(T, d)
        P = Diagonal(1 ./ (d .+ diag(T)))
        # inner tolerance tied to the outer defect: early steps need few digits,
        # and the error is still squared from step to step
        inner_tol = clamp(defect, 1e-12, 0.1)
        db, stats = Krylov.cg(K, r .- w; M = P, rtol = inner_tol, atol = 0.0,
                              itmax = 10 * N)
        if !stats.solved
            failed = true
            break
        end
        t = 1.0
        accepted = false
        defect_trial = defect
        for _ in 1:30
            @. b_trial = b - t * step_scale * db
            if !positive || in_mean_domain(D, b_trial)
                scaled_row_sums!(r_trial, D, b_trial, pair_mean)
                defect_trial = row_defect(r_trial, w)
                if defect_trial < defect
                    accepted = true
                    break
                end
            end
            t /= 2
        end
        if !accepted
            failed = true
            break
        end
        b .= b_trial
        r .= r_trial
        defect = defect_trial
        steps += 1
        verbose && println("  Newton step $steps: largest row defect $defect")
    end
    return steps, defect, failed
end

# The member of exponent p for count-symmetrised data S and rays per unit weight
# nu, by Newton's method. S is overwritten with the data of the member. If a
# Newton step cannot be solved or accepted, the fixed-point iteration
# a_i <- a_i * w_i / r_i continues from the unknown reached. Returns what
# maximum_likelihood returns.
function newton_mean_scaling(S::AbstractMatrix, w::Vector{Float64}, nu::Vector{Float64},
                             p::Float64, pair_mean::FM, pair_weight::FW,
                             max_iter::Union{Nothing,Int},
                             verbose::Bool) where {FM,FW}
    N = length(w)
    target = sqrt(N) * 8 * eps(Float64)
    ceiling = 100
    if max_iter === nothing
        max_steps = ceiling
    else
        max_steps = max_iter
    end
    if p == -1
        label = "Maximum-likelihood"
    else
        label = "Exponent-$p mean"
    end
    if verbose
        if S isa SparseMatrixCSC
            println("$label scaling: Newton, sparse")
        else
            println("$label scaling: Newton, dense")
        end
    end

    b = start_unknown(nu, p)
    D = member_data!(S, nu, b, pair_mean)
    if p == 0
        step_scale = 1.0
        positive = false
    else
        step_scale = p
        positive = true
    end
    steps, defect, failed = newton_scaling!(b, D, w, pair_mean, pair_weight, step_scale,
                                            positive, target, max_steps, verbose)
    if failed
        verbose && println("  Newton step not accepted after $steps steps; " *
                           "continuing with the fixed-point iteration")
        if p == 0
            # a_i <- a_i * w_i / r_i for x = sqrt(a) = exp(b / 2)
            x = exp.(b ./ 2)
            F_out, k, converged, delta =
                symmetric_scaling(D, x, w, sk_factor, -0.5, label;
                                  max_iter = max_iter, verbose = verbose)
        else
            # a_i <- a_i * w_i / r_i for b = a^p
            F_out, k, converged, delta =
                symmetric_scaling(D, b, w, pair_mean, -p, label;
                                  max_iter = max_iter, verbose = verbose)
        end
        return F_out, steps + k, converged, delta
    end

    converged = defect <= target
    F_out = scaled_exchange_factors(D, b, pair_mean, w)
    delta = ap_distance_certificate(w) * delta_R_raw(F_out, w)
    if converged
        verbose && println("Converged after $steps Newton steps. Final: δ⟂ ≤ $delta")
    elseif max_iter === nothing
        @warn "$label scaling reached its ceiling of $ceiling Newton steps. " *
              "Final: δ⟂ ≤ $delta"
    else
        @warn "$label scaling reached max_iter = $max_iter. Final: δ⟂ ≤ $delta"
    end
    return F_out, steps, converged, delta
end

# Reversible maximum-likelihood smoothing for ray counts n, and its
# generalisation to a mean scaling of any exponent.
#
# With the default exponent = -1 the result is X_ij = S_ij / (mu_i + mu_j), with
# S = N F + F' N and mu chosen so that X 1 = w: the maximum-likelihood estimate
# for independent rays. In terms of the multipliers lambda of Trendelkamp-Schroer
# et al., mu_i = lambda_i / w_i. Diagonal entries follow the same formula, so
# elements with no self-exchange in the trace keep a zero diagonal.
#
# Another exponent p gives the member of that exponent of the family of mean
# scalings, X_ij = D_ij * m_p(a_i, a_j), with the data D of member_data!. It
# returns noise-free data unchanged under any ray allocation. Exponents other
# than -1 are experimental: the data are a choice that does not follow from a
# likelihood, and their accuracy has not been validated.
#
# The unknown is found by Newton's method from a = w ./ n, the exact solution
# for noise-free data; it converges quadratically, in a few steps whatever the
# geometry. max_iter caps the Newton steps. If a step cannot be solved or
# accepted, the fixed-point iteration a_i <- a_i * w_i / r_i (for p = -1 that of
# Trendelkamp-Schroer et al.) continues from the unknown reached.
#
# Returns the row-normalised exchange factors, the iterations performed (Newton
# steps, plus fixed-point iterations if those ran), whether the target was
# reached, and a certified upper bound on the distance of the returned matrix to
# the feasible set.
function maximum_likelihood(F_raw::AbstractMatrix, w::AbstractVector,
                            n::AbstractVector{<:Integer};
                            exponent::Real = -1,
                            max_iter::Union{Nothing,Int} = nothing, verbose::Bool = true)
    length(n) == length(w) ||
        error("got $(length(n)) ray counts for $(length(w)) elements")
    all(n .> 0) || error("every ray count must be positive")
    p = Float64(exponent)
    isfinite(p) || error("the exponent of the mean scaling must be finite, got $exponent")
    F = F_raw
    if !(F isa SparseMatrixCSC)
        F = Matrix{Float64}(F)
    end
    wv = collect(Float64, w)
    S = count_symmetrised(F, n)
    row_sums = vec(sum(S, dims = 2))
    check_scaling_input(row_sums, wv)

    nu = collect(Float64, n) ./ wv
    pair_mean, pair_weight = pair_mean_and_weight(p)
    return newton_mean_scaling(S, wv, nu, p, pair_mean, pair_weight, max_iter, verbose)
end
