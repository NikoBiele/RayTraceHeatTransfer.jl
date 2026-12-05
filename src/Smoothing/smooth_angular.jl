# Smoothing of the angular exchange factors G[a][i, j].
#
# Constraints: G ≥ 0 with its zero pattern kept; per-bin row sums
# Σ_j G[a][i, j] = p_i[a] (the analytic emission shares, which the tracer samples
# by construction); reversed-bin reciprocity w_i G[a][i, j] = w_j G[ā][j, i].
# On the (element, bin) nodes this is the ordinary problem for the row-stochastic
# matrix 𝐅[(i,a),(j,ā)] = G[a][i, j] / p_i[a] with weights w_i p_i[a], and it
# splits into independent problems, one per reversal pair {a, ā}: a bipartite
# 2N × 2N block [[0, F_a], [F_ā, 0]]. The scaling smoothers (:ml, :sk, :ap)
# preserve the zero pattern and with it the block structure. Dykstra's
# correction (a dense rank-2 update) would fill the zero blocks, so it is refused.

# One reversal pair; nodes 1:N ↔ (·, a), N+1:2N ↔ (·, ā). The ray count of node
# (i, a) is the share p_i[a] of the rays cast from element i. exponent is the
# exponent of the mean scaling computed by :ml; the other methods ignore it.
function smooth_reversal_pair(Ga::SparseMatrixCSC, Ga_rev::SparseMatrixCSC,
                              w::AbstractVector, n::AbstractVector{<:Integer},
                              pa::AbstractVector, pa_rev::AbstractVector, ns::Int,
                              method::Symbol; exponent::Real,
                              max_iter::Union{Nothing,Int})
    N = size(Ga, 1)
    Is = Int[]
    Js = Int[]
    Vs = Float64[]
    Ia, Ja, Va = findnz(Ga)
    for t in eachindex(Va)
        i = Ia[t]
        (pa[i] > 0 && Va[t] > 0) || continue
        push!(Is, i)
        push!(Js, N + Ja[t])
        push!(Vs, Va[t] / pa[i])
    end
    Ib, Jb, Vb = findnz(Ga_rev)
    for t in eachindex(Vb)
        i = Ib[t]
        (pa_rev[i] > 0 && Vb[t] > 0) || continue
        push!(Is, N + i)
        push!(Js, Jb[t])
        push!(Vs, Vb[t] / pa_rev[i])
    end
    Fp = sparse(Is, Js, Vs, 2N, 2N)
    wp = vcat(w .* pa, w .* pa_rev)
    # nothing to project (e.g. fully transparent)
    if !any(>(0), wp) || nnz(Fp) == 0
        return spzeros(N, N), spzeros(N, N), true, 0.0, 0.0, 0
    end
    wp ./= minimum(wp[wp .> 0])
    np = max.(1, round.(Int, vcat(n .* pa, n .* pa_rev)))
    Fs, converged, delta_raw, delta_max, k_used, _, _ =
        smooth_positive_weights(Fp, wp, np, ns, method; exponent = exponent,
                                max_iter = max_iter, verbose = false)
    Gs = sparse(Diagonal(pa) * Fs[1:N, N+1:2N])
    Gs_rev = sparse(Diagonal(pa_rev) * Fs[N+1:2N, 1:N])
    return Gs, Gs_rev, converged, delta_raw, delta_max, k_used
end

# Smooth the angular exchange factors of a directional domain with one of the
# scaling smoothers, independently for every pair of opposite direction bins.
# G_smooth is written, and F_smooth as its sum over direction bins. exponent is
# the exponent of the mean scaling computed by :ml, with -1 the
# maximum-likelihood estimate; the other methods ignore it.
function smooth_angular!(rtm::RayTracingDomain2D; method::Symbol = :ml,
                         exponent::Real = -1,
                         max_iter::Union{Nothing,Int} = nothing,
                         verbose::Bool = true, keep_F_raw::Bool = true)
    dm = rtm.directional_model
    dm === nothing && error("smooth_angular!: the domain has no directional_model")
    method in (:ml, :sk, :ap) ||
        error("Directional domains are smoothed with :ml, :sk or :ap; method = " *
              ":$method would fill the zero pattern of the angular exchange factors.")
    G_raw = rtm.G_raw
    G_raw === nothing &&
        error("no angular exchange factors: set directional_model, then trace with " *
              "domain(N_rays; method = :pathlength)")
    spectral_layout = G_raw isa Vector{<:Vector}
    if spectral_layout
        K = length(G_raw)
    else
        K = 1
    end
    A  = n_angular_bins(dm)
    ns = length(rtm.surface_mapping)
    p  = emission_share_matrix(rtm)
    n  = ray_counts_for(rtm, size(p, 1), verbose)
    pair_list = [a for a in 1:A if a < reversed_bin(dm, a)]
    n_pairs = length(pair_list)

    G_all = Vector{Vector{SparseMatrixCSC{Float64,Int}}}(undef, K)
    F_all = Vector{AbstractMatrix}(undef, K)
    converged_out = Vector{Bool}(undef, K)
    delta_raw_out = Vector{Float64}(undef, K)
    delta_max_out = Vector{Float64}(undef, K)
    iterations_out = Vector{Int}(undef, K)

    for k in 1:K
        if spectral_layout
            Gk = G_raw[k]
        else
            Gk = G_raw
        end
        w  = get_w(rtm; spectral_bin = k)
        Gs = Vector{SparseMatrixCSC{Float64,Int}}(undef, A)
        conv = trues(n_pairs)
        d_raw = zeros(n_pairs)
        d_max = zeros(n_pairs)
        k_it = zeros(Int, n_pairs)
        Threads.@threads for m in eachindex(pair_list)
            a = pair_list[m]
            a_rev = reversed_bin(dm, a)
            Gs[a], Gs[a_rev], conv[m], d_raw[m], d_max[m], k_it[m] =
                smooth_reversal_pair(Gk[a], Gk[a_rev], w, n, view(p, :, a),
                                     view(p, :, a_rev), ns, method;
                                     exponent = exponent, max_iter = max_iter)
        end
        G_all[k] = Gs
        Fk = reduce(+, Gs)
        # same rule as smooth_matrix: dense above a quarter filled
        if nnz(Fk) / length(Fk) > DENSE_FILL_LIMIT
            F_all[k] = Matrix(Fk)
        else
            F_all[k] = Fk
        end
        converged_out[k] = all(conv)
        delta_raw_out[k] = maximum(d_raw)
        delta_max_out[k] = maximum(d_max)
        iterations_out[k] = maximum(k_it)
        if verbose
            if converged_out[k]
                status = ""
            else
                status = "  — NOT converged (see the warning)"
            end
            println("Smoothed G for spectral bin $k/$K with :$method: $n_pairs ",
                    "reversal pairs, iterations ≤ $(iterations_out[k]), δ_R raw ≤ ",
                    "$(round(delta_raw_out[k], sigdigits = 3)), bound after ≤ ",
                    "$(round(delta_max_out[k], sigdigits = 3))", status)
        end
    end

    if spectral_layout
        rtm.G_smooth = G_all
    else
        rtm.G_smooth = G_all[1]
    end
    # F_smooth = Σₐ G_smooth[a]
    if rtm.F_raw isa Vector
        rtm.F_smooth = F_all
    else
        rtm.F_smooth = F_all[1]
    end
    keep_F_raw || (rtm.F_raw = Matrix{Float64}(undef, 2, 2))
    return (; method = method, converged = converged_out, delta_raw = delta_raw_out,
              delta_smooth = delta_max_out, iterations = iterations_out,
              k_pcg_tot = zeros(Int, K), k_pcg_max = zeros(Int, K))
end
