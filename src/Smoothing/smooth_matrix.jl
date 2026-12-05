# Ray counts for the maximum-likelihood smoother: the counts recorded by the
# tracer when they match the matrix, otherwise equal counts (a domain without a
# ray trace, such as deterministic view factors).
function ray_counts_for(rtm, N::Int, verbose::Bool)
    if hasproperty(rtm, :ray_counts) && length(rtm.ray_counts) == N
        return rtm.ray_counts
    end
    verbose && println("    No ray counts recorded for this matrix: equal counts assumed")
    return ones(Int, N)
end

# One smoother on one matrix. Returns the smoothed matrix, whether the target
# was reached, the raw reciprocity defect, the distance of the smoothed matrix
# to the feasible set, the iterations (rounds for Dykstra) and the total and
# per-round maximum PCG iterations (zero unless Dykstra ran). exponent is the
# exponent of the mean scaling computed by :ml; the other methods ignore it.
function apply_smoother(F_raw::AbstractMatrix, w::AbstractVector,
                      n::AbstractVector{<:Integer}, num_surfaces::Int, method::Symbol;
                      exponent::Real, max_iter::Union{Nothing,Int}, verbose::Bool)
    delta_raw = delta_R_raw(F_raw, w)
    k_pcg_tot = 0
    k_pcg_max = 0
    if method == :ml
        F, k, converged, delta = maximum_likelihood(F_raw, w, n; exponent, max_iter,
                                                    verbose)
    elseif method == :sk
        F, k, converged, delta = sinkhorn_knopp(F_raw, w; max_iter, verbose)
    elseif method == :ap
        nz_over_N = count(!iszero, F_raw) / length(w)
        F, k, converged, delta = alternating_projections(F_raw, w, num_surfaces;
                                                         max_iter, verbose, nz_over_N)
    elseif method == :dykstra
        F, k, converged, delta, k_pcg_tot, k_pcg_max = dykstra(F_raw, w; max_iter, verbose)
    else
        error("Unknown smoothing method: $method, must be :ml, :sk, :ap or :dykstra.")
    end
    return F, converged, delta_raw, delta, k, k_pcg_tot, k_pcg_max
end

# apply_smoother restricted to the elements with positive weight. Elements with
# w == 0 (volumes in a transparent bin, 4κV = 0) neither emit nor absorb in that
# bin: their columns are exactly zero and reciprocity with a zero weight is
# 0 = 0, so they are left out of the smoothing rather than regularised with a
# floor. Their rows, which the solver only ever multiplies by zero emission, are
# kept as traced and row-normalised over the active elements. Surfaces always
# have positive weight and come first, so num_surfaces is unchanged. Returns a
# matrix of the same size as F_raw.
function smooth_positive_weights(F_raw::AbstractMatrix, w::AbstractVector,
                       n::AbstractVector{<:Integer}, num_surfaces::Int, method::Symbol;
                       exponent::Real, max_iter::Union{Nothing,Int}, verbose::Bool)
    active = findall(>(0), w)
    if length(active) == length(w)
        return apply_smoother(F_raw, w, n, num_surfaces, method; exponent, max_iter,
                              verbose)
    end
    inactive = findall(<=(0), w)
    verbose && println("    $(length(inactive)) zero-weight elements excluded ",
                       "from the smoothing")

    F_act = F_raw[active, active]
    rs = sum(F_act, dims=2)
    rs[rs .== 0] .= 1
    F_act = F_act ./ rs
    out = apply_smoother(F_act, w[active], n[active], num_surfaces, method;
                         exponent, max_iter, verbose)

    F_sub = out[1]
    if F_sub isa SparseMatrixCSC
        F_smooth = spzeros(eltype(F_sub), size(F_raw)...)
    else
        F_smooth = zeros(eltype(F_sub), size(F_raw))
    end
    F_smooth[active, active] = F_sub
    F_rows = F_raw[inactive, active]
    rs = sum(F_rows, dims=2)
    rs[rs .== 0] .= 1
    F_smooth[inactive, active] = F_rows ./ rs
    return (F_smooth, out[2:end]...)
end

# Smooth one exchange-factor matrix of a domain with the chosen method:
# :ml (maximum likelihood for the recorded ray counts), :sk (symmetric
# Sinkhorn-Knopp), :ap (alternating projections) or :dykstra. There is no
# routing: the method asked for is the method run. max_iter caps its
# iterations (rounds for Dykstra); nothing lets it run until it converges or
# stops making progress. exponent is the exponent of the mean scaling computed
# by :ml, with -1 the maximum-likelihood estimate; the other methods ignore it.
#
# Sparse input stays sparse for :ml, :sk and :ap unless more than a quarter of
# its entries are nonzero; Dykstra works on dense arrays and refuses input whose
# working set does not fit in memory.
function smooth_matrix(rtm::Union{RayTracingDomain2D,SurfaceDomain3D},
                       F_raw::AbstractMatrix;
                       method::Symbol=:ml,
                       exponent::Real=-1,
                       max_iter::Union{Nothing,Int}=nothing,
                       smooth_surfaces_only::Bool=false,
                       verbose::Bool=true,
                       renorm::Bool=true,
                       spectral_bin::Int=1)

    method in (:ml, :sk, :ap, :dykstra) ||
        error("Unknown smoothing method: $method, must be :ml, :sk, :ap or :dykstra.")

    w = get_w(rtm; spectral_bin)
    if rtm isa RayTracingDomain2D
        num_surfaces = length(rtm.surface_mapping)
    else
        num_surfaces = size(F_raw, 1)
    end

    # a surfaces-only smoothing keeps the wall block of the weights and the matrix
    if smooth_surfaces_only
        w = w[1:num_surfaces]
        if size(F_raw, 1) > num_surfaces
            F_raw = F_raw[1:num_surfaces, 1:num_surfaces]
        end
    end
    N = length(w)
    size(F_raw, 1) == N ||
        error("the exchange-factor matrix has $(size(F_raw, 1)) rows for $N weights")
    verbose && println("Matrix size: $(N)×$(N)")
    n = ray_counts_for(rtm, N, verbose)

    if method == :dykstra && 64 * N^2 > 0.5 * Sys.free_memory()
        error("method = :dykstra needs about $(round(64 * N^2 / 2^30; sigdigits=3)) GB " *
              "of dense working arrays for N = $N, more than half the free memory; " *
              "use method = :ml, which works on the sparse matrix.")
    end
    if F_raw isa SparseMatrixCSC
        nz = nnz(F_raw)
        verbose && println("    nonzeros: ", nz, ", per row: ", round(nz / N; sigdigits=6),
                           ", density: ", round(nz / N^2; sigdigits=6))
        if method == :dykstra || nz / N^2 > DENSE_FILL_LIMIT
            F_raw = Matrix(F_raw)
        end
    end

    if renorm
        w = w ./ minimum(w[w .> 0])
    end
    return smooth_positive_weights(F_raw, w, n, num_surfaces, method; exponent, max_iter,
                                   verbose)
end
