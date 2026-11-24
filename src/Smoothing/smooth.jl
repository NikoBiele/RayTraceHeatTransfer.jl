"""
    smooth!(rtm; method=:ml, exponent=-1, max_iter=nothing, verbose=true, renorm=true,
            keep_F_raw=true)

Smooth the raw exchange factors in `rtm.F_raw` onto the set of physically
admissible exchange factors, storing the result in `rtm.F_smooth`.

Ray tracing produces exchange factors that violate reciprocity to within Monte
Carlo error. `smooth!` removes the defect with the method asked for; there is no
automatic choice between methods. Every method returns a non-negative matrix
with unit row sums that satisfies reciprocity to rounding.

Only `F_smooth` is written, so `F_raw` survives and the same domain may be
smoothed repeatedly under different settings. To chain two methods, copy
`F_raw`, set `rtm.F_raw = rtm.F_smooth` and call `smooth!` again.

# Keyword arguments
- `method`: the smoother.
  - `:ml` (default): the maximum-likelihood estimate for the ray counts recorded
    by the tracer. It is matched to the trace under any ray allocation, keeps
    the traced zero pattern and works on sparse input.
  - `:sk`: symmetric Sinkhorn-Knopp scaling. The fastest method; it equals the
    maximum-likelihood estimate when the rays were cast in proportion to the
    reciprocity weights, and keeps the traced zero pattern.
  - `:ap`: alternating projections. Equal to `:sk` to second order in the raw
    defect, and slower; kept for completeness.
  - `:dykstra`: Dykstra's algorithm, the Frobenius-nearest admissible matrix.
    It works on dense arrays and can fill traced zeros.
- `exponent`: exponent of the mean scaling computed by `:ml`; the other methods
  ignore it. The default `-1` is the maximum-likelihood estimate. Another value
  gives the member of that exponent of the family of mean scalings (`0` is the
  geometric mean, `1` the arithmetic mean), fitted to the same ray counts.
  Exponents other than `-1` are experimental and have not been validated.
- `max_iter`: cap on the iterations of the method (rounds for `:dykstra`). With
  the default `nothing` the method runs until it converges or stops making
  progress, up to a last-resort ceiling. Stopping at a cap or a stall warns and
  leaves `converged` false.
- `renorm`: scale the weight vector by its smallest entry before smoothing.
- `verbose`: print per-bin progress and distance bounds.
- `keep_F_raw`: keep `rtm.F_raw` after smoothing.

With `method = :ap`, the a priori alternating-projection rate is printed, and
`smooth!` warns before it starts when that rate predicts more than 10 000
iterations.

With a `directional_model` set, the angular exchange factors `G_raw` are smoothed
instead (per-bin emission shares, reversed-bin reciprocity, zero pattern kept),
independently for every pair of opposite direction bins; `G_smooth` is written and
`F_smooth` is their sum over direction bins. The methods `:ml`, `:sk` and `:ap`
apply there; `:dykstra` would fill the zero pattern and is refused. The a priori
rate of `:ap` is not predicted for directional domains.

# Returns
A named tuple of diagnostics. `method` is the smoother that ran; every other
field is a vector with one entry per spectral bin (length 1 for grey or
spectrally uniform domains):

- `converged`: whether the method reached its target
- `delta_raw`: reciprocity defect of the raw matrix, a lower bound on its
  distance to the admissible set
- `delta_smooth`: distance from `F_smooth` to the admissible set: a certified
  upper bound for `:ml`, `:sk` and `:ap`, the exact distance for `:dykstra`
- `iterations`: iterations performed (rounds for `:dykstra`)
- `k_pcg_tot`, `k_pcg_max`: total and per-round maximum preconditioned conjugate
  gradient iterations in the dual solves of `:dykstra`; `0` for other methods

For `:spectral_variable` domains, bins with identical extinction are smoothed
once and the result shared, so their entries are identical by construction.

# Example
```julia
stats = smooth!(domain)
all(stats.converged) || @warn "smoothing did not converge"
maximum(stats.delta_smooth) # worst-case distance to the admissible set across bins
```

"""
function smooth!(rtm::Union{RayTracingDomain2D,SurfaceDomain3D};
                 method::Symbol=:ml,
                 exponent::Real=-1,
                 max_iter::Union{Nothing,Int}=nothing,
                 verbose::Bool=true,
                 renorm::Bool=true,
                 keep_F_raw::Bool=true)

    method in (:ml, :sk, :ap, :dykstra) ||
        error("Unknown smoothing method: $method, must be :ml, :sk, :ap or :dykstra.")

    # directional domain: smooth the angular exchange factors with the same
    # method, F_smooth = Σₐ G_smooth[a]
    if rtm isa RayTracingDomain2D && rtm.directional_model !== nothing
        return smooth_angular!(rtm; method = method, exponent = exponent,
                               max_iter = max_iter, verbose = verbose,
                               keep_F_raw = keep_F_raw)
    end

    if method == :ap
        warn_slow_alternating_projections(rtm, verbose)
    end

    # Smooth exchange factors based on spectral mode
    if rtm.spectral_mode == :spectral_variable && rtm isa RayTracingDomain2D
        # Variable spectral - smooth each F matrix separately
        groups, reps, nonuniform = group_uniform_bins(rtm.uniform_across_bin)

        n_bins = rtm.n_spectral_bins
        F_smooth = Vector{AbstractMatrix}(undef, n_bins)
        converged_out = Vector{Bool}(undef, n_bins)
        delta_raw_out = Vector{Float64}(undef, n_bins)
        delta_smooth_out = Vector{Float64}(undef, n_bins)
        iterations_out = Vector{Int}(undef, n_bins)
        k_pcg_tot_out = Vector{Int}(undef, n_bins)
        k_pcg_max_out = Vector{Int}(undef, n_bins)

        # bins with their own extinction field, then one representative per group
        # of bins with identical uniform extinction
        bin_sets = Vector{Vector{Int}}()
        for bin in nonuniform
            push!(bin_sets, [bin])
        end
        for idx_group in groups
            push!(bin_sets, collect(idx_group))
        end
        for bins in bin_sets
            bin = first(bins)
            verbose && println("Smoothing F matrix for spectral bin $bin/$n_bins")
            F_bin, converged_i, delta_raw_i, delta_smooth_i, iterations_i, k_pcg_tot_i,
                k_pcg_max_i = smooth_matrix(rtm, rtm.F_raw[bin];
                                            method=method,
                                            exponent=exponent,
                                            max_iter=max_iter,
                                            verbose=verbose,
                                            smooth_surfaces_only=rtm.surfaces_only,
                                            renorm=renorm,
                                            spectral_bin=bin)
            for j in bins
                F_smooth[j] = F_bin
                converged_out[j] = converged_i
                delta_raw_out[j] = delta_raw_i
                delta_smooth_out[j] = delta_smooth_i
                iterations_out[j] = iterations_i
                k_pcg_tot_out[j] = k_pcg_tot_i
                k_pcg_max_out[j] = k_pcg_max_i
            end
        end

    else
        # Grey or uniform spectral - single F matrix
        if rtm.spectral_mode != :grey
            verbose && println("Smoothing single F matrix for uniform spectral extinction")
        else
            verbose && println("Smoothing single F matrix for grey extinction")
        end

        F_smooth, converged_i, delta_raw_i, delta_smooth_i, iterations_i, k_pcg_tot_i,
            k_pcg_max_i = smooth_matrix(rtm, rtm.F_raw;
                                        method=method,
                                        exponent=exponent,
                                        max_iter=max_iter,
                                        verbose=verbose,
                                        smooth_surfaces_only=rtm.surfaces_only,
                                        renorm=renorm)
        converged_out = [converged_i]
        delta_raw_out = [delta_raw_i]
        delta_smooth_out = [delta_smooth_i]
        iterations_out = [iterations_i]
        k_pcg_tot_out = [k_pcg_tot_i]
        k_pcg_max_out = [k_pcg_max_i]
    end

    keep_F_raw || (rtm.F_raw = Matrix{Float64}(undef, 2, 2))
    rtm.F_smooth = F_smooth
    return (; method=method, converged=converged_out, delta_raw=delta_raw_out,
            delta_smooth=delta_smooth_out, iterations=iterations_out,
            k_pcg_tot=k_pcg_tot_out, k_pcg_max=k_pcg_max_out)
end

# A priori alternating-projection rate from the blind macro-surfaces (straight
# walls in 2D, planar faces in 3D), printed when verbose, with a warning when it
# predicts many iterations: from the raw defect to the floor at the predicted
# rate. A first-order estimate, exact near the parallel-plate limit, that fine
# meshes away from it can exceed several-fold.
function warn_slow_alternating_projections(rtm::Union{RayTracingDomain2D,SurfaceDomain3D},
                                           verbose::Bool)
    pred = predict_ap_rate(rtm)
    if verbose
        rho_text = round(pred.rho_est; sigdigits=6)
        if pred.exact
            println("A priori alternating-projection rate ρ_AP ≈ $rho_text (worst bin)")
        else
            println("A priori alternating-projection rate ρ_AP ≥ $rho_text " *
                    "(worst bin, blind-set search truncated)")
        end
    end

    if rtm.F_raw isa Vector
        N_el = size(rtm.F_raw[1], 1)
    else
        N_el = size(rtm.F_raw, 1)
    end
    guard = sqrt(N_el) * 8 * eps(Float64)
    k_slow = Int[]
    n_unbounded = 0
    for rho in pred.rho_bins
        if rho >= 1
            n_unbounded += 1
        else
            k_est = ceil(Int, log(guard / max(pred.delta_init, guard)) / log(rho))
            if k_est > 10_000
                push!(k_slow, k_est)
            end
        end
    end
    if !isempty(k_slow) || n_unbounded > 0
        msg = "Alternating projections are predicted to converge slowly " *
              "(ρ_AP up to $(round(pred.rho_est; sigdigits=6))):"
        if !isempty(k_slow)
            msg *= "\n  about $(maximum(k_slow)) iterations in the slowest of " *
                   "$(length(k_slow)) bin(s) above 10 000; an estimate that fine " *
                   "meshes can exceed several-fold."
        end
        if n_unbounded > 0
            msg *= "\n  $(n_unbounded) bin(s) without a finite estimate " *
                   "(exactly bipartite blind set)."
        end
        msg *= "\n  With max_iter = nothing (the default) smoothing runs until it " *
               "converges or stalls; an explicit max_iter caps it. method = :sk " *
               "reaches the same result to second order, faster."
        @warn msg
    end
    return nothing
end
