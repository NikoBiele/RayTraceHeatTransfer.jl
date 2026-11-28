# Exchange factors of two traces of the same domain taken together: every row is the
# average of the two rows, weighted by the rays its emitter cast in each trace.
function merge_exchange_factors(F_first::AbstractMatrix, rays_first::Vector{Int},
                                F_second::AbstractMatrix, rays_second::Vector{Int})
    total = rays_first .+ rays_second
    return Diagonal(rays_first ./ total) * F_first +
           Diagonal(rays_second ./ total) * F_second
end

# The same for one matrix per spectral bin. Bins of equal extinction share one matrix in
# each trace, and share the merged matrix as well.
function merge_exchange_factors(F_first::Vector, rays_first::Vector{Int},
                                F_second::Vector, rays_second::Vector{Int})
    merged = Vector{AbstractMatrix}(undef, length(F_first))
    for k in eachindex(F_first)
        shared = 0
        for j in 1:(k - 1)
            if F_first[j] === F_first[k] && F_second[j] === F_second[k]
                shared = j
                break
            end
        end
        if shared == 0
            merged[k] = merge_exchange_factors(F_first[k], rays_first,
                                               F_second[k], rays_second)
        else
            merged[k] = merged[shared]
        end
    end
    return merged
end

# Trace the exchange factors of a domain. With append = true the rays are added to the
# :exchange trace already in the domain: the exchange factors become the average of the
# old and the new ones weighted by the rays of every emitter, the ray counts add, and the
# Sobol sequences continue where the earlier trace stopped.
function exchangeRayTracing!(rtm::RayTracingDomain2D, rays_tot::S, 
                              nudge::G, verbose::Bool,
                              rec::Union{Nothing,RayRecorder},
                              seeds::Union{UnitRange{P},Vector{P}}, rngs::Vector{<:AbstractRNG},
                              nthreads::K;
                              sampler::Symbol = :random, sobol_seed::Integer = 1,
                              ray_allocation::Union{Symbol,AbstractVector{<:Real}} = :uniform,
                              append::Bool = false
                              ) where {G, S<:Integer, P<:Integer, K<:Integer}

    # The earlier trace, kept while the new rays are traced
    ray_starts = nothing
    if append
        rtm.trace_method == :exchange ||
            error("append = true adds rays to an existing :exchange trace, but the last " *
                  "trace of this domain was :$(rtm.trace_method). Trace it first " *
                  "without append.")
        previous_F = rtm.F_raw
        previous_rays = copy(rtm.ray_counts)
        if previous_F isa Vector
            rows = size(previous_F[1], 1)
        else
            rows = size(previous_F, 1)
        end
        rows == length(previous_rays) ||
            error("append = true needs the raw exchange factors of the earlier trace, " *
                  "but F_raw is no longer in the domain (smooth! with " *
                  "keep_F_raw = false discards it).")
        # a surfaces-only domain records the counts of its walls only; its gas cells
        # start at zero, and their rays are not kept
        ray_starts = zeros(Int, length(rtm.surface_mapping) + length(rtm.volume_mapping))
        ray_starts[1:length(previous_rays)] .= previous_rays
    end

    # Ray trace domain - returns different types based on spectral mode
    F_raw = parallelRayTracing(rtm, rays_tot, nudge, verbose, seeds, rngs, nthreads;
                               rec, sampler, sobol_seed, ray_allocation, ray_starts)

    # parallelRayTracing has recorded the counts of the new rays in rtm.ray_counts
    if append
        F_raw = merge_exchange_factors(previous_F, previous_rays, F_raw, rtm.ray_counts)
        rtm.ray_counts = previous_rays .+ rtm.ray_counts
    end
                               
    # Update mesh with results
    rtm.F_raw = F_raw
    rtm.F_smooth = F_raw isa Vector ?
                [Matrix{G}(undef, 2, 2) for _ in 1:length(F_raw)] : Matrix{G}(undef, 2, 2) # initialize empty
    nothing
end
