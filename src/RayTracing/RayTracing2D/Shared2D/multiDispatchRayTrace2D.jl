"""
    (domain::RayTracingDomain2D)(N_rays; method=:exchange, sampler=nothing,
                                 seeds=nothing, rngs=nothing,
                                 nthreads=Threads.nthreads(), ray_allocation=:uniform,
                                 append=false, chunk_rays=10_000_000, rec=nothing,
                                 nudge=nothing, verbose=true)

Trace `N_rays` rays through the domain, divided over its elements (walls and cells).

# Methods
- `:exchange` (default): trace the exchange factors for the extinction of the
  domain and store them in `domain.F_raw`, one matrix per spectral bin; bins of
  equal extinction share a matrix.
- `:pathlength`: record the geometric path of every ray once, and compute the
  exchange factors of every spectral bin from the recorded paths. After a change
  of the absorption or scattering coefficients, [`exchangeFactors!`](@ref)
  recomputes them without a new trace. Needs a participating medium, and is the
  tracer for a domain with a `directional_model`, where it also fills
  `domain.G_raw`.
- `:direct`: the direct Monte Carlo method. Rays carry the power emitted at the
  prescribed temperatures, and the temperatures and heat sources are written to
  the cells from where they are absorbed. No exchange factors are produced, so
  there is nothing to smooth or solve.

# Keyword arguments
- `sampler`: `:sobol` or `:random`. The default `nothing` uses Sobol points for
  `:exchange` and `:pathlength`, and pseudorandom numbers for `:direct`, which
  cannot use Sobol points.
- `seeds`: with Sobol points, one integer that selects the realisation; the result
  does not depend on the number of threads. With `:random`, one seed per thread, a
  single starting seed, or `nothing` for the defaults.
- `rngs`: with `:random`, your own generators: one per thread, or a single one
  that is copied to every thread.
- `nthreads`: the number of threads to trace with.
- `ray_allocation`: for `:exchange`. `:uniform` gives every element the same
  number of rays; a vector of positive weights, one per element in global order,
  gives rays in proportion to the weights.
- `append`: for `:exchange`. Add the rays to the trace already in the domain: the
  exchange factors become the average of the old and the new ones, weighted by
  the rays of every element, and the ray counts add. With `:random`, pass `seeds`
  or `rngs` that differ from those of the earlier trace.
- `chunk_rays`: for `:pathlength`, the number of rays recorded at a time, which
  bounds the memory of the recording. With `N_rays <= chunk_rays` the trace is one
  chunk and its paths are kept in `domain.path_store`. A larger trace is computed
  chunk by chunk and does not keep the paths, so [`exchangeFactors!`](@ref) is
  not available afterwards; raise `chunk_rays` to `N_rays` to keep them.
- `rec`: for `:exchange`, a [`RayRecorder`](@ref) that collects the rays of chosen
  elements, for plotting.
- `nudge`: the relative distance an emission point is moved into its cell, away
  from the wall; `nothing` uses `10_000 * eps` of the floating-point type.
- `verbose`: print progress.

The domain also records the tracer in `domain.trace_method` and the rays cast from
every element in `domain.ray_counts`, which the default smoother uses.

# Example
```julia
domain(10^7)                          # exchange factors, Sobol points
domain(10^7; seeds = 2)               # another realisation
domain(10^7; method = :pathlength)    # recorded paths, for many spectral bins
```
"""
function (rtm::RayTracingDomain2D{VPF,VVPF,MT,VT,DIII,DII,GRID})(rays_tot::P; method::Symbol=:exchange,
                                nthreads::S=Threads.nthreads(),
                                seeds::Union{Vector{K},K,UnitRange{K},Nothing}=nothing,
                                rngs::Union{Vector{<:Random.AbstractRNG},<:Random.AbstractRNG,Nothing}=nothing,
                                nudge=nothing, verbose=true, rec=nothing, chunk_rays::Integer=10_000_000,
                                sampler::Union{Symbol,Nothing}=nothing,
                                ray_allocation::Union{Symbol,AbstractVector{<:Real}}=:uniform,
                                append::Bool=false) where
                                {VPF,VVPF,MT,VT,DIII,DII,P<:Integer,GRID,S<:Integer,K<:Integer}
    
    # A domain built with acceleration = false is geometry-only and has no spatial
    # acceleration structures, which every 2D tracer needs
    rtm.coarse_grid_opt === nothing &&
        error("this domain was built with acceleration = false and cannot be ray traced; " *
              "build it with acceleration = true (the default) to trace it")

    if nthreads > Threads.nthreads()
        @warn "The number of input threads is higher than the available number of the session."
    end

    # Ray allocation over the emitters: :uniform (the default) gives every emitter the
    # same number of rays; a vector of positive weights, one per emitter in global
    # index order, gives rays in proportion to the weights. Only the exchange tracer
    # takes an allocation; the other tracers allocate rays their own way.
    if method != :exchange
        if !(ray_allocation isa Symbol && ray_allocation == :uniform)
            error("ray_allocation is only available for method = :exchange. " *
                  "Omit `ray_allocation` for method = :$method.")
        end
    end

    # append = true adds the rays to the :exchange trace already in the domain instead of
    # replacing it: the exchange factors become the average of the old and the new ones
    # weighted by the rays of every emitter, and the ray counts add.
    if append && method != :exchange
        error("append = true is only available for method = :exchange. " *
              "Omit `append` for method = :$method.")
    end

    # Sampler: Sobol points wherever a ray consumes a fixed number of random numbers,
    # pseudorandom numbers otherwise. `sampler = nothing` picks this automatically.
    sobol_methods = (:exchange, :pathlength,)
    if sampler === nothing
        sampler = method in sobol_methods ? :sobol : :random
    end
    sampler in (:sobol, :random) ||
        error("Unknown sampler: $sampler, must be :sobol or :random.")
    sobol_seed = 1
    if sampler == :sobol
        method in sobol_methods ||
            error("sampler = :sobol is not available for method = :$method; it requires a tracer in which " *
                  "every ray consumes a fixed number of random numbers ($(join(sobol_methods, ", "))). " *
                  "Omit `sampler` or pass sampler = :random.")
        rngs === nothing ||
            error("`rngs` has no meaning with Sobol sampling (the default for method = :$method): the points " *
                  "come from one Sobol sequence per emitter. Pass sampler = :random to use your own generators.")
        seeds === nothing || seeds isa Integer ||
            error("Sobol sampling (the default for method = :$method) takes a single integer seed, which selects " *
                  "the realisation; the result does not depend on the number of threads. " *
                  "Pass sampler = :random to use one seed per thread.")
        if seeds !== nothing
            seeds >= 1 || error("an integer seed must be ≥ 1, got $seeds")
            sobol_seed = Int(seeds)
        end
        seeds = nothing      # the per-thread seeds below are unused by the Sobol sampler
    end

    # Appended Sobol rays continue the sequences of the earlier trace. Appended
    # pseudorandom rays must come from other streams than the earlier ones, or the same
    # rays are traced again, so the default seeds are not accepted.
    if append && sampler == :random && seeds === nothing && rngs === nothing
        error("append = true with sampler = :random needs `seeds` or `rngs` that differ " *
              "from those of the earlier trace; with the defaults the same rays would " *
              "be traced again.")
    end

    if seeds === nothing
        seeds = 1:nthreads
    elseif seeds isa Integer
        # the seeds-th block of nthreads seeds, so different integers never share a thread stream
        seeds >= 1 || error("an integer seed must be ≥ 1, got $seeds")
        seeds = ((seeds - 1) * nthreads + 1):(seeds * nthreads)
    end
    length(seeds) == nthreads ||
        error("got $(length(seeds)) seeds for $nthreads threads; supply one per thread, a single starting seed, or none")
    length(unique(seeds)) == nthreads ||
        error("seeds must be distinct; threads sharing a seed trace identical rays")

    if rngs === nothing
        rngs = [Random.Xoshiro(s) for s in seeds]
    elseif rngs isa Random.AbstractRNG
        rngs = [deepcopy(rngs) for _ in 1:nthreads]
    end
    length(rngs) == nthreads ||
        error("got $(length(rngs)) rngs for $nthreads threads")
    length(unique(objectid.(rngs))) == nthreads ||
        error("rngs must be distinct objects; `fill(Xoshiro(1), n)` aliases one RNG across all threads")
        
    # Extract floating point type from the mesh vertices (Point2{G} where G is the float type)
    FloatType = eltype(rtm.fine_mesh[1][1].T_in_g) # Gets G from PolyVolume2D{G}
    
    # Set defaults based on the mesh's floating point precision
    trace_nudge = nudge === nothing ? 10_000 * eps(FloatType) : nudge

    if method == :exchange
        exchangeRayTracing!(rtm, rays_tot, trace_nudge, verbose, rec, seeds, rngs, nthreads;
                            sampler=sampler, sobol_seed=sobol_seed,
                            ray_allocation=ray_allocation, append=append)
    elseif method == :direct
        directRayTracing!(rtm, rays_tot, trace_nudge, verbose, seeds, rngs, nthreads)
    elseif method == :pathlength
        pathRayTracing!(rtm, rays_tot, trace_nudge, verbose, seeds, rngs, nthreads;
                        chunk_rays=chunk_rays, sampler=sampler, sobol_seed=sobol_seed)
    else
        error("Unknown ray tracing method: $method, must be :exchange, :direct or :pathlength.")
    end
    rtm.trace_method = method
    return nothing
end