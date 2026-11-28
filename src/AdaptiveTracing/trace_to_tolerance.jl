# Largest number of elements for which the adaptive tracer runs. The variance of the
# solution is computed with dense N x N matrices, several products and one solve with N
# right-hand sides per evaluation, and about fifty evaluations per round.
const ADAPTIVE_ELEMENT_LIMIT = 2_000

# Symmetric matrix X = W F of the smoothed trace, with the element vectors of the grey
# system: reciprocity weights, reflectivities or albedos, prescribed temperatures
# (negative where unknown) and prescribed net powers. A surfaces-only domain keeps its
# wall elements, which come first in every vector.
function grey_element_data(rtm::RayTracingDomain2D)
    F = Matrix{Float64}(rtm.F_smooth)
    N = size(F, 1)
    w = Vector{Float64}(get_w(rtm; spectral_bin = 1)[1:N])
    b = Vector{Float64}(get_b(rtm)[1:N, 1])
    T = Vector{Float64}(get_T_in(rtm)[1:N])
    q = Vector{Float64}(get_q_in(rtm)[1:N])
    X = w .* F
    X = (X .+ X') ./ 2
    return X, w, b, T, q
end

# Rays of the next round: the rays the prediction asks for, for the worst relative error
# to reach the target with the given margin when the error falls as one over the square
# root of the rays. A round multiplies the `total` rays traced by at most `growth`, adds
# at least a tenth of them, and adds at most the `remaining` rays. Without a finite
# prediction and without a finite `growth`, the round doubles the rays.
function next_round_rays(total::Integer, worst::Float64, target::Float64, margin::Float64,
                         growth::Float64, remaining::Integer)
    fraction = margin * (worst / target)^2 - 1
    limit = growth - 1
    if !(fraction < limit)
        fraction = limit
    end
    if !isfinite(fraction)
        fraction = 1.0
    end
    asked = ceil(Int, min(fraction * total, Float64(remaining)))
    return min(max(asked, div(total, 10)), remaining)
end

# Smallest factor that error_factor returns.
const ERROR_FACTOR_FLOOR = 0.1

# Factor on the predicted standard error of a group of results, estimated from the
# changes of the last three rounds. `changes` holds, per round after the first, the sum
# of the squared changes of the results since the round before, and `predicted_changes`
# the sum of the variances that the model predicts for those changes with independent
# rays, which is the variance before the round minus the variance after it. Independent
# rays give a factor of one. Rays that cover their domain more evenly, as Sobol points
# do, change the results less, and the factor falls below one. The factor is kept between
# ERROR_FACTOR_FLOOR and one, and is one while no change has been recorded.
function error_factor(changes::Vector{Float64}, predicted_changes::Vector{Float64})
    first_round = max(1, length(changes) - 2)
    observed = sum(changes[first_round:end])
    predicted = sum(predicted_changes[first_round:end])
    if !(predicted > 0)
        return 1.0
    end
    return clamp(sqrt(observed / predicted), ERROR_FACTOR_FLOOR, 1.0)
end

"""
    trace_to_tolerance!(rtm::RayTracingDomain2D; target, max_rays, kwargs...)

Trace, smooth and solve a grey domain until the predicted error of the solution meets
`target`, or `max_rays` rays have been cast.

Rays are cast in rounds with the `:exchange` tracer. After every round the exchange
factors are smoothed by maximum likelihood, and the first-order variance of the solution
is computed from the smoothed matrix and the ray counts. It gives two relative standard
errors (root mean square error over root mean square value): that of the blackbody
emissive power `sigma T^4` of the elements whose temperature is unknown, and that of the
net power of the elements whose temperature is prescribed. A relative error of the
emissive power is four times the relative error of the temperature. The rounds stop when
both errors are at or below `target`.

The variance model assumes independent rays, which pseudorandom rays are. Sobol rays are
more accurate, by a factor that depends on the domain and on the number of rays. With
Sobol rays the predicted errors are therefore multiplied by a factor estimated during the
run, from how much the solution changes from round to round compared with what
independent rays would give. The factor is at most one and takes a second round to be
estimated. In the cases tested it was close to or above the true ratio of the errors,
which is the safe side.

By default the second round casts all the rays that the prediction of the first round
asks for, so most runs take two rounds, and a third only when the second falls short of
the target. The second round is sized before the factor of Sobol rays is known. Sobol
rays therefore get as many rays as pseudorandom rays would need, and end below the
target. A finite `growth` limits the factor by which one round multiplies the rays
traced. The run then takes more rounds, each with its own smoothing and solve, and
casts fewer rays with Sobol rays.

With `guided = true` the rays added after the first round go to the emitters that reduce
the predicted variance most, which depends on the boundary conditions of the domain; the
exchange factors remain valid for other boundary conditions, but are most accurate for
these.

Any earlier trace in the domain is replaced. On return the domain holds the raw and
smoothed exchange factors, the ray counts and the solution of `solveEquilibrium!`.

# Keywords
- `target`: relative standard error to reach, for example `0.01`.
- `max_rays`: cap on the total number of rays cast.
- `first_rays_per_emitter = 500`: rays per emitter in the first round, cast equally.
- `guided = true`: place the added rays by predicted gain; `false` adds them equally.
- `sampler = nothing`: `:sobol` or `:random`; `nothing` is the default of the tracer,
  `:sobol`. Sobol rounds continue the sequences of the earlier rounds.
- `seed = 1`: seed of the trace. Pseudorandom rounds use `seed`, `seed + 1`, and so on.
- `margin = 1.1`: factor on the rays that the prediction asks for in the next round.
- `growth = Inf`: largest factor by which one round multiplies the rays traced; `Inf`
  sets no limit.
- `max_rounds = 40`: cap on the number of rounds.
- `verbose = true`: print the rays and the predicted errors of every round.

# Returns
A named tuple with `converged` (both errors at or below `target`), `rounds`, `rays`
(total rays cast), `emissive_power_error` and `net_power_error` (the predicted relative
standard errors at the end), `emissive_power_factor` and `net_power_factor` (the factors
applied to them, one for pseudorandom rays), and `smoothing_converged`.

# Limits
The domain must be grey, without a directional model, with positive reciprocity weights
and at most $(ADAPTIVE_ELEMENT_LIMIT) elements, and at least one element must have a
prescribed temperature.
"""
function trace_to_tolerance!(rtm::RayTracingDomain2D; target::Real, max_rays::Integer,
                             first_rays_per_emitter::Integer = 500, guided::Bool = true,
                             sampler::Union{Symbol,Nothing} = nothing, seed::Integer = 1,
                             margin::Real = 1.1, growth::Real = Inf,
                             max_rounds::Integer = 40, verbose::Bool = true)
    rtm.spectral_mode == :grey ||
        error("trace_to_tolerance! needs a grey domain, got :$(rtm.spectral_mode)")
    rtm.directional_model === nothing ||
        error("trace_to_tolerance! does not support a directional model")
    target > 0 || error("target must be positive, got $target")
    margin >= 1 || error("margin must be at least 1, got $margin")
    growth > 1 || error("growth must be greater than 1, got $growth")
    first_rays_per_emitter >= 1 ||
        error("first_rays_per_emitter must be at least 1, got $first_rays_per_emitter")
    num_surfaces = length(rtm.surface_mapping)
    num_emitters = num_surfaces + length(rtm.volume_mapping)
    if rtm.surfaces_only
        N = num_surfaces
    else
        N = num_emitters
    end
    N <= ADAPTIVE_ELEMENT_LIMIT ||
        error("trace_to_tolerance! is limited to $ADAPTIVE_ELEMENT_LIMIT elements, " *
              "this domain has $N")
    all(>(0), get_w(rtm; spectral_bin = 1)[1:N]) ||
        error("trace_to_tolerance! needs positive reciprocity weights; a gas cell " *
              "without extinction has none")
    any(>=(0), get_T_in(rtm)[1:N]) ||
        error("trace_to_tolerance! needs at least one element of prescribed temperature")
    if sampler === nothing
        sampler = :sobol
    end

    # first round: equal rays
    cast = num_emitters * first_rays_per_emitter
    cast <= max_rays ||
        error("the first round casts $cast rays, more than max_rays = $max_rays")
    rtm(cast; method = :exchange, sampler = sampler, seeds = seed, verbose = false)

    rounds = 1
    smoothing_converged = true
    emissive_power_error = Inf
    net_power_error = Inf
    emissive_power_factor = 1.0
    net_power_factor = 1.0
    # results and rays of the round before, and per group of results the observed and the
    # predicted squared changes of every round after the first
    results_before = zeros(N)
    rays_before = zeros(N)
    changes = (Float64[], Float64[])
    predicted_changes = (Float64[], Float64[])
    while true
        stats = smooth!(rtm; method = :ml, verbose = false)
        smoothing_converged = smoothing_converged && all(stats.converged)
        X, w, b, T, q = grey_element_data(rtm)
        results, beta = grey_results(X, w, b, T, q)
        alpha = grey_response(X, w, b, T)
        rays_traced = rtm.ray_counts
        rays_now = Float64.(rays_traced)
        variances, gains = result_variances_and_gains(alpha, beta, X, w, rays_now,
                                                      zeros(N))
        groups = (T .< 0, T .>= 0)

        # Sobol rays: how much the results changed in this round, against the change
        # that independent rays would give
        if sampler == :sobol
            if rounds > 1
                variances_before, gains = result_variances_and_gains(alpha, beta, X, w,
                                                                     rays_before,
                                                                     zeros(N))
                for (g, group) in enumerate(groups)
                    push!(changes[g], sum(abs2, results[group] .- results_before[group]))
                    push!(predicted_changes[g],
                          sum(variances_before[group] .- variances[group]))
                end
            end
            emissive_power_factor = error_factor(changes[1], predicted_changes[1])
            net_power_factor = error_factor(changes[2], predicted_changes[2])
            results_before = results
            rays_before = rays_now
        end

        emissive_power_error = emissive_power_factor *
                               relative_error(variances, results, groups[1])
        net_power_error = net_power_factor * relative_error(variances, results, groups[2])
        worst = max(emissive_power_error, net_power_error)
        if verbose
            println("  round $rounds: $cast rays, emissive power error ",
                    round(100 * emissive_power_error; sigdigits = 3),
                    " %, net power error ",
                    round(100 * net_power_error; sigdigits = 3), " %, factors ",
                    round(emissive_power_factor; sigdigits = 2), " and ",
                    round(net_power_factor; sigdigits = 2))
        end
        if worst <= target || rounds >= max_rounds
            break
        end

        added = next_round_rays(sum(rays_traced), worst, Float64(target), Float64(margin),
                                Float64(growth), max_rays - cast)
        if added < 1
            break
        end

        # next round: appended to the trace, guided by the gains or equal
        if guided
            allocation = fill(1e-9, num_emitters)
            allocation[1:N] = guided_ray_allocation(alpha, beta, X, w, T, rays_traced,
                                                    added)
        else
            allocation = :uniform
        end
        if sampler == :sobol
            round_seed = seed
        else
            round_seed = seed + rounds
        end
        rtm(added; method = :exchange, sampler = sampler, seeds = round_seed,
            ray_allocation = allocation, append = true, verbose = false)
        cast += added
        rounds += 1
    end

    converged = max(emissive_power_error, net_power_error) <= target
    if !converged
        @warn "trace_to_tolerance! stopped at $cast rays after $rounds rounds without " *
              "reaching the target of $target: emissive power error " *
              "$emissive_power_error, net power error $net_power_error"
    end
    solveEquilibrium!(rtm, rtm.F_smooth; verbose = false)
    return (converged = converged, rounds = rounds, rays = cast,
            emissive_power_error = emissive_power_error,
            net_power_error = net_power_error,
            emissive_power_factor = emissive_power_factor,
            net_power_factor = net_power_factor,
            smoothing_converged = smoothing_converged)
end