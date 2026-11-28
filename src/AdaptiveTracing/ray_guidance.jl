# Ray guidance for the adaptive tracer: where to cast the rays of the next round so that
# the predicted variance of the solution falls most. It builds on the variances and gains
# of result_variance.jl.

# Weights of the results in the objective of the guidance. The results of the elements of
# unknown temperature (emissive powers) and those of prescribed temperature (net powers)
# have different units, so each group counts with one over the sum of its variances: both
# groups then enter the objective with the value one. An empty group, or one without
# variance, gets no weight.
function balanced_result_weights(variances::Vector{Float64}, T::Vector{Float64})
    result_weights = zeros(length(T))
    for group in (T .< 0, T .>= 0)
        total = sum(variances[group])
        if total > 0
            result_weights[group] .= 1 / total
        end
    end
    return result_weights
end

# Ray allocation of the next round: positive weights, one per element, in proportion to
# the rays that minimise the balanced sum of the result variances when rays_added rays
# are added to the rays_traced already cast. alpha, beta and X are the response matrix,
# the leaving power per unit weight and the symmetric matrix of the smoothed trace.
#
# The balance is fixed at the variances that equal added rays would give. Every iteration
# then multiplies the rays of an element by the square root of its gain and rescales to
# the total; the objective is convex and falls at every step. The weights are returned
# with a small floor, since the tracer needs every weight positive.
function guided_ray_allocation(alpha::Matrix{Float64}, beta::Vector{Float64},
                               X::Matrix{Float64}, w::Vector{Float64},
                               T::Vector{Float64}, rays_traced::Vector{Int},
                               rays_added::Integer; iterations::Int = 50)
    N = length(w)
    equal = fill(rays_added / N, N)
    variances, gains = result_variances_and_gains(alpha, beta, X, w, rays_traced .+ equal,
                                                  zeros(N))
    result_weights = balanced_result_weights(variances, T)
    rays = copy(equal)
    for _ in 1:iterations
        variances, gains = result_variances_and_gains(alpha, beta, X, w,
                                                      rays_traced .+ rays, result_weights)
        rays .*= sqrt.(gains)
        total = sum(rays)
        if !(total > 0) || !isfinite(total)
            rays = copy(equal)                     # nothing to gain: equal rays
            break
        end
        rays .*= rays_added / total
    end
    return rays ./ sum(rays) .+ 1e-9
end