# Variance of the solution of the grey equilibrium solve under the noise of a ray traced
# and smoothed exchange-factor matrix. It drives the adaptive tracer: it predicts the
# error of the solution for the rays traced so far, and tells which emitters gain most
# from more rays.
#
# The grey solver solves (I - diag(coeff) F') j = h for the power j leaving every element.
# Where the temperature is prescribed, coeff_i = b_i and h_i is the emitted power; where
# the net power is prescribed, coeff_i = 1 and h_i is that power. b is the reflectivity of
# a wall or the scattering albedo of a gas cell, and w the reciprocity weight (wall area,
# or 4 beta V of a gas cell).
#
# Every element has one result. Where the temperature is unknown it is the blackbody
# emissive power sigma T^4 [W/m2]; where it is prescribed it is the net power [W]. With
# g = F' j the incident power, the emissive power is g / w + h / ((1 - b) w), and the net
# power is h - (1 - b) g. A gas cell that only scatters (b = 1) emits nothing, and its
# result is the first term alone, the emissive power in equilibrium with the radiation
# passing through it.
#
# The noise model is that of maximum likelihood with ray counts and independent rays: in
# the symmetric form X = W F, a pair of elements (i, j), or an element with itself, has
# the variance X_ij / (nu_i + nu_j), with nu = rays / w the rays per unit weight, and the
# row sums of X are fixed by conservation.

# Coefficients and right-hand side of the grey system, for prescribed temperatures T
# (negative where unknown) and prescribed net powers q (used where T is unknown).
function grey_system(w::Vector{Float64}, b::Vector{Float64}, T::Vector{Float64},
                     q::Vector{Float64})
    N = length(w)
    coeff = zeros(N)
    h = zeros(N)
    for i in 1:N
        if T[i] < 0
            coeff[i] = 1.0
            h[i] = q[i]
        else
            coeff[i] = b[i]
            h[i] = (1 - b[i]) * w[i] * STEFAN_BOLTZMANN * T[i]^4
        end
    end
    return coeff, h
end

# Results of the grey system for the symmetric matrix X = W F, and the leaving power per
# unit weight.
function grey_results(X::Matrix{Float64}, w::Vector{Float64}, b::Vector{Float64},
                      T::Vector{Float64}, q::Vector{Float64})
    N = length(w)
    coeff, h = grey_system(w, b, T, q)
    F = X ./ w
    leaving = (I - Diagonal(coeff) * F') \ h
    incident = F' * leaving
    results = zeros(N)
    for i in 1:N
        if T[i] < 0
            results[i] = incident[i] / w[i]
            if b[i] < 1
                results[i] += h[i] / ((1 - b[i]) * w[i])
            end
        else
            results[i] = h[i] - (1 - b[i]) * incident[i]
        end
    end
    return results, leaving ./ w
end

# Response matrix of the grey system: entry (k, i) is the change of result k per unit of
# power added to the incident power of element i before it propagates. A change of the
# incident power changes the emissive power of an element of unknown temperature by
# 1 / w and the net power of an element of prescribed temperature by -(1 - b), and an
# added incident power propagates through (I - F' diag(coeff))^-1.
function grey_response(X::Matrix{Float64}, w::Vector{Float64}, b::Vector{Float64},
                       T::Vector{Float64})
    N = length(w)
    coeff, h = grey_system(w, b, T, zeros(N))
    F = X ./ w
    scale = zeros(N)
    for i in 1:N
        if T[i] < 0
            scale[i] = 1 / w[i]
        else
            scale[i] = -(1 - b[i])
        end
    end
    propagation = inv(I - F' * Diagonal(coeff))
    return Diagonal(scale) * propagation
end

# First-order variance of every result with the given rays per element, and the gain of
# every element: the decrease, per ray added to that element, of the sum of the variances
# weighted by result_weights. A unit change of X_ij changes result k by
# alpha_ki beta_j + alpha_kj beta_i, with alpha the response matrix and beta the leaving
# power per unit weight. The variance of a result is the sum over the pairs minus the part
# removed by conservation, which takes one solve with the matrix of the row sum
# constraints. The gain follows from the same solve.
function result_variances_and_gains(alpha::Matrix{Float64}, beta::Vector{Float64},
                                    X::Matrix{Float64}, w::Vector{Float64},
                                    rays::Vector{Float64},
                                    result_weights::Vector{Float64})
    N = length(w)
    nu = rays ./ w
    pair_variance = zeros(N, N)
    pair_slope = zeros(N, N)
    for j in 1:N, i in 1:N
        pair_variance[i, j] = X[i, j] / (nu[i] + nu[j])
        pair_slope[i, j] = X[i, j] / (nu[i] + nu[j])^2
    end

    # variance of every result: the pair part minus the conservation part
    coupling = Diagonal(pair_variance * beta) * alpha' +
               Diagonal(beta) * (pair_variance * alpha')
    constraint = pair_variance + Diagonal(vec(sum(pair_variance, dims = 2)))
    multipliers = constraint \ coupling
    scaled = alpha .* beta'
    pair_part = (alpha .^ 2) * (pair_variance * beta .^ 2) +
                vec(sum((scaled * pair_variance) .* scaled, dims = 2))
    variances = pair_part .- vec(sum(coupling .* multipliers, dims = 1))

    # gain of every element, from the sums over the results weighted by result_weights
    weighting = Diagonal(result_weights)
    alpha_sum = alpha' * weighting * alpha
    multiplier_sum = multipliers * weighting * multipliers'
    mixed_sum = alpha' * weighting * multipliers'
    gains = zeros(N)
    for i in 1:N
        for j in 1:N
            from_alpha = beta[j]^2 * alpha_sum[i, i] + beta[i]^2 * alpha_sum[j, j] +
                         2 * beta[i] * beta[j] * alpha_sum[i, j]
            from_multipliers = multiplier_sum[i, i] + multiplier_sum[j, j] +
                               2 * multiplier_sum[i, j]
            from_both = beta[j] * (mixed_sum[i, i] + mixed_sum[i, j]) +
                        beta[i] * (mixed_sum[j, i] + mixed_sum[j, j])
            square = from_alpha + from_multipliers - 2 * from_both
            gains[i] += pair_slope[i, j] * max(square, 0.0)
        end
        gains[i] /= w[i]
    end
    return variances, gains
end

# Relative standard error of a group of results: the root mean square of their standard
# errors over the root mean square of their values. An empty group has no error. A group
# whose values are all zero has no scale, and its error is infinite unless it is zero.
function relative_error(variances::Vector{Float64}, results::Vector{Float64},
                        group::AbstractVector{Bool})
    if !any(group)
        return 0.0
    end
    mean_variance = max(sum(variances[group]), 0.0) / count(group)
    mean_square = sum(abs2, results[group]) / count(group)
    if mean_square == 0
        if mean_variance == 0
            return 0.0
        end
        return Inf
    end
    return sqrt(mean_variance / mean_square)
end