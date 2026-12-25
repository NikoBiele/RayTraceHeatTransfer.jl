"""
    emissive_powers(j, r, h, source_known, n_surfaces; absorbed = j .- r .- h)

The emissive powers `e = j - r` of a solved system, checked for feasibility.

The emissive power of an element cannot be negative. It becomes negative when a
prescribed source removes more power than the element absorbs, and then no temperature
satisfies the prescribed conditions. The radiosity `j` alone does not reveal this, since
a reflecting or scattering element can have `j > 0` and `e < 0`.

Negative values within `sqrt(eps)` of the largest radiosity are attributed to the
accuracy of the solve and set to zero. Larger ones, and values that are not finite,
raise an error.

# Arguments
- `j`: radiosity of every element, walls first, then volumes
- `r`: reflected or scattered power of every element
- `h`: right-hand side of the system, the prescribed source where `source_known`
- `source_known`: `true` where the source is prescribed, `false` where the temperature is
- `n_surfaces`: number of wall elements

# Keyword arguments
- `absorbed`: absorbed power of every element, for the error message. The default follows
  from the energy balance, which holds when the system is solved exactly. A least-squares
  solution of an infeasible problem does not satisfy it, so there it must be given.
"""
function emissive_powers(j::AbstractVector{P}, r::AbstractVector{P}, h::AbstractVector,
                         source_known::AbstractVector{Bool}, n_surfaces::Integer;
                         absorbed::AbstractVector = j .- r .- h) where {P<:Real}
    e = j .- r
    if !all(isfinite, e)
        error("the solved radiosities are not finite. Check the exchange factors and the " *
              "prescribed conditions; at least one element with a prescribed " *
              "temperature must absorb radiation.")
    end

    # the accuracy that can be expected of the solve, relative to the largest radiosity
    tolerance = sqrt(eps(P)) * maximum(abs, j)
    infeasible = findall(e .< -tolerance)
    if isempty(infeasible)
        return max.(e, zero(P))
    end

    # with an accurate solve, at least one of these elements has a negative source
    cooled = filter(k -> source_known[k] && h[k] < 0, infeasible)
    if isempty(cooled)
        error("$(length(infeasible)) elements have a negative emissive power, but none " *
              "of them has a negative source. The linear solve is not accurate, or the " *
              "exchange factors are not non-negative with rows that sum to 1.")
    end

    # report the cooled element with the most negative emissive power
    worst = cooled[argmin(e[cooled])]
    if worst <= n_surfaces
        kind = "wall"
    else
        kind = "volume"
    end
    removed = round(-h[worst]; sigdigits = 4)
    if absorbed[worst] > 0
        available = "only about $(round(absorbed[worst]; sigdigits = 4)) is absorbed"
    else
        # far beyond the limit the other elements turn negative too, and with them the
        # computed absorbed power, which then says nothing
        available = "far less is absorbed"
    end
    error("the prescribed cooling is infeasible: $(length(infeasible)) elements would " *
          "need a negative emissive power. The worst is element $worst (a $kind), where " *
          "the source removes a power of $removed but $available. " *
          "Reduce the cooling, or prescribe the temperature instead.")
end

# `true` for every element with a prescribed source, in global order
prescribed_sources(domain::RayTracingDomain2D) = get_T_in(domain) .< -0.1
prescribed_sources(domain::SurfaceDomain3D) =
    [element.T_in_w < -0.1 for element in elementFaces(domain)]

"""
    check_spectral_emission(sol_j, F_matrices, b, h, source_known, n_surfaces)

Check the converged solution of an iterative spectral solver for feasibility, with
[`emissive_powers`](@ref) on the powers summed over the bins.

The sweeps cannot be checked themselves, since the emissive powers can be negative on the
way to a feasible solution. They are kept positive there, so an infeasible problem
converges too, to a least-squares compromise. Computed from the converged radiosities,
the emissive powers show it.

# Arguments
- `sol_j`: radiosities of every element, one bin after the other
- `F_matrices`: exchange factors of every bin
- `b`: reflectivity or scattering albedo, one row per element and one column per bin
- `h`, `source_known`, `n_surfaces`: as for `emissive_powers`
"""
function check_spectral_emission(sol_j::AbstractVector{P}, F_matrices::AbstractVector,
                                 b::AbstractMatrix, h::AbstractVector,
                                 source_known::AbstractVector{Bool},
                                 n_surfaces::Integer) where {P<:Real}
    n = size(b, 1)
    j = zeros(P, n)                     # radiosity, summed over the bins
    r = zeros(P, n)                     # reflected or scattered power
    absorbed = zeros(P, n)              # absorbed power
    for k in eachindex(F_matrices)
        j_bin = sol_j[(k-1)*n+1 : k*n]
        incident = F_matrices[k]' * j_bin
        j .+= j_bin
        r .+= b[:, k] .* incident
        absorbed .+= (1 .- b[:, k]) .* incident
    end
    emissive_powers(j, r, h, source_known, n_surfaces; absorbed = absorbed)
    return nothing
end