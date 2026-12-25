"""
    emissive_powers(j, r, h, source_known, n_surfaces)

The emissive powers `e = j - r` of a solved grey system, checked for feasibility.

The emissive power of an element cannot be negative. It becomes negative when a
prescribed source removes more power than the element absorbs, and then no temperature
satisfies the prescribed conditions. The radiosity `j` alone does not reveal this, since
a reflecting or scattering element can have `j > 0` and `e < 0`.

Negative values within `sqrt(eps)` of the largest radiosity are attributed to the
accuracy of the linear solve and set to zero. Larger ones, and values that are not
finite, raise an error.

# Arguments
- `j`: radiosity of every element, walls first, then volumes
- `r`: reflected or scattered power of every element
- `h`: right-hand side of the system, the prescribed source where `source_known`
- `source_known`: `true` where the source is prescribed, `false` where the temperature is
- `n_surfaces`: number of wall elements
"""
function emissive_powers(j::AbstractVector{P}, r::AbstractVector{P}, h::AbstractVector,
                         source_known::AbstractVector{Bool},
                         n_surfaces::Integer) where {P<:Real}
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
    absorbed = round(e[worst] - h[worst]; sigdigits = 4)   # from the balance q = e - absorbed
    error("the prescribed cooling is infeasible: $(length(infeasible)) elements would " *
          "need a negative emissive power. The worst is element $worst (a $kind), where " *
          "the source removes a power of $removed but only $absorbed is absorbed. " *
          "Reduce the cooling, or prescribe the temperature instead.")
end