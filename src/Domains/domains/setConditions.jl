# Changing the boundary conditions of a domain that is already built. Temperatures
# and heat sources do not enter the exchange factors, so the domain can be solved
# again afterwards on the same trace.

# Entry i of a condition given as one number for all elements, or as a vector
_condition_value(values::Real, i::Integer) = values
_condition_value(values::AbstractVector{<:Real}, i::Integer) = values[i]

# A condition is left out, one number, or a vector with one entry per element
_check_condition(values::Nothing, n::Integer, name::String, elements::String) = nothing
_check_condition(values::Real, n::Integer, name::String, elements::String) = nothing
function _check_condition(values::AbstractVector{<:Real}, n::Integer, name::String,
                          elements::String)
    length(values) == n ||
        error("$name has $(length(values)) entries for $n $elements")
    return nothing
end
function _check_condition(values, n::Integer, name::String, elements::String)
    error("$name must be a number or a vector of numbers, with one entry per " *
          "element for a vector")
end

"""
    setConditions!(domain::RayTracingDomain2D; T_in_w = nothing, q_in_w = nothing,
                   T_in_g = nothing, q_in_g = nothing)

Change the boundary conditions of a domain that is already built, and return the
domain. The exchange factors do not depend on these conditions, so the domain is
solved again with [`solveEquilibrium!`](@ref) on the same `F_smooth`, without a
new trace.

# Keyword arguments
- `T_in_w`, `q_in_w`: the temperature [K] and the heat source [W] of the wall
  elements.
- `T_in_g`, `q_in_g`: the temperature [K] and the heat source [W] of the cells.

Each is one number for all elements, or a vector with one entry per element in
global order: `domain.n_wall_elements` entries for the walls,
`domain.n_volume_elements` for the cells. A keyword that is left out is not
changed. The meaning is that of the domain constructor: a temperature prescribes
it, and a negative value (`-1`) leaves it unknown, in which case the heat source
of that element applies. Prescribed and unknown temperatures can be mixed in one
vector.

`domain.Q`, `domain.T` and `domain.J` keep the solution of the last solve until
the domain is solved again.

# Example
Coupling to a flow solver that supplies the temperature of every cell and takes
the radiative heat source back:

    setConditions!(domain; T_in_g = T_flow)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    Q_cells = domain.Q[domain.n_wall_elements+1:end]
"""
function setConditions!(domain::RayTracingDomain2D; T_in_w = nothing,
                        q_in_w = nothing, T_in_g = nothing, q_in_g = nothing)
    n_walls = domain.n_wall_elements
    n_cells = domain.n_volume_elements
    _check_condition(T_in_w, n_walls, "T_in_w", "wall elements")
    _check_condition(q_in_w, n_walls, "q_in_w", "wall elements")
    _check_condition(T_in_g, n_cells, "T_in_g", "cells")
    _check_condition(q_in_g, n_cells, "q_in_g", "cells")

    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        if T_in_w !== nothing
            element.T_in_w[wall] = _condition_value(T_in_w, s)
        end
        if q_in_w !== nothing
            element.q_in_w[wall] = _condition_value(q_in_w, s)
        end
    end
    for ((region, cell), v) in domain.volume_mapping
        element = domain.fine_mesh[region][cell]
        if T_in_g !== nothing
            element.T_in_g = _condition_value(T_in_g, v)
        end
        if q_in_g !== nothing
            element.q_in_g = _condition_value(q_in_g, v)
        end
    end
    return domain
end