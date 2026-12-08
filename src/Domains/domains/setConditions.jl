# Changing the boundary conditions of a domain that is already built. Temperatures
# and heat sources do not enter the exchange factors, so the domain can be solved
# again afterwards on the same trace.

# The value of a temperature for element i, whose midpoint is (x, y): from one
# number for all elements, from a vector, or from a function of position
_condition_value(values::Real, i::Integer, x, y) = values
_condition_value(values::AbstractVector{<:Real}, i::Integer, x, y) = values[i]
_condition_value(values, i::Integer, x, y) = values(x, y)

# The heat source of element i in the same way. A number or a vector gives the
# total of the element [W]. A function gives a density, which is multiplied by
# `measure`, the volume of a cell or the area of a wall element.
_source_value(values::Real, i::Integer, x, y, measure) = values
_source_value(values::AbstractVector{<:Real}, i::Integer, x, y, measure) = values[i]
_source_value(values, i::Integer, x, y, measure) = values(x, y) * measure

# A condition is left out, one number, a vector with one entry per element, or a
# function of position, which is anything else that can be called
_check_condition(values::Nothing, n::Integer, name::String, elements::String) = nothing
_check_condition(values::Real, n::Integer, name::String, elements::String) = nothing
function _check_condition(values::AbstractVector{<:Real}, n::Integer, name::String,
                          elements::String)
    length(values) == n ||
        error("$name has $(length(values)) entries for $n $elements")
    return nothing
end
function _check_condition(values, n::Integer, name::String, elements::String)
    isempty(methods(values)) &&
        error("$name must be a number, a vector of numbers with one entry per " *
              "element, or a function of position")
    return nothing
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

Each is one number for all elements, a vector with one entry per element in
global order, or a function of position. A vector has `domain.n_wall_elements`
entries for the walls and `domain.n_volume_elements` for the cells. A keyword that
is left out is not changed. The meaning is that of the domain constructor: a
temperature prescribes it, and a negative value (`-1`) leaves it unknown, in which
case the heat source of that element applies. Prescribed and unknown temperatures
can be mixed in one vector or one function.

A function is called as `f(x, y)` and is taken at the midpoint of every element.
A heat source given as a function is a density: `q_in_g` in W/m³, multiplied by
the volume of every cell, and `q_in_w` in W/m², multiplied by the area of every
wall element.

`domain.Q`, `domain.T` and `domain.J` keep the solution of the last solve until
the domain is solved again.

# Examples
Coupling to a flow solver that supplies the temperature of every cell and takes
the radiative heat source back:

    setConditions!(domain; T_in_g = T_flow)
    solveEquilibrium!(domain, domain.F_smooth; verbose = false)
    Q_cells = domain.Q[domain.n_wall_elements+1:end]

A hot floor at y = 0 and a heat release of 50 kW/m³ in the lower half of the gas:

    hot_floor(x, y) = y < 1e-9 ? 1000.0 : 500.0
    release(x, y) = y < 1.0 ? 5.0e4 : 0.0
    setConditions!(domain; T_in_w = hot_floor, q_in_g = release)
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
        x, y = element.wallMidPoints[wall]
        if T_in_w !== nothing
            element.T_in_w[wall] = _condition_value(T_in_w, s, x, y)
        end
        if q_in_w !== nothing
            element.q_in_w[wall] = _source_value(q_in_w, s, x, y, element.area[wall])
        end
    end
    for ((region, cell), v) in domain.volume_mapping
        element = domain.fine_mesh[region][cell]
        x, y = element.midPoint
        if T_in_g !== nothing
            element.T_in_g = _condition_value(T_in_g, v, x, y)
        end
        if q_in_g !== nothing
            element.q_in_g = _source_value(q_in_g, v, x, y, element.volume)
        end
    end
    return domain
end