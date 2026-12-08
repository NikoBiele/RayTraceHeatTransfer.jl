# A 2D domain built from tables of points, cells and walls. The tables are turned
# into one PolyVolume2D region per cell, which the region constructor then meshes.

# The points of cell `c`, each once and in the order given. A triangle in a table
# of four columns repeats one of its points.
function _cell_point_numbers(cells::AbstractMatrix{<:Integer}, c::Integer,
                             n_points::Integer)
    numbers = Int[]
    for p in view(cells, c, :)
        1 <= p <= n_points ||
            error("cell $c refers to point $p, but there are $n_points points")
        if !(p in numbers)
            push!(numbers, Int(p))
        end
    end
    length(numbers) == 3 || length(numbers) == 4 ||
        error("cell $c must have 3 or 4 different points, it has $(length(numbers))")
    return numbers
end

# The points of a cell in counter-clockwise order
function _counter_clockwise(points::AbstractMatrix, numbers::Vector{Int}, c::Integer)
    twice_area = zero(eltype(points))
    n = length(numbers)
    for k in 1:n
        a = numbers[k]
        b = numbers[mod1(k + 1, n)]
        twice_area += points[a, 1] * points[b, 2] - points[b, 1] * points[a, 2]
    end
    twice_area == 0 && error("cell $c has zero area")
    if twice_area < 0
        return reverse(numbers)
    end
    return numbers
end

# The key of the edge between two points, the same in both directions
function _edge_key(a::Int, b::Int)
    if a < b
        return (a, b)
    end
    return (b, a)
end

# For every edge, the cells that use it, each as (cell, local edge). Local edge k
# of a cell runs from its point k to its point k + 1.
function _edge_users(cell_numbers::Vector{Vector{Int}})
    users = Dict{Tuple{Int,Int}, Vector{Tuple{Int,Int}}}()
    for (c, numbers) in enumerate(cell_numbers)
        n = length(numbers)
        for k in 1:n
            key = _edge_key(numbers[k], numbers[mod1(k + 1, n)])
            push!(get!(() -> Tuple{Int,Int}[], users, key), (c, k))
        end
    end
    for (key, list) in users
        length(list) <= 2 ||
            error("the edge between points $(key[1]) and $(key[2]) is used by " *
                  "$(length(list)) cells; an edge can separate at most two")
    end
    return users
end

# The boundary edges, in the order of the cells and of their local edges, each as
# its two points in the direction of its cell
function _boundary_edges(cell_numbers::Vector{Vector{Int}}, users)
    boundary = Tuple{Int,Int}[]
    for numbers in cell_numbers
        n = length(numbers)
        for k in 1:n
            a = numbers[k]
            b = numbers[mod1(k + 1, n)]
            if length(users[_edge_key(a, b)]) == 1
                push!(boundary, (a, b))
            end
        end
    end
    return boundary
end

# Two checks the edge table cannot make, since it only compares point numbers:
# two boundary points at one position (cells that meet but refer to different
# points), and a boundary point inside another boundary edge (cells that meet
# along part of an edge). Either would leave a false wall inside the domain.
function _check_boundary_points(points::Matrix{G}, boundary) where {G}
    on_boundary = sort!(unique!([p for edge in boundary for p in edge]))
    seen = Dict{Tuple{G,G}, Int}()
    for p in on_boundary
        position = (points[p, 1] + zero(G), points[p, 2] + zero(G))   # -0.0 to 0.0
        if haskey(seen, position)
            error("points $(seen[position]) and $p are at the same position; cells " *
                  "that meet must refer to the same point")
        end
        seen[position] = p
    end
    tol = G(1e-9)
    for (a, b) in boundary
        ax = points[a, 1]
        ay = points[a, 2]
        dx = points[b, 1] - ax
        dy = points[b, 2] - ay
        len2 = dx * dx + dy * dy
        for p in on_boundary
            if p == a || p == b
                continue
            end
            px = points[p, 1] - ax
            py = points[p, 2] - ay
            across = dx * py - dy * px
            along = dx * px + dy * py
            if abs(across) <= tol * len2 && tol * len2 < along < (1 - tol) * len2
                error("point $p lies inside the edge between points $a and $b; " *
                      "cells must share whole edges")
            end
        end
    end
    return nothing
end

# The wall row of every boundary edge. Every row of `walls` must be a boundary
# edge, and every boundary edge must have exactly one row.
function _wall_rows(walls::AbstractMatrix{<:Integer}, users, boundary)
    size(walls, 2) == 2 ||
        error("walls must have two columns, the two points of each wall")
    rows = Dict{Tuple{Int,Int}, Int}()
    for w in axes(walls, 1)
        key = _edge_key(Int(walls[w, 1]), Int(walls[w, 2]))
        haskey(users, key) ||
            error("wall $w, between points $(key[1]) and $(key[2]), is not an edge " *
                  "of any cell")
        if length(users[key]) == 2
            c1 = users[key][1][1]
            c2 = users[key][2][1]
            error("wall $w, between points $(key[1]) and $(key[2]), is not on the " *
                  "boundary: cells $c1 and $c2 share that edge")
        end
        haskey(rows, key) &&
            error("walls $(rows[key]) and $w are the same edge, between points " *
                  "$(key[1]) and $(key[2])")
        rows[key] = w
    end
    for (a, b) in boundary
        key = _edge_key(a, b)
        if !haskey(rows, key)
            c = users[key][1][1]
            error("the boundary is open: the edge between points $a and $b of " *
                  "cell $c has no wall")
        end
    end
    return rows
end

# One value per row of a table: a single value is repeated, a vector must have
# one entry per row
function _per_row(value, n::Integer, name::String, rows::String)
    if value isa AbstractVector
        length(value) == n ||
            error("$name has $(length(value)) entries for $n $rows")
        return collect(value)
    end
    return fill(value, n)
end

# Whether a property is given as a function of position: anything that is neither a
# number nor a vector, so that an interpolant or another callable object counts too
_is_position_function(value) = !(value isa Number) && !(value isa AbstractVector)

# A property given as a function of position, as one entry per row: its value at
# the midpoint of every row. A heat source is given as a density, so `measures`
# holds what it is multiplied by, the volume of every cell or the length of every
# wall; for the other properties `measures` is `nothing`. A property that is not a
# function is returned as it is.
function _row_values(value, midpoints, measures)
    if !_is_position_function(value)
        return value
    end
    if measures === nothing
        return [value(p[1], p[2]) for p in midpoints]
    end
    return [value(p[1], p[2]) * m for (p, m) in zip(midpoints, measures)]
end

# Set every property that was given as a function of position on the small cells
# and the wall elements of a domain that has been meshed: each takes the value at
# its own midpoint, not that of the row it came from. A heat source is a density,
# in W/m³ for a cell and in W/m² for a wall, and is multiplied by the volume of the
# cell or the area of the wall element. Properties that are not functions are left
# as the rows gave them.
function _apply_position_functions!(domain, n_bins::Int, ::Type{G}; kappa, sigma_s,
                                    T_in_g, q_in_g, epsilon, T_in_w, q_in_w) where {G}
    for ((region, cell), v) in domain.volume_mapping
        element = domain.fine_mesh[region][cell]
        x, y = element.midPoint
        if _is_position_function(kappa)
            element.kappa_g = _bin_values(kappa(x, y), n_bins, G, "kappa")
        end
        if _is_position_function(sigma_s)
            element.sigma_s_g = _bin_values(sigma_s(x, y), n_bins, G, "sigma_s")
        end
        if _is_position_function(T_in_g)
            element.T_in_g = G(T_in_g(x, y))
        end
        if _is_position_function(q_in_g)
            element.q_in_g = G(q_in_g(x, y)) * element.volume
        end
    end
    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        x, y = element.wallMidPoints[wall]
        if _is_position_function(epsilon)
            element.epsilon[wall] = _bin_values(epsilon(x, y), n_bins, G, "epsilon")
        end
        if _is_position_function(T_in_w)
            element.T_in_w[wall] = G(T_in_w(x, y))
        end
        if _is_position_function(q_in_w)
            element.q_in_w[wall] = G(q_in_w(x, y)) * element.area[wall]
        end
    end
    return domain
end

# The number of spectral bins: the length of the per-bin vectors among the
# spectral properties, 1 when every entry is a number
function _bin_count(properties...)
    n_bins = 1
    for values in properties
        for v in values
            if v isa AbstractVector
                n = length(v)
                n_bins == 1 || n == n_bins ||
                    error("spectral properties disagree on the number of bins: " *
                          "$n_bins and $n")
                n_bins = n
            end
        end
    end
    return n_bins
end

# A spectral property in the layout a PolyVolume2D holds: a number for a grey
# domain, a vector with one entry per bin otherwise
function _bin_values(v, n_bins::Int, ::Type{G}, name::String) where {G}
    if v isa AbstractVector
        length(v) == n_bins ||
            error("$name has an entry with $(length(v)) values for $n_bins " *
                  "spectral bins")
        if n_bins == 1
            return G(v[1])
        end
        return Vector{G}(v)
    end
    if n_bins == 1
        return G(v)
    end
    return fill(G(v), n_bins)
end

# The divisions of every cell, from one integer or one tuple per cell
function _divisions(Ndiv, n_cells::Integer)
    if Ndiv isa Integer
        Ndiv >= 1 || error("Ndiv must be at least 1")
        return fill((Int(Ndiv), Int(Ndiv)), n_cells)
    end
    length(Ndiv) == n_cells ||
        error("Ndiv has $(length(Ndiv)) entries for $n_cells cells")
    return [(Int(d[1]), Int(d[2])) for d in Ndiv]
end

# The region of one cell, with its geometry and solid walls
function _table_region(points::Matrix{G}, numbers::Vector{Int}, solid::BitVector,
                       n_bins::Int) where {G}
    p = [Point2{G}(points[k, 1], points[k, 2]) for k in numbers]
    if length(numbers) == 3
        return PolyVolume2D{G}(SVector(p[1], p[2], p[3]),
                               SVector(solid[1], solid[2], solid[3]),
                               n_bins, zero(G), zero(G))
    end
    return PolyVolume2D{G}(SVector(p[1], p[2], p[3], p[4]),
                           SVector(solid[1], solid[2], solid[3], solid[4]),
                           n_bins, zero(G), zero(G))
end

# A quadrilateral must be convex, since the division of a cell and its inward
# normals both rely on it. Going counter-clockwise, every corner must turn left or
# go straight on. A corner that turns right is an inward corner, or the sign of a
# cell whose points are listed in an order that crosses itself.
function _check_convex(points::Matrix{G}, numbers::Vector{Int}, c::Integer) where {G}
    n = length(numbers)
    if n != 4
        return nothing
    end
    for k in 1:n
        a = numbers[mod1(k - 1, n)]
        b = numbers[k]
        d = numbers[mod1(k + 1, n)]
        ux = points[b, 1] - points[a, 1]
        uy = points[b, 2] - points[a, 2]
        vx = points[d, 1] - points[b, 1]
        vy = points[d, 2] - points[b, 2]
        turn = ux * vy - uy * vx
        turn >= -sqrt(eps(G)) * hypot(ux, uy) * hypot(vx, vy) ||
            error("cell $c is not convex: it turns inward at point $b. Split it " *
                  "into two triangles, or check the order of its points")
    end
    return nothing
end

# The topology of a mesh from its tables: the coordinates, the points of every cell
# in counter-clockwise order, the cells at every edge, and the boundary edges
function _table_topology(points::AbstractMatrix{<:Real},
                         cells::AbstractMatrix{<:Integer})
    size(points, 2) == 2 ||
        error("points must have two columns, the coordinates of each point")
    size(cells, 2) == 3 || size(cells, 2) == 4 ||
        error("cells must have three or four columns, the points of each cell")
    xy = Matrix{float(eltype(points))}(points)
    n_points = size(xy, 1)
    n_cells = size(cells, 1)
    n_cells >= 1 || error("cells is empty")

    cell_numbers = [_counter_clockwise(xy, _cell_point_numbers(cells, c, n_points), c)
                    for c in 1:n_cells]
    for c in 1:n_cells
        _check_convex(xy, cell_numbers[c], c)
    end
    users = _edge_users(cell_numbers)
    boundary = _boundary_edges(cell_numbers, users)
    _check_boundary_points(xy, boundary)
    return xy, cell_numbers, users, boundary
end

# The boundary edges as a table with one row of two point numbers per edge
function _boundary_table(boundary)
    table = Matrix{Int}(undef, length(boundary), 2)
    for (w, (a, b)) in enumerate(boundary)
        table[w, 1] = a
        table[w, 2] = b
    end
    return table
end

"""
    boundaryEdges(points, cells)

Return the boundary of a mesh as a table of walls: one row of two point numbers
for every edge that belongs to one cell only. `points` and `cells` are the tables
of [`RayTracingDomain2D`](@ref), and the same checks apply to them.

This is the table the domain constructor builds its walls from when it is given
no `walls`, in the same order. Use it when the walls need different properties
and the mesher delivers no list of boundary edges: compute the table, set a
property per row, and pass both to the constructor.

The rows follow the cells, and within a cell its edges, each edge in the
counter-clockwise direction of its cell.

# Example
    walls = boundaryEdges(points, cells)
    x = (points[walls[:, 1], 1] .+ points[walls[:, 2], 1]) ./ 2   # edge midpoints
    T_in_w = ifelse.(x .< 0.5, 1000.0, 300.0)                     # hot on the left
    domain = RayTracingDomain2D(points, cells; walls = walls, T_in_w = T_in_w)
"""
function boundaryEdges(points::AbstractMatrix{<:Real},
                       cells::AbstractMatrix{<:Integer})
    xy, cell_numbers, users, boundary = _table_topology(points, cells)
    return _boundary_table(boundary)
end

"""
    RayTracingDomain2D(points, cells; walls=nothing, Ndiv=1,
                       kappa=0.0, sigma_s=0.0, T_in_g=-1.0, q_in_g=0.0,
                       epsilon=1.0, T_in_w=-1.0, q_in_w=0.0,
                       phase=IsotropicScattering(), reflection=DiffuseReflection(),
                       verbose=true, surfaces_only=false, acceleration=true)

Build a 2D domain from tables, the form in which a mesher delivers a mesh. The
constructor orients the cells, finds which edges are shared and which are on the
boundary, and checks that the boundary is closed, so that no ray can leave the
domain. The domain may have holes: the edges around a hole belong to one cell
only, so they become walls like the outer ones.

# Arguments
- `points`: one row of two coordinates per point.
- `cells`: one row of point numbers per cell, in three or four columns. In a table
  of four columns a triangle repeats one of its points. Cells that meet must share
  a whole edge and refer to the same two points. A quadrilateral must be convex.

# Keyword arguments
- `walls`: one row of two point numbers per boundary segment, which fixes the
  order of the walls for properties that differ from wall to wall. Every wall
  must be on the boundary and every boundary edge must have a wall. Without the
  table, every boundary edge becomes a wall and the wall properties must be
  single values or functions of position. Either way the boundary is closed.
  [`boundaryEdges`](@ref) returns the table for a mesh that comes without one.
- `Ndiv`: the divisions of every cell: one integer, or one tuple of two per cell
  (two equal numbers for a triangle). With `1` every cell is one element.
- `kappa`, `sigma_s`: absorption and scattering coefficients [m⁻¹] of the cells.
- `T_in_g`, `q_in_g`: the condition of the medium in every cell. A temperature [K]
  prescribes it; a negative value (`-1`) leaves it unknown, and `q_in_g` then
  prescribes the heat source [W]. The defaults are radiative equilibrium.
- `epsilon`: the emissivity of the walls.
- `T_in_w`, `q_in_w`: the condition of every wall, in the same way. The defaults
  are an adiabatic wall.
- `phase`, `reflection`: how the cells scatter and the walls reflect over
  direction, for a domain with a `directional_model`.
- `verbose`, `surfaces_only`, `acceleration`: as for the constructor from regions.

Every property except `phase` and `reflection` is one value for all cells (or
walls), a vector with one entry per cell (or wall), or a function of position.
For a spectral domain an entry of `kappa`, `sigma_s` or `epsilon` is itself a
vector with one value per bin. A vector is always read as one entry per cell or
wall, so one spectrum for all cells is `fill(spectrum, n_cells)`. `phase` and
`reflection` are one value or a vector.

A function is called as `f(x, y)` and returns the property at that point. It is
taken at the midpoint of every element, after the cells have been divided with
`Ndiv`, so the elements of one cell can differ and the property does not depend on
how the domain was cut into cells. Anything that is neither a number nor a vector
is taken as a function, so an interpolant or another callable object works, and
the function may jump. For a spectral domain it returns a vector with one value
per bin.

A heat source given as a function is a density: `q_in_g` in W/m³, multiplied by
the volume of every element, and `q_in_w` in W/m², multiplied by the area of every
wall element. Given as a number or a vector it is the total of the cell or the
wall [W], which the elements share by volume or area.

# Result
A domain like one built from regions, which also stores `points`, `cells` (as
oriented) and `walls`. [`elementParents`](@ref) gives, for every element in
global order, the row it came from: the wall for a wall element, the cell for an
element of the medium.

# Example
    points = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0]
    cells  = [1 2 3 4]
    walls  = [1 2; 2 3; 3 4; 4 1]
    domain = RayTracingDomain2D(points, cells; walls = walls, Ndiv = 11,
                                kappa = 1.0, T_in_w = [1000.0, 0.0, 0.0, 0.0])
"""
function RayTracingDomain2D(points::AbstractMatrix{<:Real},
                            cells::AbstractMatrix{<:Integer};
                            walls::Union{Nothing, AbstractMatrix{<:Integer}} = nothing,
                            Ndiv = 1,
                            kappa = 0.0, sigma_s = 0.0, T_in_g = -1.0, q_in_g = 0.0,
                            epsilon = 1.0, T_in_w = -1.0, q_in_w = 0.0,
                            phase = IsotropicScattering(),
                            reflection = DiffuseReflection(),
                            verbose::Bool = true, surfaces_only::Bool = false,
                            acceleration::Bool = true)

    # ---- topology ------------------------------------------------------------
    xy, cell_numbers, users, boundary = _table_topology(points, cells)
    G = eltype(xy)
    n_cells = size(cells, 1)

    if walls === nothing
        # the walls are derived, so a property cannot be given wall by wall
        for (name, value) in (("epsilon", epsilon), ("T_in_w", T_in_w),
                              ("q_in_w", q_in_w), ("reflection", reflection))
            value isa AbstractVector &&
                error("$name is given per wall, which needs the `walls` table")
        end
        wall_table = _boundary_table(boundary)
    else
        wall_table = Matrix{Int}(walls)
    end
    wall_row = _wall_rows(wall_table, users, boundary)
    n_walls = size(wall_table, 1)
    verbose && println("Building a domain from $n_cells cells and $n_walls walls...")

    # ---- properties, one entry per cell or wall --------------------------------
    # A property given as a function of position is taken at the midpoint of every
    # cell or wall here, and again on the small cells once the mesh is made. A heat
    # source given as a function is a density, so here it is multiplied by the
    # volume of the cell or the length of the wall.
    cell_midpoints = Vector{NTuple{2, G}}(undef, n_cells)
    cell_volumes = Vector{G}(undef, n_cells)
    for c in 1:n_cells
        numbers = cell_numbers[c]
        n = length(numbers)
        cell_midpoints[c] = (sum(xy[p, 1] for p in numbers) / n,
                             sum(xy[p, 2] for p in numbers) / n)
        twice_area = zero(G)
        for k in 1:n
            a = numbers[k]
            b = numbers[mod1(k + 1, n)]
            twice_area += xy[a, 1] * xy[b, 2] - xy[b, 1] * xy[a, 2]
        end
        cell_volumes[c] = twice_area / 2
    end
    wall_midpoints = Vector{NTuple{2, G}}(undef, n_walls)
    wall_lengths = Vector{G}(undef, n_walls)
    for w in 1:n_walls
        a = wall_table[w, 1]
        b = wall_table[w, 2]
        wall_midpoints[w] = ((xy[a, 1] + xy[b, 1]) / 2, (xy[a, 2] + xy[b, 2]) / 2)
        wall_lengths[w] = hypot(xy[b, 1] - xy[a, 1], xy[b, 2] - xy[a, 2])
    end

    kappa_cells = _per_row(_row_values(kappa, cell_midpoints, nothing), n_cells,
                           "kappa", "cells")
    sigma_cells = _per_row(_row_values(sigma_s, cell_midpoints, nothing), n_cells,
                           "sigma_s", "cells")
    T_cells = _per_row(_row_values(T_in_g, cell_midpoints, nothing), n_cells,
                       "T_in_g", "cells")
    q_cells = _per_row(_row_values(q_in_g, cell_midpoints, cell_volumes), n_cells,
                       "q_in_g", "cells")
    phase_cells = _per_row(phase, n_cells, "phase", "cells")
    epsilon_walls = _per_row(_row_values(epsilon, wall_midpoints, nothing), n_walls,
                             "epsilon", "walls")
    T_walls = _per_row(_row_values(T_in_w, wall_midpoints, nothing), n_walls,
                       "T_in_w", "walls")
    q_walls = _per_row(_row_values(q_in_w, wall_midpoints, wall_lengths), n_walls,
                       "q_in_w", "walls")
    reflection_walls = _per_row(reflection, n_walls, "reflection", "walls")
    n_bins = _bin_count(kappa_cells, sigma_cells, epsilon_walls)

    # ---- one region per cell ---------------------------------------------------
    regions = Vector{PolyVolume2D{G}}(undef, n_cells)
    edge_wall = Vector{Vector{Int}}(undef, n_cells)   # wall of each local edge, or 0
    for c in 1:n_cells
        numbers = cell_numbers[c]
        n = length(numbers)
        rows = zeros(Int, n)
        for k in 1:n
            key = _edge_key(numbers[k], numbers[mod1(k + 1, n)])
            if length(users[key]) == 1
                rows[k] = wall_row[key]
            end
        end
        edge_wall[c] = rows

        region = _table_region(xy, numbers, rows .> 0, n_bins)
        region.kappa_g = _bin_values(kappa_cells[c], n_bins, G, "kappa")
        region.sigma_s_g = _bin_values(sigma_cells[c], n_bins, G, "sigma_s")
        region.T_in_g = G(T_cells[c])
        region.q_in_g = G(q_cells[c])
        region.phase = phase_cells[c]
        for k in 1:n
            w = rows[k]
            if w > 0
                region.epsilon[k] = _bin_values(epsilon_walls[w], n_bins, G, "epsilon")
                region.T_in_w[k] = G(T_walls[w])
                region.q_in_w[k] = G(q_walls[w])
                region.reflection[k] = reflection_walls[w]
            else
                # a shared edge is no wall; these values are never used
                region.epsilon[k] = _bin_values(1, n_bins, G, "epsilon")
            end
        end
        regions[c] = region
    end

    # ---- mesh, through the constructor from regions ------------------------------
    domain = RayTracingDomain2D(regions, _divisions(Ndiv, n_cells); verbose = verbose,
                                surfaces_only = surfaces_only,
                                acceleration = acceleration)

    # ---- properties given as functions, on every small cell and wall element -----
    _apply_position_functions!(domain, n_bins, G; kappa = kappa, sigma_s = sigma_s,
                               T_in_g = T_in_g, q_in_g = q_in_g, epsilon = epsilon,
                               T_in_w = T_in_w, q_in_w = q_in_w)

    # ---- the row every element came from ----------------------------------------
    n_surfaces = length(domain.surface_mapping)
    parents = zeros(Int, n_surfaces + length(domain.volume_mapping))
    for ((c, fine, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[c][fine]
        k, _ = containing_edge(domain.coarse_mesh[c], element.wallMidPoints[wall])
        parents[s] = edge_wall[c][k]
        parents[s] > 0 ||
            error("a wall element of cell $c lies on an edge that is not a wall")
    end
    for ((c, fine), v) in domain.volume_mapping
        parents[n_surfaces + v] = c
    end

    oriented = Matrix{Int}(undef, n_cells, size(cells, 2))
    for c in 1:n_cells
        numbers = cell_numbers[c]
        for j in axes(oriented, 2)
            oriented[c, j] = numbers[min(j, length(numbers))]
        end
    end

    domain.points = xy
    domain.cells = oriented
    domain.walls = wall_table
    domain.parents = parents
    return domain
end