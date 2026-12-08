# The cells of a mesh divided into smaller cells, returned as tables again.

# The number of the point p among the refined points, which is added if no point is
# there yet. Points are found through a grid of size tol, counted from `origin`.
# The neighbouring grid cells are checked too, so two copies of one point that
# differ by rounding get the same number.
function _refined_point!(numbers::Dict{Tuple{Int, Int}, Int}, listed, p, origin, tol)
    ix = round(Int, (p[1] - origin[1]) / tol)
    iy = round(Int, (p[2] - origin[2]) / tol)
    for dx in -1:1, dy in -1:1
        known = get(numbers, (ix + dx, iy + dy), 0)
        if known > 0
            return known
        end
    end
    push!(listed, p)
    numbers[(ix, iy)] = length(listed)
    return length(listed)
end

"""
    refine_mesh(points, cells, divisions)

Divide every cell of a mesh into smaller cells and return the result as tables, with
one row per small cell. `points` and `cells` are the tables of
[`RayTracingDomain2D`](@ref), from [`block_mesh`](@ref) or from any other mesher,
and the same checks apply to them.

The cells are divided exactly as `RayTracingDomain2D(points, cells; Ndiv = divisions)`
divides them, so both give the same small cells in the same order. The tables are
for a solver that needs the small cells themselves, with their points and their
neighbours, such as a flow solver coupled to the radiation. They are not needed to
vary a property over the domain: for that, give the property to
`RayTracingDomain2D` as a function of position and divide with `Ndiv`.

# Arguments
- `points`: one row of two coordinates per point.
- `cells`: one row of point numbers per cell, in three or four columns.
- `divisions`: the divisions of every cell: one integer, or one tuple of two per
  cell (two equal numbers for a triangle). The cells at a shared edge must divide
  it into the same number of parts, as the divisions from `block_mesh` do.

# Result
A named tuple with
- `points`: one row of two coordinates per point. Its first rows are the points
  given, with their numbers unchanged.
- `cells`: one row of four point numbers per small cell, counter-clockwise; a
  triangle repeats its last point.
- `parents`: for every small cell, the row of the cell it came from.

# Example
The radiation on the blocks and another solver on the refined cells. Cell `i` of
the medium in `domain` is row `i` of `fine.cells`, so the two exchange vectors
without a mapping:

    outline = [0.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 2.0; 0.0 2.0]
    blocks = block_mesh(outline; cell_size = 0.1)
    fine = refine_mesh(blocks.points, blocks.cells, blocks.divisions)
    domain = RayTracingDomain2D(blocks.points, blocks.cells; Ndiv = blocks.divisions)
"""
function refine_mesh(points, cells, divisions)
    xy, cell_numbers, users, boundary = _table_topology(points, cells)
    G = eltype(xy)
    n_cells = length(cell_numbers)
    counts = _divisions(divisions, n_cells)

    # Points closer than tol are one point. It is far below the size of a cell and
    # coarse enough for the grid numbers of _refined_point! to stay whole numbers.
    x_low, x_high = extrema(view(xy, :, 1))
    y_low, y_high = extrema(view(xy, :, 2))
    tol = max(sqrt(eps(G)), G(1e-12)) * max(x_high - x_low, y_high - y_low)
    origin = (x_low, y_low)

    # the points given come first and keep their numbers
    listed = NTuple{2, G}[(xy[k, 1], xy[k, 2]) for k in axes(xy, 1)]
    numbers = Dict{Tuple{Int, Int}, Int}()
    for (k, p) in enumerate(listed)
        ix = round(Int, (p[1] - origin[1]) / tol)
        iy = round(Int, (p[2] - origin[2]) / tol)
        numbers[(ix, iy)] = k
    end

    rows = Vector{Int}[]
    parents = Int[]
    for c in 1:n_cells
        corners = cell_numbers[c]
        n = length(corners)
        # an edge of one cell only is a wall, which the triangle mesher looks at
        solid = BitVector([length(users[_edge_key(corners[k], corners[mod1(k + 1, n)])]) == 1
                           for k in 1:n])
        region = _table_region(xy, corners, solid, 1)
        n1, n2 = counts[c]
        if n == 3
            n1 == n2 ||
                error("cell $c is a triangle, so its two divisions must be equal; " *
                      "they are $n1 and $n2")
            region = meshTriangle(region, n1)
        else
            region = meshQuad(region, n1, n2)
        end
        for element in region.subVolumes
            row = [_refined_point!(numbers, listed, (v[1], v[2]), origin, tol)
                   for v in element.vertices]
            if _twice_area(listed[row]) < 0
                reverse!(row)
            end
            push!(rows, row)
            push!(parents, c)
        end
    end

    refined_points = Matrix{G}(undef, length(listed), 2)
    for (k, p) in enumerate(listed)
        refined_points[k, 1] = p[1]
        refined_points[k, 2] = p[2]
    end
    refined_cells = Matrix{Int}(undef, length(rows), 4)
    for (r, row) in enumerate(rows)
        for j in 1:4
            refined_cells[r, j] = row[min(j, length(row))]
        end
    end
    return (; points = refined_points, cells = refined_cells, parents)
end