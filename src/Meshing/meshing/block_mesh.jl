# Blocks from an outline, part 3: the cuts that are dropped again, the divisions of
# the blocks, and the public function block_mesh.

# a cut is dropped only if every piece this creates has at least this quality
const _QUALITY_FLOOR = 0.5

# ---- pieces with at most four corners -------------------------------------------

# The pieces between a set of cuts, with every piece of more than four corners
# split, and two counts: the pieces that needed a split and the thin pieces
function _split_pieces(vertices::Vector{NTuple{2, G}}, cuts, theta::G, tol) where {G}
    pieces = Vector{NTuple{2, G}}[]
    n_split = 0
    for piece in _pieces_between_cuts(vertices, cuts, tol)
        if length(piece) > 4
            n_split += 1
        end
        append!(pieces, _split_piece(piece, vertices, theta, tol))
    end
    n_thin = count(_is_thin_piece, pieces)
    return (; pieces, n_split, n_thin)
end

# whether a side of the piece lies on the cut
function _lies_on_cut(piece, cut, tol)
    n = length(piece)
    for k in 1:n
        on_cut = _distance_to_segment(piece[k], cut[1], cut[2]) < tol &&
                 _distance_to_segment(piece[mod1(k + 1, n)], cut[1], cut[2]) < tol
        if on_cut
            return true
        end
    end
    return false
end

# whether two pieces have the same corners, in any order
function _same_piece(piece_a, piece_b, tol)
    if length(piece_a) != length(piece_b)
        return false
    end
    return all(p -> any(q -> _point_distance(p, q) < tol, piece_b), piece_a)
end

# The angle error of a set of pieces [deg]: how far each piece is from right angles
# (its corner furthest from 90 degrees; for a triangle, its widest corner above 90
# degrees), weighted by the area of the piece
function _angle_error(pieces)
    total_area = sum(_piece_area, pieces)
    weighted = sum(piece -> _piece_area(piece) * (1 - _piece_quality(piece)), pieces)
    return 90 * weighted / total_area
end

# ---- the cuts that are dropped again ---------------------------------------------

# The blocks of an outline: the pieces between its corner cuts, after the cuts that
# make thin pieces have been dropped. A cut at a thin piece may be dropped whole if
# that leaves fewer thin pieces, no more pieces that need a split, and every piece
# the drop creates has a quality of at least _QUALITY_FLOOR. Every pass drops the
# cut that leaves the fewest thin pieces and, among those, the smallest angle
# error, so the result does not depend on the order of the cuts. A pass drops one
# cut, so there are at most as many passes as cuts.
function _outline_blocks(vertices::Vector{NTuple{2, G}}, theta::G, tol) where {G}
    cuts = _corner_cuts(vertices, theta, tol)
    current = _split_pieces(vertices, cuts, theta, tol)
    for pass in 1:length(cuts)
        if current.n_thin == 0
            break
        end
        best = current
        best_cuts = cuts
        best_error = G(Inf)
        found = false
        for k in eachindex(cuts)
            at_thin_piece = any(piece -> _is_thin_piece(piece) &&
                                         _lies_on_cut(piece, cuts[k], tol), current.pieces)
            if !at_thin_piece
                continue
            end
            trial_cuts = vcat(cuts[1:(k - 1)], cuts[(k + 1):end])
            trial = _split_pieces(vertices, trial_cuts, theta, tol)
            if trial.n_thin >= current.n_thin || trial.n_split > current.n_split
                continue
            end
            created_worst = G(Inf)                    # worst piece the drop creates
            for piece in trial.pieces
                if !any(known -> _same_piece(piece, known, tol), current.pieces)
                    created_worst = min(created_worst, _piece_quality(piece))
                end
            end
            if created_worst < _QUALITY_FLOOR - _measure_tolerance(G)
                continue
            end
            # rounded, so that drops that mirror each other tie and the first is taken
            trial_error = round(_angle_error(trial.pieces); digits = 6)
            better = !found || trial.n_thin < best.n_thin ||
                     (trial.n_thin == best.n_thin && trial_error < best_error)
            if better
                best = trial
                best_cuts = trial_cuts
                best_error = trial_error
                found = true
            end
        end
        if !found
            break
        end
        current = best
        cuts = best_cuts
    end
    return current.pieces
end

# ---- divisions --------------------------------------------------------------------

# the representative of a group of edges, with the path shortened on the way
function _group_of(parent::Vector{Int}, i::Int)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

# The divisions of every block for a target cell size. Edges that must be cut into
# the same number of parts form groups: the opposite sides of a quadrilateral, the
# inner sides of a triangle, and the two blocks at a shared edge. Every group gets
# its count from its longest edge. A quadrilateral gets (n1, n2), with n1 along its
# sides 1 and 3. A triangle gets (n, n) from its inner sides and its wall sides
# follow, so a long wall refines neither the triangle nor its neighbours. A triangle
# without an inner side gets its count from its longest side.
function _block_divisions(coordinates::Vector{NTuple{2, G}}, faces::Vector{Vector{Int}},
                          cell_size) where {G}
    edge_number = Dict{Tuple{Int, Int}, Int}()
    lengths = G[]
    is_inner = Bool[]                                 # whether two blocks share the edge
    for (key, users) in _edge_users(faces)
        push!(lengths, _point_distance(coordinates[key[1]], coordinates[key[2]]))
        push!(is_inner, length(users) == 2)
        edge_number[key] = length(lengths)
    end
    face_edges = Vector{Int}[]
    for face in faces
        n = length(face)
        push!(face_edges,
              [edge_number[_edge_key(face[k], face[mod1(k + 1, n)])] for k in 1:n])
    end

    parent = collect(1:length(lengths))
    for edges in face_edges
        if length(edges) == 4
            parent[_group_of(parent, edges[1])] = _group_of(parent, edges[3])
            parent[_group_of(parent, edges[2])] = _group_of(parent, edges[4])
        else
            inner = [e for e in edges if is_inner[e]]
            for e in inner
                parent[_group_of(parent, e)] = _group_of(parent, inner[1])
            end
        end
    end
    longest = zeros(G, length(lengths))
    for e in eachindex(lengths)
        group = _group_of(parent, e)
        longest[group] = max(longest[group], lengths[e])
    end

    divisions = Vector{Tuple{Int, Int}}(undef, length(faces))
    for (c, edges) in enumerate(face_edges)
        if length(edges) == 4
            n1 = max(1, round(Int, longest[_group_of(parent, edges[1])] / cell_size))
            n2 = max(1, round(Int, longest[_group_of(parent, edges[2])] / cell_size))
            divisions[c] = (n1, n2)
        else
            inner = [e for e in edges if is_inner[e]]
            target = maximum(lengths[edges])
            if !isempty(inner)
                target = longest[_group_of(parent, inner[1])]
            end
            n = max(1, round(Int, target / cell_size))
            divisions[c] = (n, n)
        end
    end
    return divisions
end

# ---- the public function ----------------------------------------------------------

"""
    block_mesh(outline; cell_size, direction=nothing)

Divide a 2D domain without holes into blocks with three or four corners, from the
ordered corner points of its perimeter. The blocks are quadrilaterals wherever the
walls allow it, with triangles only at walls that slant against the grid. They
come as tables for [`RayTracingDomain2D`](@ref), together with the divisions that
give cells of about `cell_size`.

The grid follows the wall direction that carries the most wall length. From every
corner of the outline a cut is made along the grid until it meets a wall, and the
pieces between the cuts are the blocks. Cuts that would leave thin pieces are
dropped again, so a wall at a small angle to the grid becomes the slanted side of
a quadrilateral instead of the long side of a thin triangle.

# Arguments
- `outline`: the corner points of the perimeter in order, as a list of points or a
  matrix with one row of two coordinates per point. It may run in either direction
  and may repeat its first point at the end. It must not cross or touch itself.
  A point on a straight wall is kept as a corner, so it forces a block boundary
  there.

# Keyword arguments
- `cell_size`: the target size of a cell [m]. Every block side is cut into the
  whole number of parts that comes closest.
- `direction`: the direction of the grid [deg], counter-clockwise from the x axis.
  Without it the direction is found from the walls. Set it when the walls leave
  the choice open, as for a regular polygon.

# Result
A named tuple with
- `points`: one row of two coordinates per point,
- `cells`: one row of four point numbers per block, counter-clockwise; a triangle
  repeats its last point,
- `divisions`: one tuple of two counts per block, for the keyword `Ndiv`.

The points are numbered anew and are not in the order of `outline`.

# Example
    outline = [0.0 0.0; 2.0 0.0; 2.0 1.0; 1.0 2.0; 0.0 2.0]
    mesh = block_mesh(outline; cell_size = 0.1)
    domain = RayTracingDomain2D(mesh.points, mesh.cells; Ndiv = mesh.divisions,
                                kappa = (x, y) -> y < 1.0 ? 2.0 : 0.2)

A property that varies over the domain is best given as a function of position, as
`kappa` is here. Every small cell then takes the value at its own midpoint, so the
property does not depend on where the blocks happen to lie. A number or a vector
gives one value per block. A solver that needs the small cells themselves as
tables gets them from [`refine_mesh`](@ref).
"""
function block_mesh(outline; cell_size, direction = nothing)
    cell_size > 0 || error("cell_size must be positive")
    vertices = _outline_points(outline)
    G = typeof(vertices[1][1])
    tol = _length_tolerance(vertices)
    theta = _dominant_angle(vertices, tol)
    if direction !== nothing
        theta = mod(G(direction), 90)
    end

    pieces = _outline_blocks(vertices, theta, tol)

    coordinates = copy(vertices)
    faces = [[_point_index!(coordinates, p, tol) for p in piece] for piece in pieces]
    divisions = _block_divisions(coordinates, faces, cell_size)

    points = Matrix{G}(undef, length(coordinates), 2)
    for (k, p) in enumerate(coordinates)
        points[k, 1] = p[1]
        points[k, 2] = p[2]
    end
    cells = Matrix{Int}(undef, length(faces), 4)
    for (c, face) in enumerate(faces)
        for j in 1:4
            cells[c, j] = face[min(j, length(face))]
        end
    end
    return (; points, cells, divisions)
end