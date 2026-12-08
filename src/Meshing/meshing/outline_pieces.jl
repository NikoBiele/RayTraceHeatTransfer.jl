# Blocks from an outline, part 2: the pieces between the cuts, their shape measures,
# and the split of a piece with more than four corners. A piece is a
# counter-clockwise list of points.

# a triangle is thin if its longest side is more than this many times its shortest
const _THIN_TRIANGLE_RATIO = 3

# a quadrilateral is thin if two opposite sides differ by more than this factor
const _THIN_TAPER = 2

# a part with a corner wider than this [deg] is not accepted from a split
const _WIDEST_CORNER = 179.9

# the levels to which the split of a piece tries cuts to a wall besides diagonals
const _SPLIT_LEVELS = 3

# the smallest difference that is told apart between two measures of order one
_measure_tolerance(::Type{G}) where {G} = 4096 * eps(G)

# ---- the pieces between the cuts -------------------------------------------------

# the number of the point p in the list, which is added if it is not there yet
function _point_index!(coordinates, p, tol)
    for (i, q) in enumerate(coordinates)
        if _point_distance(p, q) < tol
            return i
        end
    end
    push!(coordinates, p)
    return length(coordinates)
end

# the point where two cuts cross strictly inside both, or nothing
function _cut_crossing(cut_a, cut_b, tol)
    rx = cut_a[2][1] - cut_a[1][1]
    ry = cut_a[2][2] - cut_a[1][2]
    qx = cut_b[2][1] - cut_b[1][1]
    qy = cut_b[2][2] - cut_b[1][2]
    length_a = hypot(rx, ry)
    length_b = hypot(qx, qy)
    denom = rx * qy - ry * qx
    if abs(denom) < _parallel_tolerance(typeof(denom)) * length_a * length_b
        return nothing
    end
    wx = cut_b[1][1] - cut_a[1][1]
    wy = cut_b[1][2] - cut_a[1][2]
    along_a = (wx * qy - wy * qx) / denom * length_a
    along_b = (wx * ry - wy * rx) / denom * length_b
    inside = along_a > tol && along_a < length_a - tol &&
             along_b > tol && along_b < length_b - tol
    if !inside
        return nothing
    end
    return (cut_a[1][1] + along_a / length_a * rx, cut_a[1][2] + along_a / length_a * ry)
end

# twice the signed area of a list of points, positive when counter-clockwise
function _twice_area(points)
    twice = zero(points[1][1])
    n = length(points)
    for k in 1:n
        p = points[k]
        q = points[mod1(k + 1, n)]
        twice += p[1] * q[2] - q[1] * p[2]
    end
    return twice
end

# the area of a piece
_piece_area(piece) = _twice_area(piece) / 2

# The pieces an outline is divided into by its cuts. The walls and the cuts are
# split at every point that lies on them, which gives the edges. Each piece is then
# found by walking along its edges with the piece on the left, taking the sharpest
# left turn at every point. Every edge is walked once in each direction, so the
# walk ends.
function _pieces_between_cuts(vertices::Vector{NTuple{2, G}}, cuts, tol) where {G}
    coordinates = copy(vertices)
    for cut in cuts
        _point_index!(coordinates, cut[1], tol)
        _point_index!(coordinates, cut[2], tol)
    end
    for i in 1:length(cuts), j in (i + 1):length(cuts)
        p = _cut_crossing(cuts[i], cuts[j], tol)
        if p !== nothing
            _point_index!(coordinates, p, tol)
        end
    end

    n = length(vertices)
    segments = [(vertices[k], vertices[mod1(k + 1, n)]) for k in 1:n]
    append!(segments, cuts)
    edges = Set{Tuple{Int, Int}}()
    for (a, b) in segments
        ex = b[1] - a[1]
        ey = b[2] - a[2]
        segment_length = hypot(ex, ey)
        on_segment = Tuple{G, Int}[]                  # position along it, point number
        for (i, p) in enumerate(coordinates)
            along = ((p[1] - a[1]) * ex + (p[2] - a[2]) * ey) / segment_length
            distance = abs((p[1] - a[1]) * ey - (p[2] - a[2]) * ex) / segment_length
            if distance < tol && along > -tol && along < segment_length + tol
                push!(on_segment, (along, i))
            end
        end
        sort!(on_segment)
        for m in 1:(length(on_segment) - 1)
            p = on_segment[m][2]
            q = on_segment[m + 1][2]
            if p != q
                push!(edges, (min(p, q), max(p, q)))
            end
        end
    end

    # the neighbours of every point, counter-clockwise around it
    neighbours = [Int[] for i in eachindex(coordinates)]
    for (p, q) in edges
        push!(neighbours[p], q)
        push!(neighbours[q], p)
    end
    for i in eachindex(coordinates)
        sort!(neighbours[i]; by = j -> atan(coordinates[j][2] - coordinates[i][2],
                                            coordinates[j][1] - coordinates[i][1]))
    end

    directed = vcat(collect(edges), [(q, p) for (p, q) in edges])
    sort!(directed)                                   # a fixed order of the pieces
    visited = Set{Tuple{Int, Int}}()
    pieces = Vector{NTuple{2, G}}[]
    for (p, q) in directed
        if (p, q) in visited
            continue
        end
        numbers = Int[]
        a = p
        b = q
        while !((a, b) in visited)
            push!(visited, (a, b))
            push!(numbers, a)
            around = neighbours[b]
            k = findfirst(==(a), around)
            c = around[mod1(k - 1, length(around))]   # the sharpest left turn at b
            a = b
            b = c
        end
        piece = coordinates[numbers]
        if _twice_area(piece) > 0                     # the outside is walked clockwise
            push!(pieces, piece)
        end
    end
    return pieces
end

# ---- shape measures --------------------------------------------------------------

# the interior angles [deg] of a piece
function _interior_angles(piece)
    n = length(piece)
    return [_corner_wedge(piece[mod1(k - 1, n)], piece[k], piece[mod1(k + 1, n)])[2]
            for k in 1:n]
end

# the lengths of the sides of a piece, side k from point k to point k + 1
function _side_lengths(piece)
    n = length(piece)
    return [_point_distance(piece[k], piece[mod1(k + 1, n)]) for k in 1:n]
end

# whether an angle [deg] lies along one of the dominant directions
function _is_aligned(angle::G, theta::G) where {G}
    offset = mod(angle - theta, 90)
    return min(offset, 90 - offset) < _angle_tolerance(G)
end

# Whether a piece is square: a rectangle, or a right triangle with both legs along
# the dominant directions. Both are meshed as an orthogonal grid.
function _is_square_piece(piece::Vector{NTuple{2, G}}, theta::G) where {G}
    if length(piece) == 4
        return all(a -> abs(a - 90) < _angle_tolerance(G), _interior_angles(piece))
    end
    if length(piece) == 3
        n_aligned = 0
        for k in 1:3
            if _is_aligned(_direction_angle(piece[k], piece[mod1(k + 1, 3)]), theta)
                n_aligned += 1
            end
        end
        return n_aligned == 2
    end
    return false
end

# The quality of a piece with three or four corners, at most 1. For a quadrilateral
# it is 1 for a rectangle and falls as the corner furthest from 90 degrees moves
# away. For a triangle it is 1 unless a corner is wider than 90 degrees.
function _piece_quality(piece)
    angles = _interior_angles(piece)
    if length(piece) == 4
        return 1 - maximum(a -> abs(a - 90), angles) / 90
    end
    return 1 - max(zero(eltype(angles)), maximum(angles) - 90) / 90
end

# Whether a piece is thin: a triangle with one side much longer than another, or a
# quadrilateral with two opposite sides of very different length. Both mesh badly,
# since their sides must take the same number of divisions.
function _is_thin_piece(piece)
    side = _side_lengths(piece)
    if length(piece) == 3
        return maximum(side) > _THIN_TRIANGLE_RATIO * minimum(side)
    end
    if length(piece) == 4
        taper = max(max(side[1], side[3]) / min(side[1], side[3]),
                    max(side[2], side[4]) / min(side[2], side[4]))
        return taper > _THIN_TAPER
    end
    return false
end

# ---- the split of a piece with more than four corners ---------------------------

# whether the points p and q lie on one wall of the outline
function _on_one_wall(p, q, vertices, tol)
    n = length(vertices)
    for k in 1:n
        a = vertices[k]
        b = vertices[mod1(k + 1, n)]
        if _distance_to_segment(p, a, b) < tol && _distance_to_segment(q, a, b) < tol
            return true
        end
    end
    return false
end

# The ways to split a piece in two, each as its two parts. A split is a diagonal
# between two corners, or a cut from a corner along a dominant direction that ends
# on a side of the piece that is a wall. Such a cut adds a point on the wall only,
# where there is no neighbour, so the blocks stay conforming.
function _piece_splits(piece::Vector{NTuple{2, G}}, vertices, theta::G, tol) where {G}
    n = length(piece)
    splits = Tuple{Vector{NTuple{2, G}}, Vector{NTuple{2, G}}}[]
    for i in 1:n, j in (i + 2):n
        if i == 1 && j == n                           # these two corners are neighbours
            continue
        end
        push!(splits, (piece[i:j], vcat(piece[j:n], piece[1:i])))
    end
    for i in 1:n
        v = piece[i]
        start, span = _corner_wedge(piece[mod1(i - 1, n)], v, piece[mod1(i + 1, n)])
        for (relative, angle) in _directions_in_wedge(start, span, theta)
            dx = cosd(angle)
            dy = sind(angle)
            nearest = G(Inf)                          # distance to the first side met
            side = 0                                  # that side, from point side on
            position = zero(G)                        # where on that side, as a length
            side_length = zero(G)
            for m in 1:n
                if m == i || mod1(m + 1, n) == i      # the two sides at the corner itself
                    continue
                end
                p = piece[m]
                ex = piece[mod1(m + 1, n)][1] - p[1]
                ey = piece[mod1(m + 1, n)][2] - p[2]
                this_length = hypot(ex, ey)
                denom = dx * ey - dy * ex
                if abs(denom) > _parallel_tolerance(G) * this_length
                    distance = ((p[1] - v[1]) * ey - (p[2] - v[2]) * ex) / denom
                    along = ((p[1] - v[1]) * dy - (p[2] - v[2]) * dx) / denom * this_length
                    met = distance > tol && along > -tol && along < this_length + tol
                    if met && distance < nearest
                        nearest = distance
                        side = m
                        position = along
                        side_length = this_length
                    end
                end
            end
            if side == 0 || position < tol || position > side_length - tol
                continue                              # ends at a corner: a diagonal
            end
            if !_on_one_wall(piece[side], piece[mod1(side + 1, n)], vertices, tol)
                continue
            end
            hit = (v[1] + nearest * dx, v[2] + nearest * dy)
            turned = vcat(piece[i:n], piece[1:(i - 1)])       # the piece from corner i
            stop = mod(side - i, n) + 1                       # the start of the side met
            push!(splits, (vcat(turned[1:stop], [hit]),
                           vcat([hit], turned[(stop + 1):n], [v])))
        end
    end
    return splits
end

# The measure of a set of parts, smaller is better: the thin parts, then the
# triangles, then the share of the area in square parts (negative), then the
# quality of the worst part (negative)
function _split_measure(parts, theta)
    n_thin = count(_is_thin_piece, parts)
    n_triangles = count(part -> length(part) == 3, parts)
    total_area = sum(_piece_area, parts)
    square_area = zero(total_area)
    for part in parts
        if _is_square_piece(part, theta)
            square_area += _piece_area(part)
        end
    end
    worst = minimum(_piece_quality, parts)
    return (n_thin, n_triangles, -round(square_area / total_area; digits = 9),
            -round(worst; digits = 9))
end

# A piece split along diagonals only, into parts with three or four corners. A
# diagonal joins two corners, so no point is added. At every step the diagonal with
# the best worse part is taken; a part that needs another split counts as 0.
function _diagonal_parts(piece::Vector{NTuple{2, G}}) where {G}
    n = length(piece)
    if n <= 4
        return [piece]
    end
    best_quality = -G(Inf)
    best_a = piece
    best_b = piece
    for i in 1:n, j in (i + 2):n
        if i == 1 && j == n                           # these two corners are neighbours
            continue
        end
        part_a = piece[i:j]
        part_b = vcat(piece[j:n], piece[1:i])
        quality_a = zero(G)
        if length(part_a) <= 4
            quality_a = _piece_quality(part_a)
        end
        quality_b = zero(G)
        if length(part_b) <= 4
            quality_b = _piece_quality(part_b)
        end
        quality = min(quality_a, quality_b)
        if quality > best_quality + _measure_tolerance(G)
            best_quality = quality
            best_a = part_a
            best_b = part_b
        end
    end
    return vcat(_diagonal_parts(best_a), _diagonal_parts(best_b))
end

# A piece split into parts with three or four corners. Every split from
# _piece_splits is tried, each part is split further in the same way, and the set
# of parts with the smallest measure is taken. Beyond _SPLIT_LEVELS, and if no
# split is accepted, the piece is split along diagonals only, which always ends.
function _split_piece(piece::Vector{NTuple{2, G}}, vertices, theta::G, tol;
                      level = 1) where {G}
    if length(piece) <= 4
        return [piece]
    end
    if level > _SPLIT_LEVELS
        return _diagonal_parts(piece)
    end
    best_parts = _diagonal_parts(piece)
    best_measure = nothing
    for (part_a, part_b) in _piece_splits(piece, vertices, theta, tol)
        # a part without area lies on a line
        flat = _piece_area(part_a) < tol * maximum(_side_lengths(part_a)) ||
               _piece_area(part_b) < tol * maximum(_side_lengths(part_b))
        if flat
            continue
        end
        parts = vcat(_split_piece(part_a, vertices, theta, tol; level = level + 1),
                     _split_piece(part_b, vertices, theta, tol; level = level + 1))
        widest = maximum(part -> maximum(_interior_angles(part)), parts)
        if any(part -> length(part) > 4, parts) || widest > _WIDEST_CORNER
            continue
        end
        measure = _split_measure(parts, theta)
        if best_measure === nothing || measure < best_measure
            best_measure = measure
            best_parts = parts
        end
    end
    return best_parts
end