# Blocks from an outline, part 1: the outline, its directions and the cuts from its
# corners. An outline is the ordered list of the corner points of a domain without
# holes. Inside this family of files a point is a tuple of two coordinates and an
# angle is in degrees.

# walls whose directions differ by less than this angle [deg] count as one direction
const _SAME_DIRECTION = 1.0

# the smallest angle [deg] that is told apart from zero
_angle_tolerance(::Type{G}) where {G} = max(G(1e-6), 1000 * eps(G))

# the smallest sine of the angle between two lines that are not taken as parallel
_parallel_tolerance(::Type{G}) where {G} = 4096 * eps(G)

# The smallest length that is told apart from zero, from the extent of the points.
# Two points closer than this are one point.
function _length_tolerance(points::Vector{NTuple{2, G}}) where {G}
    x_low, x_high = extrema(p[1] for p in points)
    y_low, y_high = extrema(p[2] for p in points)
    return sqrt(eps(G)) * max(x_high - x_low, y_high - y_low)
end

# the distance between two points
_point_distance(p, q) = hypot(q[1] - p[1], q[2] - p[2])

# twice the signed area of the triangle a, b, p: positive if p is to the left of
# the line from a to b
_cross(a, b, p) = (b[1] - a[1]) * (p[2] - a[2]) - (b[2] - a[2]) * (p[1] - a[1])

# the distance from the point p to the segment from a to b
function _distance_to_segment(p, a, b)
    ex = b[1] - a[1]
    ey = b[2] - a[2]
    along = ((p[1] - a[1]) * ex + (p[2] - a[2]) * ey) / (ex^2 + ey^2)
    along = clamp(along, zero(along), one(along))
    return hypot(p[1] - a[1] - along * ex, p[2] - a[2] - along * ey)
end

# ---- the outline ---------------------------------------------------------------

# the points of an outline given as a matrix with one row of two coordinates each
function _as_points(outline::AbstractMatrix)
    size(outline, 2) == 2 ||
        error("an outline given as a matrix must have two columns, x and y")
    G = float(eltype(outline))
    G <: AbstractFloat || error("the coordinates of the outline must be real numbers")
    return NTuple{2, G}[(G(outline[k, 1]), G(outline[k, 2])) for k in axes(outline, 1)]
end

# the points of an outline given as a list of points with two coordinates each
function _as_points(outline::AbstractVector)
    isempty(outline) && error("the outline is empty")
    all(p -> length(p) == 2, outline) ||
        error("every point of the outline must have two coordinates, x and y")
    kinds = [promote_type(typeof(p[1]), typeof(p[2])) for p in outline]
    G = float(reduce(promote_type, kinds))
    G <: AbstractFloat || error("the coordinates of the outline must be real numbers")
    return NTuple{2, G}[(G(p[1]), G(p[2])) for p in outline]
end

# whether the segment from a to b and the segment from c to d cross or touch
function _segments_meet(a, b, c, d, tol)
    touching = _distance_to_segment(c, a, b) < tol ||
               _distance_to_segment(d, a, b) < tol ||
               _distance_to_segment(a, c, d) < tol || _distance_to_segment(b, c, d) < tol
    if touching
        return true
    end
    return _cross(a, b, c) * _cross(a, b, d) < 0 && _cross(c, d, a) * _cross(c, d, b) < 0
end

# The corner points of an outline, each once and counter-clockwise. The outline may
# be a matrix or a list of points, closed (first point repeated at the end) or
# open, and in either direction. It must have at least three points, no wall of
# zero length, no wall that folds back on the one before, and no two walls that
# cross or touch. The point numbers in the error messages are those of the input.
function _outline_points(outline)
    points = _as_points(outline)
    length(points) >= 3 || error("an outline needs at least three points")
    tol = _length_tolerance(points)
    tol > 0 || error("all points of the outline are the same point")
    if _point_distance(points[1], points[end]) < tol
        pop!(points)                                  # the outline was given closed
    end
    n = length(points)
    n >= 3 || error("an outline needs at least three different points")

    G = typeof(tol)
    for k in 1:n
        next = mod1(k + 1, n)
        _point_distance(points[k], points[next]) >= tol ||
            error("points $k and $next of the outline are the same point")
    end
    for k in 1:n
        previous = points[mod1(k - 1, n)]
        start, span = _corner_wedge(previous, points[k], points[mod1(k + 1, n)])
        folded = span < _angle_tolerance(G) || span > 360 - _angle_tolerance(G)
        folded && error("the outline folds back on itself at point $k")
    end
    for i in 1:n, j in (i + 2):n
        if i == 1 && j == n                           # these two walls share point 1
            continue
        end
        meet = _segments_meet(points[i], points[mod1(i + 1, n)], points[j],
                              points[mod1(j + 1, n)], tol)
        meet && error("the outline crosses or touches itself: the wall from point $i " *
                      "meets the wall from point $j")
    end

    twice_area = zero(G)
    for k in 1:n
        p = points[k]
        q = points[mod1(k + 1, n)]
        twice_area += p[1] * q[2] - q[1] * p[2]
    end
    twice_area != 0 || error("the outline encloses no area")
    if twice_area < 0
        reverse!(points)
    end
    return points
end

# ---- directions and corners ----------------------------------------------------

# the angle [deg, 0 to 360) of the direction from p to q
_direction_angle(p, q) = mod(atand(q[2] - p[2], q[1] - p[1]), 360)

# The inside of the corner v of a counter-clockwise outline: it starts at the
# direction to the next point and spans `span` degrees counter-clockwise, to the
# direction of the previous point
function _corner_wedge(previous, v, next)
    start = _direction_angle(v, next)
    span = mod(_direction_angle(v, previous) - start, 360)
    return start, span
end

# The dominant direction of an outline [deg, 0 to 90): the wall direction that,
# together with its perpendicular, carries the most wall length. Walls within
# _SAME_DIRECTION of each other count together. Of equal directions the first wins.
function _dominant_angle(vertices::Vector{NTuple{2, G}}, tol) where {G}
    n = length(vertices)
    angles = zeros(G, n)
    lengths = zeros(G, n)
    for k in 1:n
        a = vertices[k]
        b = vertices[mod1(k + 1, n)]
        angles[k] = mod(atand(b[2] - a[2], b[1] - a[1]), 90)
        lengths[k] = _point_distance(a, b)
    end
    best = angles[1]
    best_score = -one(G)
    for k in 1:n
        score = zero(G)
        for j in 1:n
            difference = abs(angles[j] - angles[k])
            difference = min(difference, 90 - difference)
            if difference < _SAME_DIRECTION
                score += lengths[j]
            end
        end
        if score > best_score + tol
            best_score = score
            best = angles[k]
        end
    end
    return best
end

# The dominant directions (theta and the three at right angles to it) that lie
# strictly inside a corner, each as its angle from the start of the corner and its
# own angle, in the order they are met from the start
function _directions_in_wedge(start::G, span::G, theta::G) where {G}
    found = Tuple{G, G}[]
    for quarter in 0:3
        angle = mod(theta + 90 * quarter, 360)
        relative = mod(angle - start, 360)
        if relative > _angle_tolerance(G) && relative < span - _angle_tolerance(G)
            push!(found, (relative, angle))
        end
    end
    return sort(found)
end

# ---- cuts ----------------------------------------------------------------------

# The first point where a ray from `origin` along `angle` meets a wall of the
# outline, or nothing if it meets none
function _first_wall_hit(origin::NTuple{2, G}, angle::G,
                         vertices::Vector{NTuple{2, G}}, tol) where {G}
    n = length(vertices)
    dx = cosd(angle)
    dy = sind(angle)
    nearest = G(Inf)                                  # distance to the nearest wall met
    for k in 1:n
        a = vertices[k]
        b = vertices[mod1(k + 1, n)]
        ex = b[1] - a[1]
        ey = b[2] - a[2]
        wall_length = hypot(ex, ey)
        denom = dx * ey - dy * ex
        if abs(denom) > _parallel_tolerance(G) * wall_length
            ax = a[1] - origin[1]
            ay = a[2] - origin[2]
            distance = (ax * ey - ay * ex) / denom    # along the ray
            along = (ax * dy - ay * dx) / denom * wall_length    # along the wall
            if distance > tol && along > -tol && along < wall_length + tol
                nearest = min(nearest, distance)
            end
        end
    end
    if !isfinite(nearest)
        return nothing
    end
    return (origin[1] + nearest * dx, origin[2] + nearest * dy)
end

# add a cut to the list unless it is already there, in either direction; returns
# whether it was added
function _add_cut!(cuts, cut, tol)
    for known in cuts
        forward = _point_distance(known[1], cut[1]) < tol &&
                  _point_distance(known[2], cut[2]) < tol
        backward = _point_distance(known[1], cut[2]) < tol &&
                   _point_distance(known[2], cut[1]) < tol
        if forward || backward
            return false
        end
    end
    push!(cuts, cut)
    return true
end

# The corner cuts of an outline: from every corner, a cut along every dominant
# direction that points into the domain, until it meets a wall. A cut is a tuple of
# its two end points. Corners that the cuts make on slanted walls are not followed
# up, so this is a single pass.
function _corner_cuts(vertices::Vector{NTuple{2, G}}, theta::G, tol) where {G}
    n = length(vertices)
    cuts = Tuple{NTuple{2, G}, NTuple{2, G}}[]
    for k in 1:n
        v = vertices[k]
        start, span = _corner_wedge(vertices[mod1(k - 1, n)], v, vertices[mod1(k + 1, n)])
        for (relative, angle) in _directions_in_wedge(start, span, theta)
            hit = _first_wall_hit(v, angle, vertices, tol)
            if hit !== nothing
                _add_cut!(cuts, (v, hit), tol)
            end
        end
    end
    return cuts
end