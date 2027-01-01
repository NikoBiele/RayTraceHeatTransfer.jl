"""
    normalize_polygons(POLY_A, POLY_B)

Move two polygons to the origin and scale them to unit size, together, so that their
view factors are unchanged. Returns the two polygons as Nx3 matrices, the length they were
divided by, and the rounding error to expect in their new coordinates.

The rounding error comes from the original coordinates: far from the origin they carry
fewer digits relative to the size of the polygons.
"""
function normalize_polygons(POLY_A::Matrix{G}, POLY_B::Matrix{G}) where {G}
    # test for cartesian coordinates, a missing third one is zero
    if size(POLY_A, 2) == 2
        POLY_A = hcat(POLY_A, zeros(G, size(POLY_A, 1), 1))
    elseif size(POLY_A, 2) != 3
        error("Input 1: Matrix dimensions incorrect.")
    end
    if size(POLY_B, 2) == 2
        POLY_B = hcat(POLY_B, zeros(G, size(POLY_B, 1), 1))
    elseif size(POLY_B, 2) != 3
        error("Input 2: Matrix dimensions incorrect.")
    end

    lowest = min.(minimum(POLY_A, dims=1), minimum(POLY_B, dims=1))
    highest = max.(maximum(POLY_A, dims=1), maximum(POLY_B, dims=1))
    center = (lowest .+ highest) ./ 2
    scale = maximum(highest .- lowest)
    largest = max(maximum(abs, lowest), maximum(abs, highest))
    roundoff = eps(G) * max(one(G), largest / scale)
    return (POLY_A .- center) ./ scale, (POLY_B .- center) ./ scale, scale, roundoff
end

"""
    polygon_area(POLY, tolerance, name)

The area and the unit normal vector of a planar polygon with any number of vertices, convex
or not. Raises an error, starting with `name`, if the vertices are not in one plane.
"""
function polygon_area(POLY::Matrix{G}, tolerance::G, name::String) where {G}
    n_vertices = size(POLY, 1)
    if n_vertices < 3
        error("$name: Not enough coordinates to specify a polygon.")
    end
    # the triangles from the first vertex to every edge, added as vectors: triangles outside
    # a polygon that is not convex count as negative
    area_vector = zeros(G, 3)
    for i in 2:n_vertices-1
        area_vector += cross(POLY[i,:] - POLY[1,:], POLY[i+1,:] - POLY[1,:]) / 2
    end
    for i in 2:n_vertices
        # zero for a vertex in the plane through the first vertex
        volume = abs(dot(area_vector, POLY[i,:] - POLY[1,:]))
        if volume > tolerance
            error("$name: Polygon vertices are not coplanar.")
        end
    end
    area = norm(area_vector)
    return area, area_vector / area
end

"""
    crosses_plane(POLY, PLANE, normal, tolerance)

Whether the polygon `POLY` has vertices on both sides of the plane of the polygon `PLANE`,
which has the unit normal vector `normal`.
"""
function crosses_plane(POLY::Matrix{G}, PLANE::Matrix{G}, normal::Vector{G},
                       tolerance::G) where {G}
    distances = [dot(normal, POLY[i,:] - PLANE[1,:]) for i in 1:size(POLY, 1)]
    return minimum(distances) < -tolerance && maximum(distances) > tolerance
end

"""
    viewFactor3D(POLY_A, POLY_B; check_planes=true)

The view factors between two planar polygons in any position, evaluated analytically.
Returns `F_AB`, `F_BA`, `area_A` and `area_B`.

If both surfaces are black and nothing blocks the view between them, the net heat transfer
from A to B is `area_A * F_AB * sigma * (T_A^4 - T_B^4)`. Surfaces that are not black also
reflect, which takes the whole enclosure.

# Arguments
- `POLY_A`, `POLY_B`: one row per vertex, in order around the polygon, and the columns x, y
  and z. Without a third column, z is zero. A polygon can have any number of vertices and
  need not be convex, but its edges must not cross each other, and all its vertices must
  lie in one plane. Both faces of a polygon count, whichever way around it is given.
- `check_planes`: raise an error if one polygon crosses the plane of the other. The part
  behind the plane cannot be seen, and would be subtracted from the view factor.

The arithmetic is carried out in the element type of the inputs (`Float64`, `Double64`,
`BigFloat`, ...), with tolerances that follow its precision.

# Example
```julia
# two unit squares facing each other at unit distance
lower = [0.0 0.0 0.0; 1.0 0.0 0.0; 1.0 1.0 0.0; 0.0 1.0 0.0]
upper = [0.0 0.0 1.0; 1.0 0.0 1.0; 1.0 1.0 1.0; 0.0 1.0 1.0]
F_AB, F_BA, area_A, area_B = viewFactor3D(lower, upper)
```

# References
The expression is from Narayanaswamy, Arvind. "An analytic expression for radiation view
factor between two arbitrarily oriented planar polygons." International Journal of Heat and
Mass Transfer 91 (2015): 841-847.

The original MATLAB implementation is by Jacob A. Kerkhoff and Michael J. Wagner, University
of Wisconsin-Madison, Energy Systems Optimization Lab
(https://github.com/uw-esolab/docs/tree/main/tools/viewfactor), written for the paper "A
Flexible Thermal Model for Solar Cavity Receivers Using Analytical View Factors"
(https://doi.org/10.1115/ES2021-63810). It was translated to Julia by Nikolaj Maack
Bielefeld during studies at Aalborg University, Thermal Energy and Process Engineering, and
is published in RayTraceHeatTransfer.jl with permission from the original authors. The ray
tracing part of the original function was not translated.
"""
function viewFactor3D(POLY_A::Matrix{G}, POLY_B::Matrix{G};
                      check_planes::Bool=true) where {G}

    # INITIALIZATION

    # View factors depend neither on size nor on position, but the tolerances below do. The
    # polygons are therefore moved to the origin and scaled to unit size
    POLY_A, POLY_B, scale, roundoff = normalize_polygons(POLY_A, POLY_B)
    almostZero = 10*roundoff
    halfTol = almostZero*10
    # edges with sin²(angle) below this are evaluated with the parallel formula (Eq. 23):
    # in Float64 (≈1.6e-10, about 1e-3 degrees) the skew formula loses precision faster
    # than the parallel formula gains it; eps^(5/8) carries that balance to any precision
    parallelTol = eps(G)^(5//8)

    # CONFIRM CORRECT INPUTS AND FIND AREAS

    N = size(POLY_A, 1)  # number of vertices in polygon A
    M = size(POLY_B, 1)  # number of vertices in polygon B
    area_A, normal_A = polygon_area(POLY_A, halfTol, "Input 1")
    area_B, normal_B = polygon_area(POLY_B, halfTol, "Input 2")
    if check_planes
        # wider than the other tolerances: the normal vector of a polygon much smaller than
        # the distance between the two carries more rounding
        planeTol = sqrt(roundoff)
        if crosses_plane(POLY_B, POLY_A, normal_A, planeTol)
            error("polygon 2 crosses the plane of polygon 1, which cannot see the part " *
                  "behind it. Cut polygon 2 at the plane and keep the part in front.")
        elseif crosses_plane(POLY_A, POLY_B, normal_B, planeTol)
            error("polygon 1 crosses the plane of polygon 2, which cannot see the part " *
                  "behind it. Cut polygon 1 at the plane and keep the part in front.")
        end
    end

    # VIEW FACTOR ANALYTICAL CALCULATION

    # terms to sum to yield conductance, in the working precision
    sumTerms = zeros(G, N, M)
    # tracks which terms come from parallel edges (for debugging)
    skewPairs = zeros(Int, N, M)
    for p = 1:M # loop through vertices of polygon B
        for i = 1:N  # loop through vertices of polygon A
            r_i = permutedims(POLY_A[i,:])
            r_p = permutedims(POLY_B[p,:])

            # loop pairings of vertices to cycle through edges
            if i < N
                r_j = permutedims(POLY_A[i+1,:])
            else # loop
                r_j = permutedims(POLY_A[1,:])
            end
            if p < M
                r_q = permutedims(POLY_B[p+1,:])
            else # loop
                r_q = permutedims(POLY_B[1,:])
            end

            # check for coincident vertices - nudge polygon B vertices if found
            if norm(r_i - r_p) < halfTol || norm(r_j - r_p) < halfTol
                r_p .+= almostZero
            elseif norm(r_i - r_q) < halfTol || norm(r_j - r_q) < halfTol
                r_q .+= almostZero
            end

            # determine parameterized coordinates for each edge, and minimum
            #  distance between edge rays (edges extended infinitely into space)
            dMin, sOrigin, sHat, lHat, lOrigin, skew =
                edgePairParameters3D(r_i, r_j, r_p, r_q, parallelTol)

            if skew # if these edges are NOT parallel...
                # locate each vertex in the parameterized coordinate system
                s_i = dot((r_i - sOrigin), sHat)
                s_j = dot((r_j - sOrigin), sHat)
                l_p = dot((r_p - lOrigin), lHat)
                l_q = dot((r_q - lOrigin), lHat)

                skewPairs[i,p] = 1
                # the true angle between the edges, accurate also for small angles
                alpha = atan(norm(cross(vec(sHat), vec(lHat))), dot(sHat, lHat))
                cosAlpha = cos(alpha)
                sinAlpha = sin(alpha)

                # Eq.(22a) from paper - calculate final terms that yield the
                #  view factor when summed and divided by (4*pi*area)
                sumTerms[i,p] = cosAlpha *
                    (f3D(s_j, l_q, alpha, cosAlpha, sinAlpha, dMin, almostZero)
                    - f3D(s_i, l_q, alpha, cosAlpha, sinAlpha, dMin, almostZero)
                    - f3D(s_j, l_p, alpha, cosAlpha, sinAlpha, dMin, almostZero)
                    + f3D(s_i, l_p, alpha, cosAlpha, sinAlpha, dMin, almostZero))
            else     # alternate expression for when alpha approaches zero
                lHat = sHat # this is important for the parallel case
                # locate each vertex in the parameterized coordinate system
                s_i = dot((r_i - sOrigin), sHat)
                s_j = dot((r_j - sOrigin), sHat)
                l_p = dot((r_p - lOrigin), lHat)
                l_q = dot((r_q - lOrigin), lHat)

                skewPairs[i,p] = 0
                sumTerms[i,p] = dot(sHat, lHat) *
                    (fParallel3D(s_j, l_q, dMin, almostZero)
                    - fParallel3D(s_i, l_q, dMin, almostZero)
                    - fParallel3D(s_j, l_p, dMin, almostZero)
                    + fParallel3D(s_i, l_p, dMin, almostZero))
            end
        end
    end

    # "radiation conductance" : radUA = area_A*F_AB = area_B*F_BA
    radUA = abs(sum(sumTerms))/(4*G(pi))   # 4π in G: 4*pi alone would be a Float64

    F_AB = radUA/area_A
    F_BA = radUA/area_B

    return F_AB, F_BA, area_A*scale^2, area_B*scale^2
end