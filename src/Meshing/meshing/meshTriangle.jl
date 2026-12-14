# Updated 2d version of meshTriangle with spectral support
function meshTriangle(face::PolyVolume2D{G}, Ndim::P) where {G, P<:Integer}
    # Determine spectral mode from parent face
    is_spectral = isa(face.kappa_g, Vector)
    n_bins = is_spectral ? length(face.kappa_g) : 1
    
    # Get default extinction values from parent face
    kappa_default = is_spectral ? face.kappa_g[1] : face.kappa_g
    sigma_s_default = is_spectral ? face.sigma_s_g[1] : face.sigma_s_g
    
    # save triangle midpoint
    triangle_midPoint = face.midPoint
    
    # The edge to mirror across, which gets the row of triangular cells. It is the
    # longest edge: the four-sided cells then have the largest angle of the triangle
    # at their corners, so they are as little skewed as the triangle allows. Edges
    # equal up to rounding count as a tie. A tie goes to a wall edge, so the
    # triangular cells sit at the wall where that costs nothing in shape, and
    # otherwise to the first edge, so congruent triangles mesh alike.
    norm1 = norm(face.vertices[1] - face.vertices[2])
    norm2 = norm(face.vertices[2] - face.vertices[3])
    norm3 = norm(face.vertices[3] - face.vertices[1])
    norms = [norm1, norm2, norm3]
    max_norm = maximum(norms)
    longest = [k for k in 1:3 if norms[k] >= max_norm * (1 - 1e-12)]
    position = findfirst(k -> face.solidWalls[k], longest)
    if position === nothing
        position = 1
    end
    max_index = longest[position]
    
    # mirror the opposite point
    if max_index == 1
        point_to_mirror = face.vertices[3]
        startpoint = face.vertices[1]
        line = face.vertices[2] - face.vertices[1]
        diag_ind = 1 # diagonal wall index
        mirror_ind = 2 # mirror point new index
    elseif max_index == 2
        point_to_mirror = face.vertices[1]
        startpoint = face.vertices[2]
        line = face.vertices[3] - face.vertices[2]
        diag_ind = 2 # diagonal wall index
        mirror_ind = 3 # mirror point new index
    else # max_index == 3
        point_to_mirror = face.vertices[2]
        startpoint = face.vertices[3]
        line = face.vertices[1] - face.vertices[3]
        diag_ind = 3 # diagonal wall index
        mirror_ind = 4 # mirror point new index
    end
    line_midpoint = startpoint + line/2
    vec = point_to_mirror - line_midpoint
    mirrored = - vec + line_midpoint
        
    if max_index == 1
        new_points = SVector(face.vertices[1], mirrored, face.vertices[2], face.vertices[3])
        new_solid = SVector(face.solidWalls[1], face.solidWalls[1], face.solidWalls[2], face.solidWalls[3])
    elseif max_index == 2
        new_points = SVector(face.vertices[1], face.vertices[2], mirrored, face.vertices[3])
        new_solid = SVector(face.solidWalls[1], face.solidWalls[2], face.solidWalls[2], face.solidWalls[3])
    else # max_index == 3
        new_points = SVector(face.vertices[1], face.vertices[2], face.vertices[3], mirrored)
        new_solid = SVector(face.solidWalls[1], face.solidWalls[2], face.solidWalls[3], face.solidWalls[3])
    end
    # points to keep (triangle indices)
    tria_ids = setdiff([1,2,3,4], [mirror_ind]) # order of triangle points (counter clockwise) (from end of diagonal)

    # create the new face (now quadrilateral) - UPDATED with spectral support
    face2 = PolyVolume2D{G}(new_points, new_solid, n_bins, kappa_default, sigma_s_default)

    # mesh as if it was a quadrilateral
    face2 = meshQuad(face2, Ndim, Ndim)

    # The point on the line through the mirrored edge that is nearest to the midpoint
    # of the triangle. It may lie beyond the ends of the edge. The vector from it to
    # the midpoint is then at a right angle to the edge, which the test below needs.
    point_vector = triangle_midPoint - startpoint
    t = dot(point_vector, line) / dot(line, line)
    nearest_point = startpoint + t * line

    # The parallelogram is cut along the mirrored edge: the cells with their midpoint
    # on that edge are halved, the cells on the side of the triangle are kept and the
    # others are left out. A cell is placed by the distance of its midpoint from the
    # edge, counted in rows of cells. The midpoint of the triangle lies a third of the
    # triangle's height from the edge, and a row is that height divided by Ndim. The
    # cells on the edge are at row 0 and the first cells to keep at row 1, so the
    # test does not depend on the size of the triangle.
    to_midpoint = triangle_midPoint - nearest_point
    for subface in face2.subVolumes
        row = Ndim * dot(to_midpoint, subface.midPoint - nearest_point) /
              (3 * dot(to_midpoint, to_midpoint))
        if abs(row) < 0.5
            # the cell is on the mirrored edge: keep its half inside the triangle

            # the walls of that half: two from the cell, one from the mirrored edge
            subface_solid_wall_ids = setdiff([1, 2, 3, 4], [mirror_ind - 1, mirror_ind])
            walls_ids = sort([subface_solid_wall_ids..., diag_ind])
            walls_solid = [i == diag_ind ? face.solidWalls[diag_ind] :
                           subface.solidWalls[i] for i in walls_ids]

            subface_points = SVector{3}(subface.vertices[tria_ids]...)
            subface_solid = SVector{3}(walls_solid...)
            subface_keeper = PolyVolume2D{G}(subface_points, subface_solid, n_bins,
                                             kappa_default, sigma_s_default)
            addSubVolume!(face, subface_keeper)
        elseif row > 0
            # the cell is inside the triangle
            addSubVolume!(face, subface)
        end
    end

    return face

end

# updated 3d version of meshQuad with spectral support
function meshTriangle(face::Vector{Vector{G}}, Ndim::P) where {G,P<:Integer}
    # save triangle midpoint
    triangle_midPoint = sum(face)/3
    
    # insert a point opposite of one the point opposite the longest edge
    norm1 = norm(face[1][1:2] - face[2][1:2])
    norm2 = norm(face[2][1:2] - face[3][1:2])
    norm3 = norm(face[3][1:2] - face[1][1:2])
    norms = [norm1, norm2, norm3]
    max_norm = maximum(norms)
    # longest edge; edges equal up to rounding count as a tie, which goes to the first, so congruent triangles mesh alike
    max_index = findfirst(n -> n >= max_norm * (1 - 1e-12), norms)
    
    # mirror the opposite point
    if max_index == 1
        point_to_mirror = face[3][1:2]
        startpoint = face[1][1:2]
        line = face[2][1:2] - face[1][1:2]
        diag_ind = 1 # diagonal wall index
        mirror_ind = 2 # mirror point new index
    elseif max_index == 2
        point_to_mirror = face[1][1:2]
        startpoint = face[2][1:2]
        line = face[3][1:2] - face[2][1:2]
        diag_ind = 2 # diagonal wall index
        mirror_ind = 3 # mirror point new index
    else # max_index == 3
        point_to_mirror = face[2][1:2]
        startpoint = face[3][1:2]
        line = face[1][1:2] - face[3][1:2]
        diag_ind = 3 # diagonal wall index
        mirror_ind = 4 # mirror point new index
    end
    line_midpoint = startpoint + line/2
    vec = point_to_mirror - line_midpoint
    mirrored = - vec + line_midpoint
        
    if max_index == 1
        new_points = SVector(
            Point2(face[1][1:2]...),
            Point2(mirrored...),
            Point2(face[2][1:2]...),
            Point2(face[3][1:2]...))
    elseif max_index == 2
        new_points = SVector(
            Point2(face[1][1:2]...),
            Point2(face[2][1:2]...),
            Point2(mirrored...),
            Point2(face[3][1:2]...),
        )
    else # max_index == 3
        new_points = SVector(
            Point2(face[1][1:2]...),
            Point2(face[2][1:2]...),
            Point2(face[3][1:2]...),
            Point2(mirrored...),
        )
    end
    # points to keep (triangle indices)
    tria_ids = setdiff([1,2,3,4], [mirror_ind]) # order of triangle points (counter clockwise) (from end of diagonal)

    # create the new face (now quadrilateral)
    new_solid = SVector(true, true, true, true)
    face2 = PolyVolume2D{G}(new_points, new_solid, 1, G(1), G(1))

    # mesh as if it was a quadrilateral
    face2 = meshQuad(face2, Ndim, Ndim)

    # The point on the line through the mirrored edge that is nearest to the midpoint
    # of the triangle. The vector from it to the midpoint is at a right angle to the
    # edge, which the test below needs.
    point_vector = triangle_midPoint[1:2] - startpoint
    t = dot(point_vector, line) / dot(line, line)
    nearest_point = startpoint + t * line

    # The parallelogram is cut along the mirrored edge: the cells with their midpoint
    # on that edge are halved, the cells on the side of the triangle are kept and the
    # others are left out. A cell is placed by the distance of its midpoint from the
    # edge, counted in rows of cells. The midpoint of the triangle lies a third of the
    # triangle's height from the edge, and a row is that height divided by Ndim. The
    # cells on the edge are at row 0 and the first cells to keep at row 1, so the
    # test does not depend on the size of the triangle. A halved cell is returned as
    # a triangle with its third point repeated.
    to_midpoint = triangle_midPoint[1:2] - nearest_point
    point1 = Point3[]
    point2 = Point3[]
    point3 = Point3[]
    point4 = Point3[]
    for subface in face2.subVolumes
        row = Ndim * dot(to_midpoint, subface.midPoint - nearest_point) /
              (3 * dot(to_midpoint, to_midpoint))
        if abs(row) < 0.5
            # the cell is on the mirrored edge: keep its half inside the triangle
            half = subface.vertices[tria_ids]
            push!(point1, Point3(half[1]..., 0.0))
            push!(point2, Point3(half[2]..., 0.0))
            push!(point3, Point3(half[3]..., 0.0))
            push!(point4, Point3(half[3]..., 0.0))
        elseif row > 0
            # the cell is inside the triangle
            push!(point1, Point3(subface.vertices[1]..., 0.0))
            push!(point2, Point3(subface.vertices[2]..., 0.0))
            push!(point3, Point3(subface.vertices[3]..., 0.0))
            push!(point4, Point3(subface.vertices[4]..., 0.0))
        end
    end

    return point1, point2, point3, point4

end