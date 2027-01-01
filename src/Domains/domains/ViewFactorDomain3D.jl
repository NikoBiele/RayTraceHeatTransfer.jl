# Updated constructor with spectral support
function ViewFactorDomain3D(points::Matrix{G}, faces::Matrix{P}, Ndims::P,
                       q_in_w::Vector{G}, T_in_w::Vector{G}, 
                       epsilon::Union{Vector{G}, Vector{Vector{G}}}) where {G, P<:Integer}
    
    faces_oriented, enclosed_volume = orientFaces(points, faces)

    # Determine spectral mode from epsilon
    is_spectral = isa(epsilon[1], Vector)
    if is_spectral
        if std([std(epsilon[i]) for i in 1:size(epsilon, 1)]) > 1e-6
            spectral_mode = :spectral_variable
        else
            spectral_mode = :spectral_uniform
        end
    else
        spectral_mode = :grey
    end
    n_bins = is_spectral ? length(epsilon[1]) : 1
    
    # Create super faces
    superFaces = PolyFace3D[]
    for (i, face_rows) in enumerate(eachrow(faces_oriented))
        if length(unique(face_rows)) == 3 || length(face_rows) == 3
            points3d = [Point3{G}(points[fr,:]) for fr in unique(face_rows)]
        elseif length(face_rows) == 4
            points3d = [Point3{G}(points[face_rows[j],:]) for j in 1:4]
        else
            error("Superfaces in 3D must consist of 3 or 4 points")
        end
        
        inwardNormal = -normalize(cross(points3d[2] - points3d[1], points3d[3] - points3d[1]))
        push!(superFaces, PolyFace3D(points3d, inwardNormal, epsilon[i], q_in_w[i],
                                     T_in_w[i]))
    end
    
    # Mesh the faces
    mesh3D = meshFaces(points, faces_oriented, Ndims)
    num_faces = length(mesh3D)
    
    first_epsilon = nothing
    uniform_epsilon = true
    for i in 1:num_faces
        superFaces[i].subFaces = PolyFace3D[]
        
        # First pass: create all subfaces with q=0
        for j in 1:length(mesh3D[i][1])
            p1 = Point3{G}(mesh3D[i][1][j]...)
            p2 = Point3{G}(mesh3D[i][2][j]...)
            p3 = Point3{G}(mesh3D[i][3][j]...)
            p4 = Point3{G}(mesh3D[i][4][j]...)
            
            inwardNormal = -normalize(cross(p2 - p1, p3 - p1))
            if p3 == p4             # the mesher repeats the last vertex of a triangle 
                push!(superFaces[i].subFaces, 
                    PolyFace3D([p1, p2, p3], inwardNormal, epsilon[i], zero(G), T_in_w[i]))
            else
                push!(superFaces[i].subFaces, 
                    PolyFace3D([p1, p2, p3, p4], inwardNormal, epsilon[i], zero(G),
                               T_in_w[i]))
            end
        end
        
        # Second pass: distribute flux proportional to area
        total_area = sum(subface.area for subface in superFaces[i].subFaces)
        
        for subface in superFaces[i].subFaces
            # Each subface gets flux proportional to its area fraction
            subface.q_in_w = q_in_w[i] * (subface.area / total_area)
            if first_epsilon === nothing && isa(subface.epsilon, Vector)
                first_epsilon = subface.epsilon[1]
            elseif first_epsilon === nothing && !isa(subface.epsilon, Vector)
                first_epsilon = subface.epsilon
            else
                for bin in 1:n_bins
                    if !isapprox(subface.epsilon[bin], first_epsilon, atol=1e-5)
                        uniform_epsilon = false
                    end
                end
            end
        end
    end

    # Return with superFaces as facesMesh (this is the variable name expected)
    number_of_elements = size(faces_oriented)[1]
    F_raw = Matrix{G}(undef, number_of_elements, number_of_elements)
    F_smooth = Matrix{G}(undef, number_of_elements, number_of_elements)
    return ViewFactorDomain3D{G, P}(points, faces_oriented, Ndims,
                                superFaces, F_raw, F_smooth, 
                                spectral_mode, n_bins,
                                nothing, nothing, nothing,
                                nothing, nothing,            # Q, T
                                uniform_epsilon, true)
end
    
"""
    (domain::ViewFactorDomain3D)(; parallel=true, verbose=true)

Compute the analytical view factors between all elements of the enclosure and store
them in `domain.F_raw`. They depend on the geometry only, so one computation serves
every spectral bin.

# Keyword arguments
- `parallel`: compute the view factors on the threads of the session.
- `verbose`: print progress.

# Example
```julia
domain()
solveEquilibrium!(domain, domain.F_raw)
```
"""
function (vfd::ViewFactorDomain3D{G})(; parallel::Bool=true, verbose::Bool=true) where {G}

    # Calculate view factors (wavelength-independent!)
    verbose && println("Computing view factors (geometry only, wavelength-independent)...")
    F_raw = enclosureViewFactors3D(vfd, parallel)
    
    vfd.F_raw = F_raw
    vfd.F_smooth = Matrix{G}(undef, 2, 2)

    return nothing
end