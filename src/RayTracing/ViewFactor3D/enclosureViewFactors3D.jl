"""
    check_convex(vfd)

Raise an error if the enclosure is not convex: if any corner lies behind any of the faces.
Surfaces could then block each other's view, which the analytical view factors ignore.

The row sums of the view factors do not show this reliably. A surface behind the plane of
another counts as negative, and in a closed enclosure this can cancel in the sums.
"""
function check_convex(vfd::ViewFactorDomain3D{G}) where {G}
    corners = reduce(vcat, [face.vertices for face in vfd.facesMesh])
    # the longest side of the box around the enclosure
    longest = maximum(1:3) do k
        return maximum(c[k] for c in corners) - minimum(c[k] for c in corners)
    end
    # wide enough for flat walls whose corners were rounded to single precision
    tolerance = longest * 1e-6
    for (i, face) in enumerate(vfd.facesMesh)
        origin = face.vertices[1]
        inward = face.inwardNormal
        for corner in corners
            distance = sum(inward[k] * (corner[k] - origin[k]) for k in 1:3)
            if distance < -tolerance
                error("a corner of the geometry lies " *
                      "$(round(Float64(-distance); sigdigits = 3)) behind face $i. The " *
                      "analytical view factors need a convex enclosure, where no surface " *
                      "blocks another. Use RayTracingDomain3D_surfaces for other shapes.")
            end
        end
    end
    return nothing
end

function enclosureViewFactors3D(vfd::ViewFactorDomain3D{G}, parallel::Bool) where {G}
    check_convex(vfd)

    elements = 0
    for superface in vfd.facesMesh
        for subface in superface.subFaces
            elements += 1
        end
    end

    # View factors and vertex matrices in the domain's element type G, so the
    # analytical evaluation and the row normalisation run in that precision
    F_raw        = zeros(G, elements, elements)
    faces        = Vector{Matrix{G}}(undef, elements)

    # ---- Pass 1: faces vertices --------------------------------
    k = 0
    for superface in vfd.facesMesh
        for subface in superface.subFaces
            k += 1
            verts  = subface.vertices
            face   = Matrix{G}(undef, length(verts), 3)
            for v in eachindex(verts)
                face[v, :] = verts[v]
            end
            faces[k] = face
        end
    end

    # ---- Pass 2: upper triangle -------------------------------
    fillRow! = function (i)
        face1 = faces[i]
        for j in (i + 1):elements
            # check_convex covers the planes of the whole enclosure
            v1, v2, A1, A2 = viewFactor3D(face1, faces[j]; check_planes = false)
            F_raw[i, j] = v1
            F_raw[j, i] = v2
        end
    end

    if parallel
        # Row i costs (elements - i), so a plain @threads split is badly
        # unbalanced. Pairing i with (elements + 1 - i) makes the work per
        # task roughly constant.
        npair = cld(elements, 2)
        @threads for p in 1:npair
            fillRow!(p)
            q = elements + 1 - p
            q > p && fillRow!(q)
        end
    else
        for i in 1:elements
            fillRow!(i)
        end
    end

    # ---- Pass 3: check and normalize the rows -----------------
    # The rows of a closed, convex enclosure sum to 1 up to rounding. The normalization
    # removes the rounding, and must not hide anything larger. The rounding is largest
    # between surfaces that are almost parallel
    if !all(isfinite, F_raw)
        i, j = Tuple(findfirst(!isfinite, F_raw))
        error("the view factor from element $i to element $j is not finite. Check the " *
              "coordinates of the enclosure.")
    end
    row_sums = sum(F_raw, dims=2)
    deviation, worst = findmax(abs.(row_sums .- 1))
    if deviation > 1e-4
        error("the view factors from element $(worst[1]) sum to " *
              "$(round(Float64(row_sums[worst]); sigdigits = 5)) instead of 1, which is " *
              "more than rounding. Check the coordinates of the enclosure, or give them " *
              "in higher precision, such as BigFloat.")
    end
    return F_raw ./ row_sums
end