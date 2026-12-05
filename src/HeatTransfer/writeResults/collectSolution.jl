# The heat sources and temperatures of the last solve as vectors in global element
# order: walls first, then cells, which is the order of the rows and columns of the
# exchange factors. They are read from the elements the solvers wrote them to, so
# the vectors and the element fields cannot differ.

# 2D: the order is that of the surface and volume mappings
function collectSolution!(domain::RayTracingDomain2D)
    n_surfaces = length(domain.surface_mapping)
    n_elements = n_surfaces
    if !domain.surfaces_only
        n_elements += length(domain.volume_mapping)
    end
    Q = zeros(n_elements)
    T = zeros(n_elements)
    for ((region, cell, wall), s) in domain.surface_mapping
        element = domain.fine_mesh[region][cell]
        Q[s] = element.q_w[wall]
        T[s] = element.T_w[wall]
    end
    if !domain.surfaces_only
        for ((region, cell), v) in domain.volume_mapping
            element = domain.fine_mesh[region][cell]
            Q[n_surfaces + v] = element.q_g
            T[n_surfaces + v] = element.T_g
        end
    end
    domain.Q = Q
    domain.T = T
    return nothing
end

# 3D: the order is that of elementFaces
function collectSolution!(domain::SurfaceDomain3D{G, P}) where {G, P}
    elements = elementFaces(domain)
    domain.Q = G[element.q_w for element in elements]
    domain.T = G[element.T_w for element in elements]
    return nothing
end