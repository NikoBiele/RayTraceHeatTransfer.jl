"""
    elementFaces(domain)

The subfaces of `domain` in global element order: element `k` is row and column
`k` of the exchange factor matrix, and entry `k` of the solution vectors.

This ordering is the single definition used by the solver write-back and by the
plotting extension. Anything that indexes elements by position should obtain
that position from here rather than re-deriving it.
"""
elementFaces(domain) = [sf for f in domain.facesMesh for sf in f.subFaces]

"""
    elementParents(domain)

For every element in global order, the row of the input it came from.

For a 3D domain that is the face of each element, in the same order as
[`elementFaces`](@ref). For a 2D domain built from tables it is the wall of each
wall element, followed by the cell of each element of the medium.
"""
function elementParents(domain::D) where D<:SurfaceDomain3D
    return [i for (i, f) in enumerate(domain.facesMesh) for _ in f.subFaces]
end

function elementParents(domain::RayTracingDomain2D)
    domain.parents === nothing &&
        error("elementParents needs a 2D domain built from tables (points, cells, " *
              "walls); this one was built from regions")
    return domain.parents
end