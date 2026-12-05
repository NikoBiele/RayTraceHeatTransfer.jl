# Neighbour candidates for stepping a ray from cell to cell. For every open edge
# of every cell, the cells that share a point with that edge are listed, the cell
# across the edge first. A ray leaving through the edge is looked for among them,
# and the search over the whole domain is only the fallback.

# The cell containing `point`, among the candidates of edge `k` of cell `c`;
# 0 when none of them contains it
@inline function nextCell(neighbours::CellNeighbours{G}, c::Integer, k::Integer,
                          point::Point2{G}) where {G}
    e = 4 * (c - 1) + k
    @inbounds for i in neighbours.start[e]:(neighbours.start[e + 1] - 1)
        candidate = neighbours.candidates[i]
        if pointInPolygonFast2D(point, neighbours.cells[candidate])
            return Int(candidate)
        end
    end
    return 0
end

function buildCellNeighbours(domain::RayTracingDomain2D)
    return buildCellNeighbours(domain.fine_mesh, domain.volume_mapping)
end

function buildCellNeighbours(fine_mesh::Vector{Vector{PolyVolume2D{G}}},
                             volume_mapping) where {G}
    # ---- one flat list of cells, in the order of the volume numbers --------------
    n_cells = sum(length, fine_mesh)
    cells = Vector{PolyVolume2D{G}}(undef, n_cells)
    region = Vector{Int32}(undef, n_cells)
    index = Vector{Int32}(undef, n_cells)
    offset = zeros(Int, length(fine_mesh))
    c = 0
    for (r, list) in enumerate(fine_mesh)
        offset[r] = c
        for (i, cell) in enumerate(list)
            c += 1
            cells[c] = cell
            region[c] = r
            index[c] = i
            volume_mapping[(r, i)] == c ||
                error("the cells are not numbered in the order of the regions")
        end
    end

    # ---- the cells at every point --------------------------------------------------
    # points of different cells that coincide agree to rounding only, so they are
    # matched on a lattice far finer than any cell. Two coinciding points can fall
    # on different sides of a lattice line; that costs a candidate, which the
    # fallback search replaces, and never a wrong cell.
    lo_x = hi_x = cells[1].vertices[1][1]
    lo_y = hi_y = cells[1].vertices[1][2]
    for cell in cells, v in cell.vertices
        lo_x = min(lo_x, v[1])
        hi_x = max(hi_x, v[1])
        lo_y = min(lo_y, v[2])
        hi_y = max(hi_y, v[2])
    end
    lattice = G(1e-9) * max(hi_x - lo_x, hi_y - lo_y)
    point_key(v) = (round(Int64, v[1] / lattice), round(Int64, v[2] / lattice))

    at_point = Dict{Tuple{Int64,Int64}, Vector{Int32}}()
    for c in 1:n_cells, v in cells[c].vertices
        push!(get!(() -> Int32[], at_point, point_key(v)), Int32(c))
    end

    # ---- candidates of every open edge ------------------------------------------------
    start = Vector{Int32}(undef, 4 * n_cells + 1)
    candidates = Int32[]
    for c in 1:n_cells
        cell = cells[c]
        n = length(cell.vertices)
        for k in 1:4
            first_candidate = length(candidates) + 1
            start[4 * (c - 1) + k] = first_candidate
            if k > n || cell.solidWalls[k]
                continue                      # no such edge, or a wall: nothing beyond it
            end
            at_a = at_point[point_key(cell.vertices[k])]
            at_b = at_point[point_key(cell.vertices[mod1(k + 1, n)])]
            # the cell across the edge has both of its points: it is tried first
            for other in at_a
                if other != c && other in at_b
                    push!(candidates, other)
                end
            end
            # then the cells that touch the edge at one of its points
            for list in (at_a, at_b), other in list
                if other != c && !(other in view(candidates, first_candidate:length(candidates)))
                    push!(candidates, other)
                end
            end
        end
    end
    start[end] = length(candidates) + 1

    return CellNeighbours{G}(cells, region, index, offset, start, candidates)
end