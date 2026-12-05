# ---- directional (angular) model and element-level descriptors --------------
# Functions operating on these live in HeatTransfer/directional/DirectionalModels.jl.

"""
    AngularBins(n_azimuth, n_polar)

Angular discretisation of a 2D (projected 3D) domain: `n_azimuth` uniform bins
in the in-plane azimuth φ ∈ [−π, π) times `n_polar` uniform bins in the
out-of-plane direction cosine |μ_z| ∈ [0, 1] (±z folded), so all bins have equal
solid angle. `n_azimuth` must be even, so that every bin has a reversed bin;
a multiple of 4 puts bin edges on the tangents of axis-aligned walls.
"""
struct AngularBins <: AbstractDirectionalModel
    n_azimuth::Int
    n_polar::Int
end

"Isotropic scattering (the default for volumes)."
struct IsotropicScattering <: AbstractPhaseFunction end

"""
    HenyeyGreenstein(g)

Henyey–Greenstein phase function with asymmetry factor −1 < g < 1.
"""
struct HenyeyGreenstein <: AbstractPhaseFunction
    g::Float64
    function HenyeyGreenstein(g::Real)
        -1 < g < 1 || error("HenyeyGreenstein: asymmetry factor must satisfy −1 < g < 1, got $g")
        return new(Float64(g))
    end
end

"""
    TabulatedScattering(table)

User-supplied redistribution table Φ[b, b′] (incident bin b → outgoing bin b′)
at the domain's angular resolution; rows must sum to 1 and columns must sum to 1.
"""
struct TabulatedScattering <: AbstractPhaseFunction
    table::Matrix{Float64}
end

"Diffuse (Lambertian) reflection (the default for walls)."
struct DiffuseReflection <: AbstractWallReflection end

"""
    SpecularReflection(specularity = 1.0)

Fraction `specularity` of the reflected power is mirrored about the wall
normal, the rest is reflected diffusely; 0 ≤ specularity ≤ 1.
"""
struct SpecularReflection <: AbstractWallReflection
    specularity::Float64
    function SpecularReflection(specularity::Real = 1.0)
        0 <= specularity <= 1 || error("SpecularReflection: specularity must lie in [0, 1], got $specularity")
        return new(Float64(specularity))
    end
end

"""
    TabulatedReflection(table)

User-supplied wall redistribution table Φ[b, b′] at the domain's angular
resolution; rows must sum to 1 and the table must satisfy detailed balance
against the wall's Lambertian emission shares (see `check_redistribution_table`).
"""
struct TabulatedReflection <: AbstractWallReflection
    table::Matrix{Float64}
end

# Define a custom PolyVolume2D type
mutable struct PolyVolume2D{G}

    # geometric variables, fixed types, no uncertainty (unchanged)
    vertices::Vector{Point2{G}}
    solidWalls::Vector{Bool}
    midPoint::Point2{G}
    wallMidPoints::Vector{Point2{G}}
    inwardNormals::Vector{Point2{G}}
    volume::G
    area::Vector{G}
    subVolumes::Vector{PolyVolume2D{G}} # not fixed

    # boundary properties (unchanged)
    epsilon::Vector{Union{G, Vector{G}}} # spectral emissivity
    # per wall: how reflected power is redistributed over direction bins -
    # one descriptor (all spectral bins) or a vector with one per spectral bin
    reflection::Vector{Union{AbstractWallReflection, Vector{<:AbstractWallReflection}}}

    # UPDATED: local gas extinction properties - now Union for spectral support
    kappa_g::Union{G, Vector{G}}     # absorption coefficient [m^-1] - scalar (grey) or vector (spectral)
    sigma_s_g::Union{G, Vector{G}}   # scattering coefficient [m^-1] - scalar (grey) or vector (spectral)
    # how scattered power is redistributed over direction bins -
    # one descriptor (all spectral bins) or a vector with one per spectral bin
    phase::Union{AbstractPhaseFunction, Vector{<:AbstractPhaseFunction}}
    
    # UPDATED: state variables (volume) - now Union for spectral support
    j_g::Union{G, Vector{G}}         # outgoing power [W]
    g_a_g::Union{G, Vector{G}}       # incident absorbed power [W]
    e_g::Union{G, Vector{G}}         # emissive power [W]
    r_g::Union{G, Vector{G}}         # reflected power [W]
    g_g::Union{G, Vector{G}}         # incident power [W]
    i_g::Union{G, Vector{G}}         # total intensity [W*m^(-2)*sr^(-1)]
    q_in_g::G      # input source terms [W]
    q_g::G         # source terms [W]
    T_in_g::G      # input temperatures [K]
    T_g::G         # temperatures [K]

    # UPDATED: state variables (walls) - Vector of Union for wall × spectral support
    j_w::Vector{Union{G, Vector{G}}}     # vector of outgoing power [W] - each wall can be grey or spectral
    g_a_w::Vector{Union{G, Vector{G}}}   # vector of incident absorbed power [W]
    e_w::Vector{Union{G, Vector{G}}}     # vector of emissive power [W]
    r_w::Vector{Union{G, Vector{G}}}     # vector of reflected power [W]
    g_w::Vector{Union{G, Vector{G}}}     # vector of incident power [W]
    i_w::Vector{Union{G, Vector{G}}}     # vector of total intensity [W*m^(-2)*sr^(-1)]
    q_in_w::Vector{G}  # vector of input source terms [W]
    q_w::Vector{G}     # vector of source terms [W]
    T_in_w::Vector{G}  # vector of input temperatures [K]
    T_w::Vector{G}     # vector of temperatures [K]
end

# Neighbour candidates for stepping a ray from cell to cell (see cellNeighbours.jl)
struct CellNeighbours{G}
    cells::Vector{PolyVolume2D{G}}   # every cell, in the order of the volume numbers
    region::Vector{Int32}            # the region of every cell
    index::Vector{Int32}             # the number of every cell within its region
    offset::Vector{Int}              # offset[region] + index is the volume number
    start::Vector{Int32}             # candidates of edge k of cell c are
    candidates::Vector{Int32}        #   candidates[start[4(c-1)+k] : start[4(c-1)+k+1]-1]
end

struct GridCell2D{G,P}
    face_indices::Vector{P}
    bounds::Tuple{Point2{G}, Point2{G}}  # min and max points
end

struct SpatialGrid{G,P}
    cells::Matrix{GridCell2D{G,P}}
    cell_size::Point2{G}
    min_point::Point2{G}
    max_point::Point2{G}
    dims::Tuple{P,P}
end

mutable struct IntermediateMesh2D{VPF,VVPF,MT,GRID}
    coarse_mesh::VPF
    fine_mesh::VVPF
    coarse_grid::GRID  
    fine_grids::Vector{GRID}
    
    # UPDATED: Exchange factor matrices - Union for spectral support
    F_raw::Union{MT, Vector{MT}}              # Single matrix (grey) or vector of matrices (spectral)
    F_smooth::Union{MT, Vector{MT}}           # Single matrix (grey) or vector of matrices (spectral)
end

# Bounding box for fast rejection tests
struct BoundingBox2D{G}
    min_x::G
    max_x::G
    min_y::G
    max_y::G
end

# Uniform grid for O(1) spatial queries
struct UniformGrid{G}
    cells::Matrix{Vector{Int}}  # Grid cells containing face indices
    cell_size::G               # Size of each grid cell
    origin::Point2{G}          # Bottom-left corner of grid
    inv_cell_size::G          # Precomputed 1/cell_size for fast division
    nx::Int                   # Number of cells in x direction
    ny::Int                   # Number of cells in y direction
end

# Geometric ray paths recorded once, from which exchange factors follow for
# any absorption coefficients (see exchangeFactors!). Flat CSR layout:
# segments of ray r are seg_cell[ray_start[r]:ray_start[r+1]-1] with lengths
# seg_len[...]; the ray was emitted by global element ray_emitter[r] with
# in-plane direction ray_dir[r] and ended on global surface ray_end[r]
# (0 if it escaped). Cell indices are global volume indices
# (num_surfaces + volume index). Lengths are Float32: 1e-7 relative is far
# below Monte-Carlo noise.
struct RayPathStore
    seg_cell::Vector{Int32}
    seg_len::Vector{Float32}
    ray_start::Vector{Int}            # length n_rays + 1
    ray_emitter::Vector{Int32}
    ray_end::Vector{Int32}
    ray_dir::Vector{Point2{Float32}}
    num_surfaces::Int
    num_volumes::Int
    rays_per_emitter::Int
end

"""
    RayTracingDomain2D(faces, Ndiv; verbose=true, surfaces_only=false,
                       acceleration=true)

A meshed 2D domain of participating medium and walls: the object that is traced,
smoothed and solved.

# Arguments
- `faces`: a vector of [`PolyVolume2D`](@ref) regions with their properties and
  boundary conditions set. The domain works on a copy, so `faces` can be reused.
- `Ndiv`: a vector with one tuple of two integers per region, the number of cells
  along its first wall and along the adjacent direction. A triangle takes two
  equal numbers.

# Keyword arguments
- `verbose`: print progress.
- `surfaces_only`: the medium does not take part; only the walls exchange.
- `acceleration`: build the spatial acceleration structures for ray tracing. With
  `false` the domain holds the geometry only (cells, walls, areas, mappings) and
  cannot be traced.

# Workflow
```julia
domain = RayTracingDomain2D([face], [(11, 11)])   # mesh
domain(10^7; method = :exchange)                   # trace the exchange factors
smooth!(domain)                                    # enforce reciprocity
solveEquilibrium!(domain, domain.F_smooth)         # solve
T_gas = [cell.T_g for cell in domain.fine_mesh[1]] # read the solution
```

A spectral domain also needs `domain.spectral_model` set before the solve (see
[`PlanckBands`](@ref), [`ConstantWeights`](@ref), [`adaptiveSpectralBins`](@ref)),
and a directional one `domain.directional_model` before the trace (see
[`AngularBins`](@ref)).

# Fields
Elements are numbered globally with the walls first, then the cells of the medium.

- `coarse_mesh`: the regions the domain was built from.
- `fine_mesh`: the cells, `fine_mesh[r][c]` for cell `c` of region `r`; each is a
  [`PolyVolume2D`](@ref) that carries the solution.
- `surface_mapping`, `volume_mapping`: from `(region, cell, wall)` and
  `(region, cell)` to the wall and cell numbers.
- `n_wall_elements`, `n_volume_elements`: the number of wall elements and of
  cells. In a vector in global order the walls are entries `1:n_wall_elements`
  and the cells are the entries after them. A surfaces-only domain is solved on
  its wall elements alone.
- `surface_areas`, `volumes`: wall lengths [m] and cell areas [m²], in that order.
- `F_raw`, `F_smooth`: the traced and the smoothed exchange factors: one matrix for
  a grey domain, a vector with one matrix per bin for a spectral one.
- `G_raw`, `G_smooth`: the angular exchange factors of a directional domain, one
  matrix per direction bin.
- `spectral_mode`: `:grey`, `:spectral_uniform` (properties equal in every bin) or
  `:spectral_variable`, detected from the regions.
- `n_spectral_bins`, `spectral_model`, `directional_model`: the spectral and
  directional setup.
- `J`: the power [W] leaving every element in the last solve, with the layout of
  the exchange factors.
- `Q`, `T`: the heat source [W] and the temperature [K] of every element in the
  last solve, as vectors in the order of the rows of the exchange factors: walls
  first, then cells. `Q` is emission minus absorption, the heat that must be
  supplied to the element to hold it steady, so `sum(Q)` is zero in a closed
  problem.
- `energy_error`: the relative energy conservation error of the last solve, per
  bin for a spectral domain.
- `trace_method`, `ray_counts`: the tracer of the last trace and the rays cast
  from every element.
- `path_store`: the recorded ray paths of a `:pathlength` trace.

The remaining fields are caches and acceleration structures for the tracer.
"""
mutable struct RayTracingDomain2D{VPF,VVPF,MT,VT,DIII,DII,GRID}
    # Original fields (matching your exact RayTracingMesh structure)
    coarse_mesh::VPF
    fine_mesh::VVPF
    coarse_grid::GRID
    fine_grids::Vector{GRID}
    F_raw::Union{AbstractMatrix, SparseMatrixCSC{Float64, Int64}, Vector{SparseMatrixCSC{Float64, Int64}},
            Vector{AbstractMatrix}, Vector{AbstractMatrix{Float64}}, Vector{Matrix{Float64}}}              # UPDATED: Union for spectral support
    F_smooth::Union{AbstractMatrix, SparseMatrixCSC{Float64, Int64}, Vector{SparseMatrixCSC{Float64, Int64}},
            Vector{AbstractMatrix}, Vector{AbstractMatrix{Float64}}, Vector{Matrix{Float64}}}           # UPDATED: Union for spectral support
    surface_areas::VT
    volumes::VT
    surface_mapping::DIII
    volume_mapping::DII
    # the number of wall elements and of cells. Elements are numbered with the walls
    # first, so the cells are the elements from n_wall_elements + 1 on.
    n_wall_elements::Int
    n_volume_elements::Int
    
    # NEW: Spectral metadata
    spectral_mode::Symbol        # :grey, :spectral_uniform, :spectral_variable
    n_spectral_bins::Int        # Number of spectral bins (1 for grey)

    spectral_model::Union{Nothing, AbstractSpectralModel}  # how emission is divided over bins (PlanckBands, ConstantWeights, ...)
    path_store::Union{Nothing, RayPathStore}   # recorded geometric ray paths (method = :pathlength)
    directional_model::Union{Nothing, AbstractDirectionalModel}  # angular bins; nothing = diffuse walls, isotropic scattering
    # angular exchange factors, one sparse N×N matrix per direction bin: G_raw[a][i, j] is the
    # fraction of i's emission first interacting at j while travelling in bin a, so that
    # sum(G_raw) == F_raw. Grey: G_raw[a]; spectral: G_raw[k][a] for spectral bin k.
    G_raw::Union{Nothing, Vector{SparseMatrixCSC{Float64, Int64}}, Vector{Vector{SparseMatrixCSC{Float64, Int64}}}}
    G_smooth::Union{Nothing, Vector{SparseMatrixCSC{Float64, Int64}}, Vector{Vector{SparseMatrixCSC{Float64, Int64}}}}
    # solution of the last solve, in global element order, with the layout of the exchange
    # factors it pairs with: power [W] leaving each element
    #   grey                 J[i]            (pairs with F)
    #   spectral             J[k][i]         (pairs with F[k])
    #   grey directional     J[i, b]         (pairs with G[b]; sum over b is the grey J)
    #   spectral directional J[k][i, b]      (pairs with G[k][b])
    J::Union{Nothing, Vector{Float64}, Vector{Vector{Float64}}, Matrix{Float64}, Vector{Matrix{Float64}}}
    # heat source [W] and temperature [K] of every element after the last solve, in
    # global element order. Q is emission minus absorption, summed over the spectrum:
    # the heat that must be supplied to the element to hold it steady.
    Q::Union{Nothing, Vector{Float64}}
    T::Union{Nothing, Vector{Float64}}
    surfaces_only::Bool         # indicates if the mesh includes volumes
    uniform_across_bin::Vector{Float64} # vector of uniform extinction (-1.0 where nonuniform)
    # Optimized cache structures (existing)
    coarse_face_cache::Vector{PolyVolume2D}  # Flattened for direct indexing
    fine_face_cache::Vector{Vector{PolyVolume2D}}  # Pre-allocated fine faces
    
    # Pre-computed geometric data for faster access
    coarse_wall_normals::Vector{Vector{Point2}}  # Inward normals per face
    coarse_wall_midpoints::Vector{Vector{Point2}}  # Wall midpoints per face
    fine_wall_normals::Vector{Vector{Vector{Point2}}}  # Fine mesh normals
    fine_wall_midpoints::Vector{Vector{Vector{Point2}}}  # Fine mesh wall midpoints
    
    # Spatial acceleration structures (existing)
    coarse_bounding_boxes::Vector{Tuple{Point2, Point2}}  # (min, max) per coarse face
    fine_bounding_boxes::Vector{Vector{Tuple{Point2, Point2}}}  # Bounding boxes for fine faces
    
    # Optimized spatial acceleration structures
    coarse_grid_opt::Union{Nothing, UniformGrid}
    coarse_bboxes_opt::Union{Nothing, Vector{<:BoundingBox2D}}
    fine_grids_opt::Union{Nothing, Vector{<:UniformGrid}}
    fine_bboxes_opt::Union{Nothing, Vector{<:Vector{<:BoundingBox2D}}}

    # automatic calculation of global energy conservation error
    energy_error::Union{Nothing, G, Vector{G}} where {G}

    # tracer of the last trace (:none before any trace, else :exchange, :direct or
    # :pathlength)
    trace_method::Symbol

    # rays cast from each emitter in the last :exchange or :pathlength trace, in
    # global element order (walls first, then gas cells); empty before any such
    # trace. The maximum-likelihood smoother weights each row by its count.
    ray_counts::Vector{Int}

    # the tables a domain was built from (points, cells and walls, with the cells
    # as oriented), and for every element in global order the row it came from: the
    # wall row for a wall element, the cell row for a cell element. `nothing` for a
    # domain built from PolyVolume2D regions.
    points::Union{Nothing, AbstractMatrix}
    cells::Union{Nothing, AbstractMatrix}
    walls::Union{Nothing, AbstractMatrix}
    parents::Union{Nothing, Vector{Int}}

    # neighbour candidates of every cell edge, for stepping rays from cell to cell;
    # built together with the spatial acceleration, `nothing` without it
    neighbours::Union{Nothing, CellNeighbours}
end

mutable struct PolyFace3D{G}

    # geometric variables (unchanged)
    vertices::Union{Nothing, Vector{Point3{G}}}
    midPoint::Union{Nothing, Point3{G}}
    inwardNormal::Union{Nothing, Point3{G}}
    area::Union{Nothing, G}
    subFaces::Union{Nothing, Vector{PolyFace3D{G}}}

    # UPDATED: emissivity - now Union for spectral support
    epsilon::Union{Nothing, G, Vector{G}}  # scalar (grey) or vector (spectral)

    # UPDATED: state variables - spectral quantities are vectors, physical quantities are scalars
    j_w::Union{Nothing, G, Vector{G}}     # outgoing power [W] - spectral
    g_a_w::Union{Nothing, G, Vector{G}}   # incident absorbed power [W] - spectral
    e_w::Union{Nothing, G, Vector{G}}     # emissive power [W] - spectral
    r_w::Union{Nothing, G, Vector{G}}     # reflected power [W] - spectral
    g_w::Union{Nothing, G, Vector{G}}     # incident power [W] - spectral
    i_w::Union{Nothing, G, Vector{G}}     # total intensity [W*m^(-2)*sr^(-1)] - spectral
    q_in_w::Union{Nothing, G}          # input source term [W] - scalar (total)
    q_w::Union{Nothing, G}                # source term [W] - scalar (total)
    T_in_w::Union{Nothing, G}          # input temperature [K] - scalar
    T_w::Union{Nothing, G}                # temperature [K] - scalar (physical quantity)
end

"""
    ViewFactorDomain3D(points, faces, Ndims, q_in_w, T_in_w, epsilon)

A 3D enclosure of surfaces without a participating medium, whose exchange factors
are analytical view factors (see [`viewFactor3D`](@ref)). The view factors take no
account of surfaces blocking each other, so the enclosure must be convex; use
[`RayTracingDomain3D_surfaces`](@ref) otherwise. They are computed in the
floating-point type of `points`, so a `BigFloat` enclosure is solved in that
precision.

# Arguments
- `points`: the vertices, a matrix with one row of three coordinates per point.
- `faces`: the planar faces, a matrix of point numbers with one row per face. A
  row of four different points is a quadrilateral; a row with three different
  points is a triangle. The constructor orients the faces consistently.
- `Ndims`: the number of divisions along every edge of a face, which meshes each
  face into elements.
- `q_in_w`, `T_in_w`: the boundary condition of every face. A temperature [K] in
  `T_in_w` prescribes it; a negative value (`-1`) leaves it unknown, and `q_in_w`
  then prescribes the heat source [W] of the face, shared among its elements by
  area.
- `epsilon`: the emissivity of every face: a number for a grey enclosure, or a
  vector with one entry per spectral bin.

# Workflow
```julia
domain = ViewFactorDomain3D(points, faces, 10, q_in_w, T_in_w, epsilon)
domain()                                    # compute the view factors
solveEquilibrium!(domain, domain.F_raw)     # solve
T = [element.T_w for element in elementFaces(domain)]
```

Analytical view factors satisfy reciprocity to rounding, so there is no smoothing
step and the solve takes `domain.F_raw`. A spectral enclosure also needs
`domain.spectral_model` set before the solve.

# Fields
- `points`, `faces`, `Ndims`: the input geometry, with the faces as oriented.
- `facesMesh`: the faces, each a [`PolyFace3D`](@ref) whose `subFaces` are its
  elements and carry the solution; [`elementFaces`](@ref) lists all elements in
  global order.
- `F_raw`: the view factors. They depend on the geometry only, so one matrix
  serves every spectral bin.
- `spectral_mode`, `n_spectral_bins`, `spectral_model`: the spectral setup.
- `J`: the power [W] leaving every element in the last solve, per bin for a
  spectral enclosure.
- `Q`, `T`: the heat source [W] and the temperature [K] of every element in the
  last solve, as vectors in the order of [`elementFaces`](@ref). `Q` is emission
  minus absorption, the heat that must be supplied to the element to hold it
  steady, so `sum(Q)` is zero in a closed enclosure.
- `energy_error`: the relative energy conservation error of the last solve.
"""
mutable struct ViewFactorDomain3D{G,P<:Integer} <: SurfaceDomain3D{G,P}
    points::AbstractMatrix
    faces::AbstractMatrix
    Ndims::P
    facesMesh::Vector{PolyFace3D{G}}
    F_raw::AbstractMatrix
    F_smooth::AbstractMatrix  # View factors (wavelength-independent!)
    
    # NEW: Spectral metadata
    spectral_mode::Symbol        # :grey or :spectral
    n_spectral_bins::Int        # Number of spectral bins (1 for grey)
    spectral_model::Union{Nothing, AbstractSpectralModel}  # how emission is divided over bins
    energy_error::Union{Nothing, G, Vector{G}}
    J::Union{Nothing, Vector{G}, Vector{Vector{G}}}   # solution of the last solve: J[i] (grey) or J[k][i] (spectral), power [W] leaving each subface
    # heat source [W] and temperature [K] of every element after the last solve, in
    # global element order. Q is emission minus absorption, summed over the spectrum:
    # the heat that must be supplied to the element to hold it steady.
    Q::Union{Nothing, Vector{G}}
    T::Union{Nothing, Vector{G}}
    uniform_epsilon::Bool        # Whether to use uniform epsilon solver
    surfaces_only::Bool         # dummy, always true, used for dispatch
end

"""
    RayRecorder(ids; bin = 1, nt = Threads.nthreads())

Collects the rays that chosen elements emit during an `:exchange` trace of a 2D
domain, for plotting.

# Arguments
- `ids`: the global numbers of the elements whose rays are recorded; wall elements
  come first, then cells.
- `bin`: the spectral bin whose rays are recorded.
- `nt`: the number of threads of the trace. The default fits a trace that runs on
  all threads.

Pass the recorder to the trace as `rec`. Afterwards [`collect_rays`](@ref) returns
what was recorded: for every ray the point it was emitted from, and the point of
its first interaction, in the medium or at a wall.

# Example
    recorder = RayRecorder([1, 2])
    domain(100_000; method = :exchange, rec = recorder)
    origins, endpoints = collect_rays(recorder)
"""
struct RayRecorder{P}
    ids::Vector{P}
    bin::P
    origins::Vector{Vector{Point2{Float64}}}
    endpoints::Vector{Vector{Point2{Float64}}}
end

# ---------- macro-surface grouping ----------
struct MacroSurface
    normal::Tuple{Float64,Float64}   # unit inward normal (orientation matters)
    offset::Float64                  # n . x for points on the line
    weight::Float64                  # summed element areas
    endpoints::Vector{NTuple{2,Float64}}   # element endpoints (for tests)
    element_ids::Vector{Int}         # global exchange-matrix indices
end

###################################################

"""
Intersection primitive. Every subface is triangulated for intersection;
a quad becomes two of these, both carrying the same `element`.
Edges precomputed for Möller–Trumbore.
"""
struct Tri3D{T<:AbstractFloat}
    a::Point3{T}
    ab::Vec3{T}
    ac::Vec3{T}
    element::Int32          # row/column index in F
end

"""
One radiative element, flattened. This is a row of F.
Triangles store v[4] == v[3].
"""
struct Facet3D{T<:AbstractFloat}
    v::SVector{4,Point3{T}}
    nv::Int8                # 3 or 4
    inwardNormal::Vec3{T}         # unit, into the enclosure
    e1::Vec3{T}             # tangent frame for cosine-weighted emission
    e2::Vec3{T}
    centroid::Point3{T}
    area::T
    tri_split::T            # area fraction of first triangle (quad sampling)
    parent::Int32           # index into facesMesh
end

struct BVHNode{T<:AbstractFloat}
    bmin::Point3{T}
    bmax::Point3{T}
    left::Int32             # left child; right is left+1. <0 marks a leaf
    first::Int32            # first primitive in `order` (leaves only)
    count::Int32
end

struct BVH{T<:AbstractFloat}
    nodes::Vector{BVHNode{T}}
    order::Vector{Int32}    # permutation into domain.tris
end

"""
    RayTracingDomain3D_surfaces(points, faces, Ndims, q_in_w, T_in_w, epsilon;
                                planarity_tol=1e-8)

A 3D enclosure of surfaces without a participating medium, whose exchange factors
are found by ray tracing. Unlike [`ViewFactorDomain3D`](@ref) it handles enclosures
that are not convex, where surfaces block each other.

# Arguments
- `points`: the vertices, a matrix with one row of three coordinates per point.
- `faces`: the planar faces, a matrix of point numbers with one row per face. A
  row of four different points is a quadrilateral; a row with three different
  points is a triangle. The constructor orients the faces consistently.
- `Ndims`: the number of divisions along every edge of a face, which meshes each
  face into elements.
- `q_in_w`, `T_in_w`: the boundary condition of every face. A temperature [K] in
  `T_in_w` prescribes it; a negative value (`-1`) leaves it unknown, and `q_in_w`
  then prescribes the heat source [W] of the face, shared among its elements by
  area.
- `epsilon`: the emissivity of every face: a number for a grey enclosure, or a
  vector with one entry per spectral bin.

# Keyword arguments
- `planarity_tol`: the tolerance of the check that every face is planar.

# Workflow
```julia
domain = RayTracingDomain3D_surfaces(points, faces, 10, q_in_w, T_in_w, epsilon)
domain(10^7)                                  # trace the exchange factors
smooth!(domain)                               # enforce reciprocity
solveEquilibrium!(domain, domain.F_smooth)    # solve
T = [element.T_w for element in elementFaces(domain)]
```

A spectral enclosure also needs `domain.spectral_model` set before the solve.

# Fields
- `points`, `faces`, `Ndims`: the input geometry, with the faces as oriented.
- `facesMesh`: the faces, each a [`PolyFace3D`](@ref) whose `subFaces` are its
  elements and carry the solution; [`elementFaces`](@ref) lists all elements in
  global order.
- `F_raw`, `F_smooth`: the traced and the smoothed exchange factors. They depend
  on the geometry only, so one matrix serves every spectral bin.
- `spectral_mode`, `n_spectral_bins`, `spectral_model`: the spectral setup.
- `J`: the power [W] leaving every element in the last solve, per bin for a
  spectral enclosure.
- `energy_error`: the relative energy conservation error of the last solve.
- `ray_counts`: the rays cast from every element in the last trace.

The remaining fields are caches for the tracer.
"""
mutable struct RayTracingDomain3D_surfaces{G,P<:Integer} <: SurfaceDomain3D{G,P}
    points::AbstractMatrix
    faces::AbstractMatrix
    Ndims::P
    facesMesh::Vector{PolyFace3D{G}}

    F_raw::AbstractMatrix           # sparse, wavelength-independent
    F_smooth::AbstractMatrix

    # derived cache, rebuilt by flatten!
    facets::Union{Nothing, Vector{Facet3D{G}}}
    tris::Union{Nothing, Vector{Tri3D{G}}}
    bvh::Union{Nothing, BVH{G}}
    flattened::Bool

    spectral_mode::Symbol
    n_spectral_bins::Int
    spectral_model::Union{Nothing, AbstractSpectralModel}  # how emission is divided over bins
    energy_error::Union{Nothing, G, Vector{G}}
    J::Union{Nothing, Vector{G}, Vector{Vector{G}}}   # solution of the last solve: J[i] (grey) or J[k][i] (spectral), power [W] leaving each subface
    # heat source [W] and temperature [K] of every element after the last solve, in
    # global element order. Q is emission minus absorption, summed over the spectrum:
    # the heat that must be supplied to the element to hold it steady.
    Q::Union{Nothing, Vector{G}}
    T::Union{Nothing, Vector{G}}
    uniform_epsilon::Bool
    surfaces_only::Bool             # always true; kept for compatibility

    # rays cast from each subface in the last trace, in global element order;
    # empty before any trace. The maximum-likelihood smoother weights each row
    # by its count.
    ray_counts::Vector{Int}
end

struct DomainPlot3D{P,S,D,F}
    plot::P
    selected::S
    describe::D
    elements::F
    parents::Vector{Int}
end