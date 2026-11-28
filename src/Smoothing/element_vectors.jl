"""
    get_w(domain; spectral_bin = 1)

Return the reciprocity weight of every element of `domain` as a vector.

The weight of a wall element is its area. The weight of a gas cell is four times its
extinction coefficient (absorption plus scattering) times its volume, taken in the
spectral bin `spectral_bin`. A 2D domain lists its wall elements first and its gas cells
after them, which is the order of the rows of the exchange factor matrix. A 3D surface
domain has wall elements only.

With `W = Diagonal(get_w(domain))`, reciprocity of the exchange factor matrix `F` reads
`W * F == F' * W`.

The weights can also guide the 2D `:exchange` tracer, so that every element emits rays
in proportion to its weight:

    domain(1_000_000; method = :exchange, ray_allocation = get_w(domain))

`ray_allocation` needs positive weights, so this fails for a domain with a transparent
gas cell, which has weight zero.
"""
function get_w(rtm::Union{RayTracingDomain2D,SurfaceDomain3D}; spectral_bin::Int=1)
    
    if typeof(rtm) <: RayTracingDomain2D
        # Extract surface areas, volumes, and local extinction for specific spectral bin
        w = zeros(length(rtm.surface_mapping)+length(rtm.volume_mapping))
        
        for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
            face = rtm.fine_mesh[coarse_idx][fine_idx]
            w[surface_idx] = face.area[wall_idx]
        end
        for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
            face = rtm.fine_mesh[coarse_idx][fine_idx]
            element_idx = length(rtm.surface_mapping) + volume_idx
            # Extract local extinction for specific spectral bin
            if isa(face.kappa_g, Vector)
                local_beta = face.kappa_g[spectral_bin] + face.sigma_s_g[spectral_bin]
            else
                local_beta = face.kappa_g + face.sigma_s_g
            end
            w[element_idx] = 4*local_beta*face.volume
        end
        return w
    elseif typeof(rtm) <: SurfaceDomain3D
        w = Float64[]
        for emitter_face in rtm.facesMesh
            for emitter_sub in emitter_face.subFaces
                push!(w, emitter_sub.area)
            end
        end
        return w
    else
        error("Unknown domain type $rtm.")
    end
end

function get_b(rtm::Union{RayTracingDomain2D,SurfaceDomain3D})

    if typeof(rtm) <: RayTracingDomain2D
        b_mat = Matrix{Float64}(undef, length(rtm.surface_mapping)+length(rtm.volume_mapping), rtm.n_spectral_bins)    
        for m in 1:rtm.n_spectral_bins
            for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
                face = rtm.fine_mesh[coarse_idx][fine_idx]
                b_mat[surface_idx,m] = 1 - face.epsilon[wall_idx][m]
            end
            for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
                face = rtm.fine_mesh[coarse_idx][fine_idx]
                element_idx = length(rtm.surface_mapping) + volume_idx
                β = face.sigma_s_g[m] + face.kappa_g[m]
                b_mat[element_idx,m] = β > 0 ? face.sigma_s_g[m] / β : 0.0   # transparent bin: no scattering
            end
        end
    elseif typeof(rtm) <: SurfaceDomain3D
        N_surfs = sum([length(superface.subFaces) for superface in rtm.facesMesh])
        b_mat = Matrix{Float64}(undef, N_surfs, rtm.n_spectral_bins)
        for m in 1:rtm.n_spectral_bins
            surf_count = 1
            for superface in rtm.facesMesh
                for face in superface.subFaces
                    b_mat[surf_count,m] = 1 - face.epsilon[m]
                    surf_count += 1
                end
            end
        end
    else
        error("Unknown domain type: $(typeof(rtm))")
    end
        
    return b_mat
end

function get_T_in(rtm::RayTracingDomain2D)
    # Extract surface areas, volumes, and local extinction for specific spectral bin
    T_in = Vector{Float64}(undef, length(rtm.surface_mapping)+length(rtm.volume_mapping))
    
    for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        T_in[surface_idx] = face.T_in_w[wall_idx]
    end
    for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        element_idx = length(rtm.surface_mapping) + volume_idx
        T_in[element_idx] = face.T_in_g
    end
        
    return T_in
end

function get_q_in(rtm::RayTracingDomain2D)
    # Prescribed net powers [W], in global element order; used where the temperature
    # is unknown
    q_in = Vector{Float64}(undef, length(rtm.surface_mapping)+length(rtm.volume_mapping))

    for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        q_in[surface_idx] = face.q_in_w[wall_idx]
    end
    for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        element_idx = length(rtm.surface_mapping) + volume_idx
        q_in[element_idx] = face.q_in_g
    end

    return q_in
end

function get_T_current(rtm::RayTracingDomain2D)
    # Extract surface areas, volumes, and local extinction for specific spectral bin
    T_current = Vector{Float64}(undef, length(rtm.surface_mapping)+length(rtm.volume_mapping))
    
    for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        T_current[surface_idx] = face.T_w[wall_idx]
    end
    for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        element_idx = length(rtm.surface_mapping) + volume_idx
        T_current[element_idx] = face.T_g
    end
        
    return T_current
end
