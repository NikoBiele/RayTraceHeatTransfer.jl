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
