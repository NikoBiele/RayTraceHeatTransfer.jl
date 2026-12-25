function updateSpectralEmission!(domain::SurfaceDomain3D{G,P}, iter::Int, 
                                   F_matrices::Union{AbstractMatrix, Vector{AbstractMatrix}}, sol_j::Vector{G}, 
                                   emitFrac::AbstractMatrix, temperatures::Vector{G}, 
                                   emissive::Vector{G}) where {G,P}
    
    b = get_b(domain)
    n = size(b,1)
    if iter > 1
        # Update from previous iteration ( using e=sum(D*j) )
        if isa(F_matrices, AbstractVector)
            fill!(emissive, zero(G))
            tmp = zeros(G, n)
            for i in 1:domain.n_spectral_bins
                jb = view(sol_j, n*(i-1)+1:i*n)
                mul!(tmp, F_matrices[i]', jb)
                @views emissive .+= jb .- b[:, i] .* tmp
            end
            emissive .= max.(emissive, 10*eps(G))
        elseif isa(F_matrices, AbstractMatrix)
            fill!(emissive, zero(G))
            tmp = zeros(G, n)
            for i in 1:domain.n_spectral_bins
                jb = view(sol_j, n*(i-1)+1:i*n)
                mul!(tmp, F_matrices', jb)
                @views emissive .+= jb .- b[:, i] .* tmp
            end
            emissive .= max.(emissive, 10*eps(G))
        else
            error("Incorrect type of 'F_matrices', must be 'Vector{Matrix}' or 'Matrix', got: $(typeof(F_matrices))")
        end
    else
        surf_count = 0
        for superface in domain.facesMesh
            for subface in superface.subFaces
                surf_count += 1
                                
                if subface.T_in_w < -0.1
                    # Known flux - use max temperature
                    emissive[surf_count] = subface.area * STEFAN_BOLTZMANN * maximum(temperatures)^4
                else
                    # Known temperature
                    emissive[surf_count] = subface.area * STEFAN_BOLTZMANN * subface.T_in_w^4
                end
            end
        end
    end
    
    return emissive
end

function updateSpectralEmission!(rtm::RayTracingDomain2D, iter::Int, F_matrices::Vector{AbstractMatrix},
                                sol_j::Vector{G}, emitFrac::AbstractMatrix, temperatures::Vector{G}, emissive::Vector{G}) where {G}
    num_surfaces = length(rtm.surface_mapping)
    b = get_b(rtm)
    n = size(b,1)

    if iter > 1
        # Update from previous iteration ( using e=sum(D*j) )
        fill!(emissive, zero(G))
        tmp = zeros(G, n)
        for i in 1:rtm.n_spectral_bins
            jb = view(sol_j, n*(i-1)+1:i*n)
            mul!(tmp, F_matrices[i]', jb)
            @views emissive .+= jb .- b[:, i] .* tmp
        end
        emissive .= max.(emissive, 10*eps(G))
    else
        # The first sweep has no solution to compute the emission from, so every element of
        # unknown temperature is guessed to be as hot as the hottest prescribed one
        T_guess = maximum(temperatures)
        for ((coarse_face, fine_face, wall_index), surface_index) in rtm.surface_mapping
            face = rtm.fine_mesh[coarse_face][fine_face]
            if face.T_in_w[wall_index] < -0.1  # known source flux element
                T = T_guess
            else
                T = face.T_in_w[wall_index]
            end
            emissive[surface_index] = face.area[wall_index] * STEFAN_BOLTZMANN * T^4
        end
        for ((coarse_face, fine_face), volume_index) in rtm.volume_mapping
            face = rtm.fine_mesh[coarse_face][fine_face]
            if face.T_in_g < -0.1 # known source flux element
                T = T_guess
            else
                T = face.T_in_g
            end
            emissive[num_surfaces + volume_index] = 4 * STEFAN_BOLTZMANN * face.volume * T^4
        end
    end

    return emissive
    
end