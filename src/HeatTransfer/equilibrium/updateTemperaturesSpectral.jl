# Temperatures of all elements from their emissive powers and emission fractions. They are
# only returned. The elements get their temperatures when the finished solution is written,
# so a solve that raises an error leaves the previous solution as it was.
function updateTemperaturesSpectral!(rtm::RayTracingDomain2D, emissive::Vector{G},
                                     planckFrac::Matrix{G}) where {G}

    num_surfaces = length(rtm.surface_mapping)
    num_volumes = length(rtm.volume_mapping)
    temperatures = zeros(G, num_surfaces + num_volumes)

    # Temperatures of the surfaces
    for ((coarse_idx, fine_idx, wall_idx), surface_idx) in rtm.surface_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]

        if face.T_in_w[wall_idx] < -0.1  # Radiative equilibrium (unknown temperature)
            epsilon_vals = face.epsilon[wall_idx]
            area_val = face.area[wall_idx]

            # Weighted epsilon based on this element's emission fractions
            weighted_epsilon = sum([epsilon_vals[j] * planckFrac[surface_idx, j]
                                    for j in 1:rtm.n_spectral_bins])

            # Compute temperature from emissive power
            temperatures[surface_idx] = (emissive[surface_idx] /
                (weighted_epsilon * STEFAN_BOLTZMANN * area_val))^(1/4)
        else
            # Prescribed temperature
            temperatures[surface_idx] = face.T_in_w[wall_idx]
        end
    end

    # Temperatures of the volumes
    for ((coarse_idx, fine_idx), volume_idx) in rtm.volume_mapping
        face = rtm.fine_mesh[coarse_idx][fine_idx]
        element_idx = num_surfaces + volume_idx

        if face.T_in_g < -0.1  # Radiative equilibrium (unknown temperature)
            kappa_vals = face.kappa_g
            volume_val = face.volume

            # Weighted kappa based on this element's emission fractions
            weighted_kappa = sum([kappa_vals[j] * planckFrac[element_idx, j]
                                  for j in 1:rtm.n_spectral_bins])

            # Compute temperature from emissive power
            temperatures[element_idx] = (emissive[element_idx] /
                (4 * STEFAN_BOLTZMANN * weighted_kappa * volume_val))^(1/4)
        else
            # Prescribed temperature
            temperatures[element_idx] = face.T_in_g
        end
    end

    return temperatures
end

function updateTemperaturesSpectral!(domain::SurfaceDomain3D{G,P}, emissive::Vector{G},
                                     planckFrac::Matrix{G}) where {G,P}

    N_surfs = sum([length(superface.subFaces) for superface in domain.facesMesh])
    temperatures = zeros(G, N_surfs)

    surf_count = 0
    for superface in domain.facesMesh
        for subface in superface.subFaces
            surf_count += 1

            if subface.T_in_w < -0.1  # Radiative equilibrium (unknown temperature)
                if isa(subface.epsilon, Vector)
                    epsilon_vals = subface.epsilon
                else
                    epsilon_vals = [subface.epsilon]
                end

                # Weighted epsilon based on this element's emission fractions
                weighted_epsilon = sum([epsilon_vals[j] * planckFrac[surf_count, j]
                                        for j in 1:domain.n_spectral_bins])

                # Compute temperature from emissive power
                temperatures[surf_count] = (emissive[surf_count] /
                    (weighted_epsilon * STEFAN_BOLTZMANN * subface.area))^(1/4)
            else
                # Prescribed temperature
                temperatures[surf_count] = subface.T_in_w
            end
        end
    end

    return temperatures
end