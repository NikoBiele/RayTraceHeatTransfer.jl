# Fixed radiative transfer algorithm

# Updated compute_emissive_powers - use precomputed kappa
function computeEmissivePowersVariable!(mesh::RayTracingDomain2D, ws::OneMatrixWorkspace{P},
                                        E_known::Vector{P}, Q_known::Vector{P}) where {P}
    
    # Build Q_vec_known
    if mesh.surfaces_only
        Q_vec_known = vcat(ws.bin_Qw_known)
    else
        Q_vec_known = vcat(ws.bin_Qw_known, ws.bin_Qg_known)
    end

    # Surface emissive powers
    N_surfs = length(mesh.surface_mapping)
    for i in 1:N_surfs
        if Q_vec_known[i] == 0
            E_known[i] = ws.epsw[i] * STEFAN_BOLTZMANN * ws.Area[i] * ws.Tw[i]^4
            Q_known[i] = 0
        else
            E_known[i] = 0
            Q_known[i] = ws.qw[i]
        end
    end
    
    # Volume emissive powers - use precomputed kappa
    if !mesh.surfaces_only
        for vol_count in 1:length(mesh.volume_mapping)
            vol_idx = N_surfs + vol_count
            
            if Q_vec_known[vol_idx] == 0
                E_known[vol_idx] = 4 * ws.kappa_g[vol_count] * STEFAN_BOLTZMANN * ws.Volume[vol_count] * ws.Tg[vol_count]^4
                Q_known[vol_idx] = 0
            else
                E_known[vol_idx] = 0
                Q_known[vol_idx] = ws.qg[vol_count]
            end
        end
    end
end

# Temperatures from the emissive powers e, which `emissive_powers` has checked to be
# finite and non-negative. An element that cannot emit has no defined temperature and
# is given 0 K.
function computeTemperaturesVariable!(mesh::RayTracingDomain2D, ws::OneMatrixWorkspace{P},
                                      T::Vector{P}, e::Vector{P}) where {P}

    # Surface temperatures
    N_surfs = length(mesh.surface_mapping)
    for i in 1:N_surfs
        if ws.epsw[i] > 0.0 && ws.Area[i] > 0.0
            T[i] = (e[i] / (ws.epsw[i] * STEFAN_BOLTZMANN * ws.Area[i]))^0.25
        else
            T[i] = 0.0
        end
    end

    # Volume temperatures - use precomputed kappa
    if !mesh.surfaces_only
        for vol_count in 1:length(mesh.volume_mapping)
            vol_idx = N_surfs + vol_count
            kappa = ws.kappa_g[vol_count]
            volume = ws.Volume[vol_count]
            if kappa > 0.0 && volume > 0.0
                T[vol_idx] = (e[vol_idx] / (4 * kappa * volume * STEFAN_BOLTZMANN))^0.25
            else
                T[vol_idx] = 0.0
            end
        end
    end
end

# Main solver - UNCHANGED except using getValueB
function equilibriumGrey2D!(mesh::RayTracingDomain2D, F::AbstractMatrix; spectral_bin::N=1, verbose::Bool=true) where {N<:Integer} # P<:Real, 
    verbose && println("=== Variable Extinction Memory-Optimized Steady State Solver ===")
    
    # Count surfaces and volumes
    N_surfs = length(mesh.surface_mapping)
    N_vols = mesh.surfaces_only ? 0 : length(mesh.volume_mapping)
    n = N_surfs + N_vols
        
    # Allocate workspace
    verbose && println("Allocating workspace...")
    ws = OneMatrixWorkspace{Float64}(N_surfs, N_vols)
    
    # Use work vectors for main arrays
    E_known = ws.work_vec1
    Q_known = ws.work_vec2
    
    # Step 1: Populate workspace from mesh
    verbose && println("Populating workspace from mesh...")
    populateWorkspace!(ws, mesh, spectral_bin)
    
    # Step 2: Compute emissive powers with variable extinction
    verbose && println("Computing emissive powers with variable extinction...")
    computeEmissivePowersVariable!(mesh, ws, E_known, Q_known)
    
    # Step 3: Compute B matrix with variable extinction
    verbose && println("Computing B matrix with variable extinction...")
    b = zeros(n)
    
    # Check if we need scattering calculations
    has_scattering = any(ws.omega_g .> 1e-6)
    has_reflection = sum(ws.epsw) < n
    
    if has_scattering || has_reflection
        # Surface reflectivity terms
        for j in 1:N_surfs
            b[j] = 1.0 - ws.epsw[j]
        end
        
        # Volume scattering terms - use precomputed omega
        if !mesh.surfaces_only
            for vol_count in 1:N_vols
                vol_idx = N_surfs + vol_count
                b[vol_idx] = ws.omega_g[vol_count]
            end
        end
    end
    
    # Step 4: Build system matrix M directly in matrix1 (overwrite B)
    verbose && println("Assembling linear system...")
    M = ws.matrix1
    fill!(M, zero(Float64))
    h = zeros(n)
    
    # Build Q_vec_known and RHS
    if mesh.surfaces_only
        Q_vec_known = vcat(ws.bin_Qw_known)
    else
        Q_vec_known = vcat(ws.bin_Qw_known, ws.bin_Qg_known)
    end
    for i in 1:n
        if Q_vec_known[i] == 1
            h[i] = Q_known[i]
        else
            h[i] = E_known[i]
        end
    end
    
    # System matrix M == I − Diagonal(coeff)·Fᵀ
    coeff = ifelse.(Q_vec_known .== 1, 1.0, b)

    # Step 5: Solve linear system
    verbose && println("Solving linear system...")
    solver = :grey_direct                          # which linear solver ran
    converged = true                               # a direct solve has nothing to converge
    gmres_iterations = 0                           # GMRES iterations, summed over restarts
    if F isa SparseMatrixCSC
        # matrix-free and threaded: neither Fᵀ nor M is formed
        op = ExchangeSystemOp(F, coeff)
        wkr = GmresWorkspace(op, h; memory = 50)   # GMRES(50): cap on the Krylov subspace
        gmres!(wkr, op, h; restart = true, rtol = 1e-12)
        j = wkr.x                                  # the solution
        solver = :grey_gmres
        converged = wkr.stats.solved
        gmres_iterations = wkr.stats.niter
        wkr.stats.solved ||
            @warn "Grey GMRES did not reach rtol = 1e-12" wkr.stats.niter
        if verbose
            println("Grey GMRES iterations: ", wkr.stats.niter)   # summed over restarts
            println("Grey GMRES converged:  ", wkr.stats.solved)
            println("Grey GMRES status:     ", wkr.stats.status)
        end
    else
        M = I - Diagonal(coeff) * permutedims(F)
        j = M \ h
    end
        
    # Step 6: Compute Abs = A' * j and r = R' * j
    verbose && println("Computing absorbed and reflected energies...")
    Abs = ws.work_vec4
    r = ws.work_vec5
    fill!(Abs, zero(Float64))
    fill!(r, zero(Float64))
    
    if F isa SparseMatrixCSC
        # Column sweep over F (CSC-native): column i of F holds F[k,i] for all senders k.
        # g_i = Σ_k F[k,i]·j[k] is the total incident power on element i.
        # Receiver i then splits its OWN incident power:
        #   r[i]   = b[i]     · g_i     (reflected/scattered by receiver i)
        #   Abs[i] = (1−b[i]) · g_i     (absorbed by receiver i)
        rows = rowvals(F); vals = nonzeros(F)
        @inbounds for i in 1:n                 # column i == receiving element
            g_i = 0.0
            for idx in nzrange(F, i)
                k = rows[idx]                  # sending element
                g_i += vals[idx] * j[k]        # F[k,i]·j[k]
            end
            r[i]   = b[i] * g_i
            Abs[i] = (1.0 - b[i]) * g_i
        end
    else
        # Dense: same receiver-indexed split
        for i in 1:n
            g_i = zero(Float64)
            for k in 1:n
                g_i += F[k,i] * j[k]
            end
            r[i]   = b[i] * g_i
            Abs[i] = (1.0 - b[i]) * g_i
        end
    end

    # Step 9: Compute temperatures with variable extinction
    # infeasible conditions raise an error here, before anything is written to the mesh
    e = emissive_powers(j, r, h, Q_vec_known .== 1, N_surfs)
    verbose && println("Computing temperatures with variable extinction...")
    T = ws.work_vec1  # Reuse work_vec1
    computeTemperaturesVariable!(mesh, ws, T, e)
    
    # Step 10: Write results to mesh
    verbose && println("Writing results to mesh...")
    writeResultsToDomain!(mesh, j, Abs, r; T=T, spectral_bin=spectral_bin)

    # Step 11: Compute energy conservation error
    verbose && println("Computing (relative) energy conservation error...")
    mesh.energy_error = sum(j - r - Abs) / (sum(j) > 1000*eps(Float64) ? sum(j) : one(Float64))
    mesh.J = copy(j)    
    verbose && println("=== Variable Extinction Steady State Solution Complete ===")
    
    if verbose
        show(stdout, MIME"text/plain"(), mesh)
        println()
    end
    # a linear problem: one solve, with no outer iteration and no temperature sweeps
    return (; solver = solver, converged = converged, iterations = 1,
            convergence_error = 0.0, max_dT = 0.0,
            linear_iterations = gmres_iterations, newton_steps = 0,
            jacobian_builds = 0)
end