# Compute emissive powers (surfaces only!)
function computeEmissivePowers!(E_known::Vector{P}, Q_known::Vector{P}, 
                                    ws::SurfaceOnlyWorkspace{P}, N_surfs::Int) where {P}
    
    σ = stefan_boltzmann(P)                     # Stefan–Boltzmann constant in the working type
    # Surface emissive powers
    for i in 1:N_surfs
        if ws.bin_Qw_known[i] == 0  # Known temperature
            E_known[i] = ws.epsw[i] * σ * ws.Area[i] * ws.Tw[i]^4
            Q_known[i] = zero(P)
        else  # Known flux
            E_known[i] = zero(P)
            Q_known[i] = ws.qw[i]
        end
    end
end

# Temperatures from the emissive powers e, which `emissive_powers` has checked to be
# finite and non-negative (surfaces only!). An element that cannot emit has no defined
# temperature and is given 0 K.
function computeTemperatures!(T::Vector{P}, e::Vector{P},
                              ws::SurfaceOnlyWorkspace{P}, N_surfs::Int) where {P}

    sigma = stefan_boltzmann(P)     # Stefan–Boltzmann constant in the working type
    for i in 1:N_surfs
        if ws.epsw[i] > 0 && ws.Area[i] > 0
            T[i] = (e[i] / (ws.epsw[i] * sigma * ws.Area[i]))^0.25
        else
            T[i] = zero(P)
        end
    end
end

"""
    SurfaceSystemOp(F, coeff, n)

Matrix-free form of `M == I − Diagonal(coeff)·Fᵀ`.

`M·x = x − coeff .* (Fᵀx)`, and `Fᵀx` is the cache-friendly direction for a
CSC matrix — each output entry is a dot product of one column with `x`, so no
transpose is materialised. Forming `M` explicitly would allocate three
full-size sparse temporaries.
"""
struct SurfaceSystemOp{T, MT}
    F::MT
    coeff::Vector{T}
    n::Int
    tmp::Vector{T}
end

SurfaceSystemOp(F, coeff::Vector{T}, n::Int) where {T} =
    SurfaceSystemOp{T, typeof(F)}(F, coeff, n, Vector{T}(undef, n))

Base.size(A::SurfaceSystemOp)                = (A.n, A.n)
Base.size(A::SurfaceSystemOp, ::Integer)     = A.n
Base.eltype(::SurfaceSystemOp{T}) where {T}  = T

function LinearAlgebra.mul!(y::AbstractVector, A::SurfaceSystemOp, x::AbstractVector)
    mul!(y, transpose(A.F), x)
    @inbounds @. y = x - A.coeff * y
    return y
end

function LinearAlgebra.mul!(y::AbstractVector, A::SurfaceSystemOp, x::AbstractVector,
                            α::Number, β::Number)
    mul!(A.tmp, transpose(A.F), x)
    @inbounds @. A.tmp = x - A.coeff * A.tmp
    @inbounds @. y = α * A.tmp + β * y
    return y
end

# Main grey solver for 3D surfaces - ALWAYS solves
# All arithmetic runs in the element type of F (Float64, Double64, BigFloat, …).
function equilibriumSurfacesGrey3D!(domain::D, F::AbstractMatrix; 
                                   spectral_bin::Int=1, verbose::Bool=true) where {D<:SurfaceDomain3D}
    verbose && println("=== 3D Surface-Only Grey Solver ===")
    
    P = eltype(F)                               # working precision follows the exchange factors

    # Count surfaces (no volumes!)
    N_surfs = sum([length(superface.subFaces) for superface in domain.facesMesh])
    n = N_surfs
    
    verbose && println("Found $N_surfs surfaces")
    
    # Allocate workspace
    ws = SurfaceOnlyWorkspace{P}(N_surfs)
    
    # Use work vectors
    E_known = ws.work_vec1
    Q_known = ws.work_vec2
    
    # Populate workspace
    verbose && println("Populating workspace...")
    populateWorkspace!(ws, domain, spectral_bin)
    
    # Compute emissive powers
    verbose && println("Computing emissive powers...")
    computeEmissivePowers!(E_known, Q_known, ws, N_surfs)

    # Step 3: Compute B matrix with variable extinction
    verbose && println("Computing B matrix with variable extinction...")
    b = zeros(P, n)
    
    # Check if we need scattering calculations
    has_reflection = sum(ws.epsw) < n
    
    if has_reflection
        # Surface reflectivity terms
        for j in 1:N_surfs
            b[j] = one(P) - ws.epsw[j]
        end
    end
    
    # Build system matrix M
    verbose && println("Assembling linear system...")
    h = ws.work_vec3
    
    Q_vec_known = ws.bin_Qw_known
    for i in 1:n
        h[i] = Q_vec_known[i] == 1 ? Q_known[i] : E_known[i]
    end
    
    # Build system matrix M  ==  I − Diagonal(coeff)·Fᵀ
    coeff = P[Q_vec_known[i] == 1 ? one(P) : one(P) - ws.epsw[i] for i in 1:n]

    # Step 7: Solve linear system
    verbose && println("Solving linear system...")
    solver = :grey_direct                       # which linear solver ran
    converged = true                            # a direct solve has nothing to converge
    gmres_iterations = 0                        # GMRES iterations, summed over restarts
    if F isa SparseMatrixCSC
        rtol = 1e-12 * eps(P) / eps(Float64)    # 1e-12 in Float64, scaled to the working precision
        op  = SurfaceSystemOp(F, coeff, n)
        wkr = GmresWorkspace(op, h; memory = 50)  # GMRES(50): hard cap on the Krylov subspace
        gmres!(wkr, op, h; restart = true, rtol = rtol)
        j = wkr.x          # solution; wkr.stats for residual history / iters
        solver = :grey_gmres
        converged = wkr.stats.solved
        gmres_iterations = wkr.stats.niter
        wkr.stats.solved || @warn "Grey GMRES did not reach rtol = $rtol" wkr.stats.niter
        verbose && println("Grey GMRES iterations: ", wkr.stats.niter)     # total inner iterations, summed over all restarts
        verbose && println("Grey GMRES converged:  ", wkr.stats.solved)    # true if the tolerance was reached before the iteration limit
        verbose && println("Grey GMRES status:     ", wkr.stats.status)    # Krylov.jl's text description of how the run ended
    else
        # Dense: M as a plain dense matrix in P (LAPACK in Float64, generic LU otherwise)
        M = Matrix{P}(I - Diagonal(coeff) * F')
        j = M \ h
    end

    # Step 6: Compute Abs = A' * j and r = R' * j
    verbose && println("Computing absorbed and reflected energies...")
    Abs = ws.work_vec4
    r = ws.work_vec5
    fill!(Abs, zero(P))
    fill!(r, zero(P))
    
    if F isa SparseMatrixCSC
        # Column sweep over F (CSC-native): column i of F holds F[k,i] for all senders k.
        # g_i = Σ_k F[k,i]·j[k] is the total incident power on element i.
        # Receiver i then splits its OWN incident power:
        #   r[i]   = b[i]     · g_i     (reflected/scattered by receiver i)
        #   Abs[i] = (1−b[i]) · g_i     (absorbed by receiver i)
        rows = rowvals(F); vals = nonzeros(F)
        @inbounds for i in 1:n                 # column i == receiving element
            g_i = zero(P)
            for idx in nzrange(F, i)
                k = rows[idx]                  # sending element
                g_i += vals[idx] * j[k]        # F[k,i]·j[k]
            end
            r[i]   = b[i] * g_i
            Abs[i] = (one(P) - b[i]) * g_i
        end
    else
        # Dense: same receiver-indexed split
        for i in 1:n
            g_i = zero(P)
            for k in 1:n
                g_i += F[k,i] * j[k]
            end
            r[i]   = b[i] * g_i
            Abs[i] = (one(P) - b[i]) * g_i
        end
    end
    
    # Step 9: Compute temperatures
    # infeasible conditions raise an error here, before anything is written to the domain
    e = emissive_powers(j, r, h, Q_vec_known .== 1, N_surfs)
    verbose && println("Computing temperatures...")
    T = ws.work_vec1
    computeTemperatures!(T, e, ws, N_surfs)
    
    # Step 10: Write results to domain
    verbose && println("Writing results to domain...")
    writeResultsToDomain!(domain, j, Abs, r; T=T, spectral_bin=spectral_bin)

    # Step 11: Compute energy conservation error
    verbose && println("Computing (relative) energy conservation error...")
    domain.energy_error = sum(j - r - Abs) / (sum(j) > 1000*eps(P) ? sum(j) : one(P))
    domain.J = copy(j)    
    verbose && println("=== 3D Grey Solution Complete ===")
    
    if verbose
        show(stdout, MIME"text/plain"(), domain)
        println()
    end
    # a linear problem: one solve, with no outer iteration and no temperature sweeps
    return (; solver = solver, converged = converged, iterations = 1,
            convergence_error = zero(P), max_dT = zero(P),
            linear_iterations = gmres_iterations, newton_steps = 0,
            jacobian_builds = 0)
end