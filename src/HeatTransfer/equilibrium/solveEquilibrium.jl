"""
    solveEquilibrium!(domain, F_matrices; max_iters=1000, convergence_tol=1e-12,
                      verbose=true)

Solve the radiative steady state of `domain` on the exchange factors `F_matrices`
(`domain.F_smooth`, or `domain.F_raw` for analytical view factors) and write the
result to the domain: temperatures, heat sources, the radiative quantities of every
element, `domain.J` and `domain.energy_error`. The heat sources and temperatures
are also stored as vectors in global element order, `domain.Q` and `domain.T`.

The solver is chosen from the domain; there is nothing to select:

- grey: one linear solve, direct for dense exchange factors and GMRES for sparse
  ones.
- spectral, without reflection or scattering and with properties equal in every
  bin: one linear solve and one temperature update.
- spectral otherwise: Woodbury sweeps over the temperature field until the
  radiosities stop changing, with Newton acceleration in 2D.
- with a `directional_model` set: the grey or spectral directional solver.

# Keyword arguments
- `max_iters`: cap on the sweeps of the iterative spectral solvers.
- `convergence_tol`: tolerance on the relative change of the radiosities between
  two sweeps of the iterative spectral solvers.
- `verbose`: print progress and a summary of the domain.

The grey and direct spectral solvers ignore `max_iters` and `convergence_tol`.

# Returns
A named tuple of diagnostics, with the same fields from every solver:

- `solver`: the solver that ran: `:grey_direct`, `:grey_gmres`, `:grey_directional`,
  `:spectral_direct`, `:spectral_woodbury` or `:spectral_directional`
- `converged`: whether the solver reached its target. For the iterative spectral
  solvers that is `convergence_tol` or the rounding floor, and `false` means
  `max_iters` was reached; for GMRES it is its own tolerance; direct solves are
  always `true`
- `iterations`: sweeps performed; `1` for the solvers without an outer iteration
- `convergence_error`: relative change of the radiosities in the last sweep; `0`
  for the solvers without an outer iteration
- `max_dT`: largest temperature change in the last sweep [K]; `0` for the solvers
  without an outer iteration
- `linear_iterations`: iterations of the iterative linear solver: GMRES for the
  grey solvers on sparse exchange factors, the inner conjugate gradient summed
  over all sweeps for the 2D spectral solver on sparse exchange factors; `0` when
  the linear solves are direct
- `newton_steps`: accepted Newton steps of the 2D spectral solver; `0` otherwise
- `jacobian_builds`: assemblies of the Newton Jacobian in the 2D spectral solver;
  `0` otherwise

# Example
```julia
stats = solveEquilibrium!(domain, domain.F_smooth; verbose = false)
stats.converged || @warn "the solve did not converge"
stats.iterations
```
"""
function solveEquilibrium!(domain::Union{RayTracingDomain2D, SurfaceDomain3D},
                           F_matrices::Union{AbstractMatrix, Vector{AbstractMatrix}};
                           max_iters::Int=1000, convergence_tol::G=1e-12,
                           verbose::Bool=true) where G
    diagnostics = runEquilibriumSolver!(domain, F_matrices; max_iters=max_iters,
                                        convergence_tol=convergence_tol, verbose=verbose)
    # the heat sources and temperatures of the elements, as vectors in global order
    collectSolution!(domain)
    return diagnostics
end

# The solver that fits a 2D domain, by its directional model and spectral mode
function runEquilibriumSolver!(domain::RayTracingDomain2D, F_matrices;
                               max_iters, convergence_tol, verbose)
    mode = domain.spectral_mode
    if domain.directional_model !== nothing
        if mode == :grey
            return equilibriumGreyDirectional2D!(domain, F_matrices; verbose=verbose)
        elseif mode == :spectral_variable
            return equilibriumSpectralDirectional2D!(domain, F_matrices;
                                                     max_iters=max_iters,
                                                     convergence_tol=convergence_tol,
                                                     verbose=verbose)
        end
        error("the domain is :spectral_uniform (no reflection or scattering), so a " *
              "directional_model has nothing to redistribute; set " *
              "domain.directional_model = nothing")
    end
    if mode == :grey
        return equilibriumGrey2D!(domain, F_matrices; verbose=verbose)
    elseif mode == :spectral_uniform || mode == :spectral_variable
        return equilibriumSpectral2D!(domain, F_matrices; max_iters=max_iters,
                                      convergence_tol=convergence_tol, verbose=verbose)
    end
    error("Unknown spectral mode: $mode")
end

# The solver that fits a 3D surface domain, by its spectral mode
function runEquilibriumSolver!(domain::SurfaceDomain3D, F_matrices;
                               max_iters, convergence_tol, verbose)
    mode = domain.spectral_mode
    if mode == :grey
        return equilibriumSurfacesGrey3D!(domain, F_matrices; verbose=verbose)
    elseif mode == :spectral_uniform || mode == :spectral_variable
        return equilibriumSurfacesSpectral3D!(domain, F_matrices; max_iters=max_iters,
                                              convergence_tol=convergence_tol,
                                              verbose=verbose)
    end
    error("Unknown spectral mode: $mode")
end