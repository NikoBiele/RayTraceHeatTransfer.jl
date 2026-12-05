abstract type SurfaceDomain3D{G,P} end
"""
    AbstractSpectralModel

The supertype of the spectral models. A spectral domain carries one model in
`domain.spectral_model`, which decides how the blackbody emission of an element at
temperature `T` is divided over the spectral bins.

The models of the package are [`PlanckBands`](@ref), [`ConstantWeights`](@ref) and
[`PiecewiseBands`](@ref); [`adaptiveSpectralBins`](@ref) builds one from absorption
data.

A new model is a subtype with methods for five functions of the package, which are
not exported:

- `n_bins(m)`: the number of bins.
- `validate(m, n_bins_domain)`: check the model against the number of bins of the
  domain, with an error on failure.
- `describe(m)`: one line of text for the display of the domain.
- `fill_bin_fractions!(row, m, T)`: write into `row` the fraction of the emission
  at `T` that falls in every bin; the fractions sum to 1.
- `bin_fraction_derivatives!(row, m, T)`: write into `row` the derivatives of
  those fractions with respect to `T`.
"""
abstract type AbstractSpectralModel end

"""
    AbstractDirectionalModel

The supertype of the directional models. A 2D domain with a model in
`domain.directional_model` resolves the direction of travel in angular bins, so
that a phase function and a wall reflection that is not diffuse can redistribute
power over direction. Without a model (`nothing`), walls reflect diffusely and the
medium scatters isotropically.

The package has one model, [`AngularBins`](@ref).
"""
abstract type AbstractDirectionalModel end
abstract type AbstractPhaseFunction end
abstract type AbstractWallReflection end