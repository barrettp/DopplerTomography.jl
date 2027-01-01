"""
Doppler tomography of binary stars: maps of line emission in velocity space from
spectra taken at a series of orbital phases.
"""
module DopplerTomography

using Measurements: Measurements
using NLSolversBase: only_fg!
using Optim: LBFGS, Options, optimize, minimizer
using LinearAlgebra: LinearAlgebra, Adjoint
using SparseArrays: SparseMatrixCSC, sparse, nnz, nonzeros, nzrange, rowvals
using SpecialFunctions: erf
using SpectrumBase: SpectrumBase, AbstractSpectrum, SingleSpectrum, spectral_axis, flux_axis, meta
using Unitful: Unitful, Quantity, Units, unit, ustrip, @u_str

export Grid, Cartesian, InsideOut, Tomogram, Inversion, BackProjection, MaximumEntropy
export Prior, Uniform, Smooth, Blurred, Pixelwise, Planewise, Stereographic, Tapered
export Frame, Standard, Linear, Spherical, Pole, Slow, Fast, Reciprocal, Mapped, Globe, locate, average, resample, fraction, stereograph
export area, points, plane, velocity, flux, assemble, sharpen, reconstruct, estimate!, entropy, chisq

include("grid.jl")
include("tomogram.jl")
include("frames.jl")
include("globe.jl")
include("spectra.jl")
include("projection.jl")
include("threads.jl")
include("backprojection.jl")
include("entropy.jl")
include("priors.jl")

end
