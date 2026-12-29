"""
Doppler tomography of binary stars: maps of line emission in velocity space from
spectra taken at a series of orbital phases.
"""
module DopplerTomography

using Measurements: Measurements
using SparseArrays: SparseMatrixCSC
using SpecialFunctions: erf
using SpectrumBase: SpectrumBase, AbstractSpectrum, SingleSpectrum, spectral_axis, flux_axis, meta
using Unitful: Unitful, Quantity, Units, unit, ustrip, @u_str

export Grid, Cartesian, Tomogram, Inversion, BackProjection
export area, velocity, flux, assemble, sharpen, reconstruct

include("grid.jl")
include("tomogram.jl")
include("spectra.jl")
include("projection.jl")
include("backprojection.jl")

end
