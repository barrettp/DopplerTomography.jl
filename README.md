# DopplerTomography

[![Build Status](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml?query=branch%3Amain)

Maps of line emission in velocity space from phase-resolved spectra of binary stars.
So far it does filtered back-projection; maximum entropy is not yet implemented.
Julia 1.11 or later is required.

## Usage

Each exposure is a [SpectrumBase](https://github.com/JuliaAstro/SpectrumBase.jl)
spectrum, continuum subtracted, with its orbital `phase` (in cycles, zero when the
donor is nearest the observer) and optionally its `exposure` length, also in cycles.
The wavelength bins must be evenly spaced in velocity.

```julia
using DopplerTomography, SpectrumBase, Unitful

# wave: wavelengths in angstrom; observations: (values, phase, exposure) per spectrum.
# Units are optional, but SpectrumBase wants them on both axes or on neither.
spectra = [spectrum(wave, values; phase, exposure)
           for (values, phase, exposure) in observations]
grid = Cartesian(2000u"km/s"; spacing = 20u"km/s")

tomogram = reconstruct(BackProjection(), spectra, grid; rest = 6562.8u"angstrom")

A = assemble(spectra, grid; rest = 6562.8u"angstrom", fwhm = 80u"km/s")
model = A * vec(tomogram)   # predicted spectra, comparable with flux(spectra)
```

`tomogram[i, j]` is the line flux per km/s at velocity `grid[i, j] = (vx, vy)`, with `vx`
pointing from the accretor to the donor and `vy` along the donor's motion.
