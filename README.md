# DopplerTomography

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://barrettp.github.io/DopplerTomography.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://barrettp.github.io/DopplerTomography.jl/dev/)

[![Build Status](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/barrettp/DopplerTomography.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/barrettp/DopplerTomography.jl)

A Julia implementation of Doppler tomography (Marsh and Horne), which maps the line emission of a binary star in velocity
space from spectra taken around its orbit, with the inside-out maps of Kotze et al.

## Installation

Julia 1.11 or later is required. [SpectrumBase](https://github.com/JuliaAstro/SpectrumBase.jl), which holds the spectra,
is not registered yet and has to be added first:

```julia
using Pkg
Pkg.add(url = "https://github.com/JuliaAstro/SpectrumBase.jl", rev = "50b6eca532126f52bfea6dffd0efc550412b2a0d")
Pkg.add(url = "https://github.com/barrettp/DopplerTomography.jl")
Pkg.add(["Measurements", "Unitful"])    # for the errors and units in the example
```

## Example

A maximum entropy map of a spot of emission, from 40 simulated spectra of Hα:

```julia
using DopplerTomography, Measurements, SpectrumBase, Unitful

wave = range(6515, 6610, 201)                     # angstrom
velocity = @. 299792.458 * (wave / 6562.8 - 1)    # km/s
spectra = map(range(0, 1, 41)[1:40]) do phase     # the spot is at (vx, vy) = (-500, 350) km/s
    centre = 500cospi(2phase) + 350sinpi(2phase)
    profile = @. exp(-((velocity - centre) / 200)^2 / 2) + 0.05 * randn()
    spectrum(wave, profile .± 0.05; phase)        # continuum subtracted, phase in cycles
end

grid = Cartesian(1000u"km/s"; spacing = 40u"km/s")
tomogram = reconstruct(MaximumEntropy(), spectra, grid; rest = 6562.8u"angstrom", fwhm = 100u"km/s")

grid[argmax(tomogram)]                            # the brightest pixel, near (-500, 350)
```

## Status

Filtered back-projection and maximum entropy work on a Cartesian velocity grid and on the inside-out one, and the tests
check them on simulated spectra. On VLT spectra of the cataclysmic variable WZ Sge the maps show the disc and the bright
spot where expected, but maximum entropy reaches a reduced χ² of 1 there only after masking the absorbed line core and
enlarging the errors.
Line blends, modulated emission, bootstrap errors and plot recipes are not implemented yet.

## Documentation

- [Guide](https://barrettp.github.io/DopplerTomography.jl/dev/guide/)
- [Spectra from FITS files](https://barrettp.github.io/DopplerTomography.jl/dev/fits/)
- [A real example: WZ Sge](https://barrettp.github.io/DopplerTomography.jl/dev/wzsge/)
- [Reference](https://barrettp.github.io/DopplerTomography.jl/dev/api/)

`julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'` builds them as a site in `docs/build`
(Julia 1.11 or later).
