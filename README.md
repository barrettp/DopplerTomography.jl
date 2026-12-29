# DopplerTomography

[![Build Status](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/DopplerTomography.jl/actions/workflows/CI.yml?query=branch%3Amain)

Maps of line emission in velocity space from phase-resolved spectra of binary stars.
It does filtered back-projection and maximum entropy. Julia 1.11 or later is required.

The [documentation](https://barrettp.github.io/DopplerTomography.jl/dev/) has installation
instructions, a guide, a tutorial that reads spectra from FITS files and an example on
ESO spectra of WZ Sge. Its source is in
[`docs/src`](docs/src); build it with `julia --project=docs docs/make.jl`.

## Usage

Each exposure is a [SpectrumBase](https://github.com/JuliaAstro/SpectrumBase.jl)
spectrum, continuum subtracted, with its orbital `phase` (in cycles, zero when the
donor is nearest the observer) and optionally its `exposure` length, also in cycles.

```julia
using DopplerTomography, Measurements, SpectrumBase, Unitful

# wave: wavelengths in angstrom; observations: (values, errors, phase, exposure) per
# spectrum. Units are optional, but SpectrumBase wants them on both axes or on neither.
spectra = [spectrum(wave, values .± errors; phase, exposure)
           for (values, errors, phase, exposure) in observations]
grid = Cartesian(2000u"km/s"; spacing = 20u"km/s")
rest = 6562.8u"angstrom"

tomogram = reconstruct(MaximumEntropy(), spectra, grid; rest, fwhm = 80u"km/s")

A = assemble(spectra, grid; rest, fwhm = 80u"km/s")
model = A * vec(tomogram)   # predicted spectra, comparable with flux(spectra)
chisq(spectra, model)       # reduced chi squared of the fit

quick = reconstruct(BackProjection(), spectra, grid; rest)
```

## Methods

Start Julia with threads (`julia -t auto`) and `reconstruct` shares its matrix
products between them, which mostly speeds up maximum entropy.

`MaximumEntropy()` needs an uncertainty on every flux and `fwhm`, the width of the
line profile from one point (the instrumental resolution at least). It fits to a
reduced χ² of `target = 1` with a default image `prior = Smooth(200)` (FWHM in km/s)
or `Uniform()`. An infinite or NaN uncertainty, or a NaN flux, masks a point. Keep
the grid spacing no coarser than `fwhm`.

`BackProjection()` is much faster and does not weight by the uncertainties. The
wavelength bins must be evenly spaced in velocity. A point whose flux or uncertainty
is NaN or infinite is interpolated from its neighbours (zero beyond the outermost
good points), and a spectrum with no other points is left out, each with a warning.

## Inside-out maps

`InsideOut` is the framework of [Kotze et al. (2015)](https://arxiv.org/abs/1507.05213):
square pixels on a plane where the distance from the middle is `limit` minus the speed,
so the fastest gas is in the middle and zero velocity is the rim. The data are projected
straight onto those pixels, with both methods as above.

```julia
grid = InsideOut(2000u"km/s"; spacing = 40u"km/s")
tomogram = reconstruct(MaximumEntropy(), spectra, grid; rest, fwhm = 80u"km/s")

flux(tomogram)                # flux in each pixel, the brightness Kotze et al. show
plane(grid, i, j)             # where to plot pixel [i, j]
plane(grid, (0, 350))         # where to plot the velocity (vx, vy) of a model
```

Its pixels cover very unequal velocity areas, so each is sampled at `samples = 3`
points per side. Either grid takes `center = (vx, vy)`; `center = (0, -K1)` centres
the map on the accretor without shifting the spectra.

## Maps

`tomogram[i, j]` is the line flux per km/s at velocity `grid[i, j] = (vx, vy)`, with `vx`
pointing from the accretor to the donor and `vy` along the donor's motion.
