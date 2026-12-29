# Spectra from FITS files

This tutorial reads a time series of spectra with
[FITSFiles.jl](https://github.com/JuliaAstro/FITSFiles.jl) and maps the Hα emission.

There is one file per exposure, laid out as the reduced spectra of the
[ESO Science Archive](https://archive.eso.org) are: the time of the exposure is in the
primary header, and a binary table holds one row whose cells are the wavelength, flux
and error arrays. The files used here are **simulated**, so that the page builds without
downloading anything; [`simulate.jl`](https://github.com/barrettp/DopplerTomography.jl/blob/main/docs/simulate.jl)
writes them. They imitate the short-period binary WZ Sge, and
[A real example](wzsge.md) maps the real thing.

```@setup fits
using DopplerTomography
include(joinpath(pkgdir(DopplerTomography), "docs", "simulate.jl"))
using CairoMakie
CairoMakie.activate!(type = "png")
```

The ephemeris gives a time at which the donor is nearest the observer, and the period.
For WZ Sge the eclipse ephemeris of
[Patterson et al. (2018)](https://arxiv.org/abs/1801.00189) marks the eclipse of the
bright spot, which follows that moment by 0.046 cycles
([Steeghs et al. 2001](https://arxiv.org/abs/astro-ph/0109311)):

```@example fits
const PERIOD = 0.05668784689                              # d
const EPOCH = 37547.22891 - 0.046 * PERIOD                # MJD, donor nearest us

paths = Simulation.simulate(mktempdir(); epoch = EPOCH, period = PERIOD)
length(paths)
```

## Looking at a file

`fits` returns the header-data units of a file. Their data are read only when used.

```@example fits
using FITSFiles

hdus = fits(first(paths))
info(hdus)
```

```@example fits
header = hdus[1].cards
(header["OBJECT"], header["MJD-OBS"], header["EXPTIME"])
```

```@example fits
table = hdus[2].data
(keys(table), size(table.WAVE))
```

## Reading one exposure

The map needs, for each exposure, the line profile with the continuum subtracted, its
uncertainties, the orbital phase at mid-exposure and the length of the exposure in
cycles. Here the continuum is a straight line fitted on both sides of Hα.

```@example fits
using DopplerTomography, Measurements, SpectrumBase, Unitful

const REST = 656.281u"nm"                   # Hα in air
const LIMIT = 2500                          # km/s, half width of the window kept
const SIDE = 1800                           # km/s, beyond which there is only continuum
const LIGHT = 299792.458                    # km/s
const DAY = 86400                           # s
const FLUX = u"erg/s/cm^2/angstrom"

function load(path)
    hdus = fits(path)
    header, table = hdus[1].cards, hdus[2].data
    wave = vec(table.WAVE) .* u"nm"
    counts, errors = Float64.(vec(table.FLUX)), Float64.(vec(table.ERR))

    speed = LIGHT .* (ustrip.(wave ./ REST) .- 1)
    keep = abs.(speed) .< LIMIT
    side = keep .& (abs.(speed) .> SIDE)
    line = [one.(speed) speed]
    continuum = line * (line[side, :] \ counts[side])
    profile = (counts .- continuum)[keep] .± errors[keep]

    duration = Float64(header["EXPTIME"]) / DAY
    middle = Float64(header["MJD-OBS"]) + duration / 2
    return spectrum(wave[keep], profile .* FLUX;
                    phase = mod((middle - EPOCH) / PERIOD, 1), exposure = duration / PERIOD)
end

spectra = load.(paths)
length(spectra)
```

## The trailed spectrogram

Stacking the profiles in order of phase shows the two peaks of the accretion disc and
the sine waves of the bright spot and the donor.

```@example fits
using CairoMakie

const SYSTEMIC = -72u"km/s"

sorted = sort(spectra; by = s -> s.phase)
speeds = velocity(first(sorted); rest = REST)
trail = reshape(flux(sorted), length(speeds), :)

figure = Figure(size = (600, 420))
axis = Axis(figure[1, 1]; xlabel = "velocity (km/s)", ylabel = "orbital phase")
heatmap!(axis, speeds, [s.phase for s in sorted], trail; colormap = :magma)
figure
```

## The maps

`systemic` is the velocity of the binary's centre of mass, and `fwhm` the width of the
line from one point of the flow. Keep the pixels no larger than `fwhm`.

```@example fits
const FWHM = 80u"km/s"
grid = Cartesian(2000u"km/s"; spacing = 40u"km/s")

mapped = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)
quick = reconstruct(BackProjection(), spectra, grid; rest = REST, systemic = SYSTEMIC, window = 100u"km/s")

function draw(tomogram; title)
    speeds = first.(tomogram.grid[:, 1])
    figure = Figure(size = (520, 440))
    axis = Axis(figure[1, 1]; title, xlabel = "vx (km/s)", ylabel = "vy (km/s)",
                aspect = DataAspect())
    image = heatmap!(axis, speeds, speeds, Matrix(tomogram); colormap = :magma)
    Colorbar(figure[1, 2], image)
    return figure
end

draw(mapped; title = "maximum entropy")
```

```@example fits
draw(quick; title = "back-projection")
```

The ring is the disc, the spot at the top is the donor on the positive `vy` axis, and
the one at upper left is where the gas stream strikes the disc.

## Checking the fit

[`assemble`](@ref) gives the matrix that predicts the spectra from a map, so the fit
can be compared with the data. Maximum entropy stops at a reduced χ² of one.

```@example fits
A = assemble(spectra, grid; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)
chisq(spectra, A * vec(mapped))
```

## The inside-out map

The same spectra on an [`InsideOut`](@ref) grid put the fastest gas in the middle.

```@example fits
inner = InsideOut(2000u"km/s"; spacing = 40u"km/s")
inverted = reconstruct(MaximumEntropy(), spectra, inner; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)

coordinates = [plane(inner, i, 1)[1] for i in axes(inner, 1)]
figure = Figure(size = (520, 440))
axis = Axis(figure[1, 1]; title = "inside-out", xlabel = "X", ylabel = "Y", aspect = DataAspect())
heatmap!(axis, coordinates, coordinates, flux(inverted); colormap = :magma)
donor = plane(inner, (0, 493))
scatter!(axis, [donor[1]], [donor[2]]; color = :transparent, strokecolor = :white,
         strokewidth = 1.5, markersize = 18)
figure
```

The circle marks the velocity of the donor.

## With your own data

- **Times** must be barycentric (or heliocentric) before they become phases. The light
  travel time across the Earth's orbit reaches eight minutes, a tenth of the orbit of
  WZ Sge. Archive headers usually give UTC at the observatory, as `MJD-OBS`.
- **Wavelengths** and `rest` must both be in air or both in vacuum.
- **Continuum** windows must be free of line emission. If they hold line wings, too much
  is subtracted, no positive map fits, and maximum entropy follows the noise instead.
- **Uncertainties** set how closely maximum entropy fits. Check the error column
  against the scatter in a stretch of continuum.
- **Bad pixels** are masked by giving them a `NaN` flux or an infinite uncertainty.
- **Telluric lines** and other emission lines inside the window should be masked too.
