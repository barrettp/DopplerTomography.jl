# A real example: WZ Sge

WZ Sge is a short-period cataclysmic variable and a classic target of Doppler
tomography. This page maps its Hα emission from 33 spectra of 100 s each, taken with
X-shooter on the VLT on 11 June 2025, a little more than one 82-minute orbit.

The spectra are public in the [ESO Science Archive](https://archive.eso.org). The
repository holds their Hα region, 1.1 MB in
[`docs/data/wzsge`](https://github.com/barrettp/DopplerTomography.jl/tree/main/docs/data),
so that this page builds without downloading anything.

*Based on data obtained from the ESO Science Archive Facility with DOI
<https://doi.org/10.18727/archive/71>, under ESO programme 115.288W.001. The data are
ESO's, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), here cut to
649–664 nm with their headers kept.*

```@setup wzsge
using DopplerTomography
using CairoMakie
CairoMakie.activate!(type = "png")
```

## Finding the data

Reduced spectra in the archive can be searched through its
[spectral query form](https://archive.eso.org/scienceportal/home), or with an ADQL
query of the table `ivoa.ObsCore` sent to `https://archive.eso.org/tap_obs`:

```sql
SELECT dp_id, t_min, t_exptime, em_min, em_max
FROM ivoa.ObsCore
WHERE dataproduct_type = 'spectrum' AND instrument_name = 'XSHOOTER'
  AND proposal_id = '115.288W.001'
  AND CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', 301.904, 17.704, 0.02)) = 1
ORDER BY t_min
```

It returns the three arms of the spectrograph. The files of the red arm, from 534 to
1020 nm, hold Hα. Each `dp_id` names a file, which can be downloaded from
`https://dataportal.eso.org/dataPortal/file/` followed by the identifier.
[`extract.jl`](https://github.com/barrettp/DopplerTomography.jl/blob/main/docs/extract.jl)
does that for these 33 and keeps the region around Hα.

## Reading the files

`fits` reads a gzipped file as it is, and a URL too, so the same code reads the extract,
a downloaded original or the archive. ESO's headers depart from the FITS standard in two
harmless ways, whose warnings are silenced here.

```@example wzsge
using FITSFiles, Logging

folder = joinpath(pkgdir(DopplerTomography), "docs", "data", "wzsge")
paths = filter(endswith(".fits.gz"), readdir(folder; join = true))

exposures = with_logger(ConsoleLogger(stderr, Logging.Error)) do
    [fits(path) for path in paths]
end

header = first(exposures)[1].cards
(header["OBJECT"], header["DATE-OBS"], header["SPECSYS"], header["ESO QC VRAD BARYCOR"])
```

## Times and phases

The wavelengths are those seen at the observatory (`TOPOCENT`), and `MJD-OBS` is in
UTC. Both have to be moved to the centre of mass of the solar system: the velocities
with the correction in the header, and the times with the light travel time, which
[SOFA.jl](https://github.com/JuliaAstro/SOFA.jl) gives from the position of the Earth.

```@example wzsge
using LinearAlgebra, SOFA

const LIGHT = 299792.458                        # km/s
const AU = 1.495978707e8                        # km
const DAY = 86400                               # s
const TDB = 69.184                              # s, TDB - UTC in 2025
const RA, DEC = 301.90299, 17.70377             # degrees
const STAR = [cosd(DEC) * cosd(RA), cosd(DEC) * sind(RA), sind(DEC)]

# Barycentric Julian date, in TDB, of a time in UTC.
function barycenter(mjd)
    earth = SOFA.epv00(2400000.5, mjd + TDB / DAY).bary[1]
    return 2400000.5 + mjd + (TDB + dot(earth, STAR) * AU / LIGHT) / DAY
end
nothing # hide
```

The [eclipse ephemeris](https://arxiv.org/abs/1801.00189) times the eclipse of the bright
spot, which comes 0.046 cycles after the donor passes in front of the white dwarf
([Steeghs et al. 2001](https://arxiv.org/abs/astro-ph/0109311)). Phase zero is the latter.

```@example wzsge
const PERIOD = 0.05668784689                    # d
const ECLIPSE = 2437547.72891                   # BJD
const OFFSET = 0.046                            # cycles
nothing # hide
```

## Profiles

Three things make real spectra differ from the simulated ones.

- The slit lets through more light in some exposures than in others, so each spectrum
  is divided by its own continuum.
- The disc is seen nearly edge on and absorbs the core of the line. A map of emission
  cannot produce a dip, so the points within 250 km/s of it are masked.
- The bright spot changes strength with orbital phase, which tomography assumes it does
  not. An error of 15 % of the line is added to every point to allow for it.

The last two are choices, made for the maximum entropy fit alone.

```@example wzsge
using Measurements, SpectrumBase, Unitful

const REST = 656.281u"nm"                       # Hα in air
const LIMIT = 3000                              # km/s, half width of the window kept
const SIDE = 2300                               # km/s, beyond which there is only continuum
const DIP = -100                                # km/s, velocity of the absorption

function load(hdus; core = 0, floor = 0)
    header, table = hdus[1].cards, hdus[2].data
    shift = 1 + header["ESO QC VRAD BARYCOR"] / LIGHT
    wave = 10 .* vec(table.WAVE) .* shift       # Å
    speed = LIGHT .* (wave ./ ustrip(u"angstrom", REST) .- 1)
    keep = abs.(speed) .< LIMIT
    good = vec(table.QUAL) .== 0

    side = keep .& good .& (abs.(speed) .> SIDE)
    counts, errors = vec(table.FLUX), vec(table.ERR)
    line = [one.(speed) speed]
    continuum = line * (line[side, :] \ counts[side])

    profile = ifelse.(good, counts ./ continuum .- 1, NaN)
    sigma = hypot.(errors ./ continuum, floor .* profile)
    sigma[abs.(speed .- DIP) .< core] .= Inf

    duration = Float64(header["EXPTIME"]) / DAY
    middle = Float64(header["MJD-OBS"]) + duration / 2
    phase = mod((barycenter(middle) - ECLIPSE) / PERIOD + OFFSET, 1)
    return spectrum(wave[keep], profile[keep] .± sigma[keep]; phase, exposure = duration / PERIOD)
end

spectra = load.(exposures)
fitted = load.(exposures; core = 250, floor = 0.15)
nothing # hide
```

The profile is in units of the continuum, and plain wavelengths are in angstrom.

```@example wzsge
using CairoMakie

sorted = sort(spectra; by = s -> s.phase)
speeds = velocity(first(sorted); rest = REST)
trail = reshape(flux(sorted), length(speeds), :)

figure = Figure(size = (600, 420))
axis = Axis(figure[1, 1]; xlabel = "velocity (km/s)", ylabel = "orbital phase")
heatmap!(axis, speeds, [s.phase for s in sorted], trail; colormap = :magma)
figure
```

The two peaks of the disc straddle the absorbed core, and the bright spot weaves
between them.

## The maps

The systemic velocity of WZ Sge is −72 km/s.

```@example wzsge
const SYSTEMIC = -72u"km/s"
const FWHM = 80u"km/s"
grid = Cartesian(2400u"km/s"; spacing = 40u"km/s")

mapped = reconstruct(MaximumEntropy(), fitted, grid; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)
quick = reconstruct(BackProjection(), spectra, grid; rest = REST, systemic = SYSTEMIC,
                    window = 100u"km/s")

function draw(x, values; title, xlabel = "vx (km/s)", ylabel = "vy (km/s)")
    figure = Figure(size = (520, 440))
    axis = Axis(figure[1, 1]; title, xlabel, ylabel, aspect = DataAspect())
    image = heatmap!(axis, x, x, values; colormap = :magma)
    Colorbar(figure[1, 2], image)
    return figure
end

draw(first.(grid[:, 1]), Matrix(mapped); title = "maximum entropy")
```

```@example wzsge
draw(first.(grid[:, 1]), Matrix(quick); title = "back-projection")
```

Both show the ring of the disc and, at upper left near (−680, 480) km/s, the bright spot
where the gas stream is expected to strike it. That it falls there is a check of the
phase zero and of the signs of the velocities.

## How far to trust it

```@example wzsge
A = assemble(fitted, grid; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)
chisq(fitted, A * vec(mapped))
```

This value is the target of the fit, and it is reached only because of the mask and the
added error: without them no positive map does better than a reduced χ² of about 19.
The data cover little more than one orbit, so take the lumps around the ring as
uncertain. The back-projection uses every point, and its hole in the middle is partly the
absorption.

## The inside-out map

```@example wzsge
inner = InsideOut(2400u"km/s"; spacing = 48u"km/s")
inverted = reconstruct(MaximumEntropy(), fitted, inner; rest = REST, systemic = SYSTEMIC, fwhm = FWHM)

coordinates = [plane(inner, i, 1)[1] for i in axes(inner, 1)]
draw(coordinates, flux(inverted); title = "inside-out", xlabel = "X", ylabel = "Y")
```
