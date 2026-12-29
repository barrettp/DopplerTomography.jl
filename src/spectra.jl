const ANGSTROM = u"angstrom"
const LIGHTSPEED = SpectrumBase.SPEED_OF_LIGHT / 1000  # km/s

"""
    velocity(spectrum; rest)

Radial velocity in km/s of each point of a spectrum, relative to the rest
wavelength `rest` of the line. Plain wavelengths are in angstrom.
"""
velocity(spectrum::SingleSpectrum; rest) =
    LIGHTSPEED .* (bare.(spectral_axis(spectrum), ANGSTROM) ./ bare(rest, ANGSTROM) .- 1)

# Rows of the projection matrix run in order of increasing wavelength.
ascending(spectrum, values) = issorted(spectral_axis(spectrum)) ? values : reverse(values)

fluxunit(spectra) = unit(eltype(flux_axis(first(spectra))))

# Stripping units from a `Measurement` allocates, so its value or uncertainty is taken first.
samples(spectrum, units) =
    ascending(spectrum, ustrip.(units, Measurements.value.(flux_axis(spectrum))))

uncertainties(spectrum, units) =
    ascending(spectrum, ustrip.(units, Measurements.uncertainty.(flux_axis(spectrum))))

# A point is masked unless its flux and its uncertainty are both finite.
usable(spectrum, units) =
    isfinite.(samples(spectrum, units)) .& isfinite.(uncertainties(spectrum, units))

"""
    flux(spectra)

Data vector matching the rows of [`assemble`](@ref): the fluxes of all spectra, in
the units of the first, each in order of increasing wavelength.
"""
function flux(spectra::AbstractVector{<:AbstractSpectrum})
    units = fluxunit(spectra)
    return reduce(vcat, [samples(spectrum, units) for spectrum in spectra])
end
