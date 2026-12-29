const TOLERANCE = 0.05  # allowed relative variation of the velocity bins

"""
    Inversion

Method of turning spectra into a map, given to [`reconstruct`](@ref).
"""
abstract type Inversion end

"""
    BackProjection <: Inversion

Filtered back-projection (Marsh 2001; Marsh 2021, eq. 23).
"""
struct BackProjection <: Inversion end

convolve(kernel, f) = [sum(m -> kernel(n - m) * f[m], eachindex(f)) for n in eachindex(f)]

# Band-limited |s| filter sampled in velocity, for unit bin spacing.
ramp(k) = iszero(k) ? 1 / 4 : isodd(k) ? -1 / (π * k)^2 : 0.0

function smooth(f, spacing, sigma)
    iszero(sigma) && return f
    half = ceil(Int, CUTOFF * sigma / spacing)
    gauss(k) = exp(-(k * spacing / sigma)^2 / 2)
    total = sum(gauss, -half:half)
    return convolve(k -> abs(k) <= half ? gauss(k) / total : 0.0, f)
end

"""
    sharpen(flux, spacing; window = 0)

Apply the back-projection filter to a line profile sampled every `spacing` km/s.
`window` is the FWHM in km/s of a Gaussian that suppresses noise; zero applies none.
"""
sharpen(flux::AbstractVector{<:Real}, spacing; window = 0) =
    convolve(ramp, smooth(flux, spacing, bare(window, KMS) / WIDTH)) ./ spacing

function filtered(spectrum, units; rest, window)
    v = ascending(spectrum, velocity(spectrum; rest))
    spacing = (last(v) - first(v)) / (length(v) - 1)
    all(d -> isapprox(d, spacing; rtol = TOLERANCE), diff(v)) || throw(ArgumentError(
        "back-projection needs evenly spaced velocity bins; resample the spectra first"))
    return widths(v) .* sharpen(samples(spectrum, units), spacing; window)
end

"""
    reconstruct(BackProjection(), spectra, grid; rest, systemic = 0, window = 0)

Map of the line emission on `grid` by filtered back-projection. The spectra must be
continuum subtracted, evenly spaced in velocity, and cover the orbit (or half of
it) evenly. See [`assemble`](@ref) for the metadata and the other keywords.
"""
function reconstruct(::BackProjection, spectra::AbstractVector{<:AbstractSpectrum}, grid::Grid;
                     rest, systemic = 0, window = 0)
    units = fluxunit(spectra)
    profiles = reduce(vcat, [filtered(spectrum, units; rest, window) for spectrum in spectra])
    A = assemble(spectra, grid; rest, systemic, subsamples = 1)
    # 2π times the phase step, 0.5 / N.
    smeared = (π / length(spectra)) .* (A' * profiles)
    values = reshape(smeared, size(grid)) ./ [area(grid, j) for j in LinearIndices(grid)]
    return Tomogram(values, grid, units / KMS)
end
