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

# Replace masked values by linear interpolation in velocity. Beyond the outermost
# good points the line is taken to be zero, as the continuum is subtracted.
function interpolate!(values, v, good)
    known = findall(good)
    for k in eachindex(values)
        good[k] && continue
        j = searchsortedfirst(known, k)
        if 1 < j <= length(known)
            a, b = known[j-1], known[j]
            values[k] = values[a] + (values[b] - values[a]) * (v[k] - v[a]) / (v[b] - v[a])
        else
            values[k] = zero(eltype(values))
        end
    end
    return values
end

function filtered(spectrum, good, units; rest, window)
    v = ascending(spectrum, velocity(spectrum; rest))
    spacing = (last(v) - first(v)) / (length(v) - 1)
    all(d -> isapprox(d, spacing; rtol = TOLERANCE), diff(v)) || throw(ArgumentError(
        "back-projection needs evenly spaced velocity bins; resample the spectra first"))
    values = interpolate!(samples(spectrum, units), v, good)
    return widths(v) .* sharpen(values, spacing; window)
end

"""
    reconstruct(BackProjection(), spectra, grid; rest, systemic = 0, window = 0)

Map of the line emission on `grid` by filtered back-projection. The spectra must be
continuum subtracted, evenly spaced in velocity, and cover the orbit (or half of
it) evenly. See [`assemble`](@ref) for the metadata and the other keywords.

A point whose flux or uncertainty is NaN or infinite is filled by interpolating its
neighbours, and a spectrum with no other points is left out, each with a warning.
"""
function reconstruct(::BackProjection, spectra::AbstractVector{<:AbstractSpectrum}, grid::Grid;
                     rest, systemic = 0, window = 0)
    units = fluxunit(spectra)
    good = [usable(spectrum, units) for spectrum in spectra]
    used = findall(any, good)
    isempty(used) && throw(ArgumentError("all points are masked"))
    masked = sum(k -> count(!, good[k]), used)
    masked > 0 && @warn "back-projection: interpolating $masked masked points"
    omitted = length(spectra) - length(used)
    omitted > 0 && @warn "back-projection: leaving out $omitted spectra with every point masked"
    profiles = reduce(vcat, [filtered(spectra[k], good[k], units; rest, window) for k in used])
    A = Threaded(assemble(spectra[used], grid; rest, systemic, subsamples = 1))
    # 2π times the phase step, 0.5 / N.
    smeared = (π / length(used)) .* (A' * profiles)
    values = reshape(map((x, a) -> iszero(a) ? zero(x) : x / a, smeared, areas(grid)), size(grid))
    return Tomogram(values, grid, units / KMS)
end

# Back-projection gives flux per unit velocity area, which has no bounded form on a sphere.
reconstruct(::BackProjection, ::AbstractVector{<:AbstractSpectrum}, ::Globe; kwargs...) =
    throw(ArgumentError("back-projection needs a grid on the plane, not a Globe"))
