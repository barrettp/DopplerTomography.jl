const BLUR = 200.0          # FWHM in km/s of the standard smooth default
const STEPS = 40            # most values of the entropy weight to try
const ITERATIONS = 1000     # most L-BFGS iterations for one weight
const HISTORY = 20          # L-BFGS memory
const PRECISION = 1e-10     # relative change of the objective that ends a solution
const MATCH = 0.01          # allowed relative miss of the target χ²
const CHANGE = 0.01         # allowed last change of the map, relative to its peak
const LEAP = log(5.0)       # largest step in the logarithm of the weight
const SLOPES = (0.1, 2.0)   # range of d(ln χ²) / d(ln weight)
const FLOOR = 1e-8          # smallest weight, relative to the first

"""
    Prior

The default image of maximum entropy: what the map would be with no data.
"""
abstract type Prior end

"""
    Uniform()

A flat default with the mean of the map, weighted by pixel area.
"""
struct Uniform <: Prior end

"""
    Smooth(fwhm)

A default that is the map blurred by a Gaussian of width `fwhm` in km/s, so that
the data alone fix the structure on larger scales. On an [`InsideOut`](@ref) grid
the flux in each pixel is blurred on the inside-out plane, and on a [`Mapped`](@ref)
grid the blur is in velocity, as with [`Blurred`](@ref).
"""
struct Smooth{T} <: Prior
    fwhm::T
end

# The default of a reconstruction on a grid.
usual(::Grid) = Smooth(BLUR)

"""
    estimate!(default, prior, image, grid)

Fill `default` with the default image that `prior` derives from `image`.
"""
function estimate!(default, ::Uniform, image, grid::Grid)
    sizes = reshape(areas(grid), size(grid))
    return fill!(default, sum(sizes .* image) / sum(sizes))
end

function blur(axis, sigma)
    kernel = [exp(-((a - b) / sigma)^2 / 2) for a in axis, b in axis]
    return kernel ./ sum(kernel; dims = 2)
end

function estimate!(default, prior::Smooth, image, grid::Cartesian)
    sigma = bare(prior.fwhm, KMS) / WIDTH
    default .= blur(grid.vx, sigma) * image * transpose(blur(grid.vy, sigma))
    return default
end

function estimate!(default, prior::Smooth, image, grid::InsideOut)
    sigma = bare(prior.fwhm, KMS) / WIDTH
    sizes = reshape(areas(grid), size(grid))
    inside = sizes .> 0
    kernel = blur(grid.axis, sigma)
    total = kernel * (sizes .* image) * transpose(kernel)
    covered = kernel * inside * transpose(kernel)
    default .= ifelse.(inside, total ./ covered ./ sizes, zero(eltype(default)))
    return default
end

# Entropy of one pixel, after Skilling: zero at the default, negative elsewhere.
gain(i, q) = iszero(i) ? -q : i - q - i * log(i / q)

"""
    entropy(image, default)

Entropy `Σ I - q - I ln(I/q)` of a positive image relative to its default.
"""
entropy(image, default) = sum(Base.broadcasted(gain, image, default))

# Data and inverse variances; points that are not finite are masked with weight zero.
function observations(spectra)
    units = fluxunit(spectra)
    data = flux(spectra)
    errors = reduce(vcat, [uncertainties(spectrum, units) for spectrum in spectra])
    good = reduce(vcat, [usable(spectrum, units) for spectrum in spectra])
    any(iszero, errors[good]) && throw(ArgumentError(
        "every flux needs an uncertainty: attach them with `flux .± errors`; an infinite one masks a point"))
    weights = ifelse.(good, inv.(errors) .^ 2, zero(eltype(errors)))
    all(iszero, weights) && throw(ArgumentError("all points are masked"))
    return ifelse.(good, data, zero(eltype(data))), weights
end

misfit(model, data, weights) = sum(weights .* abs2.(model .- data)) / count(!iszero, weights)

"""
    chisq(spectra, model)

Reduced χ² of `model`, ordered as `flux(spectra)`, over the unmasked points.
"""
chisq(spectra::AbstractVector{<:AbstractSpectrum}, model::AbstractVector) =
    misfit(model, observations(spectra)...)

"""
    MaximumEntropy <: Inversion

The map of greatest entropy among those that fit the data to a chosen χ²
(Marsh & Horne 1988).
"""
struct MaximumEntropy <: Inversion end

# Minimise χ²·N/2 - weight·entropy. The unknown is the flux in each pixel, in units of
# the flux of a pixel of typical area at unit intensity; `scale` turns it back into
# intensity. The variable is its square root, which keeps the map positive and makes
# the curvature of the entropy nearly uniform.
function solve(A, scale, data, weights, default, weight, image; iterations)
    tiny = floatmin(eltype(image))
    function objective!(value, gradient, root)
        trial = abs2.(root) .+ tiny
        residual = A * (scale .* trial) .- data
        if gradient !== nothing
            slope = scale .* (A' * (weights .* residual))
            gradient .= 2 .* root .* (slope .+ weight .* log.(trial ./ default))
        end
        value === nothing && return nothing
        return sum(weights .* abs2.(residual)) / 2 - weight * entropy(trial, default)
    end
    options = Options(; iterations, f_reltol = PRECISION, g_abstol = 0.0, show_warnings = false)
    result = optimize(only_fg!(objective!), sqrt.(image), LBFGS(m = HISTORY), options)
    return abs2.(minimizer(result))
end

# Vary the entropy weight until the fit reaches the target and the map, which the
# default follows, stops changing.
function search(A, data, weights, grid, prior; target, steps, iterations, change)
    sizes = areas(grid)
    # Areas relative to their mean, all one on a grid of equal pixels. Empty pixels stay zero.
    shares = sizes ./ (sum(sizes) / count(>(0), sizes))
    scale = map(share -> iszero(share) ? share : inv(share), shares)
    flat = ones(eltype(A), length(grid))
    misfit(A * flat, data, weights) <= target && return flat .* (shares .> 0)
    pixels = shares .* flat
    image = scale .* pixels
    default = similar(image)
    first_weight = maximum(abs, scale .* (A' * (weights .* (A * image .- data))))
    weight, slope = first_weight, 1.0
    previous = nothing
    fit = Inf
    ready = prepare(prior, grid)
    for _ in 1:steps
        estimate!(reshape(default, size(grid)), ready, reshape(image, size(grid)), grid)
        level = max.(shares .* default, floatmin(eltype(default)))
        next = solve(A, scale, data, weights, level, weight, pixels; iterations)
        moved = maximum(abs, next .- pixels) / maximum(next)
        pixels = next
        image = scale .* pixels
        fit = misfit(A * image, data, weights)
        miss = log(fit / target)
        abs(miss) <= MATCH && moved <= change && return image
        if previous !== nothing && !(weight ≈ previous.weight)
            slope = clamp((miss - previous.miss) / log(weight / previous.weight), SLOPES...)
        end
        previous = (; weight, miss)
        weight = max(weight * exp(clamp(-miss / slope, -LEAP, LEAP)), FLOOR * first_weight)
    end
    @warn "maximum entropy stopped at χ² = $(round(fit; sigdigits = 4)), not the target $target; " *
          "check the uncertainties, and that the grid spacing is not coarser than `fwhm` or the velocity bins"
    return image
end

"""
    reconstruct(MaximumEntropy(), spectra, grid; rest, fwhm, systemic = 0,
                prior = Smooth(200), target = 1)

Maximum entropy map of the line emission on `grid`. The spectra must be continuum
subtracted and their fluxes must carry uncertainties (`flux .± errors`). A point
with an infinite uncertainty, or a flux or uncertainty that is NaN, is masked.

`fwhm` is the width of the line profile from one point, instrument included, and
`target` is the reduced χ² to reach; a warning is given if it is not reached.
`prior` chooses the default image; on a [`Globe`](@ref) it is [`Uniform`](@ref) unless
given. `steps` and `iterations` limit the work, which
ends when the map changes by less than `change` of its peak. See
[`assemble`](@ref) for the metadata and the other keywords.
"""
function reconstruct(::MaximumEntropy, spectra::AbstractVector{<:AbstractSpectrum}, grid::Grid;
                     rest, fwhm, systemic = 0, subsamples = SUBSAMPLES, prior = usual(grid),
                     target = 1, steps = STEPS, iterations = ITERATIONS, change = CHANGE)
    data, weights = observations(spectra)
    A = Threaded(assemble(spectra, grid; rest, systemic, fwhm, subsamples))
    # Work in units of the flat map that fits best, whatever the flux units are.
    flat = A * ones(eltype(A), length(grid))
    level = sum(weights .* data .* flat) / sum(weights .* abs2.(flat))
    level > 0 || throw(ArgumentError(
        "the line flux is not positive; maximum entropy needs emission above the continuum"))
    image = search(A, data ./ level, weights .* level^2, grid, prior;
                   target, steps, iterations, change)
    values = reshape(level .* image, size(grid))
    return Tomogram(values, grid, fluxunit(spectra) / KMS)
end
