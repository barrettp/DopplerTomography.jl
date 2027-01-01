const FINENESS = 3    # pixels of the blurring grid per standard deviation of the blur

"""
    Pixelwise()

A default with the same flux in every pixel, whatever its area in velocity. It depends
on the grid, unlike [`Uniform`](@ref). A pixel that the edge of the map cuts counts as a
whole one, so that a sliver gets a high brightness; [`Planewise`](@ref) avoids that.
"""
struct Pixelwise <: Prior end

function estimate!(default, ::Pixelwise, image, grid::Grid)
    sizes = reshape(areas(grid), size(grid))
    each = sum(sizes .* image) / count(!iszero, sizes)
    default .= ifelse.(sizes .> 0, each ./ sizes, zero(eltype(default)))
    return default
end

"""
    Planewise()

A default with the same flux in every unit of area on the plane of the grid: what a
uniform image on that plane implies. It depends on the grid, unlike [`Uniform`](@ref).
It is [`Pixelwise`](@ref) with the pixels that the edge cuts counted by their
[`fraction`](@ref).
"""
struct Planewise <: Prior end

# A `Planewise` prior made ready for one grid.
struct Parts{T} <: Prior
    parts::Matrix{T}
    areas::Vector{T}
end

function estimate!(default, prior::Parts, image, grid::Grid)
    sizes = reshape(prior.areas, size(grid))
    parts = ifelse.(sizes .> 0, prior.parts, 0)
    each = sum(sizes .* image) / sum(parts)
    default .= ifelse.(sizes .> 0, each .* parts ./ sizes, zero(eltype(default)))
    return default
end

estimate!(default, prior::Planewise, image, grid::Grid) =
    estimate!(default, prepare(prior, grid), image, grid)

"""
    Explicit <: Prior

A default given outright as a density in velocity, m(vx, vy), the same on every grid:
each pixel gets the integral of m over its velocity area, scaled to the flux of the map.
It is defined by `density(prior, velocity)`.
"""
abstract type Explicit <: Prior end

"""
    Stereographic(scale)

A default that is flat on the sphere of [`Globe`](@ref)`(scale)`: per unit velocity
area it falls as (1 + v²/scale²)⁻², v counted from zero.
"""
struct Stereographic{T} <: Explicit
    scale::T
end

"""
    Tapered(limit; power = 4)

A default flat in velocity out to the speed `limit` and falling as (limit/v)^power
beyond, so that its total is finite. `power` must be at least 4 for the default to stay
bounded at the infinity pole of a [`Globe`](@ref). Out to `limit` it is as flat as
[`Uniform`](@ref).
"""
struct Tapered{T} <: Explicit
    limit::T
    power::T
end

function Tapered(limit; power = 4)
    fastest = float(bare(limit, KMS))
    fastest > 0 || throw(ArgumentError("the limit must be positive"))
    power >= 4 || throw(ArgumentError("the power must be at least 4"))
    return Tapered(fastest, oftype(fastest, power))
end

density(prior::Stereographic, velocity) = falloff(float(bare(prior.scale, KMS)), velocity)
density(prior::Tapered, velocity) = (prior.limit / max(hypot(velocity...), prior.limit))^prior.power

# An `Explicit` prior made ready for one grid: the shape of the default.
struct Shaped{T} <: Prior
    shape::Matrix{T}
    areas::Vector{T}
end

function estimate!(default, prior::Shaped, image, grid::Grid)
    level = sum(prior.areas .* vec(image)) / sum(prior.areas .* vec(prior.shape))
    return default .= level .* prior.shape
end

estimate!(default, prior::Explicit, image, grid::Grid) =
    estimate!(default, prepare(prior, grid), image, grid)

"""
    Blurred(fwhm)

A default that is the map blurred in velocity by a Gaussian of width `fwhm` in km/s,
the same on every grid: the blur is made on a fine Cartesian lattice and integrated
over each pixel. On a [`Cartesian`](@ref) grid [`Smooth`](@ref) is nearly the same.
"""
struct Blurred{T} <: Prior
    fwhm::T
end

# A `Blurred` prior made ready for one grid: `deposit[a, j]` is the velocity area that
# pixel `j` puts on lattice point `a`.
struct Smoothing{M,K,T} <: Prior
    deposit::M
    kernel::K
    coverage::Matrix{T}
    areas::Vector{T}
end

"""
    prepare(prior, grid)

The form of `prior` that [`estimate!`](@ref) applies repeatedly to maps on `grid`.
"""
prepare(prior::Prior, grid::Grid) = prior
prepare(::Planewise, grid::Grid) = Parts(fraction(grid), areas(grid))

prepare(prior::Explicit, grid::Grid) =
    Shaped(average(velocity -> density(prior, velocity), grid), areas(grid))

# A smooth default on a `Mapped` grid is one blurred in velocity.
prepare(prior::Smooth, grid::Mapped) = prepare(Blurred(prior.fwhm), grid)
estimate!(default, prior::Smooth, image, grid::Mapped) =
    estimate!(default, Blurred(prior.fwhm), image, grid)

prepare(::Blurred, ::Globe) = throw(ArgumentError(
    "a blur in velocity does not reach the whole sphere: use Uniform() on a Globe"))
usual(::Globe) = Uniform()

function prepare(prior::Blurred, grid::Grid)
    sigma = bare(prior.fwhm, KMS) / WIDTH
    sigma > 0 || throw(ArgumentError("the width of the blur must be positive"))
    cells = [points(grid, k) for k in 1:length(grid)]
    farthest = maximum(cell -> maximum(p -> maximum(abs, first(p)), cell), cells)
    pitch = sigma / FINENESS
    half = ceil(Int, (farthest + CUTOFF * sigma) / pitch)
    lattice = (-half:half) .* pitch
    n = length(lattice)
    rows, columns, shares = Int[], Int[], Float64[]
    for (j, cell) in enumerate(cells), ((vx, vy), share) in cell
        iszero(share) && continue
        # Split between the four nearest points of the lattice.
        x, y = (vx - first(lattice)) / pitch, (vy - first(lattice)) / pitch
        i, k = floor(Int, x), floor(Int, y)
        s, t = x - i, y - k
        for (di, wx) in ((0, 1 - s), (1, s)), (dk, wy) in ((0, 1 - t), (1, t))
            push!(rows, clamp(i + di + 1, 1, n) + n * (clamp(k + dk + 1, 1, n) - 1))
            push!(columns, j)
            push!(shares, share * wx * wy)
        end
    end
    deposit = sparse(rows, columns, shares, n^2, length(grid))
    kernel = [exp(-((a - b) / sigma)^2 / 2) for a in lattice, b in lattice]
    covered = reshape(deposit * ones(length(grid)), n, n)
    coverage = kernel * covered * transpose(kernel)
    return Smoothing(deposit, kernel, coverage, areas(grid))
end

estimate!(default, prior::Blurred, image, grid::Grid) =
    estimate!(default, prepare(prior, grid), image, grid)

# The blurred flux over the blurred area, so that a constant map is left as it is.
function estimate!(default, prior::Smoothing, image, grid::Grid)
    n = size(prior.kernel, 1)
    spread = reshape(prior.deposit * vec(image), n, n)
    total = prior.kernel * spread * transpose(prior.kernel)
    level = map((f, c) -> iszero(c) ? zero(f) : f / c, total, prior.coverage)
    values = prior.deposit' * vec(level)
    default .= reshape(map((v, a) -> iszero(a) ? zero(v) : v / a, values, prior.areas), size(grid))
    return default
end
