const KMS = u"km/s"
const SAMPLES = 3    # sample points per side of an inside-out pixel

bare(x::Real, ::Units) = x
bare(x::Quantity, units::Units) = ustrip(units, x)

"""
    Grid{T} <: AbstractMatrix{NTuple{2,T}}

Pixels in velocity space: `grid[i, j]` is the `(vx, vy)` of a pixel in km/s.
`vx` points from the accretor to the donor and `vy` along the donor's motion.
"""
abstract type Grid{T} <: AbstractMatrix{NTuple{2,T}} end

"""
    Cartesian(limit; spacing, center = (0, 0))
    Cartesian(vx, vy; center = (0, 0))

Grid of equal rectangular pixels. The first form covers `-limit:spacing:limit` on
both axes about the velocity `center`; plain numbers are in km/s. In the second
form `vx` and `vy` are relative to `center`.
"""
struct Cartesian{T,R<:AbstractRange{T}} <: Grid{T}
    vx::R
    vy::R
    center::NTuple{2,T}
end

velocities(::Type{T}, center) where {T} = (T(bare(center[1], KMS)), T(bare(center[2], KMS)))

Cartesian(vx::R, vy::R; center = (0, 0)) where {T,R<:AbstractRange{T}} =
    Cartesian{T,R}(vx, vy, velocities(T, center))

function axis(limit, spacing)
    width = float(bare(spacing, KMS))
    half = round(Int, bare(limit, KMS) / width)
    return (-half:half) .* width
end

function Cartesian(limit; spacing, center = (0, 0))
    values = axis(limit, spacing)
    return Cartesian(values, values; center)
end

Base.size(grid::Cartesian) = (length(grid.vx), length(grid.vy))
Base.getindex(grid::Cartesian, i::Int, j::Int) = grid.center .+ (grid.vx[i], grid.vy[j])

"""
    InsideOut(limit; spacing, center = (0, 0), samples = 3)

Grid of the inside-out framework (Kotze et al. 2015): square pixels of side
`spacing` on a plane in which the distance from the middle is `limit` minus the
speed and the direction is that of the velocity. The fastest gas is in the middle
and `center` is the rim. Speeds are relative to `center`; plain numbers are in km/s.

The velocity pixels are very unequal. Each is sampled at `samples` points per side.
"""
struct InsideOut{T,R<:AbstractRange{T}} <: Grid{T}
    axis::R
    limit::T
    center::NTuple{2,T}
    samples::Int
end

function InsideOut(limit; spacing, center = (0, 0), samples = SAMPLES)
    samples > 0 || throw(ArgumentError("samples must be positive"))
    values = axis(limit, spacing)
    T = eltype(values)
    return InsideOut{T,typeof(values)}(values, last(values), velocities(T, center), samples)
end

Base.size(grid::InsideOut) = (length(grid.axis), length(grid.axis))

# Velocity, relative to the center, of the point (x, y) of the inside-out plane.
function unfold(grid::InsideOut, x, y)
    radius = hypot(x, y)
    iszero(radius) && return (grid.limit, zero(grid.limit))
    speed = max(grid.limit - radius, zero(radius))
    return (speed * x / radius, speed * y / radius)
end

Base.getindex(grid::InsideOut, i::Int, j::Int) = grid.center .+ unfold(grid, grid.axis[i], grid.axis[j])

# Velocity area per unit area of the plane.
function density(grid::InsideOut, x, y)
    radius = hypot(x, y)
    return 0 < radius < grid.limit ? (grid.limit - radius) / radius : zero(radius)
end

# An antiderivative of 1/hypot(x, y) in both x and y.
antiderivative(x, y) = (iszero(x) ? zero(x) : x * asinh(y / abs(x))) +
                       (iszero(y) ? zero(y) : y * asinh(x / abs(y)))

"""
    points(grid, index...)

The `((vx, vy), area)` pairs that make up a pixel; the areas add to `area`.
"""
points(grid::Grid, index...) = ((grid[index...], area(grid, index...)),)

points(grid::InsideOut, k::Int) = points(grid, Tuple(CartesianIndices(grid)[k])...)

function points(grid::InsideOut, i::Int, j::Int)
    side = step(grid.axis)
    x, y = grid.axis[i], grid.axis[j]
    offsets = ((1:grid.samples) .- (grid.samples + 1) / 2) .* (side / grid.samples)
    spots = vec([(x + a, y + b) for a in offsets, b in offsets])
    shares = [density(grid, u, w) * (side / grid.samples)^2 for (u, w) in spots]
    total = sum(shares)
    # A pixel wholly inside the rim has an exact area, which sampling misses near the middle.
    if total > 0 && hypot(abs(x) + side / 2, abs(y) + side / 2) <= grid.limit
        x1, x2, y1, y2 = x - side / 2, x + side / 2, y - side / 2, y + side / 2
        inverse = antiderivative(x2, y2) - antiderivative(x1, y2) -
                  antiderivative(x2, y1) + antiderivative(x1, y1)
        shares .*= (grid.limit * inverse - side^2) / total
    end
    return [(grid.center .+ unfold(grid, u, w), share) for ((u, w), share) in zip(spots, shares)]
end

"""
    area(grid, index...)

Area of a pixel in velocity space, in (km/s)².
"""
area(grid::Cartesian, index...) = step(grid.vx) * step(grid.vy)
area(grid::InsideOut, index...) = sum(last, points(grid, index...))

areas(grid::Grid) = [area(grid, k) for k in 1:length(grid)]

"""
    plane(grid, velocity)
    plane(grid, i, j)

Coordinates at which to plot a `velocity` `(vx, vy)`, or pixel `[i, j]`, on the
plane of `grid`: the velocity itself, except on an [`InsideOut`](@ref) grid.
"""
plane(::Cartesian, velocity) = (bare(velocity[1], KMS), bare(velocity[2], KMS))
plane(grid::Grid, i::Integer, j::Integer) = plane(grid, grid[i, j])
plane(grid::InsideOut, i::Integer, j::Integer) = (grid.axis[i], grid.axis[j])

function plane(grid::InsideOut, velocity)
    vx = bare(velocity[1], KMS) - grid.center[1]
    vy = bare(velocity[2], KMS) - grid.center[2]
    speed = hypot(vx, vy)
    iszero(speed) && return (grid.limit, zero(grid.limit))
    radius = max(grid.limit - speed, 0)
    return (radius * vx / speed, radius * vy / speed)
end
