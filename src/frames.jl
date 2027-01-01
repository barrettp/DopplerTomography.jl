const ORDER = 16        # Gauss-Legendre points on each piece of a pixel edge
const NEGLIGIBLE = 1e-12  # smallest pixel area kept, relative to the whole disc

"""
    Frame

A radial coordinate ρ for velocity space, the direction staying that of the velocity.
A frame is defined by `speed(frame, radius, limit)`, its inverse
`radius(frame, speed, limit)` and `slope(frame, radius, limit)`, the derivative of the
speed; `limit` is the fastest speed of the map.
"""
abstract type Frame end

"""
    Standard()

The velocity plane itself: ρ = v.
"""
struct Standard <: Frame end

"""
    Linear()

The linear inside-out frame of Kotze et al. (2015): ρ = limit - v.
"""
struct Linear <: Frame end

"""
    Pole

The side from which a [`Spherical`](@ref) is seen: [`Slow`](@ref) or [`Fast`](@ref).
"""
abstract type Pole end

"""
    Slow()

A sphere seen from χ = 0, with zero velocity in the middle: ρ = χ.
"""
struct Slow <: Pole end

"""
    Fast()

A sphere seen from χ = π, with the fastest gas in the middle: ρ = π - χ.
"""
struct Fast <: Pole end

"""
    Spherical(scale; view = Slow())

Velocities on a sphere, v = `scale` tan(χ/2), so that `scale` falls on the equator.
The sphere is flattened with distances from the pole kept: ρ is χ or π - χ in radians.
"""
struct Spherical{T,P<:Pole} <: Frame
    scale::T
    view::P
end

Spherical(scale; view = Slow()) = Spherical(float(bare(scale, KMS)), view)

"""
    Reciprocal(product; minimum)

ρ = `product` / v, for speeds from `minimum` up: the rest of velocity space is left
out of the map. A pixel spans a range of speeds that grows as v² and shrinks as
`minimum` rises; `product` only sets the units of the plane.
"""
struct Reciprocal{T} <: Frame
    product::T
    minimum::T
end

function Reciprocal(product; minimum)
    product > 0 && minimum > zero(minimum) ||
        throw(ArgumentError("the product and the minimum speed must be positive"))
    return Reciprocal(promote(float(product), float(bare(minimum, KMS)))...)
end

# The angle of a sphere and its radius on the plane are each a function of the other.
polar(::Slow, x) = x
polar(::Fast, x) = π - x
sense(::Slow, x) = x
sense(::Fast, x) = -x

speed(::Standard, rho, limit) = rho
radius(::Standard, speed, limit) = speed
slope(::Standard, rho, limit) = one(rho)

speed(::Linear, rho, limit) = limit - rho
radius(::Linear, speed, limit) = limit - speed
slope(::Linear, rho, limit) = -one(rho)

speed(frame::Spherical, rho, limit) = frame.scale * tan(polar(frame.view, rho) / 2)
radius(frame::Spherical, speed, limit) = polar(frame.view, 2 * atan(speed / frame.scale))
slope(frame::Spherical, rho, limit) =
    sense(frame.view, frame.scale) / (2 * cos(polar(frame.view, rho) / 2)^2)

speed(frame::Reciprocal, rho, limit) = frame.product / rho
radius(frame::Reciprocal, speed, limit) = frame.product / speed
slope(frame::Reciprocal, rho, limit) = -frame.product / rho^2

# The slowest speed that a frame can hold.
slowest(::Frame, limit) = zero(limit)
slowest(frame::Reciprocal, limit) = frame.minimum

# The smallest and largest radius on the plane.
radii(frame::Frame, limit) =
    minmax(radius(frame, slowest(frame, limit), limit), radius(frame, limit, limit))

# Velocity area per unit area of the plane, v |dv/dρ| / ρ. At the middle it is the
# limit of that, or zero where it diverges.
function density(frame::Frame, rho, limit)
    low, high = radii(frame, limit)
    low <= rho <= high || return zero(rho)
    iszero(rho) && return iszero(speed(frame, rho, limit)) ? abs2(slope(frame, rho, limit)) : zero(rho)
    return speed(frame, rho, limit) * abs(slope(frame, rho, limit)) / rho
end

# Gauss-Legendre points and weights on [0, 1] (Golub-Welsch).
function legendre(order)
    off = [k / sqrt(4k^2 - 1) for k in 1:order-1]
    nodes, vectors = LinearAlgebra.eigen(LinearAlgebra.SymTridiagonal(zeros(order), off))
    return (nodes .+ 1) ./ 2, abs2.(vectors[1, :])
end

const RULE = legendre(ORDER)

# The integral of f(ρ) dθ along the straight edge from p to q. The edge is cut at its
# closest approach to the middle and where it crosses the radii in `cuts`.
function circulate(f, p, q, cuts)
    d = q .- p
    cross = p[1] * d[2] - p[2] * d[1]
    iszero(cross) && return zero(cross)
    a, b = sum(abs2, d), sum(p .* d)
    breaks = [zero(a), one(a), -b / a]
    for cut in cuts
        discriminant = b^2 - a * (sum(abs2, p) - cut^2)
        discriminant > 0 || continue
        push!(breaks, (-b - sqrt(discriminant)) / a, (-b + sqrt(discriminant)) / a)
    end
    filter!(t -> 0 <= t <= 1, sort!(breaks))
    total = zero(cross)
    for k in 1:length(breaks)-1
        start, width = breaks[k], breaks[k+1] - breaks[k]
        for (node, weight) in zip(RULE...)
            at = p .+ (start + width * node) .* d
            square = sum(abs2, at)
            total += width * weight * f(sqrt(square)) / square
        end
    end
    return cross * total
end

# Velocity area of the rectangle from `low` to `high` on the plane, inside the disc of
# the map: the integral of H dθ round its edges, where H(ρ) = |v(ρ)² - v(inner)²| / 2.
function cover(frame, limit, low, high)
    inner, outer = radii(frame, limit)
    base = abs2(speed(frame, inner, limit))
    enclosed(rho) = abs(abs2(speed(frame, clamp(rho, inner, outer), limit)) - base) / 2
    corners = (low, (high[1], low[2]), high, (low[1], high[2]))
    return sum(k -> circulate(enclosed, corners[k], corners[mod1(k + 1, 4)], (inner, outer)), 1:4)
end

"""
    Mapped(frame, limit; pixels, center = (0, 0), samples = 3)

Square pixels, `pixels` to a side, on the plane of a [`Frame`](@ref), covering the
velocities up to `limit` about `center` and no others. Pixels are cut at the edge of
that disc, and their areas in velocity are exact. Each is sampled at `samples` points
per side.
"""
struct Mapped{T,F<:Frame,R<:AbstractRange{T}} <: Grid{T}
    frame::F
    axis::R
    limit::T
    center::NTuple{2,T}
    samples::Int
    areas::Matrix{T}
end

function Mapped(frame::Frame, limit; pixels, center = (0, 0), samples = SAMPLES)
    samples > 0 || throw(ArgumentError("samples must be positive"))
    pixels > 0 || throw(ArgumentError("pixels must be positive"))
    fastest = float(bare(limit, KMS))
    T = typeof(fastest)
    extent = last(radii(frame, fastest))
    side = 2 * extent / pixels
    axis = ((1:pixels) .- (pixels + 1) / 2) .* side
    half = side / 2
    areas = [cover(frame, fastest, (x - half, y - half), (x + half, y + half)) for x in axis, y in axis]
    threshold = NEGLIGIBLE * π * fastest^2
    areas .= ifelse.(areas .> threshold, areas, zero(T))
    return Mapped{T,typeof(frame),typeof(axis)}(frame, axis, fastest, velocities(T, center), samples, areas)
end

Base.size(grid::Mapped) = size(grid.areas)
Base.getindex(grid::Mapped, i::Int, j::Int) = grid.center .+ unfold(grid, grid.axis[i], grid.axis[j])

# Velocity, relative to the center, of the point (x, y) of the plane.
function unfold(grid::Mapped, x, y)
    rho = hypot(x, y)
    fast = speed(grid.frame, clamp(rho, radii(grid.frame, grid.limit)...), grid.limit)
    iszero(rho) && return (fast, zero(fast))
    return (fast * x / rho, fast * y / rho)
end

area(grid::Mapped, index...) = grid.areas[index...]

points(grid::Mapped, k::Int) = points(grid, Tuple(CartesianIndices(grid)[k])...)

function points(grid::Mapped, i::Int, j::Int)
    side = step(grid.axis)
    x, y = grid.axis[i], grid.axis[j]
    offsets = ((1:grid.samples) .- (grid.samples + 1) / 2) .* (side / grid.samples)
    spots = vec([(x + a, y + b) for a in offsets, b in offsets])
    shares = [density(grid.frame, hypot(u, w), grid.limit) for (u, w) in spots]
    total = sum(shares)
    if total > 0
        shares .*= grid.areas[i, j] / total
    else
        # A sliver that no sample falls in: put it at the nearest velocity of the disc.
        spots[1] = (x, y)
        shares[1] = grid.areas[i, j]
    end
    return [(grid.center .+ unfold(grid, u, w), share) for ((u, w), share) in zip(spots, shares)]
end

plane(grid::Mapped, i::Integer, j::Integer) = (grid.axis[i], grid.axis[j])

function plane(grid::Mapped, velocity)
    vx = bare(velocity[1], KMS) - grid.center[1]
    vy = bare(velocity[2], KMS) - grid.center[2]
    fast = hypot(vx, vy)
    rho = radius(grid.frame, clamp(fast, slowest(grid.frame, grid.limit), grid.limit), grid.limit)
    iszero(fast) && return (rho, zero(rho))
    return (rho * vx / fast, rho * vy / fast)
end

# The part of the square of side `side` about (x, y) that lies between two radii.
function within(x, y, side, inner, outer)
    half = side / 2
    corners = ((x - half, y - half), (x + half, y - half), (x + half, y + half), (x - half, y + half))
    enclosed(rho) = (abs2(clamp(rho, inner, outer)) - abs2(inner)) / 2
    covered = sum(k -> circulate(enclosed, corners[k], corners[mod1(k + 1, 4)], (inner, outer)), 1:4)
    return clamp(covered / side^2, 0, 1)
end

"""
    fraction(grid)

The part of each pixel's square, on the plane of the grid, that lies inside the map:
one except for pixels that the edge of the velocity disc cuts.
"""
fraction(grid::Cartesian) = ones(size(grid))
fraction(grid::InsideOut) =
    [within(x, y, step(grid.axis), zero(grid.limit), grid.limit) for x in grid.axis, y in grid.axis]
fraction(grid::Mapped) =
    [within(x, y, step(grid.axis), radii(grid.frame, grid.limit)...) for x in grid.axis, y in grid.axis]

# The pixel whose square holds a coordinate of an evenly spaced axis, if any.
function bin(axis, x)
    k = round(Int, (x - first(axis)) / step(axis)) + 1
    return checkbounds(Bool, axis, k) ? k : 0
end

"""
    locate(grid, velocity)

Index of the pixel that holds a `velocity` `(vx, vy)`, or `nothing` outside the map.
"""
function locate(grid::Cartesian, velocity)
    i = bin(grid.vx, bare(velocity[1], KMS) - grid.center[1])
    j = bin(grid.vy, bare(velocity[2], KMS) - grid.center[2])
    return iszero(i) || iszero(j) ? nothing : CartesianIndex(i, j)
end

# Speeds that a grid with a plane of its own can hold.
holds(grid::InsideOut, fast) = fast <= grid.limit
holds(grid::Mapped, fast) = slowest(grid.frame, grid.limit) <= fast <= grid.limit

function locate(grid::Union{InsideOut,Mapped}, velocity)
    offset = bare.(velocity, KMS) .- grid.center
    holds(grid, hypot(offset...)) || return nothing
    x, y = plane(grid, velocity)
    n = length(grid.axis)
    i = clamp(round(Int, (x - first(grid.axis)) / step(grid.axis)) + 1, 1, n)
    j = clamp(round(Int, (y - first(grid.axis)) / step(grid.axis)) + 1, 1, n)
    return CartesianIndex(i, j)
end

"""
    average(f, grid; samples = 3)

The map on `grid` of a continuous image, `f((vx, vy))` being its flux per unit velocity
area: the mean over each pixel. On a [`Globe`](@ref) the mean is of the flux per unit
area of the sphere. `samples` sets the points per side on a [`Cartesian`](@ref) grid;
other grids use their own.
"""
function average(f, grid::Grid)
    values = map(1:length(grid)) do k
        cell = points(grid, k)
        total = sum(last, cell)
        iszero(total) && return zero(total)
        return sum(((v, share),) -> iszero(share) ? zero(share) : f(v) / jacobian(grid, v) * share, cell) / total
    end
    return reshape(values, size(grid))
end

function average(f, grid::Cartesian; samples = SAMPLES)
    offsets = ((1:samples) .- (samples + 1) / 2) ./ samples
    du, dw = step(grid.vx), step(grid.vy)
    return [sum(f(grid[i, j] .+ (a * du, b * dw)) for a in offsets, b in offsets) / samples^2
            for i in axes(grid, 1), j in axes(grid, 2)]
end

"""
    resample(tomogram, grid::Cartesian; samples = 3)

The map as it is on a common Cartesian grid, as flux per unit velocity area, each pixel
of the map being constant. Outside the map it is zero.
"""
function resample(tomogram::Tomogram, grid::Cartesian; samples = SAMPLES)
    values = average(grid; samples) do velocity
        index = locate(tomogram.grid, velocity)
        return isnothing(index) ? zero(eltype(tomogram)) : tomogram[index] * jacobian(tomogram.grid, velocity)
    end
    return Tomogram(values, grid, unit(tomogram))
end
