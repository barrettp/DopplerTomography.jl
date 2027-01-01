"""
    Globe(scale; cells, center = (0, 0), samples = 3)

Cells in (χ, θ) on the sphere of diameter `scale` that touches the velocity plane at
`center`: v = `scale` tan(χ/2), θ the direction of the velocity. `cells` equal steps of χ
run from zero velocity (χ = 0) to infinite velocity (χ = π), both ordinary points of the
sphere, and twice as many steps of θ go round. Pixel `[i, j]` is step `i` of χ and `j`
of θ.

Areas are areas on the sphere, so that map values are flux per unit area of the sphere:
the flux per unit velocity area is the value times (1 + v²/scale²)⁻². [`Uniform`](@ref)
is then flat on the sphere, the same as [`Stereographic`](@ref)`(scale)`. `average` and
`resample` convert between the two. Inverting velocity, v → scale²/v, reverses the order
of the steps of χ.
"""
struct Globe{T} <: Grid{T}
    scale::T
    center::NTuple{2,T}
    cells::Int
    samples::Int
end

function Globe(scale; cells, center = (0, 0), samples = SAMPLES)
    samples > 0 || throw(ArgumentError("samples must be positive"))
    cells > 0 || throw(ArgumentError("cells must be positive"))
    diameter = float(bare(scale, KMS))
    diameter > 0 || throw(ArgumentError("the scale must be positive"))
    T = typeof(diameter)
    return Globe{T}(diameter, velocities(T, center), cells, samples)
end

Base.size(grid::Globe) = (grid.cells, 2 * grid.cells)

# The step of both angles.
pitch(grid::Globe) = oftype(grid.scale, π) / grid.cells

# Velocity, relative to the center, of the point (χ, θ) of the sphere.
function unfold(grid::Globe, chi, theta)
    fast = grid.scale * tan(chi / 2)
    s, c = sincos(theta)
    return (fast * c, fast * s)
end

# The angles (χ, θ) of a velocity.
function angles(grid::Globe, velocity)
    offset = bare.(velocity, KMS) .- grid.center
    return 2 * atan(hypot(offset...) / grid.scale), mod2pi(atan(offset[2], offset[1]))
end

Base.getindex(grid::Globe, i::Int, j::Int) =
    grid.center .+ unfold(grid, (i - 0.5) * pitch(grid), (j - 0.5) * pitch(grid))

function area(grid::Globe, i::Int, j::Int)
    width = pitch(grid)
    return abs2(grid.scale / 2) * width * (2 * sin((i - 0.5) * width) * sin(width / 2))
end

area(grid::Globe, k::Int) = area(grid, Tuple(CartesianIndices(grid)[k])...)

points(grid::Globe, k::Int) = points(grid, Tuple(CartesianIndices(grid)[k])...)

function points(grid::Globe, i::Int, j::Int)
    width = pitch(grid)
    offsets = ((1:grid.samples) .- (grid.samples + 1) / 2) ./ grid.samples
    chis = (i - 0.5 .+ offsets) .* width
    thetas = (j - 0.5 .+ offsets) .* width
    each = area(grid, i, j) / (grid.samples * sum(sin, chis))
    return [(grid.center .+ unfold(grid, chi, theta), each * sin(chi)) for chi in chis for theta in thetas]
end

# On the plane, the sphere seen from χ = 0.
function plane(grid::Globe, velocity)
    chi, theta = angles(grid, velocity)
    s, c = sincos(theta)
    return (chi * c, chi * s)
end

function plane(grid::Globe, i::Integer, j::Integer)
    s, c = sincos((j - 0.5) * pitch(grid))
    chi = (i - 0.5) * pitch(grid)
    return (chi * c, chi * s)
end

# The pixel that holds the angles (χ, θ).
function cell(grid::Globe, chi, theta)
    width = pitch(grid)
    return CartesianIndex(clamp(floor(Int, chi / width) + 1, 1, grid.cells),
                          clamp(floor(Int, mod2pi(theta) / width) + 1, 1, 2 * grid.cells))
end

locate(grid::Globe, velocity) = cell(grid, angles(grid, velocity)...)

fraction(grid::Globe) = ones(size(grid))

# The density per unit velocity area of a flat density on the sphere of diameter `scale`.
falloff(scale, velocity) = inv(abs2(1 + sum(abs2, velocity) / abs2(scale)))

# The velocity density of a map value of one: what a unit of velocity area weighs in the
# area of a grid's pixels. A plane is a sphere of infinite diameter.
jacobian(::Grid{T}, velocity) where {T} = falloff(T(Inf), velocity)
jacobian(grid::Globe, velocity) = falloff(grid.scale, bare.(velocity, KMS) .- grid.center)

"""
    stereograph(tomogram, pole; rim, pixels, samples = 3)

A map on a [`Globe`](@ref) as seen on a plane from one pole of its sphere, a stereographic
view, which keeps angles. With [`Slow`](@ref) zero velocity is in the middle and the plane
is the velocity plane: the standard view. With [`Fast`](@ref) infinite velocity is in the
middle and the distance from it is scale²/v: the inside-out view. θ is the same in both,
and so is the brightness, the flux per unit velocity area.

`rim` is the speed at the edge of the view: the fastest shown with `Slow`, the slowest
with `Fast`. Returns `(; axis, values)`: square pixels, `pixels` to a side, at `axis` in
km/s both ways, relative to the center of the grid, and zero outside the rim.
"""
function stereograph(tomogram::Tomogram{<:Any,<:Globe}, pole::Pole; rim, pixels, samples = SAMPLES)
    grid = tomogram.grid
    speed = float(bare(rim, KMS))
    speed > 0 && pixels > 0 && samples > 0 ||
        throw(ArgumentError("rim, pixels and samples must be positive"))
    edge = grid.scale * tan(polar(pole, 2 * atan(speed / grid.scale)) / 2)
    side = 2 * edge / pixels
    axis = ((1:pixels) .- (pixels + 1) / 2) .* side
    offsets = ((1:samples) .- (samples + 1) / 2) .* (side / samples)
    function brightness(x, y)
        rho = hypot(x, y)
        rho <= edge || return zero(eltype(tomogram))
        chi = polar(pole, 2 * atan(rho / grid.scale))
        return tomogram[cell(grid, chi, atan(y, x))] * cos(chi / 2)^4
    end
    values = [sum(brightness(x + a, y + b) for a in offsets, b in offsets) / samples^2
              for x in axis, y in axis]
    return (; axis, values)
end
