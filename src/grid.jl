const KMS = u"km/s"

bare(x::Real, ::Units) = x
bare(x::Quantity, units::Units) = ustrip(units, x)

"""
    Grid{T} <: AbstractMatrix{NTuple{2,T}}

Pixels in velocity space: `grid[i, j]` is the `(vx, vy)` of a pixel in km/s.
`vx` points from the accretor to the donor and `vy` along the donor's motion.
"""
abstract type Grid{T} <: AbstractMatrix{NTuple{2,T}} end

"""
    Cartesian(limit; spacing)
    Cartesian(vx, vy)

Grid of equal rectangular pixels. The first form covers `-limit:spacing:limit` on
both axes; plain numbers are in km/s.
"""
struct Cartesian{T,R<:AbstractRange{T}} <: Grid{T}
    vx::R
    vy::R
end

function Cartesian(limit; spacing)
    width = float(bare(spacing, KMS))
    half = round(Int, bare(limit, KMS) / width)
    axis = (-half:half) .* width
    return Cartesian(axis, axis)
end

Base.size(grid::Cartesian) = (length(grid.vx), length(grid.vy))
Base.getindex(grid::Cartesian, i::Int, j::Int) = (grid.vx[i], grid.vy[j])

"""
    area(grid, index...)

Area of a pixel in (km/s)².
"""
area(grid::Cartesian, index...) = step(grid.vx) * step(grid.vy)
