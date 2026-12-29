"""
    Tomogram <: AbstractMatrix

A map on a velocity [`Grid`](@ref). Values are line flux per km/s, in the units
`unit(tomogram)`, so that projecting the map gives back the units of the spectra.
"""
struct Tomogram{T,G<:Grid,U} <: AbstractMatrix{T}
    values::Matrix{T}
    grid::G
    unit::U
end

Base.size(tomogram::Tomogram) = size(tomogram.values)
Base.IndexStyle(::Type{<:Tomogram}) = IndexLinear()
Base.getindex(tomogram::Tomogram, i::Int) = tomogram.values[i]

Unitful.unit(tomogram::Tomogram) = tomogram.unit
