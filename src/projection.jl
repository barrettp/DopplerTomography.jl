const SUBSAMPLES = 5              # phases averaged over one exposure
const CUTOFF = 4                  # Gaussians are truncated at this many sigma
const WIDTH = 2 * sqrt(2 * log(2))  # FWHM of a Gaussian of unit sigma

function widths(v)
    n = length(v)
    return [(v[min(k + 1, n)] - v[max(k - 1, 1)]) / (min(k + 1, n) - max(k - 1, 1)) for k in 1:n]
end

function prepare(spectrum; rest, subsamples)
    v = ascending(spectrum, velocity(spectrum; rest))
    exposure = get(meta(spectrum), :exposure, 0)
    count = iszero(exposure) ? 1 : subsamples
    angles = [sincospi(2 * (spectrum.phase + exposure * ((k - 0.5) / count - 0.5))) for k in 1:count]
    width = widths(v)
    return (; v, width, widest = maximum(width), narrowest = minimum(diff(v); init = Inf), angles)
end

# Add the line from velocity `center` into `column`; return the bins touched.
function deposit!(column, bins, center, sigma, weight)
    (; v, width, widest) = bins
    if iszero(sigma)
        first(v) <= center <= last(v) || return 1:0
        k = min(searchsortedlast(v, center), length(v) - 1)
        t = (center - v[k]) / (v[k+1] - v[k])
        column[k] += weight * (1 - t) / width[k]
        column[k+1] += weight * t / width[k+1]
        return k:k+1
    end
    reach = CUTOFF * sigma + widest
    range = searchsortedfirst(v, center - reach):searchsortedlast(v, center + reach)
    scale = 1 / (sqrt(2) * sigma)
    for k in range
        low = (v[k] - width[k] / 2 - center) * scale
        high = (v[k] + width[k] / 2 - center) * scale
        column[k] += weight * (erf(high) - erf(low)) / (2 * width[k])
    end
    return range
end

# The most entries that the column of a pixel made of `cell` points can have.
function capacity(data, sigma, cell)
    all(point -> iszero(last(point)), cell) && return 0
    low = minimum(p -> first(p)[1], cell), minimum(p -> first(p)[2], cell)
    high = maximum(p -> first(p)[1], cell), maximum(p -> first(p)[2], cell)
    extent = hypot(high[1] - low[1], high[2] - low[2])
    return sum(data) do bins
        span = 2 * (CUTOFF * sigma + bins.widest)
        single = iszero(sigma) ? 2.0 : span / bins.narrowest + 1
        touched = min(length(cell) * single, single + extent / bins.narrowest + 1)
        floor(Int, min(length(bins.v), length(bins.angles) * touched))
    end
end

# The index type that can address a matrix of this size.
indextype(entries, rows) = max(entries, rows) <= typemax(Int32) ? Int32 : Int

function build(::Type{T}, ::Type{I}, data, grid, systemic, sigma, entries) where {T,I}
    colptr = Vector{I}(undef, length(grid) + 1)
    rows = sizehint!(I[], entries)
    values = sizehint!(T[], entries)
    column = zeros(T, maximum(bins -> length(bins.v), data))
    for j in 1:length(grid)
        colptr[j] = length(values) + 1
        cell = points(grid, j)
        offset = 0
        for bins in data
            low, high = length(bins.v) + 1, 0
            for ((vx, vy), share) in cell
                iszero(share) && continue
                weight = share / length(bins.angles)
                for (s, c) in bins.angles
                    touched = deposit!(column, bins, systemic - vx * c + vy * s, sigma, weight)
                    isempty(touched) && continue
                    low, high = min(low, first(touched)), max(high, last(touched))
                end
            end
            for k in low:high
                iszero(column[k]) && continue
                push!(rows, offset + k)
                push!(values, column[k])
                column[k] = 0
            end
            offset += length(bins.v)
        end
    end
    colptr[end] = length(values) + 1
    total = sum(bins -> length(bins.v), data)
    # Give back what was reserved and not used; Julia keeps an excess up to an eighth.
    sizehint!(rows, length(rows))
    sizehint!(values, length(values))
    return SparseMatrixCSC(total, length(grid), colptr, rows, values)
end

"""
    assemble(spectra, grid; rest, systemic = 0, fwhm = 0, subsamples = 5)

Sparse matrix `A` that projects a map on `grid` onto the spectra:
`A * vec(map)` predicts `flux(spectra)` and `A'` is the transpose.

Each spectrum needs `phase` in its metadata, in orbital cycles with zero when the
donor is nearest the observer. An optional `exposure`, also in cycles, is averaged
over `subsamples` phases.

`rest` is the rest wavelength of the line, `systemic` the systemic velocity and
`fwhm` the width of the Gaussian line profile from one point, instrument included.
With `fwhm = 0` a point is split linearly between the two nearest bins, and bins
are then left empty if the grid spacing is coarser than them.
"""
function assemble(spectra::AbstractVector{<:AbstractSpectrum}, grid::Grid;
                  rest, systemic = 0, fwhm = 0, subsamples = SUBSAMPLES)
    data = [prepare(spectrum; rest, subsamples) for spectrum in spectra]
    T = float(promote_type(eltype(first(grid)), eltype(first(data).v)))
    sigma = bare(fwhm, KMS) / WIDTH
    entries = sum(j -> capacity(data, sigma, points(grid, j)), 1:length(grid))
    I = indextype(entries, sum(bins -> length(bins.v), data))
    return build(T, I, data, grid, bare(systemic, KMS), sigma, entries)
end
