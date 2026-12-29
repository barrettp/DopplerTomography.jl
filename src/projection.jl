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
    return (; v, width, widest = maximum(width), angles)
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

function build(::Type{T}, data, grid, systemic, sigma) where {T}
    colptr = Vector{Int}(undef, length(grid) + 1)
    rows = Int[]
    values = T[]
    column = zeros(T, maximum(bins -> length(bins.v), data))
    for (j, (vx, vy)) in enumerate(grid)
        colptr[j] = length(values) + 1
        offset = 0
        for bins in data
            low, high = length(bins.v) + 1, 0
            weight = area(grid, j) / length(bins.angles)
            for (s, c) in bins.angles
                touched = deposit!(column, bins, systemic - vx * c + vy * s, sigma, weight)
                isempty(touched) && continue
                low, high = min(low, first(touched)), max(high, last(touched))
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
    return build(T, data, grid, bare(systemic, KMS), bare(fwhm, KMS) / WIDTH)
end
