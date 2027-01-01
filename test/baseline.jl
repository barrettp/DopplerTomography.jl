# Maps of the Cartesian and inside-out grids as they were before the frames were added.
# `record()` writes them to reference.bin; run it only to accept a deliberate change.

module Baseline

using DopplerTomography, Measurements, SpectrumBase

const REFERENCE = joinpath(@__DIR__, "reference.bin")
const LIGHTSPEED = 299792.458        # km/s
const REST = 6562.8                  # angstrom
const BINS = -1200:20.0:1200
const PHASES = (0:19) ./ 20
const SPOTS = [(280.0, -480.0, 80.0, 1000.0), (0.0, 360.0, 80.0, 600.0), (-400.0, 120.0, 120.0, 800.0)]
const FWHM = 60.0
const NOISE = 0.2
const GRIDS = (Cartesian(800; spacing = 40), InsideOut(800; spacing = 40))

# Deterministic noise, so that the data do not depend on a random number generator.
function steady()
    return map(enumerate(PHASES)) do (n, phase)
        values = sum(
            total .* exp.(-((BINS .+ vx .* cospi(2phase) .- vy .* sinpi(2phase)) ./
                            hypot(width, FWHM / 2.3548)) .^ 2 ./ 2) ./
            (sqrt(2π) * hypot(width, FWHM / 2.3548))
            for (vx, vy, width, total) in SPOTS)
        values .+= NOISE .* sqrt(2) .* sin.(12.9898 .* (eachindex(BINS) .+ 121n))
        errors = fill(NOISE, length(BINS))
        spectrum(REST .* (1 .+ BINS ./ LIGHTSPEED), values .± errors; phase)
    end
end

# The deterministic results (projection, back-projection) and the iterative ones.
function compute()
    spectra = steady()
    direct, iterated = Vector{Float64}[], Vector{Float64}[]
    for grid in GRIDS
        A = assemble(spectra, grid; rest = REST, fwhm = FWHM)
        push!(direct, A * ones(length(grid)))
        push!(direct, vec(reconstruct(BackProjection(), spectra, grid; rest = REST)))
        for prior in (Smooth(200), Uniform())
            t = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = FWHM, prior)
            push!(iterated, vec(t))
        end
    end
    return direct, iterated
end

function record()
    direct, iterated = compute()
    write(REFERENCE, reduce(vcat, [direct; iterated]))
end

# The stored results, cut to the lengths of those computed now.
function stored(results)
    values = collect(reinterpret(Float64, read(REFERENCE)))
    length(values) == sum(length, results) || error("the baseline has another size")
    edges = cumsum([0; length.(results)])
    return [values[edges[k]+1:edges[k+1]] for k in eachindex(results)]
end

end
