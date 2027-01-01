# A continuous model of a cataclysmic variable in velocity space, a Keplerian disc, a
# ballistic stream and a bright spot, and its trailed spectra. The spectra come from a
# quadrature of the model of their own, not from the projection of the package.

module Synthetic

using LinearAlgebra, Random
using Measurements, SpectrumBase, SpecialFunctions

# The binary: mass ratio M2/M1 and orbital speed K1 + K2 in km/s. Lengths are in
# separations and times in orbital periods over 2π, so that G(M1 + M2) = 1.
const RATIO = 0.1
const ORBIT = 550.0
const PRIMARY = 1 / (1 + RATIO)         # mass of the accretor
const SECONDARY = RATIO / (1 + RATIO)   # mass of the donor
const ACCRETOR = (0.0, -SECONDARY * ORBIT)

# The disc: Keplerian speeds about the accretor between its edges, emissivity r^-1.5.
const OUTER = 750.0
const INNER = 1600.0
const EDGE = 30.0                       # softness of the edges, km/s
const EMISSIVITY = 1.5
const DISC = 1000.0                     # line fluxes of the three parts
const SPOT = 100.0
const STREAM = 50.0
const SPOTSPEED = 850.0                 # Keplerian speed of the spot, on the disc
const SPOTWIDTH = 100.0                 # standard deviations in velocity, km/s
const STREAMWIDTH = 60.0

# The observations.
const VMAX = 2000.0                     # fastest gas of the model
const LIGHTSPEED = 299792.458
const REST = 6562.8                     # angstrom
const BINS = -2400:20.0:2400
const EXPOSURES = 40
const INSTRUMENT = 80.0                 # FWHM, km/s
const SIGNAL = 40.0                     # peak of the trail over the noise
const SEED = 2026
const LATTICE = 8.0                     # spacing of the quadrature, km/s
const SHIFT = 0.3137                    # its offset, so that it matches no grid
const REACH = 5                         # standard deviations kept of a line
const STEP = 1e-4                       # of the stream's orbit
const KICK = 1e-3                       # the stream's start beyond L1

# Positions of the two stars on the x axis, about the centre of mass.
const STARS = (-SECONDARY, PRIMARY)

# Force along x of the rotating frame on the line of the stars.
pull(x) = x - PRIMARY * (x - STARS[1]) / abs(x - STARS[1])^3 -
          SECONDARY * (x - STARS[2]) / abs(x - STARS[2])^3

function lagrange()
    low, high = STARS[1] + 1e-3, STARS[2] - 1e-3
    for _ in 1:60
        middle = (low + high) / 2
        pull(low) * pull(middle) <= 0 ? (high = middle) : (low = middle)
    end
    return (low + high) / 2
end

# Rate of change of (x, y, u, w) in the rotating frame.
function motion(s)
    x, y, u, w = s
    near = hypot(x - STARS[1], y)^3
    far = hypot(x - STARS[2], y)^3
    return (u, w,
            2w + x - PRIMARY * (x - STARS[1]) / near - SECONDARY * (x - STARS[2]) / far,
            -2u + y - PRIMARY * y / near - SECONDARY * y / far)
end

function advance(s, h)
    a = motion(s)
    b = motion(s .+ h / 2 .* a)
    c = motion(s .+ h / 2 .* b)
    d = motion(s .+ h .* c)
    return s .+ h / 6 .* (a .+ 2 .* b .+ 2 .* c .+ d)
end

# Velocity in the inertial frame, km/s.
inertial((x, y, u, w)) = ORBIT .* (u - y, w + x)

# Radius of the disc: where the Keplerian speed is that of its outer edge.
const RADIUS = PRIMARY * (ORBIT / OUTER)^2

# The ballistic stream from L1 to the edge of the disc: velocities, evenly spaced in
# time, and the velocity of the spot: that of the disc, just inside its edge, at the
# azimuth where the stream meets it.
function stream()
    state = (lagrange() - KICK, 0.0, 0.0, 0.0)
    path = NTuple{2,Float64}[]
    n = 0
    while hypot(state[1] - STARS[1], state[2]) > RADIUS
        iszero(n % 100) && push!(path, inertial(state))
        state = advance(state, STEP)
        n += 1
    end
    offset = (state[1] - STARS[1], state[2]) ./ RADIUS
    return path, ACCRETOR .+ SPOTSPEED .* (-offset[2], offset[1])
end

const PATH, HOTSPOT = stream()

edge(x) = 1 / (1 + exp(-x / EDGE))

# Brightness of the disc at a Keplerian speed, per unit of its flux.
radial(speed) = iszero(speed) ? 0.0 :
                  speed^(2 * EMISSIVITY - 6) * edge(speed - OUTER) * edge(INNER - speed)

const NORM = sum(2π * v * radial(v) for v in 0.5:1.0:3000)

gaussian(d, sigma) = exp(-sum(abs2, d) / (2 * sigma^2)) / (2π * sigma^2)

disc(v) = DISC * radial(hypot((v .- ACCRETOR)...)) / NORM
spot(v) = SPOT * gaussian(v .- HOTSPOT, SPOTWIDTH)
tube(v) = STREAM * sum(p -> gaussian(v .- p, STREAMWIDTH), PATH) / length(PATH)

"Flux per unit velocity area of the model at `v = (vx, vy)`."
brightness(v) = hypot(v...) > VMAX ? 0.0 : disc(v) + spot(v) + tube(v)

# Trailed spectra by summing the model over a fine lattice of velocities.
function trail(phases)
    sigma = INSTRUMENT / (2 * sqrt(2 * log(2)))
    low = first(BINS) - step(BINS) / 2
    model = zeros(length(BINS), length(phases))
    lattice = (-VMAX-LATTICE:LATTICE:VMAX) .+ SHIFT * LATTICE
    cells = [((vx, vy), brightness((vx, vy)) * LATTICE^2) for vx in lattice for vy in lattice]
    filter!(c -> !iszero(last(c)), cells)
    angles = [sincospi(2 * phase) for phase in phases]
    Threads.@threads for k in eachindex(phases)
        s, c = angles[k]
        for ((vx, vy), flux) in cells
            w = -vx * c + vy * s
            start = max(floor(Int, (w - REACH * sigma - low) / step(BINS)) + 1, 1)
            stop = min(ceil(Int, (w + REACH * sigma - low) / step(BINS)), length(BINS))
            left = erf((low + (start - 1) * step(BINS) - w) / (sqrt(2) * sigma))
            for b in start:stop
                right = erf((low + b * step(BINS) - w) / (sqrt(2) * sigma))
                model[b, k] += flux * (right - left) / (2 * step(BINS))
                left = right
            end
        end
    end
    return model
end

"""
The noisy spectra of the model at `exposures` phases round the orbit, `signal` being
the peak of the trail over the noise and `seed` that of the noise. The same at every
call with the same keywords.
"""
function observe(; signal = SIGNAL, exposures = EXPOSURES, seed = SEED)
    phases = (0:exposures-1) ./ exposures
    model = trail(phases)
    noise = maximum(model) / signal
    rng = MersenneTwister(seed)
    wave = REST .* (1 .+ BINS ./ LIGHTSPEED)
    return map(enumerate(phases)) do (k, phase)
        values = model[:, k] .+ noise .* randn(rng, length(BINS))
        spectrum(wave, values .± noise; phase)
    end
end

end
