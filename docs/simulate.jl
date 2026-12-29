# The FITS files of the tutorial: a simulated binary, loosely like WZ Sge in quiescence,
# laid out as ESO lays out its reduced spectra.
module Simulation

using DopplerTomography, FITSFiles, Random, SpectrumBase

const WAVE = 640.0:0.02:673.0       # nm
const REST = 656.281                # nm, Hα in air
const NANOMETER = 10                # Å
const SYSTEMIC = -72                # km/s
const WIDTH = 80                    # km/s, FWHM of the line from one point
const COUNT = 33                    # exposures
const DURATION = 100.0              # s
const CADENCE = 170.0               # s, from one exposure to the next
const START = 60837.32              # MJD of the first
const DAY = 86400.0                 # s
const CONTINUUM = 4.0e-15           # erg/s/cm²/Å
const TILT = -0.01                  # relative change of the continuum per nm
const NOISE = 0.05 * CONTINUUM
const PEAK = 1.5 * CONTINUUM        # strongest line flux

const EDGE = 700.0                  # km/s, outer edge of the disc
const INNER = 1500.0                # km/s, inner edge, inside the continuum windows
const SOFT = 80.0                   # km/s
const SPOTS = (((-500.0, 350.0), 100.0, 2.0),   # bright spot: velocity, width, brightness
               ((0.0, 493.0), 60.0, 1.0))       # donor

function brightness(v)
    speed = hypot(v...)
    disc = (EDGE / max(speed, EDGE / 2))^3 /
           ((1 + exp((EDGE - speed) / SOFT)) * (1 + exp((speed - INNER) / SOFT)))
    return disc + sum(b * exp(-hypot((v .- c)...)^2 / (2 * σ^2)) for (c, σ, b) in SPOTS)
end

function card(number, name, unit)
    return [Card("TTYPE$number", name), Card("TUNIT$number", unit)]
end

"""
    simulate(folder; epoch, period)

Write one FITS file per exposure into `folder` and return their paths. `epoch` is
the MJD at which the donor is nearest us and `period` the orbital period in days.
"""
function simulate(folder; epoch, period)
    starts = START .+ (0:COUNT-1) .* (CADENCE / DAY)
    phases = mod.((starts .+ DURATION / 2DAY .- epoch) ./ period, 1)
    blank = [spectrum(NANOMETER .* WAVE, zero(WAVE); phase, exposure = DURATION / DAY / period)
             for phase in phases]

    grid = Cartesian(2000; spacing = 20)
    A = assemble(blank, grid; rest = NANOMETER * REST, systemic = SYSTEMIC, fwhm = WIDTH)
    model = reshape(A * brightness.(vec(collect(grid))), length(WAVE), COUNT)
    model .*= PEAK / maximum(model)

    random = MersenneTwister(1)
    continuum = @. CONTINUUM * (1 + TILT * (WAVE - REST))
    return map(enumerate(starts)) do (k, start)
        counts = continuum .+ model[:, k] .+ NOISE .* randn(random, length(WAVE))
        header = [Card("SIMPLE", true), Card("BITPIX", 8), Card("NAXIS", 0),
                  Card("OBJECT", "Simulated"), Card("MJD-OBS", start, "[d] start"),
                  Card("EXPTIME", DURATION, "[s] exposure")]
        columns = (WAVE = [collect(WAVE)], FLUX = [Float32.(counts)],
                   ERR = [fill(Float32(NOISE), length(WAVE))])
        units = vcat(card(1, "WAVE", "nm"),
                     card(2, "FLUX", "erg s-1 cm-2 Angstrom-1"),
                     card(3, "ERR", "erg s-1 cm-2 Angstrom-1"))
        path = joinpath(folder, "exposure$(lpad(k, 2, '0')).fits")
        write(path, [HDU(Primary, missing, header), HDU(Bintable, columns, units)])
        return path
    end
end

end
