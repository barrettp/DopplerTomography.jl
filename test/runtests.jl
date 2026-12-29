using DopplerTomography
using Measurements
using SpectrumBase
using Test
using Unitful

const LIGHTSPEED = 299792.458        # km/s
const REST = 6562.8                  # angstrom
const BINS = -2000:10.0:2000         # km/s
const PHASES = (0:39) ./ 40
const FLUX = 1000.0                  # integrated flux of the test spot
const SIGMA = 80.0                   # its width, km/s
const SPOT = (300.0, -500.0)         # its velocity, km/s
const GRID = Cartesian(1000; spacing = 20)
const PEAK = FLUX / (2π * SIGMA^2)

wavelength(v) = REST .* (1 .+ v ./ LIGHTSPEED)
gauss(v, mean, sigma) = exp(-(v - mean)^2 / (2 * sigma^2)) / (sqrt(2π) * sigma)
radial(phase; systemic = 0) = systemic - SPOT[1] * cospi(2 * phase) + SPOT[2] * sinpi(2 * phase)

profile(phase, bins; sigma = SIGMA, systemic = 0) =
    FLUX .* gauss.(bins, radial(phase; systemic), sigma)

simulate(; bins = BINS, kwargs...) =
    [spectrum(wavelength(bins), profile(phase, bins; kwargs...); phase) for phase in PHASES]

impulse(grid, pixel) = [float(p == pixel) for p in vec(collect(grid))]

moment(v, f, order) = sum(f .* v .^ order) / sum(f)
variance(v, f) = moment(v, f, 2) - moment(v, f, 1)^2

recover(spectra; kwargs...) = reconstruct(BackProjection(), spectra, GRID; rest = REST, kwargs...)

@testset "DopplerTomography.jl" begin
    @testset "grid" begin
        @test size(GRID) == (101, 101)
        @test GRID[51, 51] == (0.0, 0.0)
        @test GRID[end, 1] == (1000.0, -1000.0)
        @test area(GRID, 1) == 400.0
        @test Cartesian(1.0u"Mm/s"; spacing = 20u"km/s") == GRID
    end

    @testset "velocity" begin
        spec = spectrum(wavelength(BINS), zero(BINS); phase = 0.0)
        @test velocity(spec; rest = REST) ≈ collect(BINS)
        @test velocity(spec; rest = REST * u"angstrom") ≈ collect(BINS)
    end

    @testset "phase convention" begin
        peak(pixel, phase) = begin
            spec = spectrum(wavelength(BINS), zero(BINS); phase)
            A = assemble([spec], GRID; rest = REST)
            BINS[argmax(A * impulse(GRID, pixel))]
        end
        donor, side = (0.0, 300.0), (200.0, 0.0)
        @test peak(donor, 0.0) == 0
        @test peak(donor, 0.25) == 300
        @test peak(donor, 0.75) == -300
        @test peak(side, 0.0) == -200
        @test peak(side, 0.5) == 200
    end

    @testset "projection" begin
        fwhm = 100.0
        total = hypot(SIGMA, fwhm / (2 * sqrt(2 * log(2))))
        image = [PEAK * exp(-((vx - SPOT[1])^2 + (vy - SPOT[2])^2) / (2 * SIGMA^2))
                 for (vx, vy) in GRID]
        spectra = simulate(; sigma = total)
        A = assemble(spectra, GRID; rest = REST, fwhm)
        @test size(A) == (length(PHASES) * length(BINS), length(GRID))
        @test A * vec(image) ≈ flux(spectra) rtol = 2e-3
    end

    @testset "flux conservation and exposure" begin
        pixel = (0.0, 600.0)
        exposure = 0.05
        sharp = spectrum(wavelength(BINS), zero(BINS); phase = 0.0)
        long = spectrum(wavelength(BINS), zero(BINS); phase = 0.0, exposure)
        for fwhm in (0, 60)
            f = assemble([sharp], GRID; rest = REST, fwhm) * impulse(GRID, pixel)
            g = assemble([long], GRID; rest = REST, fwhm) * impulse(GRID, pixel)
            @test sum(f) * step(BINS) ≈ area(GRID, 1) rtol = 1e-3
            @test sum(g) * step(BINS) ≈ area(GRID, 1) rtol = 1e-3
            smear = (2π * 600 * exposure)^2 / 12 * (1 - 1 / 5^2)
            @test variance(BINS, g) - variance(BINS, f) ≈ smear rtol = 0.05
        end
    end

    @testset "ramp filter" begin
        f = sharpen(gauss.(BINS, 0, SIGMA), step(BINS))
        centre = findfirst(iszero, BINS)
        @test f[centre] ≈ 1 / (2π^2 * SIGMA^2) rtol = 1e-2
        far = findfirst(==(1000), BINS)
        @test f[far] ≈ -1 / (2π^2 * 1000^2) rtol = 5e-2
    end

    @testset "back-projection" begin
        t = recover(simulate())
        value, index = findmax(t)
        @test GRID[index] == SPOT
        @test value ≈ PEAK rtol = 1e-2
        @test sum(t[i] for i in eachindex(t) if hypot((GRID[i] .- SPOT)...) < 4 * SIGMA) *
              area(GRID, 1) ≈ FLUX rtol = 5e-2
    end

    @testset "noise window" begin
        window = 150.0
        blur = window / (2 * sqrt(2 * log(2)))
        @test maximum(recover(simulate(); window)) ≈ FLUX / (2π * (SIGMA^2 + blur^2)) rtol = 1e-2
    end

    @testset "systemic velocity" begin
        t = recover(simulate(; systemic = 150); systemic = 150u"km/s")
        value, index = findmax(t)
        @test GRID[index] == SPOT
        @test value ≈ PEAK rtol = 1e-2
    end

    @testset "mixed sampling" begin
        spectra = [spectrum(wavelength(bins), profile(phase, bins); phase)
                   for (k, phase) in enumerate(PHASES)
                   for bins in (isodd(k) ? BINS : -2100:15.0:2100,)]
        value, index = findmax(recover(spectra))
        @test GRID[index] == SPOT
        @test value ≈ PEAK rtol = 1e-2
    end

    @testset "units and uncertainties" begin
        cgs = u"erg/s/cm^2/angstrom"
        plain = simulate()
        united = map(enumerate(PHASES)) do (k, phase)
            values = profile(phase, BINS) .± 1.0
            wave = wavelength(BINS) .* u"angstrom"
            isodd(k) && return spectrum(wave, values .* cgs; phase)
            return spectrum(uconvert.(u"nm", wave), (values ./ 1000) .* u"W/m^2/angstrom"; phase)
        end
        @test flux(united) ≈ flux(plain)
        a, b = recover(plain), recover(united)
        @test b ≈ a
        @test unit(a) == unit(1.0 / u"km/s")
        @test unit(b) == unit(1.0 * cgs / u"km/s")
    end

    @testset "axis order and spacing" begin
        plain = simulate()
        reversed = [spectrum(reverse(spectral_axis(s)), reverse(flux_axis(s)); phase = s.phase)
                    for s in plain]
        @test flux(reversed) == flux(plain)
        @test recover(reversed) ≈ recover(plain)

        keep = [1:100; 120:length(BINS)]
        gapped = [spectrum(spectral_axis(s)[keep], flux_axis(s)[keep]; phase = s.phase) for s in plain]
        @test size(assemble(gapped, GRID; rest = REST), 1) == length(flux(gapped))
        @test_throws ArgumentError recover(gapped)
    end
end
