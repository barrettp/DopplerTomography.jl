using DopplerTomography
using LinearAlgebra
using Measurements
using Random
using SparseArrays
using SpectrumBase
using Test
using Unitful

include("baseline.jl")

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

# Copies of the spectra with `junk` in the bins listed for some of them.
damage(spectra, marks; junk = NaN) = map(enumerate(spectra)) do (k, s)
    values = copy(flux_axis(s))
    values[get(marks, k, Int[])] .= junk
    spectrum(spectral_axis(s), values; phase = s.phase)
end

# Noisy spectra of three spots, seen with an instrumental width.
const SPOTS = [(280.0, -480.0, 80.0, 1000.0), (0.0, 360.0, 80.0, 600.0), (-400.0, 120.0, 120.0, 800.0)]
const COARSE = -1200:20.0:1200
const FWHM = 60.0
const NOISE = 0.2
const PIXELS = Cartesian(800; spacing = 40)

exact(phase) = sum(
    total .* gauss.(COARSE, -vx * cospi(2 * phase) + vy * sinpi(2 * phase),
                    hypot(width, FWHM / (2 * sqrt(2 * log(2)))))
    for (vx, vy, width, total) in SPOTS)

function noisy(; scale = 1.0, units = 1, spoil = (values, errors) -> nothing)
    rng = MersenneTwister(1)
    return map((0:19) ./ 20) do phase
        values = exact(phase) .+ NOISE .* randn(rng, length(COARSE))
        errors = fill(NOISE, length(COARSE))
        spoil(values, errors)
        measured = (scale .* values) .± (scale .* errors)
        units == 1 && return spectrum(wavelength(COARSE), measured; phase)
        return spectrum(wavelength(COARSE) .* u"angstrom", measured .* units; phase)
    end
end

maxent(spectra; kwargs...) =
    reconstruct(MaximumEntropy(), spectra, PIXELS; rest = REST, fwhm = FWHM, kwargs...)

fit(spectra, map) = chisq(spectra, assemble(spectra, PIXELS; rest = REST, fwhm = FWHM) * vec(map))

const INSIDE = InsideOut(2000; spacing = 40)

# Surface brightness of the test spot.
spot(v) = PEAK * exp(-hypot((v .- SPOT)...)^2 / (2 * SIGMA^2))

# Whether each column holds no more entries than were reserved for it.
function within(spectra, grid, A, fwhm)
    data = [DopplerTomography.prepare(s; rest = REST, subsamples = 5) for s in spectra]
    sigma = fwhm / (2 * sqrt(2 * log(2)))
    return [length(nzrange(A, j)) <= DopplerTomography.capacity(data, sigma, points(grid, j))
            for j in axes(A, 2)]
end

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

    @testset "entropy" begin
        default = [1.0, 2.0, 3.0]
        @test entropy(default, default) == 0
        @test entropy(2 .* default, default) < 0
        @test entropy(default ./ 2, default) < 0
        @test entropy([0.0, 1.0], [2.0, 1.0]) == -2
    end

    @testset "default image" begin
        image = zeros(size(GRID))
        image[51, 51] = 1
        default = similar(image)
        @test all(==(1 / length(GRID)), estimate!(default, Uniform(), image, GRID))
        @test estimate!(default, Smooth(200), fill(3.0, size(GRID)), GRID) ≈ fill(3.0, size(GRID))
        estimate!(default, Smooth(200u"km/s"), image, GRID)
        sigma = 200 / (2 * sqrt(2 * log(2)))
        @test sum(default) ≈ 1 rtol = 1e-3
        @test variance(GRID.vx, vec(sum(default; dims = 2))) ≈ sigma^2 rtol = 1e-2
    end

    @testset "chisq" begin
        spectra = noisy()
        @test chisq(spectra, flux(spectra) .+ 2 * NOISE) ≈ 4
        @test chisq(spectra, reduce(vcat, exact.((0:19) ./ 20))) ≈ 1 rtol = 0.1
    end

    @testset "maximum entropy with $(nameof(typeof(prior)))" for prior in (Smooth(200), Uniform())
        spectra = noisy()
        t = maxent(spectra; prior)
        @test fit(spectra, t) ≈ 1 rtol = 0.02
        @test minimum(t) >= 0
        for (vx, vy, width, total) in SPOTS
            near = [i for i in eachindex(t) if hypot((PIXELS[i] .- (vx, vy))...) < 2.5 * width]
            @test hypot((PIXELS[near[argmax(t[near])]] .- (vx, vy))...) <= 60
            @test sum(t[near]) * area(PIXELS, 1) ≈ total rtol = 0.15
        end
    end

    @testset "target" begin
        spectra = noisy()
        @test fit(spectra, maxent(spectra; target = 2)) ≈ 2 rtol = 0.02
        @test_logs (:warn, r"not the target") maxent(spectra; target = 0.01, steps = 8)
    end

    @testset "masked points" begin
        spoil(junk) = (values, errors) -> begin
            values[30] = junk
            errors[30] = Inf
            values[60] = NaN
            errors[90] = NaN
        end
        a = maxent(noisy(; spoil = spoil(1e6)))
        b = maxent(noisy(; spoil = spoil(-1e6)))
        @test all(isfinite, a)
        @test a == b
        @test fit(noisy(; spoil = spoil(1e6)), a) ≈ 1 rtol = 0.02

        # A bad pixel may carry no uncertainty at all.
        unknown(values, errors) = (values[60] = NaN; errors[60] = 0)
        @test all(isfinite, maxent(noisy(; spoil = unknown)))
    end

    @testset "interpolation" begin
        v = [0.0, 1.0, 3.0, 4.0, 8.0, 9.0]
        good = Bool[0, 1, 0, 0, 1, 0]
        values = [NaN, 2.0, NaN, Inf, 16.0, NaN]
        @test DopplerTomography.interpolate!(values, v, good) == [0, 2, 6, 8, 16, 0]
    end

    @testset "back-projection of masked points" begin
        spectra = simulate()
        clean = @test_logs recover(spectra)
        marks = Dict(3 => collect(155:159), 5 => [1, 2, 3], 11 => [200])
        damaged = damage(spectra, marks)
        t = @test_logs (:warn, r"interpolating 9 masked points") recover(damaged)
        @test all(isfinite, t)
        @test maximum(abs, t .- clean) < 0.01 * PEAK
        @test isnan(flux_axis(damaged[3])[155])

        reversed = [spectrum(reverse(spectral_axis(s)), reverse(flux_axis(s)); phase = s.phase)
                    for s in damaged]
        @test (@test_logs (:warn, r"interpolating") recover(reversed)) ≈ t

        weighted = map(enumerate(damage(spectra, marks; junk = 1e6))) do (k, s)
            errors = ones(length(BINS))
            errors[get(marks, k, Int[])] .= Inf
            spectrum(spectral_axis(s), flux_axis(s) .± errors; phase = s.phase)
        end
        @test (@test_logs (:warn, r"interpolating") recover(weighted)) ≈ t

        dead = damage(spectra, Dict(7 => collect(eachindex(BINS))))
        u = @test_logs (:warn, r"leaving out 1 spectra") recover(dead)
        @test u ≈ recover(dead[[1:6; 8:end]])

        blank = damage(spectra, Dict(k => collect(eachindex(BINS)) for k in eachindex(PHASES)))
        @test_throws ArgumentError recover(blank)
    end

    @testset "matrix storage with $name" for (name, spectra, fwhm) in (
            ("sharp lines", noisy(), 0),
            ("broad lines", noisy(), FWHM),
            ("exposures", [spectrum(spectral_axis(s), flux_axis(s); phase = s.phase, exposure = 0.05)
                           for s in noisy()], FWHM),
            ("a gap", [spectrum(spectral_axis(s)[[1:40; 60:end]], flux_axis(s)[[1:40; 60:end]]; phase = s.phase)
                       for s in noisy()], FWHM))
        A = assemble(spectra, PIXELS; rest = REST, fwhm)
        @test eltype(rowvals(A)) == Int32
        # `sizehint!` leaves at most an eighth of the reserved storage unused.
        needed = nnz(A) * (sizeof(Float64) + sizeof(Int32)) + (size(A, 2) + 1) * sizeof(Int32)
        @test Base.summarysize(A) < 8 / 7 * needed + 1024
        @test all(within(spectra, PIXELS, A, fwhm))
    end

    @testset "matrix storage, inside-out, $name" for (name, fwhm) in (("sharp lines", 0), ("broad lines", FWHM))
        spectra = noisy()
        A = assemble(spectra, INSIDE; rest = REST, fwhm)
        @test eltype(rowvals(A)) == Int32
        needed = nnz(A) * (sizeof(Float64) + sizeof(Int32)) + (size(A, 2) + 1) * sizeof(Int32)
        @test Base.summarysize(A) < 8 / 7 * needed + 1024
        @test all(within(spectra, INSIDE, A, fwhm))
    end

    @testset "center" begin
        center = (0.0, -150.0)
        moved = Cartesian(1000; spacing = 20, center = (0u"km/s", -150u"km/s"))
        @test moved[51, 51] == center
        @test area(moved, 1) == area(GRID, 1)
        rim = InsideOut(2000; spacing = 40, center)
        @test rim[51, 76] == (0.0, 850.0)
        # A spot keeps its true velocity whatever the center of the grid.
        spectra = simulate(; sigma = hypot(SIGMA, 100 / (2 * sqrt(2 * log(2)))))
        for grid in (moved, InsideOut(2000; spacing = 40, center))
            image = spot.(vec(collect(grid)))
            A = assemble(spectra, grid; rest = REST, fwhm = 100)
            @test A * image ≈ flux(spectra) rtol = 0.02
        end
    end

    @testset "inside-out geometry" begin
        @test size(INSIDE) == (101, 101)
        @test INSIDE[51, 51] == (2000.0, 0.0)
        @test INSIDE[51, 76] == (0.0, 1000.0)
        @test INSIDE[26, 51] == (-1000.0, 0.0)
        @test INSIDE[1, 1] == (0.0, 0.0)
        @test area(INSIDE, 1, 1) == 0
        @test area(INSIDE, 51, 76) ≈ 40^2 rtol = 1e-3
        @test area(INSIDE, 51, 91) ≈ 40^2 * (2000 - 1600) / 1600 rtol = 1e-3
        # The middle pixel, where the area per unit of the plane diverges.
        @test area(INSIDE, 51, 51) ≈ 2000 * 40 * 4 * log(1 + sqrt(2)) - 40^2 rtol = 1e-10
        @test sum(area(INSIDE, k) for k in 1:length(INSIDE)) ≈ π * 2000^2 rtol = 1e-3
        for k in (CartesianIndex(51, 51), CartesianIndex(30, 70))
            cell = points(INSIDE, k[1], k[2])
            @test length(cell) == 9
            @test sum(last, cell) ≈ area(INSIDE, k[1], k[2])
        end
        @test points(GRID, 1) == ((GRID[1], area(GRID, 1)),)
        @test length(points(InsideOut(2000; spacing = 40, samples = 5), 1)) == 25
        @test_throws ArgumentError InsideOut(2000; spacing = 40, samples = 0)
    end

    @testset "plane" begin
        grid = InsideOut(2000; spacing = 40, center = (0, -150))
        @test all(plane(grid, 30, 70) .≈ (grid.axis[30], grid.axis[70]))
        @test all(plane(grid, grid[30, 70]) .≈ plane(grid, 30, 70))
        @test plane(grid, (0, -150)) == (2000.0, 0.0)
        @test plane(grid, (0u"km/s", 2850u"km/s")) == (0.0, 0.0)
        @test plane(GRID, (300u"km/s", -500)) == SPOT
        @test plane(GRID, 1, 2) == GRID[1, 2]
    end

    @testset "inside-out back-projection" begin
        t = reconstruct(BackProjection(), simulate(), INSIDE; rest = REST)
        @test all(isfinite, t)
        @test all(iszero, t[k] for k in eachindex(t) if iszero(area(INSIDE, k)))
        value, index = findmax(t)
        @test hypot((INSIDE[index] .- SPOT)...) <= 40
        @test value ≈ PEAK rtol = 5e-2
    end

    @testset "flux of a tomogram" begin
        t = recover(simulate())
        @test flux(t) == 400 .* t
        near = [i for i in eachindex(t) if hypot((GRID[i] .- SPOT)...) < 4 * SIGMA]
        @test sum(flux(t)[near]) ≈ FLUX rtol = 5e-2
    end

    @testset "inside-out default image" begin
        sizes = [area(INSIDE, i, j) for i in axes(INSIDE, 1), j in axes(INSIDE, 2)]
        inside = sizes .> 0
        default = similar(sizes)
        image = float.(rand(MersenneTwister(4), size(INSIDE)...))
        estimate!(default, Uniform(), image, INSIDE)
        @test all(≈(sum(sizes .* image) / sum(sizes)), default)
        # An equal flux in every pixel is left as it is.
        even = ifelse.(inside, 1 ./ sizes, 0.0)
        estimate!(default, Smooth(200), even, INSIDE)
        @test default[inside] ≈ even[inside]
        @test all(iszero, default[.!inside])
    end

    @testset "inside-out maximum entropy with $(nameof(typeof(prior)))" for prior in (Smooth(200), Uniform())
        spectra = noisy()
        grid = InsideOut(800; spacing = 40)
        t = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = FWHM, prior)
        @test chisq(spectra, assemble(spectra, grid; rest = REST, fwhm = FWHM) * vec(t)) ≈ 1 rtol = 0.02
        @test minimum(t) >= 0
        pixels = flux(t)
        for (vx, vy, width, total) in SPOTS
            near = [i for i in eachindex(t) if pixels[i] > 0 && hypot((grid[i] .- (vx, vy))...) < 2.5 * width]
            @test sum(pixels[near]) ≈ total rtol = 0.15
            centre = (sum(pixels[i] * grid[i][1] for i in near), sum(pixels[i] * grid[i][2] for i in near))
            @test hypot((centre ./ sum(pixels[near]) .- (vx, vy))...) <= 60
        end
    end

    @testset "index type" begin
        limit = Int(typemax(Int32))
        @test DopplerTomography.indextype(limit, 10) == Int32
        @test DopplerTomography.indextype(limit + 1, 10) == Int
        @test DopplerTomography.indextype(10, limit + 1) == Int
    end

    @testset "threaded products in $count parts" for count in (1, 3, 7, length(PIXELS) + 5)
        A = assemble(noisy(), PIXELS; rest = REST, fwhm = FWHM)
        P = DopplerTomography.Threaded(A, count)
        x, r = rand(MersenneTwister(2), size(A, 2)), rand(MersenneTwister(3), size(A, 1))
        @test reduce(vcat, P.parts) == axes(A, 2)
        @test size(P) == size(A)
        @test P * x ≈ A * x
        @test P' * r ≈ A' * r
        for (product, argument) in ((P, x), (P', r))
            method = which(mul!, Tuple{Vector{Float64},typeof(product),typeof(argument)})
            @test method.module == DopplerTomography
        end
        @test_throws DimensionMismatch P * r
        @test_throws DimensionMismatch P' * x
    end

    @testset "allocations and uncertainties" begin
        cgs = u"erg/s/cm^2/angstrom"
        for spectra in (noisy(), noisy(; units = cgs))
            flux(spectra)
            # Far fewer than one per sample.
            @test (Base.@allocations flux(spectra)) < length(flux(spectra)) ÷ 4
        end
        wave = wavelength(COARSE) .* u"angstrom"
        values = fill(2.0, length(COARSE)) .± 0.5
        spec = spectrum(wave, values .* u"W/m^2/angstrom"; phase = 0.0)
        @test all(≈(2000), DopplerTomography.samples(spec, unit(1.0 * cgs)))
        @test all(≈(500), DopplerTomography.uncertainties(spec, unit(1.0 * cgs)))
    end

    @testset "maximum entropy units and input" begin
        cgs = u"erg/s/cm^2/angstrom"
        plain = maxent(noisy())
        scaled = maxent(noisy(; scale = 1e-16, units = cgs))
        @test scaled ≈ 1e-16 .* plain rtol = 1e-3
        @test unit(scaled) == unit(1.0 * cgs / u"km/s")

        bare = [spectrum(wavelength(COARSE), exact(phase); phase) for phase in (0:19) ./ 20]
        @test_throws ArgumentError maxent(bare)
        @test_throws ArgumentError maxent(noisy(; scale = -1.0))
        @test_throws UndefKeywordError reconstruct(MaximumEntropy(), noisy(), PIXELS; rest = REST)
    end

    include("frames.jl")
    include("globe.jl")
end
