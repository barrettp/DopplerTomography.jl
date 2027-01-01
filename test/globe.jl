const SCALE = 1000.0

gaussian(centre) = v -> FLUX / (2π * SIGMA^2) * exp(-sum(abs2, v .- centre) / (2 * SIGMA^2))
summed(image, grid) = sum(image[k] * area(grid, k) for k in 1:length(grid))

@testset "areas of the sphere" begin
    for cells in (1, 2, 31, 40)
        grid = Globe(SCALE; cells)
        @test sum(area(grid, k) for k in 1:length(grid)) ≈ π * SCALE^2 rtol = 1e-12
        @test all(k -> sum(last, points(grid, k)) ≈ area(grid, k), 1:length(grid))
    end
end

@testset "whole cells and velocity area" begin
    grid = Globe(SCALE; cells = 11)
    @test all(==(1), fraction(grid))
    # Only on the sphere is a map value not a flux per unit velocity area.
    @test DopplerTomography.jacobian(GRID, SPOT) == 1
    @test DopplerTomography.jacobian(grid, SPOT) == DopplerTomography.falloff(SCALE, SPOT)
end

# Zero and infinite velocity are alike: v → scale²/v reverses the steps of χ.
@testset "inversion of velocity" begin
    grid = Globe(SCALE; cells = 31)
    for i in axes(grid, 1), j in (1, 17, 62)
        @test hypot(grid[i, j]...) * hypot(grid[32-i, j]...) ≈ SCALE^2
        @test area(grid, i, j) ≈ area(grid, 32 - i, j)
    end
    @test locate(grid, (0.0, 0.0))[1] == 1
    @test locate(grid, (1e12, 0.0))[1] == 31
    @test locate(grid, grid[7, 40]) == CartesianIndex(7, 40)
    @test all(plane(grid, grid[7, 40]) .≈ plane(grid, 7, 40))
end

# A spot at rest, at the pole, and one in the disc.
@testset "spot on the sphere, at $centre" for centre in ((0.0, 0.0), SPOT)
    spectra = [spectrum(wavelength(BINS), zero(BINS); phase) for phase in PHASES]
    truth = reduce(vcat, map(PHASES) do phase
        shift = -centre[1] * cospi(2 * phase) + centre[2] * sinpi(2 * phase)
        FLUX .* gauss.(BINS, shift, sqrt(EMITTED))
    end)
    errors = map((41, 81, 161)) do cells
        grid = Globe(SCALE; cells)
        image = average(gaussian(centre), grid)
        @test summed(image, grid) ≈ FLUX rtol = 0.02
        model = assemble(spectra, grid; rest = REST, fwhm = INSTRUMENT) * vec(image)
        mismatch(model, truth)
    end
    @test issorted(errors; rev = true)
    @test errors[end] < 0.01
    grid = Globe(SCALE; cells = 161)
    common = resample(DopplerTomography.Tomogram(collect(average(gaussian(centre), grid)), grid, u"s/km"), GRID)
    @test sum(common) * area(GRID, 1) ≈ FLUX rtol = 0.02
    @test hypot((GRID[argmax(common)] .- centre)...) <= 40
end

@testset "flat on the sphere" begin
    grid = Globe(SCALE; cells = 31)
    image = rand(MersenneTwister(8), size(grid)...)
    a, b = similar(image), similar(image)
    estimate!(a, Uniform(), image, grid)
    estimate!(b, Stereographic(SCALE), image, grid)
    @test a ≈ b
    # The same default in velocity on a grid of the plane.
    mapped = Mapped(Standard(), VMAX; pixels = 81)
    values = rand(MersenneTwister(9), size(mapped)...)
    default = similar(values)
    estimate!(default, Stereographic(SCALE * u"km/s"), values, mapped)
    @test summed(default, mapped) ≈ summed(values, mapped)
    middle, out = locate(mapped, (0.0, 0.0)), locate(mapped, (SCALE, 0.0))
    @test default[out] / default[middle] ≈ DopplerTomography.falloff(SCALE, mapped[out]) rtol = 0.01
    @test_throws ArgumentError estimate!(a, Blurred(200), image, grid)
    @test_throws ArgumentError reconstruct(BackProjection(), simulate(), grid; rest = REST)
    @test_throws ArgumentError Globe(SCALE; cells = 0)
end

@testset "maximum entropy on the sphere" begin
    spectra = noisy()
    grid = Globe(400; cells = 41)
    t = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = FWHM)
    @test chisq(spectra, assemble(spectra, grid; rest = REST, fwhm = FWHM) * vec(t)) ≈ 1 rtol = 0.02
    @test minimum(t) >= 0
end

@testset "smooth default on a frame" begin
    spectra = noisy()
    grid = Mapped(Linear(), 800; pixels = 41)
    t = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = FWHM)
    @test chisq(spectra, assemble(spectra, grid; rest = REST, fwhm = FWHM) * vec(t)) ≈ 1 rtol = 0.02
end

@testset "explicit default" begin
    limit = 800.0
    prior = Tapered(limit)
    @test DopplerTomography.density(prior, (300.0, 400.0)) == 1
    @test DopplerTomography.density(prior, (0.0, 2limit)) ≈ 1 / 16
    grid = Globe(SCALE; cells = 121)
    image = rand(MersenneTwister(10), size(grid)...)
    default = similar(image)
    estimate!(default, prior, image, grid)
    @test summed(default, grid) ≈ summed(image, grid)
    # Half of its total lies beyond the limit, and it is bounded at the infinity pole.
    inside = [hypot(grid[k]...) <= limit for k in 1:length(grid)]
    flux = [default[k] * area(grid, k) for k in 1:length(grid)]
    @test sum(flux[inside]) / sum(flux) ≈ 0.5 rtol = 0.02
    level = summed(image, grid) / (2π * limit^2)
    @test default[locate(grid, (0.0, 100.0))] ≈ level * DopplerTomography.falloff(SCALE, (0.0, 100.0))^-1 rtol = 0.02
    @test default[end, 1] ≈ level * (limit / SCALE)^4 rtol = 0.02
    # As flat as `Uniform` on a map that ends at the limit.
    mapped = Mapped(Linear(), limit; pixels = 41)
    values = rand(MersenneTwister(11), size(mapped)...)
    a, b = similar(values), similar(values)
    estimate!(a, Uniform(), values, mapped)
    estimate!(b, Tapered(limit * u"km/s"), values, mapped)
    @test a[reshape([area(mapped, k) > 0 for k in 1:length(mapped)], size(mapped))] ≈
          b[reshape([area(mapped, k) > 0 for k in 1:length(mapped)], size(mapped))]
    @test_throws ArgumentError Tapered(limit; power = 3)
    @test_throws ArgumentError Tapered(0)
    spectra = noisy()
    coarse = Globe(400; cells = 41)
    t = reconstruct(MaximumEntropy(), spectra, coarse; rest = REST, fwhm = FWHM, prior = Tapered(800))
    @test chisq(spectra, assemble(spectra, coarse; rest = REST, fwhm = FWHM) * vec(t)) ≈ 1 rtol = 0.02
end

@testset "views from the poles" begin
    grid = Globe(SCALE; cells = 181)
    t = DopplerTomography.Tomogram(collect(average(gaussian(SPOT), grid)), grid, u"s/km")
    slow = stereograph(t, Slow(); rim = 1000, pixels = 101)
    fast = stereograph(t, Fast(); rim = 250u"km/s", pixels = 201)
    @test last(slow.axis) + step(slow.axis) / 2 ≈ 1000
    @test last(fast.axis) + step(fast.axis) / 2 ≈ SCALE^2 / 250
    peak(view) = (k = argmax(view.values); (view.axis[k[1]], view.axis[k[2]]))
    # The standard view is the velocity plane, the other one scale²/v in the same direction.
    @test hypot((peak(slow) .- SPOT)...) <= 30
    @test hypot((peak(fast) .- SPOT .* SCALE^2 ./ sum(abs2, SPOT))...) <= 100
    @test maximum(slow.values) ≈ PEAK rtol = 0.05
    @test maximum(fast.values) ≈ PEAK rtol = 0.05
    @test sum(slow.values) * step(slow.axis)^2 ≈ FLUX rtol = 0.02
    # Infinite velocity, in the middle of the second view, is an ordinary point.
    @test all(isfinite, fast.values)
    @test_throws ArgumentError stereograph(t, Slow(); rim = 0, pixels = 11)
end
