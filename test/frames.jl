const VMAX = 2000.0
const FRAMES = (Standard(), Linear(), Spherical(800), Spherical(800; view = Fast()),
                Reciprocal(5e5; minimum = 250))
const INSTRUMENT = 100.0             # FWHM of the line from one point, km/s
const EMITTED = SIGMA^2 + (INSTRUMENT / (2 * sqrt(2 * log(2))))^2

label(frame) = string(nameof(typeof(frame)))
label(frame::Spherical) = string("Sphere ", nameof(typeof(frame.view)))

# The velocity area that a frame covers.
disc(frame) = π * (VMAX^2 - DopplerTomography.slowest(frame, VMAX)^2)

# Pixels that a frame covers completely or in part.
covered(grid) = [area(grid, k) > 0 for k in 1:length(grid)]

# The trailed spectrum of the test spot, whose Gaussian in velocity stays one.
analytic() = reduce(vcat, [profile(phase, BINS; sigma = sqrt(EMITTED)) for phase in PHASES])

function trail(grid; systemic = 0)
    A = assemble(simulate(), grid; rest = REST, fwhm = INSTRUMENT, systemic)
    return A * vec(average(spot, grid))
end

mismatch(model, truth) = norm(model .- truth) / norm(truth)

@testset "cell areas, $(label(frame))" for frame in FRAMES
    for pixels in (1, 2, 40, 41)
        grid = Mapped(frame, VMAX; pixels)
        @test sum(area(grid, k) for k in 1:length(grid)) ≈ disc(frame) rtol = 1e-12
        @test all(k -> area(grid, k) >= 0, 1:length(grid))
    end
    grid = Mapped(frame, VMAX; pixels = 41)
    for k in findall(covered(grid))
        cell = points(grid, k)
        @test sum(last, cell) ≈ area(grid, k)
        @test all(p -> hypot(first(p)...) <= VMAX * (1 + 1e-12), cell)
    end
end

# A pixel against the sum of the velocity area over a fine mesh of the plane.
@testset "one cell, $(label(frame))" for frame in FRAMES
    grid = Mapped(frame, VMAX; pixels = 41)
    side, n = step(grid.axis), 400
    offsets = ((1:n) .- (n + 1) / 2) .* (side / n)
    for (i, j) in ((21, 25), (30, 30), (2, 21), (8, 8))
        brute = sum(DopplerTomography.density(frame, hypot(grid.axis[i] + a, grid.axis[j] + b), VMAX)
                    for a in offsets, b in offsets) * (side / n)^2
        @test area(grid, i, j) ≈ brute rtol = 1e-3
    end
end

@testset "radius and speed, $(label(frame))" for frame in FRAMES
    for v in (150.0, 300.0, 1999.0)
        rho = DopplerTomography.radius(frame, v, VMAX)
        @test DopplerTomography.speed(frame, rho, VMAX) ≈ v
        h = 1e-6
        numeric = (DopplerTomography.speed(frame, rho + h, VMAX) -
                   DopplerTomography.speed(frame, rho - h, VMAX)) / 2h
        @test DopplerTomography.slope(frame, rho, VMAX) ≈ numeric rtol = 1e-4
    end
    grid = Mapped(frame, VMAX; pixels = 81, center = (0, -150))
    @test all(plane(grid, grid[30, 50]) .≈ plane(grid, 30, 50))
    @test locate(grid, grid[30, 50]) == CartesianIndex(30, 50)
    @test locate(grid, (0.0, 1900.0)) === nothing
end

@testset "spot and its trail, $(label(frame))" for frame in FRAMES
    errors = [mismatch(trail(Mapped(frame, VMAX; pixels)), analytic()) for pixels in (41, 81, 161)]
    @test issorted(errors; rev = true)
    @test errors[end] < 0.01
end

@testset "total flux" begin
    for frame in FRAMES
        grid = Mapped(frame, VMAX; pixels = 101)
        image = average(spot, grid)
        total = sum(image[k] * area(grid, k) for k in 1:length(grid))
        @test total ≈ FLUX rtol = 1e-2
        # The projection keeps the flux at any phase, but for the tails cut at 4 sigma.
        model = reshape(trail(grid), length(BINS), length(PHASES))
        @test all(≈(total; rtol = 1e-4), sum(model; dims = 1) .* step(BINS))
    end
end

@testset "half an orbit later, $(label(frame))" for frame in FRAMES
    grid = Mapped(frame, VMAX; pixels = 41)
    image = rand(MersenneTwister(5), length(grid))
    project(phase) = assemble([spectrum(wavelength(BINS), zero(BINS); phase)], grid;
                              rest = REST, fwhm = INSTRUMENT) * image
    for phase in (0.0, 0.13, 0.4)
        @test project(phase) ≈ reverse(project(phase + 0.5)) rtol = 1e-9
    end
end

@testset "frames agree as they are refined" begin
    spread(pixels) = begin
        models = [trail(Mapped(frame, VMAX; pixels)) for frame in FRAMES]
        maximum(mismatch(model, first(models)) for model in models)
    end
    errors = spread.((41, 81, 161))
    @test issorted(errors; rev = true)
    @test errors[end] < 0.01
end

@testset "naive default" begin
    grid = Mapped(Linear(), VMAX; pixels = 41)
    image = rand(MersenneTwister(6), size(grid)...)
    default = similar(image)
    estimate!(default, Pixelwise(), image, grid)
    flux = [default[k] * area(grid, k) for k in 1:length(grid)]
    inside = covered(grid)
    @test all(≈(first(flux[inside])), flux[inside])
    @test sum(flux) ≈ sum(image[k] * area(grid, k) for k in 1:length(grid))
    @test all(iszero, default[.!reshape(inside, size(grid))])
end

@testset "uniform on the plane, $(label(frame))" for frame in FRAMES
    grid = Mapped(frame, VMAX; pixels = 41)
    parts = fraction(grid)
    inner, outer = DopplerTomography.radii(frame, VMAX)
    @test sum(parts) * step(grid.axis)^2 ≈ π * (outer^2 - inner^2) rtol = 1e-10
    @test all(0 .<= parts .<= 1)
    image = rand(MersenneTwister(7), size(grid)...)
    default = similar(image)
    estimate!(default, Planewise(), image, grid)
    flux = [default[k] * area(grid, k) for k in 1:length(grid)]
    inside = [k for k in 1:length(grid) if area(grid, k) > 0]
    each = flux[inside] ./ parts[inside]
    @test all(≈(first(each)), each)
    @test sum(flux) ≈ sum(image[k] * area(grid, k) for k in 1:length(grid))
end

# The root mean square widths of a default about the velocity (vx, 0).
function widthsof(default, grid)
    weights = [default[k] * area(grid, k) for k in 1:length(grid)]
    weights ./= sum(weights)
    centre = sum(weights[k] * grid[k][1] for k in 1:length(grid))
    radial = sum(weights[k] * (grid[k][1] - centre)^2 for k in 1:length(grid))
    tangential = sum(weights[k] * grid[k][2]^2 for k in 1:length(grid))
    return sqrt(radial), sqrt(tangential)
end

# Speeds at which a frame's pixels are fine enough to show the width of a blur. Those of
# the reciprocal frame grow as v².
speeds(::Frame) = (600.0, 1200.0)
speeds(::Reciprocal) = (400.0, 600.0)

@testset "blurred default, $(label(frame))" for frame in FRAMES
    grid = Mapped(frame, VMAX; pixels = 121)
    default = zeros(size(grid))
    estimate!(default, Blurred(200), fill(3.0, size(grid)), grid)
    @test all(≈(3; rtol = 1e-8), default[reshape(covered(grid), size(grid))])
    # A point is blurred as widely in every direction, at any speed.
    sigma = 200 / (2 * sqrt(2 * log(2)))
    for speed in speeds(frame)
        image = zeros(size(grid))
        image[locate(grid, (speed, 0.0))] = 1
        estimate!(default, Blurred(200u"km/s"), image, grid)
        radial, tangential = widthsof(default, grid)
        @test radial ≈ sigma rtol = 0.15
        @test tangential ≈ sigma rtol = 0.15
    end
end

@testset "blurred and smooth on a Cartesian grid" begin
    image = average(spot, GRID)
    a, b = similar(image), similar(image)
    estimate!(a, Smooth(200), image, GRID)
    estimate!(b, Blurred(200), image, GRID)
    @test a ≈ b rtol = 0.02
end

@testset "locate on a Cartesian grid" begin
    @test locate(GRID, GRID[3, 7]) == CartesianIndex(3, 7)
    @test locate(GRID, GRID[3, 7] .* u"km/s") == CartesianIndex(3, 7)
    @test locate(GRID, 2 .* GRID[end, end]) === nothing
    @test map(x -> DopplerTomography.bin(GRID.vx, x), [first(GRID.vx), 2VMAX]) == [1, 0]
end

@testset "fraction of the older grids" begin
    @test all(==(1), fraction(GRID))
    grid = InsideOut(VMAX; spacing = 40)
    parts = fraction(grid)
    @test all(0 .<= parts .<= 1)
    @test sum(parts) * step(grid.axis)^2 ≈ π * VMAX^2 rtol = 1e-10
end

@testset "smooth default on a mapped grid" begin
    grid = Mapped(Linear(), VMAX; pixels = 41)
    image = rand(MersenneTwister(12), size(grid)...)
    a, b = similar(image), similar(image)
    estimate!(a, Smooth(200), image, grid)
    estimate!(b, Blurred(200), image, grid)
    @test a ≈ b
end

# The rule is made when the package is compiled, so it is checked by itself.
@testset "quadrature of a pixel edge" begin
    nodes, weights = DopplerTomography.legendre(DopplerTomography.ORDER)
    @test sum(weights) ≈ 1
    @test sum(weights .* nodes .^ 9) ≈ 1 / 10
end

@testset "resample" begin
    for grid in (Mapped(Linear(), VMAX; pixels = 101), InsideOut(VMAX; spacing = 40))
        image = average(spot, grid)
        t = DopplerTomography.Tomogram(collect(image), grid, u"s/km")
        common = resample(t, GRID)
        @test sum(common) * area(GRID, 1) ≈ FLUX rtol = 0.02
        @test hypot((GRID[argmax(common)] .- SPOT)...) <= 40
    end
end

# A frame and a number of pixels that resolve the noisy spots. The reciprocal frame needs
# a lower cutoff, to hold them, and more pixels.
coarse(frame::Frame) = (frame, 41)
coarse(::Reciprocal) = (Reciprocal(2e5; minimum = 100), 121)

@testset "maximum entropy on a frame, $(label(frame))" for frame in FRAMES
    spectra = noisy()
    chosen, pixels = coarse(frame)
    grid = Mapped(chosen, 800; pixels)
    for prior in (Uniform(), Pixelwise(), Planewise(), Blurred(200))
        t = reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = FWHM, prior)
        @test chisq(spectra, assemble(spectra, grid; rest = REST, fwhm = FWHM) * vec(t)) ≈ 1 rtol = 0.02
        @test minimum(t) >= 0
    end
end

@testset "baseline" begin
    direct, iterated = Baseline.compute()
    stored = Baseline.stored([direct; iterated])
    @test all(k -> isapprox(direct[k], stored[k]; rtol = 1e-10), eachindex(direct))
    @test all(k -> isapprox(iterated[k], stored[length(direct)+k]; rtol = 0.02), eachindex(iterated))
end
