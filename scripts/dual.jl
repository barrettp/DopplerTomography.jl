# The projective dual of the rings at the edges of the disc. Gas on a Kepler orbit about the
# accretor traces a circle in velocity. The polar dual of that circle about the accretor's
# velocity, turned a right angle against the motion and scaled by the orbit's angular
# momentum, is the orbit in space. The rings are taken from a reconstructed map, and
# straight from the spectra, whose two peaks are tangents of the inner ring.
#
#   julia --project=scripts --threads=auto scripts/dual.jl
#
# Writes dual.md and dual.png to scripts/results.

include("compare.jl")

using Unitful: ustrip
using Measurements: Measurements
using SpectrumBase: spectral_axis, flux_axis
using .Synthetic: OUTER, INNER, ACCRETOR, ORBIT, PRIMARY, STARS, lagrange

# Lengths are in separations and velocities in units of K1 + K2, so G M1 is PRIMARY.
const PIXELATION = 121                  # pixels across the reconstruction
const RAYS = 180                        # directions in which an edge is sought
const PACE = 5.0                        # step of speed along a ray, km/s
const SMOOTHING = 40.0                  # standard deviation applied to a spectrum, km/s
const OUTLIER = 3.0                     # most scatter of a point from its fellows
const DRAWS = 1:10                      # noise draws

# The two edges: speed, the range searched for it, other ranges to try, the sense of the
# step there and a warning for the figure.
const RINGS = ["Outer edge of the disc" =>
                   (speed = OUTER, range = (500.0, 1000.0), others = [(400.0, 1100.0), (600.0, 900.0)],
                    sense = 1, note = ""),
               "Inner edge of the disc" =>
                   (speed = INNER, range = (1350.0, 1850.0), others = [(1100.0, 1950.0), (1450.0, 1750.0)],
                    sense = -1, note = " (depends on the range searched)")]

# Conics, x'Qx = 0 in homogeneous coordinates.

const POLARITY = Diagonal([1.0, 1.0, -1.0])     # about the unit circle
const TURN = [0.0 1.0 0.0; -1.0 0.0 0.0; 0.0 0.0 1.0]     # (x, y) -> (y, -x)

# The conic through points, by least squares.
function fit(points)
    design = reduce(vcat, [[x^2 x * y y^2 x y 1.0] for (x, y) in points])
    a, b, c, d, e, f = svd(design).V[:, end]
    return Symmetric([a b/2 d/2; b/2 c e/2; d/2 e/2 f])
end

# The polar dual: the poles of the tangents.
dual(conic) = Symmetric(POLARITY * inv(Matrix(conic)) * POLARITY)

# The conic whose points are `matrix` times those of `conic`.
move(conic, matrix) = Symmetric(inv(matrix)' * conic * inv(matrix))

# Mean radius, distance of the center from the origin, axis ratio, eccentricity, distance
# of the nearer focus from the origin and semi-latus rectum of an ellipse.
function ellipse(conic)
    A, b = conic[1:2, 1:2], conic[1:2, 3]
    center = -(A \ b)
    values, vectors = eigen(Symmetric(A))
    squares = (center' * A * center - conic[3, 3]) ./ values
    all(>(0), squares) || error("the conic is not an ellipse")
    major, minor = maximum(squares), minimum(squares)
    axis = vectors[:, argmax(squares)]
    foci = (center .+ sqrt(major - minor) .* axis, center .- sqrt(major - minor) .* axis)
    return (; radius = (major * minor)^0.25, offset = norm(center), ratio = sqrt(minor / major),
            eccentricity = sqrt(1 - minor / major),
            focus = minimum(norm, foci), latus = minor / sqrt(major))
end

# The orbit of gas whose velocities about the accretor lie on `hodograph`.
function orbit(hodograph)
    speed = ellipse(hodograph).radius
    return move(dual(hodograph), Diagonal([PRIMARY / speed, PRIMARY / speed, 1.0]) * TURN)
end

# The orbit whose dual, about the unit circle, is `curve`.
function raise(curve)
    scale = PRIMARY * ellipse(curve).latus
    return move(curve, Diagonal([scale, scale, 1.0]) * TURN)
end

# An eccentric orbit, to check the dual where the answer is not a circle.
function check(; latus = 0.3, eccentricity = 0.4, periapse = 0.7)
    momentum = sqrt(PRIMARY * latus)
    anomalies = range(0, 2π, 50)[1:end-1]
    spin = [cos(periapse) -sin(periapse); sin(periapse) cos(periapse)]
    speeds = [spin * (PRIMARY / momentum .* [-sin(ν), eccentricity + cos(ν)]) for ν in anomalies]
    places = [spin * (latus / (1 + eccentricity * cos(ν)) .* [cos(ν), sin(ν)]) for ν in anomalies]
    found = orbit(fit(speeds))
    shape = ellipse(found)
    @test shape.eccentricity ≈ eccentricity
    @test shape.latus ≈ latus
    @test shape.focus < 1e-8
    @test shape.offset ≈ latus * eccentricity / (1 - eccentricity^2)
    off = [abs([p; 1]' * found * [p; 1]) / norm(2 * (found * [p; 1])[1:2]) for p in places]
    @test maximum(off) < 1e-8
    # The dual of the dual is the conic itself.
    again = dual(dual(fit(speeds)))
    @test again ./ again[3, 3] ≈ fit(speeds) ./ fit(speeds)[3, 3]
end

# Points that are not far from the rest by the measure `value`.
function clip(points, value)
    values = value.(points)
    middle = median(values)
    scatter = 1.4826 * median(abs.(values .- middle))
    return points[abs.(values .- middle) .<= OUTLIER * max(scatter, eps())]
end

# The value of an image on the common grid at a velocity, between its pixels.
function sample(image, velocity)
    axis = COMMON.vx
    x, y = (velocity .- first(axis)) ./ step(axis) .+ 1
    i, j = floor(Int, x), floor(Int, y)
    s, t = x - i, y - j
    return (1 - s) * ((1 - t) * image[i, j] + t * image[i, j+1]) +
           s * ((1 - t) * image[i+1, j] + t * image[i+1, j+1])
end

# The vertex of the parabola through three evenly spaced values, in steps from the middle.
vertex(a, b, c) = iszero(a - 2b + c) ? 0.0 : clamp((a - c) / (2 * (a - 2b + c)), -0.5, 0.5)

# The velocities, about the accretor and in units of K1 + K2, of the steepest step of an
# image along rays, leaving out those toward the bright spot.
function trace(image, ring)
    toward = azimuth(HOTSPOT)
    speeds = first(ring.range):PACE:last(ring.range)
    points = NTuple{2,Float64}[]
    for angle in range(0, 2π, RAYS + 1)[1:RAYS]
        apart(angle, toward) > WEDGE || continue
        way = (cos(angle), sin(angle))
        profile = [sample(image, ACCRETOR .+ s .* way) for s in speeds]
        slopes = ring.sense .* diff(profile)
        k = clamp(argmax(slopes), 2, length(slopes) - 1)
        speed = speeds[k] + PACE / 2 + PACE * vertex(slopes[k-1], slopes[k], slopes[k+1])
        push!(points, (speed / ORBIT) .* way)
    end
    return clip(points, p -> hypot(p...))
end

# The poles of the lines that touch the ring at the peaks of the spectra: n / p for the
# line n · v = p about the accretor. No map is made.
function peaks(spectra, range_)
    poles = Tuple{Float64,NTuple{2,Float64}}[]
    for spectrum in spectra
        s, c = sincospi(2 * spectrum.phase)
        normal = (-c, s)
        wave = ustrip.(spectral_axis(spectrum))
        shifts = (wave ./ REST .- 1) .* Synthetic.LIGHTSPEED .- (normal[1] * ACCRETOR[1] + normal[2] * ACCRETOR[2])
        values = Measurements.value.(ustrip.(flux_axis(spectrum)))
        smooth = [sum(values .* exp.(-((shifts .- x) ./ SMOOTHING) .^ 2 ./ 2)) for x in shifts]
        for side in (-1, 1)
            window = findall(x -> first(range_) <= side * x <= last(range_), shifts)
            k = window[argmax(smooth[window])]
            p = shifts[k] + step(Synthetic.BINS) * vertex(smooth[k-1], smooth[k], smooth[k+1])
            push!(poles, (abs(p) / ORBIT, normal .* (ORBIT / p)))
        end
    end
    return last.(clip(poles, first))
end

radius(speed) = PRIMARY * (ORBIT / speed)^2

# The orbit of one ring from a map, and of the inner ring from the spectra.
mapped(image, ring) = orbit(fit(trace(image, ring)))
direct(spectra, ring) = raise(fit(peaks(spectra, ring.range)))

function reconstruction(spectra)
    grid = tile(Standard(), PIXELATION)
    tomogram = first(solve(spectra, grid, Stereographic(SCALE)))
    return collect(resample(tomogram, COMMON))
end

row(io, name, source, truth, shapes) =
    @printf(io, "| %s | %s | %.3f | %.3f ± %.3f | %.3f ± %.3f | %.3f ± %.3f |\n", name, source, truth,
            mean(s.radius for s in shapes), std(s.radius for s in shapes),
            mean(s.offset for s in shapes), std(s.offset for s in shapes),
            mean(s.ratio for s in shapes), std(s.ratio for s in shapes))

single(io, name, source, truth, shape) =
    @printf(io, "| %s | %s | %.3f | %.3f | %.3f | %.3f |\n", name, source, truth,
            shape.radius, shape.offset, shape.ratio)

# A radius that moves with the range searched is not measured.
function sensitivity(io)
    println(io, "\n## The radius from the map against the speeds searched, first draw\n")
    println(io, "| data | ring | true radius | searched, km/s | radius |\n|---|---|---|---|---|")
    for (quality, keywords) in DATA
        image = reconstruction(observe(; keywords..., seed = first(DRAWS)))
        for (name, ring) in RINGS, range_ in [ring.range; ring.others]
            found = ellipse(mapped(image, merge(ring, (; range = range_))))
            @printf(io, "| %s | %s | %.3f | %.0f to %.0f | %.3f |\n", quality, name, radius(ring.speed),
                    range_..., found.radius)
        end
    end
end

function duals(path)
    check()
    blurred = last(truths())
    clean = observe(; signal = 1e9)
    (outer, first_), (inner, second) = RINGS
    open(path, "w") do io
        println(io, "# Projective duals of the disc's edge rings\n")
        println(io, "Lengths in binary separations; every true orbit is a circle about the accretor,")
        println(io, "so its center is on the accretor (offset 0) and its axis ratio b/a is 1.")
        println(io, "A Kepler orbit of small eccentricity e is off center by about e times its radius.\n")
        head = "| ring | from | true radius | radius | center off | axis ratio |\n|---|---|---|---|---|---|"
        println(io, "## Without noise: what the measurements themselves give\n")
        println(io, head)
        for (name, ring) in RINGS
            single(io, name, "true map, blurred", radius(ring.speed), ellipse(mapped(blurred, ring)))
        end
        single(io, outer, "spectra", radius(first_.speed), ellipse(direct(clean, first_)))
        for (quality, keywords) in DATA
            draws = map(DRAWS) do seed
                spectra = observe(; keywords..., seed)
                image = reconstruction(spectra)
                ([ellipse(mapped(image, ring)) for (_, ring) in RINGS], ellipse(direct(spectra, first_)))
            end
            println(io, "\n## ", quality, " data, ", length(DRAWS), " draws\n")
            println(io, head)
            for (k, (name, ring)) in enumerate(RINGS)
                row(io, name, "reconstructed map", radius(ring.speed), [first(d)[k] for d in draws])
            end
            row(io, outer, "spectra", radius(first_.speed), last.(draws))
        end
        sensitivity(io)
    end
end

# The points of an ellipse, going round.
function outline(conic)
    A, b = conic[1:2, 1:2], conic[1:2, 3]
    center = -(A \ b)
    values, vectors = eigen(Symmetric(A))
    axes_ = vectors * Diagonal(sqrt.((center' * A * center - conic[3, 3]) ./ values))
    return [Point2f(center .+ axes_ * [cos(t), sin(t)]) for t in range(0, 2π, 361)]
end

function picture(path)
    spectra = observe(; last(first(DATA))...)
    image = reconstruction(spectra)
    inks = ["#eb6834", "#1baf7a"]
    figure = Figure(size = (1100, 560), fontsize = 13)
    Label(figure[0, 1:2], "Rings in velocity and their duals, the orbits in space";
          fontsize = 18, font = :bold, halign = :left)
    left = Axis(figure[1, 1]; aspect = DataAspect(), title = "Velocity: rings traced on the map",
                xlabel = "vx, km/s", ylabel = "vy, km/s")
    heatmap!(left, COMMON.vx, COMMON.vy, ifelse.(WITHIN, image, NaN); colormap = cgrad(["#f4f8fe", "#0e3d7e"]),
             colorscale = sqrt, colorrange = (0, maximum(image)))
    right = Axis(figure[1, 2]; aspect = DataAspect(), title = "Space: their duals, about the accretor",
                 xlabel = "x toward the donor, separations", ylabel = "y, separations")
    for ((name, ring), ink) in zip(RINGS, inks)
        traced = trace(image, ring)
        scatter!(left, [Point2f(ACCRETOR .+ ORBIT .* p) for p in traced]; color = ink, markersize = 5)
        lines!(right, outline(orbit(fit(traced))); color = ink, linewidth = 3, label = "$name, from the map$(ring.note)")
        angle = range(0, 2π, 361)
        lines!(right, radius(ring.speed) .* cos.(angle), radius(ring.speed) .* sin.(angle);
               color = :black, linewidth = 1, linestyle = :dash, label = "true orbit")
    end
    ring = last(first(RINGS))
    poles = peaks(spectra, ring.range)
    scale = PRIMARY * ellipse(fit(poles)).latus
    scatter!(right, [Point2f(scale .* (y, -x)) for (x, y) in poles]; color = "#4a3aa7", markersize = 8,
             label = "poles of the spectral peaks")
    scatter!(right, [Point2f(0, 0)]; color = :black, marker = :cross, markersize = 12)
    text!(right, 0, 0; text = "accretor", align = (:center, :top), offset = (0, -8), fontsize = 11)
    inner = lagrange() - first(STARS)
    scatter!(right, [Point2f(inner, 0)]; color = :black, marker = :diamond, markersize = 10)
    text!(right, inner, 0; text = "L1", align = (:center, :top), offset = (0, -8), fontsize = 11)
    Legend(figure[2, 1:2], right; orientation = :horizontal, nbanks = 2, merge = true)
    save(path, figure; px_per_unit = 2)
end

mkpath(RESULTS)
duals(joinpath(RESULTS, "dual.md"))
picture(joinpath(RESULTS, "dual.png"))
