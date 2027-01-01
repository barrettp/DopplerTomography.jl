# Do standard and inside-out tomograms differ in contrast because of the grid and the
# prior it implies, or because of the data? Reconstruct one synthetic data set in every
# frame with matched and with naive priors, and compare on one velocity grid.
#
#   julia --project=scripts --threads=auto scripts/compare.jl [pixels ...]
#
# Writes runs.csv, report.md and figures to scripts/results.

include("synthetic.jl")

using DopplerTomography
using LinearAlgebra, Printf, Statistics, Test, Logging
using CairoMakie

using .Synthetic: VMAX, REST, INSTRUMENT, HOTSPOT, ACCRETOR, brightness, observe

const PIXELS = [41, 61, 81, 121]        # pixels across a grid
const SCALE = 1000.0                    # v0 of the sphere, near the disc's velocities
const BLUR = 200.0                      # FWHM of the blurred and smooth defaults
const CHANGE = 1e-3                     # convergence, tighter than the package's
const STEPS = 100
const COMMON = Cartesian(VMAX; spacing = 20)
const APERTURE = 80.0                   # radius of the spot's brightness, km/s
const SEARCH = 200.0                    # radius searched for the spot, km/s
const BAND = 80.0                       # half width of the disc ring beside the spot
const WEDGE = deg2rad(50)               # half angle left out of the ring about the spot
const RESULTS = joinpath(@__DIR__, "results")
# The data as specified, and a poorer set in which a prior has more say.
const DATA = ["good" => (signal = 40, exposures = 40), "poor" => (signal = 8, exposures = 12)]
const SEEDS = 1:10                       # noise draws of the repeated comparison
const SPHERES = (Spherical(SCALE), Spherical(SCALE; view = Fast()))
const CUTOFF = 250.0                    # slowest speed of the reciprocal frame, km/s
const RECIPROCAL = Reciprocal(CUTOFF * VMAX; minimum = CUTOFF)

# The grid of each kind with `n` pixels across.
tile(frame::Frame, n) = Mapped(frame, VMAX; pixels = n)
tile(::Type{Cartesian}, n) = Cartesian(VMAX; spacing = 2VMAX / (n - 1))
tile(::Type{InsideOut}, n) = InsideOut(VMAX; spacing = 2VMAX / (n - 1))

label(frame::Frame) = string(nameof(typeof(frame)))
label(frame::Spherical) = "Sphere, " * lowercase(string(nameof(typeof(frame.view))))
label(kind::Type) = string(nameof(kind), " (existing)")

const KINDS = (Standard(), Linear(), SPHERES..., RECIPROCAL, Cartesian, InsideOut)
const REFERENCE = label(Standard())

const FLAT = "A flat"
const BLURRED = "A blurred"
const NAIVE = "B naive"
const WHOLE = "B naive, cut pixels whole"
const CURRENT = "package default"
const PRIORS = [FLAT => Uniform(), BLURRED => Blurred(BLUR), NAIVE => Planewise(), WHOLE => Pixelwise()]

# The package's own default, which only its two grids have.
priors(::Frame) = PRIORS
priors(::Type) = [PRIORS; CURRENT => Smooth(BLUR)]

# Velocity of every pixel of the common grid, and whether it is inside the disc.
const VELOCITIES = collect(COMMON)
const WITHIN = map(v -> hypot(v...) <= VMAX, VELOCITIES)

azimuth(v) = atan((v .- ACCRETOR)[2], (v .- ACCRETOR)[1])
keplerian(v) = hypot((v .- ACCRETOR)...)
apart(a, b) = abs(mod(a - b + π, 2π) - π)

const NEAR = map(v -> hypot((v .- HOTSPOT)...) <= APERTURE, VELOCITIES)
const AROUND = map(v -> hypot((v .- HOTSPOT)...) <= SEARCH, VELOCITIES)
const RING = map(v -> abs(keplerian(v) - keplerian(HOTSPOT)) <= BAND &&
                      apart(azimuth(v), azimuth(HOTSPOT)) > WEDGE, VELOCITIES)

# Spot position (centroid of the light above the disc beside it) and its contrast.
function measure(image)
    ring = median(image[RING])
    excess = [AROUND[k] ? max(image[k] - ring, 0) : 0.0 for k in eachindex(image)]
    centre = ntuple(d -> sum(excess[k] * VELOCITIES[k][d] for k in eachindex(image)) / sum(excess), 2)
    contrast = sum(image[NEAR]) / count(NEAR) / ring
    return (; centre, contrast)
end

# The model on the common grid, and blurred by the instrument.
function truths()
    sharp = average(brightness, COMMON)
    sigma = INSTRUMENT / (2 * sqrt(2 * log(2)))
    axis = COMMON.vx
    kernel = [exp(-((a - b) / sigma)^2 / 2) for a in axis, b in axis]
    kernel ./= sum(kernel; dims = 2)
    return sharp, kernel * sharp * kernel'
end

distance(a, b, norm_) = norm((a .- b)[WITHIN]) / norm(norm_[WITHIN])

function solve(spectra, grid, prior)
    logger = TestLogger(min_level = Logging.Warn)
    seconds = @elapsed tomogram = with_logger(logger) do
        reconstruct(MaximumEntropy(), spectra, grid; rest = REST, fwhm = INSTRUMENT, prior,
                    change = CHANGE, steps = STEPS)
    end
    A = assemble(spectra, grid; rest = REST, fwhm = INSTRUMENT)
    fit = chisq(spectra, A * vec(tomogram))
    return tomogram, fit, isempty(logger.logs), seconds
end

function experiment(pixels, spectra, quality)
    sharp, blurred = truths()
    truth = measure(sharp)
    runs = []
    images = Dict{Tuple{String,String,Int},Matrix{Float64}}()
    for n in pixels, kind in KINDS
        grid = tile(kind, n)
        for (name, prior) in priors(kind)
            tomogram, fit, converged, seconds = solve(spectra, grid, prior)
            image = collect(resample(tomogram, COMMON))
            shown = Tomogram(flux(tomogram), grid, tomogram.unit)
            perpixel = measure(collect(resample(shown, COMMON))).contrast
            images[(label(kind), name, n)] = image
            found = measure(image)
            push!(runs, (; data = quality, grid = label(kind), prior = name, pixels = n,
                         unknowns = count(k -> area(grid, k) > 0, 1:length(grid)),
                         chisq = fit, converged, seconds,
                         error = hypot((found.centre .- truth.centre)...),
                         vx = found.centre[1], vy = found.centre[2],
                         contrast = found.contrast, perpixel,
                         residual = distance(image, blurred, blurred)))
            @printf("%-5s %4d %-20s %-16s chi2 %.3f %s contrast %.2f error %4.0f residual %.3f %5.1f s\n",
                    quality, n, label(kind), name, fit, converged ? " " : "*", found.contrast,
                    last(runs).error, last(runs).residual, seconds)
            flush(stdout)
        end
    end
    # How far each grid is from the standard frame, with the same prior and pixels.
    runs = map(runs) do run
        reference = images[(REFERENCE, run.prior == CURRENT ? BLURRED : run.prior, run.pixels)]
        gap = distance(images[(run.grid, run.prior, run.pixels)], reference, blurred)
        merge(run, (; gap))
    end
    return runs, images
end

function tabulate(path, runs)
    open(path, "w") do io
        println(io, join(keys(first(runs)), ','))
        for run in runs
            println(io, join((x isa AbstractString ? "\"$x\"" : x for x in values(run)), ','))
        end
    end
end

# A table of one quantity, grids down and resolutions across.
function table(io, runs, prior, quantity, format)
    pixels = unique(r.pixels for r in runs)
    println(io, "| grid | ", join(pixels, " | "), " |")
    println(io, "|---|", repeat("---|", length(pixels)))
    for grid in unique(r.grid for r in runs if r.prior == prior)
        cells = map(pixels) do n
            run = only(r for r in runs if r.grid == grid && r.prior == prior && r.pixels == n)
            Printf.format(Printf.Format(format), getproperty(run, quantity)) * (run.converged ? "" : "*")
        end
        println(io, "| ", grid, " | ", join(cells, " | "), " |")
    end
    println(io)
end

# The frames asked for; the reciprocal one is an extra.
required(::Frame) = true
required(::Union{Reciprocal,Type}) = false

# For each prior, the largest distance of some frames from the standard one and their
# largest difference in contrast from it, relative to it.
function spread(io, runs, chosen)
    pixels = unique(r.pixels for r in runs)
    println(io, "| prior | ", join(pixels, " | "), " |")
    println(io, "|---|", repeat("---|", length(pixels)))
    for (name, _) in PRIORS
        cells = map(pixels) do n
            some = [r for r in runs if r.prior == name && r.pixels == n && r.grid in chosen]
            base = only(r for r in runs if r.prior == name && r.pixels == n && r.grid == REFERENCE)
            @sprintf("%.3f / %.1f %%", maximum(r.gap for r in some),
                     100 * maximum(abs(r.contrast - base.contrast) for r in some) / base.contrast) *
                (all(r -> r.converged, [some; base]) ? "" : "*")
        end
        println(io, "| ", name, " | ", join(cells, " | "), " |")
    end
    println(io)
end

function report(path, results, reference)
    open(path, "w") do io
        println(io, "# Frames and priors\n")
        @printf(io, "Truth: spot at (%.0f, %.0f) km/s, contrast %.2f on the common grid, %.2f blurred by the instrument.\n\n",
                reference.truth.centre..., reference.truth.contrast, reference.soft.contrast)
        println(io, "Columns are pixels across a grid. `*` marks a run that did not converge.\n")
        println(io, "## How far apart the frames are\n")
        println(io, "Distance from the standard frame / difference in spot/disc contrast from it.\n")
        groups = ["Linear inside-out against standard" => [label(Linear())],
                  "All the frames asked for, the largest" => [label(k) for k in KINDS if required(k)],
                  "Reciprocal against standard" => [label(RECIPROCAL)]]
        for (title, chosen) in groups, (quality, _) in DATA
            println(io, "**", title, ", ", quality, " data**\n")
            spread(io, filter(r -> r.data == quality, results), chosen)
        end
        for (quality, _) in DATA, prior in unique(r.prior for r in results)
            runs = filter(r -> r.data == quality, results)
            println(io, "## ", quality, " data, ", prior, "\n")
            for (quantity, title, format) in ((:contrast, "Spot/disc contrast", "%.2f"),
                                              (:perpixel, "Spot/disc contrast of the flux per pixel", "%.2f"),
                                              (:error, "Spot position error, km/s", "%.0f"),
                                              (:residual, "Residual from the blurred truth", "%.3f"),
                                              (:gap, "Distance from the standard frame", "%.3f"),
                                              (:chisq, "Reduced chi squared", "%.3f"))
                println(io, "**", title, "**\n")
                table(io, runs, prior, quantity, format)
            end
        end
    end
end

function figures(folder, runs, images, reference, quality)
    frames = [label(k) for k in KINDS]
    names = [first(p) for p in PRIORS]
    n = maximum(r.pixels for r in runs)
    limit = maximum(reference.blurred)
    axis = COMMON.vx
    maps = Figure(size = (260 * length(frames), 260 * length(names) + 40))
    for (i, name) in enumerate(names), (j, frame) in enumerate(frames)
        ax = Axis(maps[i, j]; aspect = DataAspect(), title = i == 1 ? frame : "",
                  ylabel = j == 1 ? name : "")
        hidexdecorations!(ax)
        hideydecorations!(ax; label = false)
        heatmap!(ax, axis, axis, images[(frame, name, n)] .- reference.blurred;
                 colormap = :balance, colorrange = (-limit, limit) ./ 2)
    end
    Label(maps[0, :], "Map minus truth, $quality data, $n pixels across")
    save(joinpath(folder, "residuals-$quality.png"), maps)

    curves = Figure(size = (1100, 380))
    for (j, name) in enumerate(names)
        ax = Axis(curves[1, j]; title = name, xlabel = "pixels across", ylabel = "spot/disc contrast")
        for frame in frames
            chosen = [r for r in runs if r.grid == frame && r.prior == name]
            scatterlines!(ax, [r.pixels for r in chosen], [r.contrast for r in chosen]; label = frame)
        end
        hlines!(ax, [reference.soft.contrast]; color = :black, linestyle = :dash, label = "truth, blurred")
    end
    linkyaxes!(filter(x -> x isa Axis, contents(curves.layout))...)
    Legend(curves[2, :], contents(curves[1, 1])[1]; orientation = :horizontal, nbanks = 2)
    save(joinpath(folder, "contrast-$quality.png"), curves)
end

# The linear inside-out frame against the standard one over several draws of the poor
# data, whose one draw cannot show how much of a difference is chance.
function realise(path, pixels)
    keywords = Dict(DATA)["poor"]
    chosen = [p for p in PRIORS if first(p) != WHOLE]
    change = Dict((name, n) => Float64[] for (name, _) in chosen, n in pixels)
    gaps = Dict((name, n) => Float64[] for (name, _) in chosen, n in pixels)
    blurred = last(truths())
    for seed in SEEDS
        spectra = observe(; keywords..., seed)
        for n in pixels, (name, prior) in chosen
            a, b = map((Standard(), Linear())) do frame
                collect(resample(first(solve(spectra, tile(frame, n), prior)), COMMON))
            end
            push!(change[(name, n)], 100 * (measure(b).contrast / measure(a).contrast - 1))
            push!(gaps[(name, n)], distance(b, a, blurred))
        end
    end
    open(path, "a") do io
        println(io, "## Linear inside-out against standard, ", length(SEEDS), " draws of the poor data\n")
        for (title, values, format) in (("Difference in spot/disc contrast, %: mean ± scatter", change, "%+.1f"),
                                        ("Distance between the maps: mean ± scatter", gaps, "%.3f"))
            println(io, "**", title, "**\n")
            println(io, "| prior | ", join(pixels, " | "), " |")
            println(io, "|---|", repeat("---|", length(pixels)))
            for (name, _) in chosen
                cells = map(pixels) do n
                    x = values[(name, n)]
                    Printf.format(Printf.Format(format * " ± " * replace(format, "+" => "")), mean(x), std(x))
                end
                println(io, "| ", name, " | ", join(cells, " | "), " |")
            end
            println(io)
        end
    end
end

function compare(pixels)
    mkpath(RESULTS)
    sharp, blurred = truths()
    reference = (; sharp, blurred, truth = measure(sharp), soft = measure(blurred))
    results = []
    for (quality, keywords) in DATA
        runs, images = experiment(pixels, observe(; keywords...), quality)
        append!(results, runs)
        figures(RESULTS, runs, images, reference, quality)
    end
    tabulate(joinpath(RESULTS, "runs.csv"), results)
    report(joinpath(RESULTS, "report.md"), results, reference)
    realise(joinpath(RESULTS, "report.md"), pixels)
end

abspath(PROGRAM_FILE) == @__FILE__() && compare(isempty(ARGS) ? PIXELS : parse.(Int, ARGS))
