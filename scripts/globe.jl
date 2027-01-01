# Invert on the sphere itself, cells in χ and θ from zero velocity to infinity, and set it
# against frames on the plane with the same default, flat on the sphere. On the sphere the
# default is also given in velocity: flat to VMAX and rolling off beyond, as flat as the
# default of the last row, up to there.
#
#   julia --project=scripts --threads=auto scripts/globe.jl
#
# Writes globe.md to scripts/results.

include("compare.jl")

# Steps of χ for `n` pixels of the standard grid: as many unknowns below VMAX, and pixels
# of the same size at the speed SCALE.
steps(n) = round(Int, 0.75 * n)

const ROWS = ["Standard" => (n -> tile(Standard(), n), Stereographic(SCALE)),
              "Linear" => (n -> tile(Linear(), n), Stereographic(SCALE)),
              "Sphere, slow view" => (n -> tile(Spherical(SCALE), n), Stereographic(SCALE)),
              "On the sphere" => (n -> Globe(SCALE; cells = steps(n)), Uniform()),
              "On the sphere, tapered" => (n -> Globe(SCALE; cells = steps(n)), Tapered(VMAX)),
              "On the sphere, steeper" => (n -> Globe(SCALE; cells = steps(n)), Tapered(VMAX; power = 8)),
              "Standard, flat in velocity" => (n -> tile(Standard(), n), Uniform())]

# Line flux of a map, and the part of it beyond VMAX.
function beyond(tomogram)
    pixels = flux(tomogram)
    fast = sum((pixels[k] for k in eachindex(pixels) if hypot(tomogram.grid[k]...) > VMAX); init = 0.0)
    return fast / sum(pixels)
end

function trial(spectra, grid, prior, sharp, blurred)
    tomogram, fit, converged, seconds = solve(spectra, grid, prior)
    image = collect(resample(tomogram, COMMON))
    found = measure(image)
    truth = measure(sharp)
    return (; residual = distance(image, blurred, blurred), contrast = found.contrast,
            error = hypot((found.centre .- truth.centre)...), converged, seconds, fit,
            unknowns = count(k -> area(grid, k) > 0 && hypot(grid[k]...) <= VMAX, 1:length(grid)),
            outside = beyond(tomogram))
end

function sphere(path)
    sharp, blurred = truths()
    open(path, "w") do io
        println(io, "# On the sphere\n")
        println(io, "Columns are pixels across the standard grid; the sphere has 0.75 as many steps of χ.")
        println(io, "`*` marks runs that did not all converge.\n")
        for (quality, keywords) in DATA
            seeds = quality == "poor" ? SEEDS : (Synthetic.SEED,)
            results = Dict()
            for seed in seeds
                spectra = observe(; keywords..., seed)
                for n in PIXELS, (name, (grid, prior)) in ROWS
                    push!(get!(results, (name, n), []), trial(spectra, grid(n), prior, sharp, blurred))
                end
            end
            println(io, "## ", quality, " data, ", length(seeds), " draw(s)\n")
            for (title, quantity, format) in (("Residual from the blurred truth", :residual, "%.3f"),
                                              ("Spot/disc contrast", :contrast, "%.2f"),
                                              ("Spot position error, km/s", :error, "%.1f"),
                                              ("Unknowns below VMAX", :unknowns, "%.0f"),
                                              ("Fraction of the flux beyond VMAX", :outside, "%.4f"),
                                              ("Seconds", :seconds, "%.1f"))
                println(io, "**", title, "**\n")
                println(io, "| grid | ", join(PIXELS, " | "), " |")
                println(io, "|---|", repeat("---|", length(PIXELS)))
                for (name, _) in ROWS
                    cells = map(PIXELS) do n
                        runs = results[(name, n)]
                        Printf.format(Printf.Format(format), mean(getproperty(r, quantity) for r in runs)) *
                            (all(r -> r.converged, runs) ? "" : "*")
                    end
                    println(io, "| ", name, " | ", join(cells, " | "), " |")
                end
                println(io)
            end
        end
    end
end

mkpath(RESULTS)
sphere(joinpath(RESULTS, "globe.md"))
