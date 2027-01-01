# Plot the four reconstructions of scripts/globe.jl: on a common velocity grid and in the
# coordinates of each.
#
#   julia --project=scripts --threads=auto scripts/maps.jl
#
# Writes maps.png to scripts/results, and poles.png: the sphere seen from its two poles.

include("compare.jl")

using DopplerTomography: radius, jacobian

const SIZE = 121                                  # pixels across the standard grid
const SPEEDS = (500, 1000, 1500, 2000)            # speeds marked in the lower row, km/s
# One hue, light to dark.
const RAMP = cgrad(["#f4f8fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
const POWER = 8                                   # roll-off of the default given in velocity
const RIM = 250.0                                 # slowest speed of the inside-out view, km/s
const PIXELATION = 401                            # pixels across a view from a pole
const GUIDE = (:gray35, 0.55)
const INK = :gray25

# The map as flux per unit velocity area, pixel by pixel.
density(tomogram) =
    [tomogram[i, j] * jacobian(tomogram.grid, tomogram.grid[i, j])
     for i in axes(tomogram, 1), j in axes(tomogram, 2)]

# A map on a plane of its own, with circles of equal speed.
function draw!(ax, tomogram, frame; kwargs...)
    grid = tomogram.grid
    values = ifelse.(reshape([area(grid, k) > 0 for k in 1:length(grid)], size(grid)), density(tomogram), NaN)
    plot = heatmap!(ax, grid.axis, grid.axis, values; kwargs...)
    angle = range(0, 2π, 361)
    for speed in SPEEDS
        r = radius(frame, speed, VMAX)
        r > 0 || continue
        lines!(ax, r .* cos.(angle), r .* sin.(angle); color = GUIDE, linewidth = 0.8)
        text!(ax, r * cospi(-0.25), r * sinpi(-0.25); text = string(speed), fontsize = 10,
              color = :black, align = (:center, :center))
    end
    hidedecorations!(ax)
    hidespines!(ax)
    return plot
end

# The sphere in its own angles.
function draw!(ax, tomogram; kwargs...)
    grid = tomogram.grid
    chi = ((1:size(grid, 1)) .- 0.5) .* (180 / size(grid, 1))
    theta = ((1:size(grid, 2)) .- 0.5) .* (360 / size(grid, 2))
    plot = heatmap!(ax, theta, chi, permutedims(density(tomogram)); kwargs...)
    for speed in SPEEDS[2:2:end]
        level = 2 * atand(speed / SCALE)
        hlines!(ax, level; color = GUIDE, linewidth = 0.8)
        text!(ax, 356, level; text = "$speed km/s", fontsize = 10, color = INK,
              align = (:right, :bottom))
    end
    return plot
end

function maps(path)
    spectra = observe(; last(first(DATA))...)
    shared = Stereographic(SCALE)
    frames = ["Standard" => Standard(), "Linear inside-out" => Linear(),
              "Sphere, slow view" => Spherical(SCALE)]
    tomograms = [name => first(solve(spectra, tile(frame, SIZE), shared)) for (name, frame) in frames]
    globe = Globe(SCALE; cells = round(Int, 0.75 * SIZE))
    push!(tomograms, "On the sphere" => first(solve(spectra, globe, Uniform())))

    common = [collect(resample(tomogram, COMMON)) for (_, tomogram) in tomograms]
    colors = (colormap = RAMP, colorscale = sqrt, colorrange = (0, maximum(maximum, common)),
              highclip = last(RAMP), lowclip = first(RAMP))

    figure = Figure(size = (1440, 790), fontsize = 13)
    Label(figure[0, 1:4], "One synthetic data set, four reconstructions with the same default";
          fontsize = 18, font = :bold, halign = :left)
    Label(figure[1, 1:4], "On one velocity grid, vx across and vy up, km/s"; halign = :left, color = INK)
    for (j, (name, _)) in enumerate(tomograms)
        ax = Axis(figure[2, j]; aspect = DataAspect(), title = name, xticks = -2000:1000:2000,
                  yticks = -2000:1000:2000, yticklabelsvisible = j == 1, xgridvisible = false,
                  ygridvisible = false)
        image = ifelse.(WITHIN, common[j], NaN)
        heatmap!(ax, COMMON.vx, COMMON.vy, image; colors...)
    end
    Label(figure[3, 1:4], "In each one's own coordinates; circles and lines mark equal speed";
          halign = :left, color = INK)
    for (j, (_, frame)) in enumerate(frames)
        draw!(Axis(figure[4, j]; aspect = DataAspect()), last(tomograms[j]), frame; colors...)
    end
    ax = Axis(figure[4, 4]; aspect = 1, xlabel = "θ, degrees", ylabel = "χ, degrees  (v = 0 to ∞)",
              xticks = 0:90:360, yticks = 0:45:180)
    draw!(ax, last(tomograms[4]); colors...)
    Colorbar(figure[2:4, 5]; colormap = RAMP, scale = sqrt, limits = colors.colorrange,
             label = "flux per unit velocity area (square-root scale)")
    rowsize!(figure.layout, 2, Relative(0.43))
    rowsize!(figure.layout, 4, Relative(0.43))
    save(path, figure; px_per_unit = 2)
end

# The reconstruction on the sphere with the default given in velocity, from either pole.
function poles(path)
    spectra = observe(; last(first(DATA))...)
    globe = Globe(SCALE; cells = round(Int, 0.75 * SIZE))
    tomogram = first(solve(spectra, globe, Tapered(VMAX; power = POWER)))
    panels = ["Zero velocity in the middle: standard" => (Slow(), VMAX, identity),
              "Infinite velocity in the middle: inside-out, v₀²/v" => (Fast(), RIM, v -> SCALE^2 / v)]
    views = [stereograph(tomogram, pole; rim, pixels = PIXELATION) for (_, (pole, rim, _)) in panels]
    limit = maximum(view -> maximum(view.values), views)
    colors = (colormap = RAMP, colorscale = sqrt, colorrange = (0, limit))

    figure = Figure(size = (1100, 600), fontsize = 13)
    Label(figure[0, 1:2], "One map on the sphere, seen from its two poles (circles mark speed in km/s)";
          fontsize = 18, font = :bold, halign = :left)
    angle = range(0, 2π, 361)
    for (j, ((title, (_, rim, radius)), view)) in enumerate(zip(panels, views))
        ax = Axis(figure[1, j]; aspect = DataAspect(), title)
        edge = radius(rim)
        outside = [hypot(x, y) > edge for x in view.axis, y in view.axis]
        heatmap!(ax, view.axis, view.axis, ifelse.(outside, NaN, view.values); colors...)
        for speed in unique((SPEEDS..., rim))
            r = radius(speed)
            lines!(ax, r .* cos.(angle), r .* sin.(angle); color = GUIDE, linewidth = 0.8)
            text!(ax, r * cospi(-0.25), r * sinpi(-0.25); text = string(round(Int, speed)),
                  fontsize = 10, color = :black, align = (:center, :center))
        end
        hidedecorations!(ax)
        hidespines!(ax)
    end
    Colorbar(figure[1, 3]; colormap = RAMP, scale = sqrt, limits = (0, limit),
             label = "flux per unit velocity area (square-root scale)")
    save(path, figure; px_per_unit = 2)
end

mkpath(RESULTS)
maps(joinpath(RESULTS, "maps.png"))
poles(joinpath(RESULTS, "poles.png"))
