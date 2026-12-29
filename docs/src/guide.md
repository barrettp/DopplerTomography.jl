# Guide

## Spectra

The input is a vector of [SpectrumBase](https://github.com/JuliaAstro/SpectrumBase.jl)
spectra of one emission line, continuum subtracted. Each carries in its metadata

- `phase`, the orbital phase in cycles, zero when the donor is nearest the observer,
- optionally `exposure`, the length of the exposure, also in cycles.

```julia
spectra = [spectrum(wave, values .± errors; phase, exposure)
           for (values, errors, phase, exposure) in observations]
```

Plain wavelengths are in angstrom and plain velocities in km/s. Unitful quantities are
converted. SpectrumBase wants units on both axes or on neither.

A point whose flux or uncertainty is `NaN` or infinite is masked.

## Velocities

A map has two velocity axes in the orbital plane: `vx` points from the accretor to the
donor and `vy` along the donor's motion. Gas at `(vx, vy)` is seen at the radial velocity

```math
V(\phi) = \gamma - v_x \cos 2\pi\phi + v_y \sin 2\pi\phi,
```

where `γ` is the `systemic` velocity and `φ` the phase. Both `vx` and `vy` include the
factor `sin i` of the inclination. The donor therefore appears at `(0, K2)` and the
accretor at `(0, -K1)`.

`tomogram[i, j]` is the line flux per km/s at the velocity `grid[i, j]`, so that
projecting a map gives back the units of the spectra.

## Grids

[`Cartesian`](@ref) has square pixels in velocity. [`InsideOut`](@ref) has square pixels
on a plane where the distance from the middle is the speed limit minus the speed, which
spreads out the fast gas near the accretor and draws in the slow gas. Its pixels cover
very unequal velocity areas. [`flux`](@ref flux) gives the flux in each pixel, the
brightness that Kotze et al. display, and [`plane`](@ref) gives the coordinates at which
to plot a pixel or a velocity.

Either grid takes `center = (vx, vy)`. `center = (0, -K1)` centres the map on the
accretor without shifting the spectra.

## Methods

[`reconstruct`](@ref) takes the method as its first argument.

`MaximumEntropy()` finds the smoothest map, in the sense of entropy, that fits the data
to a reduced χ² of `target`. It needs an uncertainty on every flux, and `fwhm`, the
width of the line from one point, which is at least the instrumental resolution.
`prior` chooses the default image: `Smooth(200)`, the map blurred by 200 km/s, or
`Uniform()`. If it warns that it cannot reach the target, check the uncertainties and
that the grid spacing is no coarser than `fwhm` and the velocity bins.

`BackProjection()` filters the profiles and smears them across the map. It is much
faster, takes no account of the uncertainties and can give negative values. The bins
must be evenly spaced in velocity and the phases should cover the orbit, or half of it,
evenly. `window` smooths away noise.

Both assume that every point of the flow keeps a constant brightness and is visible at
all phases, moves in the orbital plane and follows the orbit. Eclipses, irradiated
faces and flickering break these assumptions and leave artefacts.

## Speed

Start Julia with threads (`julia -t auto`) and `reconstruct` shares its matrix products
between them. An inside-out grid takes longer to assemble than a Cartesian one, because
each pixel is sampled at several points.
