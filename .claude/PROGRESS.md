# Progress

## Done
- Algorithms, MEM, NaN masking, threading, InsideOut, docs, README (PRs 1-7), merged
  and live (gh-pages). No real data beyond the WZ Sge Halpha extract in docs/data.
- Frame comparison on branch `frames`, in a pull request to main. Docs build.
  Frames (src/frames.jl), priors Planewise, Pixelwise, Blurred (src/priors.jl),
  scripts/compare.jl (output in scripts/results, ignored), test/baseline.jl.

## Result (linear inside-out against standard; scripts/results/report.md)
- Flux per unit velocity area, poor data (S/N 8, 12 phases), 10 draws: matched priors
  differ 0.3 % in spot/disc contrast at 121 pixels, naive -4.0 %; the gap between them
  is 4.3-4.7 points at every resolution. So the prior.
- Good data (S/N 40, 40 phases), 1 draw: all frames and priors agree to about 2 %.
- Flux per pixel: inside-out contrast 11-18 % lower whatever the prior or data.
- Package default Smooth blurs on the plane: InsideOut vs Cartesian 6-8 % on poor data.
- Spot position within 5 km/s from 61 pixels up. At 41 pixels Cartesian, fast sphere and
  reciprocal (also at 61) do not reach chi^2 = 1.

## On the sphere (src/globe.jl, scripts/globe.jl, scripts/results/globe.md)
- `Globe`: (chi, theta) cells over the whole sphere; values are flux per sphere area, so
  v = 0 and infinity are ordinary. Inversion v -> v0^2/v reverses the chi steps.
- Same default on all grids, `Stereographic` (flat on the sphere). Good data residual:
  sphere best at 41 px (0.175 vs 0.212 standard), worst at 121 (0.134 vs 0.125); poor
  data all alike. It puts 6-15 % of the flux beyond 2000 km/s, where there is none.
- That default beats flat in velocity on every frame here (poor data 0.342 vs 0.361).
- (chi, theta) cells crowd into wedges at the poles; a cubed sphere would not.
- `Tapered(limit; power)`, a velocity default carried to the sphere (`Explicit` priors).
  Power 4 holds half its total beyond 2000: worse (0.148 vs 0.134). Power 8: 0.135.
- `stereograph(t, Slow()/Fast(); rim, pixels)`: views from the poles, v or v0^2/v.
- scripts/maps.jl plots maps.png (four tomograms) and poles.png.
- scripts/dual.jl: dual of disc rings, each with its own scale mu/v. Outer radius 0.492
  (map), 0.458 (spectra), true 0.489; inner edge moves with the range searched.

## Decisions and failed approaches (frames)
- Square pixels on each frame's plane: polar cells make Standard and Linear identical.
- Pixelwise counts a sliver as a pixel; on Linear a sliver lands at v = 0 and made a
  spurious spike (map distance 0.53). Planewise weights by the pixel fraction.
- Sphere is `Spherical` (GeometryBasics exports Sphere). Reciprocal has a cutoff.

## Next
- Merge the `frames` pull request when asked.
- MEM warning "stopped at chi^2 = x, not the target" also fires when chi^2 is within 1 %
  but the map has not settled. Fix the message.
- Later: blends, modulation maps, bootstrap. Stable badge needs a tag.

## Notes
- 101x101, 40 spectra, M4: assemble 149 ms, inside-out 853 ms; MEM about 2 s.
- MEM: L-BFGS on sqrt(flux per pixel); entropy weight searched to chi^2 = target (1 %)
  and map change < `change` (1 %). One sample per inside-out pixel stalls at chi^2 1.9.
- Masked points (`usable`): zero weight in MEM, interpolated in back-projection.
- Input: SingleSpectrum vector, metadata phase (required) and exposure, in cycles.
- SpectrumBase is unregistered, pinned by [sources], so julia >= 1.11; cannot register.

## Conventions (sources in ~/Research/arXiv; Kotze et al. 2015 is 1507.05213)
- x: accretor to donor; y: donor's motion; phase 0: donor nearest us.
- V_R = gamma - vx cos(2 pi phase) + vy sin(2 pi phase); vx, vy include sin i.
- Map values: line flux per unit velocity area; map[i, j] is at (vx_i, vy_j).
- Errata: Marsh 2001 eq. 6 omits 2 pi; Marsh & Horne 1988 sec. 2.2 swaps sin, cos.
