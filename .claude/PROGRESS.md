# Progress

## Done
- 2026-12-29: paper review; grid, spectra input, assemble, back-projection, maximum
  entropy, NaN masking. PRs 1-3 merged (merge commits); CI on main passed. No real data.
- 2026-12-29: benchmarked, then threaded products (threads.jl), Int32 matrix reserved,
  value before ustrip (PR 4, merged). 139 tests on 1.13.6, 1.12.7.

## Performance (101x101, 40 spectra, 301 bins, fwhm 100; M4)
- assemble 148 ms, 169 MiB. MEM 2.5 s (Smooth), 3.4 s (Uniform) on a loaded machine
  with 14 threads (1.6 s, 2.0 s in a quieter trial). Re-time when idle.

## Masked points (flux or uncertainty not finite; `usable` in spectra.jl)
- MEM gives them zero weight. Back-projection interpolates them in velocity (zero
  beyond the outermost good points) and leaves out fully masked spectra, warning.

## Open issues
- 201x201 maps are heavy. UVOIRSpectra.jl: set aside for now.

## Inside-out (branch insideout, built 2026-12-29; 198 tests on 1.13.6 and 1.12.7)
- InsideOut <: Grid (square pixels, radius = limit - speed, samples=3, center),
  points, plane, flux(tomogram). MEM solves for flux per pixel (area / mean area);
  the standard grid gives the same maps as before.
- One sample per pixel stalls at chi^2 1.9; 3x3 reaches 1.01. Inside pixels use the
  exact velocity area (the middle one is singular).
- assemble 853 ms inside-out vs 149 ms standard (101x101, 40 spectra, fwhm 100):
  adaptive sampling would help if it matters.

## Next
- Later: blends, modulation (Kotze half-phase maps), bootstrap, FITS, plots.

## Maximum entropy
- L-BFGS on sqrt(flux per pixel). Log intensity converged far worse.
- The entropy weight is searched until chi^2 = target (1%) and the map changes < 1%.
  Flux is rescaled by the best flat map first.

## Decisions
- Input: vector of SingleSpectrum, metadata phase (required) and exposure, in cycles.
- SpectrumBase is unregistered: pinned by [sources] to 50b6eca, so julia >= 1.11.
  Its UUID equals "Spectra" in General: cannot be registered until SpectrumBase is.
- No FFTW (ramp filter is a direct sum). Sparse matrix, not matrix-free.

## Sources (~/Research/arXiv)
- mnras235-0269.pdf: Marsh & Horne 1988 (scan, no text layer)
- 0011.020v1.pdf: Marsh 2001 review
- 2111.07943v1.pdf: Marsh 2021, 3D tomography; 2D derivation in section 2
- 1507.05213v1.pdf, 1610.09841v1.pdf: Kotze et al. 2015, 2016 (inside-out)

## Conventions
- x: accretor to donor; y: donor's motion; phase 0: donor nearest us.
- V_R = gamma - vx cos(2 pi phase) + vy sin(2 pi phase); vx, vy include sin i.
- Map values: line flux per km/s; map[i, j] is at (vx_i, vy_j).
- Back-projection: I = 2 pi * integral over phase 0..0.5 of the |s|-filtered profiles.

## Errata found
- Marsh 2001 eq. 6 and appendix omit the factor 2 pi (2021 eq. 23 has it).
- Marsh & Horne 1988 section 2.2 S-wave formula swaps sin and cos; use appendix A.
