# Progress

## Done
- 2026-12-29: algorithms, MEM, NaN masking, threading (PRs 1-4) and InsideOut (PR 5),
  all merged. 198 tests; CI passed on 1.11, 1.13, pre. No real data yet.

## Performance (101x101, 40 spectra, 301 bins, fwhm 100; M4)
- assemble 148 ms, 169 MiB. MEM 2.5 s (Smooth), 3.4 s (Uniform) on a loaded machine
  with 14 threads (1.6 s, 2.0 s in a quieter trial). Re-time when idle.
- 201x201 maps are heavy. UVOIRSpectra.jl: set aside for now.

## Masked points (flux or uncertainty not finite; `usable` in spectra.jl)
- MEM gives them zero weight. Back-projection interpolates them in velocity (zero
  beyond the outermost good points) and leaves out fully masked spectra, warning.

## Inside-out
- InsideOut <: Grid (square pixels, radius = limit - speed, samples=3, center),
  points, plane, flux(tomogram). MEM solves for flux per pixel (area / mean area);
  the standard grid gives the same maps as before.
- One sample per pixel stalls at chi^2 1.9; 3x3 reaches 1.01. Inside pixels use the
  exact velocity area (the middle one is singular).
- assemble 853 ms inside-out vs 149 ms standard.

## Documentation (PR 6, merged and live 2026-12-29)
- docs/: guide, reference, FITS tutorial (simulated, docs/simulate.jl) and wzsge.md.
  CI job deploys to gh-pages, which GitHub Pages serves (switched from main).
- docs/data/wzsge: Halpha extract of 33 ESO X-shooter spectra, made by docs/extract.jl.
  CC BY 4.0: keep headers and the credit in docs/data/README.md. UVB arm has Hbeta.
- WZ Sge: bright spot at (-680, 480), as expected. MEM stops at chi^2 19 on the raw
  profiles (core absorption, spot varies); core mask + 15 % error floor give 1.0.
- Continuum windows with line wings make MEM maps speckle.
- FITSFiles 0.4.0: standard = :lenient still warns on ESO headers.

## Next
- The MEM warning "stopped at chi^2 = x, not the target" also fires when chi^2 is within
  1 % but the map has not settled (seen with a compact lone spot). Fix the message.
- README follows StellarAtmospheres.jl. Stable badge 404s until a tag is pushed. The
  1.13 CI job uploads coverage to Codecov (OIDC, no token); a failed upload passes CI.
- Later: blends, modulation (Kotze half-phase maps), bootstrap, plots.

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
- Marsh & Horne 1988, Marsh 2001, Marsh 2021 (2D: section 2), Kotze et al. 2015, 2016.

## Conventions
- x: accretor to donor; y: donor's motion; phase 0: donor nearest us.
- V_R = gamma - vx cos(2 pi phase) + vy sin(2 pi phase); vx, vy include sin i.
- Map values: line flux per km/s; map[i, j] is at (vx_i, vy_j).
- Back-projection: I = 2 pi * integral over phase 0..0.5 of the |s|-filtered profiles.

## Errata: Marsh 2001 eq. 6 omits 2 pi; Marsh & Horne 1988 sec. 2.2 swaps sin, cos.
