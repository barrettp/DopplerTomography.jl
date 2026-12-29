# Progress

## Done
- 2026-12-29: reviewed the standard (direct) Doppler tomography papers.
- 2026-12-29: built grid, tomogram, SpectrumBase input, sparse projection (assemble) and
  filtered back-projection (reconstruct). 38 tests pass on 1.13.6 and 1.12.7.
  Committed on main, not pushed. Julia 1.11 not tested locally; no real data tried.

- 2026-12-29: built maximum entropy (entropy.jl). 74 tests pass on 1.13.6 and 1.12.7;
  README example run. Committed on main, not pushed.

- 2026-12-29: fixed NaN samples in back-projection. 88 tests pass on 1.13.6.
  Committed on main, not pushed.

## Masked points (flux or uncertainty not finite; `usable` in spectra.jl)
- MEM gives them zero weight. Back-projection interpolates them in velocity (zero
  beyond the outermost good points) and leaves out fully masked spectra, warning.

## Open issues
- MEM cost on 40 spectra of 301 bins, fwhm 100: 101x101 7 s, 201x201 26 s and a
  1.2 GB matrix.
- UVOIRSpectra.jl: set aside for now (2026-12-29).

## Next
- Later: inside-out grid (Kotze et al.), blends, modulation, bootstrap, FITS, plots.

## Maximum entropy
- L-BFGS on sqrt(intensity). Tried log intensity (the plan): still 87% of peak off in
  some pixel after 500 iterations; sqrt converged in 163. A diagonal preconditioner
  on log converged but was 4x slower.
- The entropy weight is searched until chi^2 = target (1%) and the map changes < 1%
  (the Smooth default follows the map). Flux is rescaled by the best flat map first.
- Errors: Measurements uncertainties; Inf error or NaN flux/error masks a point.
- Optim 2: only_fg! comes from NLSolversBase (a direct dependency).

## Decisions
- Input: vector of SingleSpectrum, metadata phase (required) and exposure, in cycles.
- SpectrumBase is unregistered: pinned by [sources] to 50b6eca, so julia >= 1.11.
  Its UUID equals that of "Spectra" in General; DopplerTomography cannot be
  registered until SpectrumBase is.
- Method renamed Inversion (clashes with Core.Method). No FFTW: the ramp filter is a
  direct sum. Sparse matrix, not matrix-free: revisit if big maps are too heavy.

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
