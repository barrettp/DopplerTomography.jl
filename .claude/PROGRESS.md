# Progress

## Done
- 2026-12-29: paper review; grid, spectra input, assemble, back-projection, maximum
  entropy, NaN masking. PRs 1-3 merged (merge commits); CI on main passed. No real data.
- 2026-12-29: benchmarked, then (branch performance, PR to main) threaded products
  (threads.jl), Int32 matrix reserved, value before ustrip. 139 tests on 1.13.6, 1.12.7.

## Performance (101x101, 40 spectra, 301 bins, fwhm 100; M4)
- assemble 229 -> 148 ms, 884 -> 169 MiB. MEM was 5.4 s (Smooth), 7.1 s (Uniform);
  with 14 threads 2.5 s, 3.4 s on a loaded machine (1.6 s, 2.0 s in a quieter trial).
  Re-time when the machine is idle.
- ustrip.() of Measurements allocates per sample. sizehint! will not shrink by <= 1/8.

## Masked points (flux or uncertainty not finite; `usable` in spectra.jl)
- MEM gives them zero weight. Back-projection interpolates them in velocity (zero
  beyond the outermost good points) and leaves out fully masked spectra, warning.

## Open issues
- 201x201 maps are heavy (26 s and a 1.2 GB matrix before these changes).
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
