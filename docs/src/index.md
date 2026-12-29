# DopplerTomography.jl

Doppler tomography turns spectra of a binary star, taken at a series of orbital phases,
into a map of its line emission in velocity space. Gas at one velocity traces a sine
wave through the spectra, and the map puts it at one point.

The package offers

- filtered back-projection and maximum entropy,
- maps on a Cartesian velocity grid or in the inside-out framework of
  [Kotze et al. (2015)](https://arxiv.org/abs/1507.05213),
- the projection matrix itself, to predict spectra from a map.

## Installation

Julia 1.11 or later is required. The package and
[SpectrumBase](https://github.com/JuliaAstro/SpectrumBase.jl), which holds the spectra,
are not registered, and SpectrumBase has to be added first:

```julia
pkg> add https://github.com/JuliaAstro/SpectrumBase.jl#50b6eca532126f52bfea6dffd0efc550412b2a0d
pkg> add https://github.com/barrettp/DopplerTomography.jl
```

## Where to start

- [Guide](guide.md): the input, the conventions and the methods.
- [Spectra from FITS files](fits.md): a worked example from files to maps.
- [A real example: WZ Sge](wzsge.md): the same with spectra from the ESO archive.
- [Reference](api.md): every exported name.
