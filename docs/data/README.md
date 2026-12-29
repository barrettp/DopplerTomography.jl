# Data

## wzsge

The Hα region of 33 X-shooter spectra of WZ Sge, taken on 11 June 2025.

Based on data obtained from the ESO Science Archive Facility with DOI
<https://doi.org/10.18727/archive/71>, under ESO programme 115.288W.001.

ESO holds the copyright and distributes these data under the
[Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/)
([ESO data access policy](https://archive.eso.org/cms/eso-data-access-policy.html)).
They are not covered by the licence of this package.

The files are changed from the originals: the arrays are cut to 649–664 nm and the
files are gzipped. The headers are kept, apart from the sizes of the arrays
(`NAXIS1`, `TFORMn`, `NELEM`), the checksums and two added `HISTORY` cards. Each file is
named for its identifier in the archive, with `-` for `:`, and [`extract.jl`](../extract.jl) makes them
from the originals.
