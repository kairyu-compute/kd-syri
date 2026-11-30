# Third-Party Notices for kd-syri (AiredaleSyn)

This package (`kd-syri` 0.1.0rc1, internal codename `AiredaleSyn`) is a side-by-side derivative of `schneebergerlab/syri` under the MIT License. The upstream copyright notice and MIT License text are preserved verbatim in `LICENSE`.

## Upstream Component

1. **SyRI** (`v1.8.2`, commit `acf72ccf47beffaaeade849fd258827ef24bedf4`)
   - Source: https://github.com/schneebergerlab/syri
   - Copyright: Copyright (c) 2019 Manish Goel
   - License: MIT License (see `LICENSE`)

## Runtime Dependencies (installed separately via Python packaging)

2. **NumPy** (BSD-3-Clause)
3. **pandas** (BSD-3-Clause)
4. **SciPy** (BSD-3-Clause)
5. **psutil** (BSD-3-Clause)
6. **python-igraph / igraph** (GPL-2.0-or-later; optional external runtime dependency matching upstream `syri`, not statically bundled in `kd-syri` source)
7. **longestrunsubsequence** (MIT)
8. **pysam** (MIT; wraps htslib MIT/BSD)
