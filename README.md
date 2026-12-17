# Toroidal topology of grid-cell activity precedes spatial navigation during development

Analysis code for Guardamagna, Hermansen, Carpenter, Lykken, Dunn, Moser & Moser
([bioRxiv 2026.03.10.710908](https://www.biorxiv.org/content/10.64898/2026.03.10.710908v1)).'
Contributors Matteo Guardamagna (guardamagnamatteo@gmail.com), Erik Hermansen (erik.hermansen@ntnu.no) and Jordan Carpenter (jordan.carpenter@ntnu.no)


## Contents

```
matlab/        One script per analysis (spike-train statistics, connectivity, LFP, modules, movement)
  utils/       Shared helpers, by topic: spiketrains, stats, ratemaps, modules, xcorr
python/
  clustering_and_TDA/       Module clustering and persistent-homology (TDA) pipeline
  model_recovery_analysis/  Simulated populations with known topology, and recovery tests
  umap_visualization.ipynb  PCA/UMAP embedding of binned population activity
```

Each MATLAB script has a header describing its inputs, outputs and requirements.

## Usage

Data are not included
Scripts expect per-session folders; replace the `'[data here]'` placeholders (and the `G:\` paths in
`LFP_analysis.m` and `FigureSupp_ACG_theta.m`) with your own.

MATLAB: add the helpers to the path, then run a script from the editor.

```matlab
addpath(genpath('matlab/utils'))
```

Two external MATLAB dependencies are not included and must be downloaded separately (both GPL-3.0):

- `permutationTest.m`: https://github.com/lrkrol/permutationTest
- STTC routines (`getSTTC.m`, in the `SUA analysis` folder): https://github.com/OpatzLab/HanganuOpatzToolbox

Place them anywhere on the MATLAB path (for example `matlab/utils/external/`).

Python: run scripts from inside their own folder.

```
pip install numpy scipy scikit-learn pandas matplotlib statsmodels numba ripser persim gudhi giotto-tda dreimac kneed umap-learn torch
```
Caveats: 
HD binning is either 10 bins, 0.1 rad gaussian smoothing, or 30 bins with 0.05 smoothing. 
Util "CircCoordLn" can be found at: https://github.com/erikher

The simulation code in `model_recovery_analysis/` needs only numpy, scipy, scikit-learn, matplotlib and ripser.

## Requirements

- MATLAB R2021a or newer with the Statistics and Machine Learning, Signal Processing, Image Processing,
  Mapping and Parallel Computing toolboxes.
- Python 3 with the packages above.
- On non-Windows systems, compile the MEX files in `matlab/utils/xcorr/`:
  `mex xCorrPointProcess.c`, `mex aCorrPointProcess.c`.

## License

The authors' original code is released under the [Apache License 2.0](LICENSE), provided "as is"
without warranty, for research use. Third-party code is **not** distributed here and is **not**
covered by this license: the two GPL-3.0 dependencies above, other external packages, and the
cross-correlogram routines in `matlab/utils/xcorr/`, which remain under their original terms.
See [NOTICE](NOTICE) for details. Data are not included.

