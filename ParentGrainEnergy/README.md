MTEX scripts for the paper

## Parent grain reconstruction by energy minimisation

by Ralf Hielscher, [arXiv:2612.43864](https://arxiv.org/abs/2612.43864), 2026

To run the scripts at least [MTEX 7.3](https://mtex-toolbox.github.io/download) has to be installed. Every script runs from this
folder and saves its figures into `figures/`.

| script | figure |
|---|---|
| `section_1.m` | 1, two twin bands in a martensite map; 2, continuous cooling bainite |
| `section_2_2.m` | 3, the cost functions of the two energies |
| `section_2_4.m` | 4, the variants a parent shares with its twins |
| `section_3_2.m` | 5, the steps of the simulation; 6, four simulated maps |
| `section_4_1.m` | 7, the scores of the methods on the simulated maps |

`paperFigure.m` holds the look of the figures, `simulationSteps.mat` the data of figure 5.

MTEX downloads the martensite map of figure 1 itself, figures 3 to 5 need no further data. For the others put into a folder `data/`
beside the scripts

- figure 2: the files `AusteniteContinuousSCMV_496.0DegC.ctf`, `BainiteContinuousSCMV_415.0DegC.ctf`,
  `ReconstructedContinuousSCMVCrystal.ctf` and `ReconstructedContinuousSCMVMTex.ctf` of Taylor et al.,
  https://doi.org/10.5281/zenodo.8348372 (CC BY 4.0), there in the folder
  `Continuous Cooling Bainite (SCMV)/Specific maps used for paper`,
- figures 6 and 7: the unpacked files `maps.zip` (CC BY 4.0) and `programs.zip` (tables CC BY 4.0, programs GPL 3 or later) of
  https://doi.org/10.5281/zenodo.25694286. Figure 7 needs `programs.zip` only.

The tables of the paper come from the programs in the second record.
