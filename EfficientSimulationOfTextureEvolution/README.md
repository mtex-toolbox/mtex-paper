# Efficient Simulation of Texture Evolution using Optimal Sampling

R. Hielscher, E. Wünsche

This folder contains the MATLAB scripts that produce the figures and the
tables of the paper. The figures themselves are not included; every script
writes its images and tab-separated tables next to itself.

## Simulations of Texture Evolution

The full time evolution of the two texture evolution examples of the paper is
shown in the following videos.

First, rolled magnesium under uniaxial tension, the running example of the
paper. The video shows the c-axis pole figure during the deformation for the
particle route with a random sample (Figure 2), the particle route with an
optimal and with an optimal weighted sample (Figure 10), and the harmonic route
(Figure 3) side by side
(`PlasticityMagnesium/PlasticityMagnesium.m`, `PlasticityMagnesium/make_video.sh`):

https://github.com/user-attachments/assets/b0d4c75b-b727-424d-a682-2d6f64d81d79

Second, olivine under single slip, starting from the uniform ODF. The video
compares the analytic solution with the particle route with a random sample,
the particle route with an optimal sample and the harmonic route
(Figure 12; `PlasticityOlivine/PlasticityOlivine.m`, `PlasticityOlivine/make_video.sh`):

https://github.com/user-attachments/assets/d7eb3b34-32ff-4d42-a9e7-5e3b96929397


## Requirements

- MATLAB (R2024b or later).
- [MTEX](https://mtex-toolbox.github.io) 7.2.0. It provides `optimalSample`,
  `discrepancy`, `calcTaylor`, `doEulerStep` as well as the crystal data
  (`Mg-Magnesium.cif`) and the Dubna quartzite data (`mtexdata('dubna')`,
  `SO3Fun.dubna`); no further data files are needed.
- Only for the Wasserstein distance in `DiscrepancyVsL2/DiscrepancyVsL2.m`:
  the Optimization Toolbox (`coneprog`).

## Contents

```
RunAll.m                         runs the scripts below in the right order
OptimalSampling_Magnesium/
  OptimalSamplingMagnesium.m     optimal vs. random samples of the Mg fibre ODF
  ErrorAfterDeformation.m        discrepancy of all routes after deformation
OptimalSampling_Dubna/
  OptimalSamplingDubna.m         optimal vs. random samples of the Dubna ODF
OptimalSampling_S2/
  OptimalSamplingPoleFigure.m    optimal samples of the (10-10) quartz pole figure
PlasticityMagnesium/
  PlasticityMagnesium.m          Mg under uniaxial tension, all three routes
  make_video.sh                  assembles the video from Frames/
PlasticityOlivine/
  PlasticityOlivine.m            olivine under single slip vs. the exact solution
  make_video.sh                  assembles the video from Frames/
DiscrepancyVsL2/                 Appendix
  DirichletKernel.m              the Dirichlet kernel for growing bandwidth
  DiscrepancyVsL2.m              discrepancy vs. L2 error vs. Wasserstein distance
  Wasserstein/                   spectral Wasserstein-1 solver used by DiscrepancyVsL2.m
```

Where each part of the paper comes from:

| Paper | Script |
| --- | --- |
| Optimal sampling, magnesium example | `OptimalSampling_Magnesium/OptimalSamplingMagnesium.m` |
| Optimal sampling, Dubna example | `OptimalSampling_Dubna/OptimalSamplingDubna.m` |
| Optimal sampling, pole figure example | `OptimalSampling_S2/OptimalSamplingPoleFigure.m` |
| Running magnesium example in the particle route, the harmonic route and the particle route with optimal samples | `PlasticityMagnesium/PlasticityMagnesium.m` |
| Comparison of the routes by the discrepancy after deformation | `OptimalSampling_Magnesium/ErrorAfterDeformation.m` |
| Olivine example | `PlasticityOlivine/PlasticityOlivine.m` |
| Appendix, Dirichlet kernel | `DiscrepancyVsL2/DirichletKernel.m` |
| Appendix, discrepancy vs. other error measures | `DiscrepancyVsL2/DiscrepancyVsL2.m` |

The curves are drawn with pgfplots in the LaTeX source of the paper, directly
from the tab-separated `.txt` tables the scripts write; the column names are
given in the first line of each file. The `.mat` files hold the samples and
intermediate results that later sections or scripts read.

## Running the scripts

Start MTEX and run `RunAll` from this folder:

```matlab
RunAll list          % show which script belongs to which key, run nothing
RunAll               % everything, in the order of the paper
RunAll PFSampling    % a single script
RunAll sampling      % a group: sampling / plasticity / appendix
RunAll -Deformation  % everything except the (very long) deformation study
```

`RunAll` runs every script from its own folder and writes a `run.log` there.


Alternatively, the scripts can be run cell by cell from within their own
folder, since all paths are relative to it. The expensive stages (optimal
samples, Taylor spin, reference solution) are saved to `.mat` files, which the
later sections and scripts load; the Taylor spin of the magnesium example and
the optimal sample of the olivine example are reused by later runs if present.

Dependencies between the scripts:

- `PlasticityMagnesium.m` and `ErrorAfterDeformation.m` use the optimal
  samples `OptimalSampling_Magnesium/OptimalOri.mat` written by
  `OptimalSamplingMagnesium.m`.
- `ErrorAfterDeformation.m` additionally uses the Taylor spin and the reference
  solution written by `PlasticityMagnesium.m`.

The default order of `RunAll` respects these dependencies.
