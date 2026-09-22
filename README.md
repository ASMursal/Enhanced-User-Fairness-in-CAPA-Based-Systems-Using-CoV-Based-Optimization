# Enhanced User-Fairness in CAPA-Based Systems Using CoV-Based Optimization

This repository contains the MATLAB simulation code accompanying the paper:

**"Enhanced User-Fairness in CAPA-Based Systems using CoV-Based Optimization"**  
**Authors:** Ali Mursal, Ali A. Nasir, Samir Al-Ghadhban, Saad Al-Ahmadi, Suhaib M. Al-Basit, and Abdullah Algarni  
**Published in:** *IEEE Communications Letters*, vol. 29, no. 12, pp. 2964-2968, 2025  
**Paper:** [https://doi.org/10.1109/LCOMM.2025.3621183](https://doi.org/10.1109/LCOMM.2025.3621183)

## Overview

This code studies fairness-oriented beamforming for a downlink continuous-aperture array (CAPA) system serving multiple single-antenna users. Conventional sum-rate (SR) maximization can provide high aggregate throughput while leaving users with unfavorable channels poorly served. The paper addresses this limitation through two fairness-aware objectives:

- **Geometric mean rate maximization (GMR):** balances user fairness and overall throughput.
- **Soft minimum rate maximization (SMR):** places stronger emphasis on the worst-performing users.

Both problems are reformulated using fractional-programming tools and solved directly in the continuous-aperture domain using calculus of variations (CoV). The resulting block-coordinate-descent algorithms employ closed-form updates and avoid discretizing the beamforming optimization problem into a large Fourier-domain program.

The simulations compare the proposed GMR and SMR methods with the CoV-based sum-rate benchmark from Wang, Ouyang, and Liu.

## Repository Structure

- **`Main.m`**: Runs one realization of the SR, SMR, and GMR algorithms and reports their sum rate, minimum user rate, and execution time.
- **`Fig2.m`**: Reproduces Fig. 2 of the paper. It plots the average minimum user rate and sum rate versus the number of users, using `U = [10, 12, 14]`.
- **`Fig3.m`**: Reproduces Fig. 3 of the paper. It plots minimum user rate versus transmit power and sum rate versus aperture size for `U = 10` and `U = 12`.
- **`BCD_CoV_GMR.m`**: Implements the proposed CoV-based geometric mean rate maximization algorithm.
- **`BCD_CoV_SMR.m`**: Implements the proposed CoV-based soft minimum rate maximization algorithm.
- **`BCD_CoV_SR.m`**: Implements the CoV-based weighted sum-rate benchmark.

The Green's function, channel-correlation construction, and Gauss-Legendre quadrature routines are included as local functions in each algorithm file.

## Paper-to-Code Map

| Paper component | MATLAB code |
|---|---|
| Proposed CoV-GMR method | `BCD_CoV_GMR.m` |
| Proposed CoV-SMR method | `BCD_CoV_SMR.m` |
| Sum-rate benchmark [12] | `BCD_CoV_SR.m` |
| Single-realization example | `Main.m` |
| Minimum and sum rate versus user load (Fig. 2) | `Fig2.m` |
| Power and aperture-size studies (Fig. 3) | `Fig3.m` |

## Requirements

- MATLAB R2020b or later is recommended.
- Parallel Computing Toolbox is recommended because `Fig2.m` and `Fig3.m` use `parfor` for the Monte Carlo simulations.

No external optimization package or precomputed data file is required.

## How to Run

1. Clone or download this repository.
2. Place all six `.m` files in the same directory.
3. Open MATLAB and set the repository directory as the current folder.
4. Run the desired script:

```matlab
cd('MATLAB Code')
Main
Fig2
Fig3
```

The figure scripts automatically save:

- `Figure_2.png` and `Figure_2_results.mat`
- `Figure_3.png` and `Figure_3_results.mat`

The PNG figures are exported at 300 dpi. The MAT files contain the averaged numerical results and the corresponding sweep variables.

## Default Simulation Parameters

| Parameter | Default value |
|---|---:|
| Carrier frequency | 2.4 GHz |
| CAPA dimensions | 0.5 m × 0.5 m |
| CAPA area | 0.25 m² |
| Transmit power | 100 mW |
| Noise variance | 5.6 × 10⁻³ |
| Gauss-Legendre quadrature order | 20 |
| Convergence tolerance | 10⁻⁵ |
| Monte Carlo realizations | 500 |
| Horizontal user region | −5 m to 5 m |
| User distance along the z-axis | 15 m to 30 m |
| Transmit and receive polarization | Vertical |

## Figure Settings

### Figure 2

- Number of users: `U = [10, 12, 14]`
- Transmit power: 100 mW
- Aperture area: 0.25 m²
- Outputs: average minimum user rate and average sum rate

### Figure 3

- User loads: `U = [10, 12]`
- Transmit-power sweep: 100 mW to 500 mW
- Aperture-area sweep: 0.1 m² to 0.5 m²
- The power sweep uses the default 0.25 m² aperture.
- The aperture sweep uses the default 100 mW transmit power.

## Generated Figures

The following figures were generated using the supplied MATLAB scripts and
the default simulation parameters. Because the simulations use independently
generated random user locations without a fixed random seed, numerical values
may vary slightly between runs.

### Figure 2: Performance Versus Number of Users

![Figure 2: Minimum user rate and sum rate versus number of users](figures/Figure_2.png)

### Figure 3: Performance Versus Transmit Power and Aperture Size

![Figure 3: Minimum user rate versus transmit power and sum rate versus aperture size](figures/Figure_3.png)

## Reproducibility and Runtime

- Each execution generates independent random user locations; no fixed random seed is imposed.
- The reported results are averaged over 500 Monte Carlo realizations.
- Numerical values may vary slightly between executions, while the overall performance trends should remain consistent.
- Within each realization, the same generated user locations are used across the SR, GMR, and SMR methods to ensure a fair comparison.
- For a quick functional test, temporarily reduce `numRealizations` near the beginning of each figure script, for example:

```matlab
numRealizations = 5;
```

- Exact averaged values may still vary slightly across MATLAB releases and parallel-pool configurations because of floating-point numerical differences.

## Third-Party Code

This repository includes the `lgwt` routine for computing Legendre-Gauss
quadrature nodes and weights. The routine was originally developed by
[Greg von Winckel](https://www.mathworks.com/matlabcentral/fileexchange/4540-legendre-gauss-quadrature-weights-and-nodes)
and published on MATLAB Central File Exchange.

The original submission is available at:

- [Legendre-Gauss Quadrature Weights and Nodes — MATLAB Central File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/4540-legendre-gauss-quadrature-weights-and-nodes)

The `lgwt` routine remains subject to the terms associated with its original
submission. All other original code in this repository is distributed under
the license provided in the `LICENSE` file.

## Citation

If you use this code in your research, please cite:

```bibtex
@ARTICLE{Mursal2025EnhancedFairness,
  author  = {Mursal, Ali and Nasir, Ali A. and Al-Ghadhban, Samir and
             Al-Ahmadi, Saad and Al-Basit, Suhaib M. and Algarni, Abdullah},
  journal = {IEEE Communications Letters},
  title   = {Enhanced User-Fairness in CAPA-Based Systems using
             CoV-Based Optimization},
  year    = {2025},
  volume  = {29},
  number  = {12},
  pages   = {2964--2968},
  doi     = {10.1109/LCOMM.2025.3621183}
}
```

## Acknowledgment

This work was supported by King Fahd University of Petroleum and Minerals (KFUPM), DROC, and the Interdisciplinary Research Center for Communication Systems and Sensing (IRC-CSS) under project INCS2406.
