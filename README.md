# Study of Gradient Flow Dynamics using 2-Contraction Framework: Applications in Non-Convex Optimization

This repository contains the MATLAB codes for the numerical examples discussed in the manuscript. The examples demonstrate the importance of certified initialization in solving non-convex optimization problems using gradient descent (GD).

## MATLAB Requirements

- MATLAB R2022b or later.
- No additional toolboxes are required.

## Example 1: Styblinski–Tang Function

**MATLAB file:** `Example_1_Styblinski_Tang_Function.m`

This example constructs eight certified initialization regions for the three-dimensional Styblinski–Tang function and demonstrates convergence to eight distinct local minima.

### Figures

| Figure | Description |
|---|---|
| Figure 1 | Eight positive-definite regions, selected seeds and verification balls. |
| Figure 2 | Objective error and objective function value versus GD iterations. |
| Figure 3 | Gradient norm versus GD iterations. |
| Figure 4 | Comparison of observed and theoretical convergence rates for gradient flow and gradient descent. |
| Figure 5 | Convergence of 20 initial conditions within a certified region to the same local minimum. |
| Figure 6(a) | Objective function values for random initial conditions, including near-saddle initializations. |
| Figure 6(b) | Non-monotonic objective function values using a larger fixed step size of 0.06. |

### Tables

| Table | Description |
|---|---|
| Table 1 | Certificate parameters, local minima, objective values and convergence statistics for all eight seeds. |
| Table 2 | Comparison of initialization-guided GD, random-start GD and random-start GD with Armijo backtracking. |

**Expected results:** Recovery of all eight local minima, convergence within the certified regions, and the importance of selecting suitable initial conditions and step sizes.

## Example 2: Coupled Double-Well Potential

**MATLAB file:** `Example_2_Coupled_Double_Well_Potential.m`

This example demonstrates the proposed framework for a non-separable non-convex objective function with two local minima.

### Figures

| Figure | Description |
|---|---|
| Figure 1 | Two certified initialization regions, verification balls, seeds, local minima and the saddle point. |
| Figure 2 | Objective function convergence for 12 initial conditions within each certified region. |
| Figure 3 | Objective function convergence for random and near-saddle initial conditions. |
| Figure 4(a) | Objective function convergence using randomly varying certified step sizes. |
| Figure 4(b) | Objective function behaviour using aggressive, uncertified step sizes. |

### Numerical Tables

- Certificate parameters.
- Certified GD convergence results.
- Random-start GD results.
- Random step-size comparison results.

**Expected results:** Convergence to the corresponding local minima, preservation of certified initialization regions, and monotonic objective descent under certified step sizes.

## How to Run

Open the respective MATLAB file and click **Run**.

All figures and numerical results are automatically saved in the following folders:

- `ST_Certified_Optimization_Results`
- `DW_Certified_GD_Results`

Figures are saved in PNG and editable MATLAB FIG formats. Numerical tables are saved in CSV format.

The figure and table numbers listed above follow the MATLAB scripts.
