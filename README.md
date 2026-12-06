# Study of Gradient Flow Dynamics using 2-Contraction Framework: Applications in Non-Convex Optimization

This repository contains the MATLAB codes for the numerical examples presented in the manuscript. The simulations demonstrate the proposed certified initialization framework for solving non-convex optimization problems.

## Requirements

- MATLAB R2022b or later.
- No additional toolboxes are required.

## Example 1: Styblinski–Tang Function

**File:** `Example_1_Styblinski_Tang_Function.m`

This code constructs eight certified initialization regions and demonstrates convergence to eight distinct local minima using the proposed initialization-guided gradient descent (GD) algorithm.

### Generated Figures

| Figure | Description |
|---|---|
| Figure 1 | Eight components of the positive-definite region, selected seeds and verification balls. |
| Figure 2 | Objective error and objective function value versus GD iterations. |
| Figure 3 | Gradient norm versus GD iterations. |
| Figure 4 | Observed convergence versus theoretical convergence bounds for GFD and GD. |
| Figure 5 | Convergence of 20 certified initial conditions to the same local minimum, with 3D trajectories and 2D projections. |

### Generated Tables

| Table | Description |
|---|---|
| Table 1 | Certificate parameters, objective values, local minima and convergence statistics for all eight seeds. |
| Table 2 | Comparison of initialization-guided GD, random-start GD and random-start GD with Armijo backtracking. |

**Expected results:** Recovery of all eight local minima using certified initialization, numerical verification of regional invariance, and convergence consistent with the theoretical bounds.

## Example 2: Coupled Double-Well Potential

**File:** `Example_2_Coupled_Double_Well_Potential.m`

This code demonstrates the applicability of the proposed framework to a non-separable non-convex objective function with two local minima.

### Generated Figures

| Figure | Description |
|---|---|
| Figure 1 | Two certified initialization regions, verification balls, seeds, local minima and the index-1 saddle. |
| Figure 2 | Objective function convergence from 12 certified initial conditions in each region. |
| Figure 3 | Objective function convergence from random and near-saddle initial conditions. |
| Figure 4 | Comparison of certified and aggressive randomly varying GD step sizes. |

### Generated Tables

- Certificate parameters for both initialization regions.
- Certified GD convergence and invariance statistics.
- Random-start GD results.
- Random step-size comparison results.

**Expected results:** Convergence to the corresponding local minima, preservation of certified initialization regions, monotonic objective descent under certified step sizes, and possible loss of monotonicity under aggressive step sizes.

## Running the Codes

Open the respective MATLAB script and click **Run**.

All figures and numerical results are automatically saved in the corresponding output folders:

- `ST_Certified_Optimization_Results`
- `DW_Certified_GD_Results`

Figures are saved in PNG (300 dpi) and editable MATLAB FIG formats. Numerical tables are saved in CSV format.
