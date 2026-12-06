# Example 1 — Three-dimensional Styblinski–Tang function

MATLAB companion to Section 5.1 of *Study of Gradient Flow Dynamics using 2-Contraction Framework: Applications in Non-Convex Optimization*, by Riddhi Mohan Bora and Indra Narayan Kar. The example reproduces Figures 2–5 and Tables 1–4 of the revised manuscript. It compares gradient descent (GD) initialized in eight certified regions with GD initialized at random.

## Run the example

Use base MATLAB R2022b or later. From the repository root, run these commands in MATLAB.

```matlab
cd Example1_StyblinskiTang
R = run_example1;
```

The function writes its outputs to `results/` beside the MATLAB file and returns the numerical data in `R`. To run the calculations and export the data without opening figures, use `R = run_example1('MakeFigures',false);`.

## Figures and tables

Each figure is saved as a 300 dpi PNG and an editable MATLAB FIG. The four tables are CSV files with full-precision data and one row per seed or method.

| Paper | Output in `results/` | Contents |
| --- | --- | --- |
| Figure 2 | `figure2_regions_and_balls` | Eight clipped positive-definite regions, their seeds and verification balls, with an enlarged view at seed z3 |
| Figure 3 | `figure3_certified_trajectories` | Twenty GD trajectories in the certified region at z3, with their projections onto the x1–x2 plane |
| Figure 4 | `figure4_convergence_bounds` | Observed gradient-flow and GD distances to the local minimum, with the two theoretical bounds on the common time axis t = kη |
| Figure 5 | `figure5_initialization_and_step` | Random initial points with the common fixed step, and a separate fixed-step stress test starting at z3 |
| Table 1 | `table1_certificates.csv` | Seeds, radii, objective and gradient at each seed, bounds, positive gaps Δ and sublevel thresholds c0 |
| Table 2 | `table2_minimizers.csv` | Final GD coordinates and objective values from the eight certified seeds |
| Table 3 | `table3_stopping.csv` | GD updates, final gradient norms and elapsed solver time in microseconds |
| Table 4 | `table4_comparison.csv` | Coverage of distinct local minimizers, stopping counts and median solver work for certified and random initialization |

`table4_runs.csv` records the starting point, endpoint, nearest-minimum distance and evaluation counts for each run. A positive `MinID` identifies a minimum by location. A zero records an unclassified endpoint. `figure5a_starts.csv` gives each plotted point and its region membership. `figure5b_objective.csv` gives the stress-test objective at every step. `example1_data.mat` contains the settings, tables, sampled points, trajectories and convergence-bound data.

## Check the default run

The seeds are the eight rows of Eq. (42). The default radius is 1/4, θ is 1/2, and the stopping condition is ‖∇f‖₂ ≤ 10⁻⁸. The code derives the common bounds from the coordinate ranges on the closed balls. At the defaults these give d = 21.5³, L = 43.535 and δ = d/L² ≈ 5.243705. The original step-selection calculation gives η ≈ 0.00653124808519, printed as 0.0065312 in the paper. Theorem 2 allows any common step up to 1/L ≈ 0.0229700.

For the default step calculation, let $g_j=\|\nabla f(z_j)\|_2$ and $R_j=(g_j+\sqrt{g_j^2+2\delta\theta\Delta_j})/\delta$. The code chooses

$$
\eta = 0.95\min_j\left\{\frac{1}{L},\frac{r_j-R_j}{g_j+LR_j}\right\}.
$$

| Seed indices | Gap Δ | Threshold c0 | GD updates | Final gradient norm |
| --- | ---: | ---: | ---: | ---: |
| 3 | 0.111 | −117.442 | 66 | 9.74 × 10⁻⁹ |
| 1, 4, 5 | 0.115 | −103.304 | 76 | 9.30 × 10⁻⁹ |
| 6, 7, 8 | 0.119 | −89.165 | 78 | 8.59 × 10⁻⁹ |
| 2 | 0.123 | −75.026 | 79 | 8.50 × 10⁻⁹ |

| Table 4 measure | Certified | Random |
| --- | ---: | ---: |
| Trials × starts per trial | 1 × 8 | 25 × 8 |
| Starts meeting the tolerance | 8 / 8 | 200 / 200 |
| Mean distinct minimizers per trial | 8.00 | 5.20 |
| Median GD updates per start | 77 | 110 |
| Median gradient evaluations per start | 78 | 111 |
| Median objective evaluations per start | 78 | 111 |

Each fixed-step run evaluates the objective and gradient at its initial point and after each update. The scalar outer roots of $2u^3-16u+2.5=0$ provide independent reference minima for error plots and endpoint classification. Two endpoints with equal objective values can represent different minima. The code counts a run as reaching a minimum when it meets the gradient tolerance and lies within distance 10⁻³ of the reference location. Table 2 always reports the *computed GD endpoint*. Elapsed times are measured on each run with `tic` and `toc` and depend on the machine. Seed verification is timed separately in `R.certificateSeconds`.

## Interpret the plotted initial conditions

**Figure 3.** The original twenty-start sample consists of z3 and nineteen random points accepted inside its certified sublevel. The left panel shows this sublevel. In the right panel, the outer dashed circle is the projection of the radius-1/4 **verification ball**. The blue outline is the boundary of the **projected certified region**. For each plotted coordinate pair, the code minimizes the scalar third-coordinate term over the interval permitted by the ball to compute this outline. Every saved certified iterate is checked against both the ball and the objective threshold.

**Figure 5(a).** The default recovers the earlier random-start plotting experiment. Fourteen points are drawn uniformly from the box. Three additional points have one coordinate placed within 10⁻⁹ of the scalar middle stationary point. The solid and dashed lines identify these two sampling procedures. At the default settings, all fourteen box draws lie outside the certified sublevels, and one of the three perturbed draws passes the Rayleigh screen. The CSV records both tests for every point.

To run the comparison described in the revised caption, select the following option. It draws one point in each of the eight certified sublevels and three points in the Rayleigh saddle-screen region. It verifies every label before plotting.

```matlab
run_example1('Figure5Sampling','certified-and-screened', ...
             'OutputDir','results_caption');
```

**Figure 5(b).** The manuscript specifies one initial point, z3 = (−2.9, −2.9, −2.9), and one fixed step, η = 0.060. This determines one trajectory. The function plots all 120 updates and marks increases in the objective. Its last two objective values are approximately −114.186 and −112.620.

## Vary the experiment

All options are declared at the top of `run_example1.m`. Pass name-value pairs to change them for a run. Use a different output folder to keep two runs side by side.

```matlab
% Recompute the bounds, gaps and common step for smaller verification balls.
Rsmall = run_example1('Radius',1/8,'OutputDir','results_radius_0125');

% Choose a common step covered by Theorem 2.
Rstep = run_example1('StepSize',0.01,'OutputDir','results_step_001');

% Replay the original 200 Table 4 inputs while changing the Figure 3 sample.
Rreplay = run_example1('Figure3Count',30,'Table4Starts',R.table4Starts, ...
                       'OutputDir','results_replay');
```

| Option | Accepted input |
| --- | --- |
| `Seeds`, `Radius`, `Theta` | Eight seed rows with one per sign component, a common radius or eight radii, and a scalar 0 < θ < 1. Each modified ball must pass Eq. (41) and have Δ > 0. |
| `StepSize`, `StressStep` | Common GD step for the certified study, and a separate step used only in Figure 5(b). An empty `StepSize` uses the original conservative step-selection calculation. |
| `Figure3Starts`, `Figure5Starts` | An N-by-3 matrix of initial points. For Figure 3 every row must belong to the certified region at z3. Supplied Figure 5(a) points are classified directly. |
| `Table4Starts` | An N-by-3 matrix in trial order, with a multiple of eight rows. These rows determine the number of trials. |
| `RandomSeed`, `RandomTrials`, `BoxHalfWidth` | The main Twister seed, number of eight-start random trials, and half-width of the sampling box. Defaults are 20261111, 25 and 3.5. |
| `Figure5Seed`, `Figure5Sampling` | Independent Figure 5(a) stream (default seed 97531) and sampling mode, either `archived` or `certified-and-screened`. |

The default stream generates the Figure 3 sample before the Table 4 draws, matching the original study. Changing the rejection-sampling settings can change the subsequent random batch. Pass `R.table4Starts` as above to keep that batch fixed across comparisons.

Set `'IncludeSupplement',true` to generate the supplied script’s objective-gap and gradient-norm plots and the Armijo comparison. Armijo uses exactly the same random starting points as fixed-step GD, with initial step 1, reduction factor 1/2 and sufficient-decrease constant 10⁻⁴. These outputs use the prefix `supplement_`.
