# Iterative Learning Model Predictive Control for Dose-to-Dose Optimization in Pharmaceutical Peristaltic Pump Filling

##### MEEE 6610 - Nonlinear & Adaptive Control Systems
##### Final Project
##### By Heidi Eren

## 1. Project overview

This project investigates an adaptive iterative learning model predictive control (IL-MPC) framework for improving low-volume pharmaceutical peristaltic pump filling systems. The controller combines recursive least squares (RLS), an autoregressive model with exogenous input (ARX), iterative learning control (ILC), and constrained model predictive control (MPC). Performance is compared against a reconstructed autoregressive adaptive dispensing control system (AR-ADCS) using a data-driven simulation plant.

The main objectives are to reduce systematic dosing bias, maintain individual-dose accuracy, and suppress excessive changes in pump commands under different operating conditions.

## 2. Repository structure

The following is the intended repository organization. The scripts use relative file paths, so the repository root should be the MATLAB current working directory and the CSV and generated MAT files should be accessible there.

```text
repository/
├── README.md
├── 1.2 ml.csv
├── p10-1.2ml.csv
├── scripts/
│   ├── one_AR_comp_data.m
│   ├── one_uncomp_core_data.m
│   ├── two_AR_ADCS_model.m
│   ├── three_ARX_model_parameters.m
│   ├── four_RLS_ARX_model.m
│   ├── five_MPC_controller.m
│   ├── six_Plant_model.m
│   ├── seven_ILC_MPC_model.m
│   ├── IL_MPC_gain_sweep.m
│   ├── IL_MPC_gamma_sweep.m
│   ├── IL_MPC_lambda_sweep.m
│   └── eight_RLS_ILC_MPC_vs_AR_ADCS.m
├── Independent_plant.mat       # Generated model artifact
├── ARX_initial_parameters.mat     # Generated model artifact
└── ARX_final_parameters.mat     # Generated model artifact
```

The `IL_MPC_[parameter]_sweep.m` scripts can be run after script number seven to fine-tune the model parameters before evaluating its performance with the AR-ADCS model. Additional scripts in the folder that do not have the numerical naming convention are reference scripts that outline the functions utilized. They do not need to be executed as part of the final model scripts. 

## 3. Software requirements

- MATLAB (R2019b or later recommended to run the model scripts, which use functions such as `addvars`, `groupsummary`, and `tiledlayout` where applicable).
- The supplied CSV datasets and numbered MATLAB scripts.
- The inspected controller implementations use a custom quadratic programming solver and standard MATLAB numerical operations rather than requiring the Model Predictive Control or Optimization Toolbox.  

## 4. Data sources

The experimental data were obtained from the publicly available peristaltic pump filling dataset described by Privitera et al. (2025), published in *Scientific Data*:

- Dataset publication and associated data access information: https://doi.org/10.1038/s41597-025-05902-z

The study uses the 1.2 mL filling data from two experimental conditions:

| File | Contents | Purpose |
|---|---|---|
| `1.2 ml.csv` | Uncompensated measured dispensing weights (`p [g]`) | Characterization of natural dispensing variability and identification of the independent AR(10) simulation plant |
| `p10-1.2ml.csv` | `Set volume`, `Actual weight`, and `Prediction` | Reconstruction of AR-based ADCS compensation and identification and evaluation of the ARX predictive model |

The datasets contain special markers identifying calibration or initialization periods. These must be handled during preprocessing rather than treated as physical dispensing measurements. Measured weights are converted to volumes using the assumed density of 1 g/mL. 

## 5. Running the scripts

### 5.1 Setup

1. Download or clone the complete repository.
2. Open MATLAB and set the repository root as the current working directory.
3. Add the scripts directory to the MATLAB search path:

```matlab
addpath(fullfile(pwd,'scripts'));
```

4. Ensure both CSV files are in the current working directory, preserving their exact filenames.

The numbered scripts are intended to be executed sequentially. The inspected controller scripts are ordinary MATLAB scripts, not functions requiring positional arguments. Configuration values are defined at the beginning of each script. 

### 5.2 Model identification and development

| Execution order | Script | Purpose / required inputs |
|---|---|---|
| 1 | `one_AR_comp_data.m` and `one_uncomp_core_data.m` | Visualize the uncompensated and AR-compensation approach using the supplied experimental data. |
| 2–6 | Scripts with prefixes `two_` through `six_`, in numerical order | Complete data characterization, AR-ADCS reconstruction, ARX identification and RLS evaluation, and independent plant identification/validation. Collectively these stages will produce the model artifacts below. |
| 7 | `seven_ILC_MPC_model.m` | Load both model artifacts and implement the IL-MPC closed-loop simulation and controller evaluation. |
| 8 | `eight_RLS_ILC_MPC_vs_AR_ADCS.m` | Load both model artifacts and perform the final paired controller comparison under the specified operating conditions. |

Before executing script seven or eight, verify that these files exist in the current working directory:

- `Independent_plant.mat`: must contain `betaPlant`, `pPlant`, and `residualPlant` for the simulation plant.
- `ARX_final_parameters.mat`: must contain `theta`, the initial ARX parameter vector `[a; b; c]`.

The independent plant represents correlated dispensing fluctuations using an AR(10) process with empirically sampled residuals. The simulated response to pump commands assumes proportional scaling of the uncompensated volume.

### 5.3 Optional controller tuning

After running script seven, execute the supplementary parameter-sensitivity scripts individually. No positional arguments are required by the inspected versions; edit the parameter arrays in their configuration sections to change the experiments.

| Script | Parameter varied | Values in inspected version | Defined fixed tuning values |
|---|---|---|---|
| `IL_MPC_gain_sweep.m` | ILC learning gain `L` | 0.2, 0.05 | lambda = 5; gamma = 0.5 |
| `IL_MPC_gamma_sweep.m` | ILC reference-tracking weight `gamma` | 1, 0.1 | L = 0.05; lambda = 5 |
| `IL_MPC_lambda_sweep.m` | Command increment penalty `lambda` | 0.1, 0.25, 0.5, 1, 2, 5, 10 | L = 0.2; gamma = 0.5 |

Each sweep isolates a parameter within its own configuration while the fixed settings differ between sweeps. The final comparison uses explicitly defined selected parameters rather than automatically importing an optimum from the sweeps.

### 5.4 Final testing and controller comparison

Execute:

```matlab
eight_RLS_ILC_MPC_vs_AR_ADCS
```

The inspected comparison implementation uses the following default settings:

| Parameter | MATLAB variable | Default |
|---|---|---|
| Target filling volume | `Vtg` | 1.2 mL |
| Total filling cycles | `N` | 300 |
| Initial uncompensated cycles | `TW` | 100 |
| AR-ADCS model order | `pADCS` | 10 |
| AR-ADCS moving window | `TW_ADCS` | 100 |
| RLS forgetting factor | `rho` | 0.995 |
| Initial RLS covariance | `P0` | diag([1, 0.01, 10]) |
| Prediction horizon | `params.Np` | 10 |
| Control horizon | `params.Nc` | 5 |
| Mean bias penalty | `params.wb` | 10 |
| Individual dose error penalty | `params.wV` | 1 |
| ILC learning gain | `L` | 0.05 |
| ILC reference weight | `params.gamma` | 0.1 |
| Command smoothness penalty | `params.lambda` | 5 |
| Pump command limits | `params.umin`, `params.umax` | 1.170-1.230 mL |
| Maximum command increment | `params.du_max` | 0.005 mL |
| Predicted volume bounds | `params.Vmin`, `params.Vmax` | 1.176-1.224 mL |
| Paired simulation repetitions | `nSeeds` | 10 per condition |

The three operating conditions are:

1. Nominal dispensing: baseline systematic bias of −7.35 µL and original residual amplitude.
2. Increased stochastic disturbance: residual amplitude doubled from cycle 101 through cycle 300.
3. Systematic bias step: additional −10 µL bias from cycle 201 through cycle 300.

Both controllers receive identical disturbance realizations for each paired run. Performance metrics are evaluated over cycles 101–300. The random seeds are set internally for reproducibility. The default reconstructed AR-ADCS baseline uses raw measured history and is not subject to the MPC actuator limits; set `constrainADCS=true` for a separate matched-constraints experiment. The optional `normalizeADCS` flag changes the baseline formulation and should be reported if enabled.

The ±2% volume tolerance and actuator limits are simulation design assumptions, not established product-specific regulatory or hardware specifications.

## 6. Outputs and performance metrics

The final comparison generates the following outputs in the inspected implementation:

- `Controller_comparison_runs.csv`: individual simulation metrics for each controller and condition.
- `Controller_comparison_summary.csv`: mean and standard deviation of performance metrics across repetitions.
- `Controller_comparison_convergence.csv`: convergence and recovery success counts.
- `Controller_comparison.mat`: simulation trajectories, metrics, and configuration data.
- `Controller_comparison_1.fig` through `Controller_comparison_3.fig` and corresponding PNG files: representative paired-run figures for each operating condition.

The lambda sweep additionally exports `IL_MPC_lambda_all_controllers.csv`, `IL_MPC_lambda_sensitivity.csv`, and saved MAT results.

Key metrics include absolute dosing bias, RMSE, MAE, delivered-volume standard deviation, command standard deviation, command increment standard deviation, filling-volume compliance, constraint violations, convergence/recovery, and computation time. A representative trajectory is not the same as an average across repetitions. Predicted-volume constraints do not guarantee compliance of actual simulated or physical doses under uncertainty.

## 7. References

1. D. Privitera, S. Bellissima, and S. Bartolini, “Adaptive dosing control system through ARIMA model for peristaltic pumps,” *IEEE Access*, 2023, doi: 10.1109/ACCESS.2023.3314379.
2. D. Privitera et al., “Application of LSTM and GRU neural networks to improve peristaltic pump dosing accuracy,” *Intelligent Systems with Applications*, 2025, doi: 10.1016/j.iswa.2025.200571.
3. D. Privitera, A. Mecocci, and S. Bartolini, “Extensive dataset for peristaltic pump accuracy enhancement in pharmaceutical environments,” *Scientific Data*, 2025, doi: 10.1038/s41597-025-05902-z.
4. X. Luo, Z. Zhong, P. Deng, Y. Fei, P. Cui, W. Zhu, Z. Xiao, T. Wang, and L. Li, “Adaptive closed-loop control system for the optimization of tablet manufacturing processes,” *Pharmaceutics*, vol. 17, no. 12, Art. no. 1510, 2025, doi: 10.3390/pharmaceutics17121510

The inspected comparison script implements the AR forecast, simulated pump plant, RLS estimator, MPC prediction, and quadratic programming solver as local MATLAB functions. AR-ADCS is reconstructed from the published methodology and is not claimed to be an exact reproduction of the authors' original implementation. 

## 8. AI Disclosure
Generative AI (ChatGPT) was used throughout this project to support understanding of control theory concepts, brainstorm controller design and parameter approaches, assist with MATLAB code development and debugging. AI was also used to help interpret simulation results and improve the clarity and technical language of the paper. All AI-assisted content, including code and mathematical formulations, was reviewed and revised by the author and assumes full responsibility for the accuracy, validity, and integrity of the submitted work.

## 9. Limitations

The results are simulation-based and do not establish physical pump performance or pharmaceutical product quality. The predictive model and simulated command-response relationship require experimental closed-loop validation. Future work includes lower target volumes, time-varying process dynamics, and higher-order or robust predictive control.
