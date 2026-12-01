# CubeSat inertial-parameter identification — MATLAB project

This repository implements the two-stage **differential inertial-parameter identification** method developed for a 3-DOF spherical air-bearing spacecraft simulator with three moving balancing masses and three reaction wheels.

The code performs a BASE campaign and a BASE+spacecraft campaign, reconstructs both estimates in the same canonical moving-mass configuration, and subtracts the BASE contribution to recover the spacecraft-only center-of-mass location and centroidal inertia tensor.

## Reproduce the numerical results

Place all `.m` files in one MATLAB working directory. The core function
`run_identification_campaign.m` executes the complete two-stage identification
sequence for one platform configuration. To recover spacecraft-only mass
properties, run the BASE and BASE+CubeSat campaigns and pass their results to
`extract_cubesat_parameters.m`.

### Single-spacecraft experiment

Open `base_cubesat_experiment.m` and select the desired spacecraft by changing
`nombre_cubesat` to one of the following identifiers:

```matlab
'INNOCUBE', 'TPA1', 'SOURCE', 'M3SAT', 'INFLATESAIL'
```

Run:

```matlab
base_cubesat_experiment
```

The script executes both campaigns, reconstructs the canonical estimates,
extracts the spacecraft properties, displays the results and comparison plots,
and saves the complete experiment to `resultado_experimento_BASE_<ID>.mat`.
By default, it uses `rng('shuffle')`, so noisy estimates vary between runs.
For additional diagnostic figures, CSV files, and a detailed numerical report,
select the spacecraft in `base_cubesat_experiment_report.m` and run that script.

### Reproducible five-spacecraft validation

The following MATLAB commands reproduce the identification workflow using a
single BASE campaign, one loaded campaign per spacecraft, and fixed random
seeds. They preserve the seed schedule of the original batch workflow.

```matlab
clear; clc; close all;

validate_spacecraft_database();
P_base = platform_parameters();
A0 = actuator_torque_parameters();
ids = {'INNOCUBE','TPA1','SOURCE','M3SAT','INFLATESAIL'};
seed = 20261001;

% Characterize the bare platform once.
A_base = A0;
A_base.rCMz_obj = A0.rCMz_obj_base;
rng(seed,'twister');
BASE = run_identification_campaign(P_base,A_base,'BASE');
close all;

% Repeat the same identification sequence with each mounted spacecraft.
RESULTADOS = struct;
COMBINADAS = struct;
CUBESATS = struct;
errors = zeros(numel(ids),4);
for k = 1:numel(ids)
    C = cubesat_parameters(ids{k});
    P_comb = add_cubesat_to_platform(P_base,C);
    A_comb = A0;
    A_comb.rCMz_obj = A0.rCMz_obj_cubesat;
    rng(seed+k,'twister');
    S = run_identification_campaign(P_comb,A_comb,['BASE_' C.id]);
    R = extract_cubesat_parameters(BASE,S,C);
    CUBESATS.(C.id) = C;
    COMBINADAS.(C.id) = S;
    RESULTADOS.(C.id) = R;
    errors(k,:) = [R.error_CM_norma_ideal_mm, ...
                   R.error_CM_norma_medida_mm, ...
                   R.error_J_F_ideal_pct, ...
                   R.error_J_F_medida_pct];
    close all;
end

T = table(ids(:),errors(:,1),errors(:,2),errors(:,3),errors(:,4), ...
    'VariableNames',{'Spacecraft','CM_Ideal_mm','CM_Noisy_mm', ...
    'Inertia_Ideal_pct','Inertia_Noisy_pct'});
disp(T);
writetable(T,'spacecraft_identification_errors.csv');
save('complete_results.mat','BASE','COMBINADAS','CUBESATS', ...
    'RESULTADOS','T','A0','seed');
```

For each spacecraft, `RESULTADOS.(ID).TablaCM` and `RESULTADOS.(ID).TablaJ`
contain the component-wise reference, ideal and noisy estimates. The fields
`ideal.J_CM_C` and `medida.J_CM_C` contain the identified centroidal tensors
in the spacecraft frame. Use the `error_J_F_*_pct` fields for the manuscript's
centroidal inertia error metric (only the source-supported components are
included). The BASE and loaded campaign structures contain the time histories,
canonical estimates and stage-specific viscous-friction estimates.

These commands reproduce the numerical identification workflow, not the
original manuscript-specific LaTeX formatting or figure layouts. Numerical
agreement with published values requires the same model and estimator revision,
settings, random seeds and compatible MATLAB environment.

## Core methodology

All campaign estimates are expressed in the platform BODY frame and referred to the spherical air-bearing center of rotation `CR`. Before subtraction, both campaigns are transported to the same canonical moving-mass configuration

```text
dX = dY = dZ = 0.
```

The spacecraft contribution is then recovered as

```text
S_C      = S_BASE+C - S_BASE
J_C^CR   = J_BASE+C^CR - J_BASE^CR
r_CR->CM = S_C / M_C
```

and the centroidal spacecraft inertia is obtained using the inverse parallel-axis theorem.

The estimator explicitly accounts for the time-varying inertia created by moving masses, their relative angular momentum, reaction-wheel angular momentum, gravity torque, and equivalent viscous friction.

## Validation spacecraft

The numerical cross-validation uses representative mass-property datasets associated with five nanosatellite missions/configurations. These datasets are design/CAD/mission mass-property information used to construct numerical validation cases; they are not presented as experimental estimates produced by this work.

The normalized spacecraft frame `C` is mounted to the platform frame `B` using

```text
+Y_C = +Y_B
+Z_C = +X_B
+X_C = -Z_B
```

so

```text
[x_B, y_B, z_B]' = [z_C, y_C, -x_C]'.
```

The selected mounting orientation for each case gives a local CM displacement with `x_B > 0` and `y_B < 0`.

### InnoCube

- Mass: 4.20 kg
- Local CM in `C`: `[-6.83, -9.92, +5.66] mm`
- Full centroidal tensor is available for the numerical reference.

### TPA-1

- Mass: 4.50 kg
- Local CM in `C`: `[+1.60, -2.60, +0.70] mm`
- The source spreadsheet reports inertia about the payload center of gravity.
- Source products use the positive-integral convention `Pxy = +integral(x*y dm)`; the code converts these products to the off-diagonal entries of the physical inertia tensor before applying the adopted axis rotation.

### SOURCE

- Mass: 5.02 kg
- Local CM in `C`: `[+0.30, -8.47, +0.43] mm`
- Exact available diagonal moments relative to CoM are retained.
- Source products of inertia are unavailable; zero products close the numerical plant, but only diagonal moments enter the reported reference error metric.

### M3Sat

- Component-mass sum: 4.5624 kg
- Local COV-to-CM displacement in `C`: `[-1.959996, -12.533976, +1.793222] mm`
- The supplied worksheet computes moments about the center of volume (COV).
- The code translates those moments to the CM before constructing the BASE+M3Sat numerical plant.
- Source products of inertia are unavailable; only the centroidal diagonal moments enter the reported reference error metric.

### InflateSail

- Flight-model mass: 3.4989 kg
- Local CM in `C`: `[+0.32, -13.25, +0.20] mm`
- The QB50 principal moments are reordered into the common `C` axes as `diag(0.0290, 0.0059, 0.0290) kg m^2` and used as the centroidal reference tensor.

## Main MATLAB files

| File | Purpose |
|---|---|
| `run_identification_campaign.m` | Executes the complete two-stage identification sequence for a platform configuration. |
| `platform_parameters.m` | Defines rigid-platform, moving-mass, and reaction-wheel physical parameters. |
| `actuator_torque_parameters.m` | Defines controllers, actuator limits, excitation profiles, noise, filtering, and timing. |
| `cubesat_parameters.m` | Defines the five validation spacecraft and their normalized reference properties. |
| `add_cubesat_to_platform.m` | Adds a spacecraft rigidly to the BASE model and forms the combined properties about `CR`. |
| `extract_cubesat_parameters.m` | Performs differential BASE subtraction and reference-point transformations to recover spacecraft-only properties. |
| `simulate_platform.m` | Integrates one experiment stage using `ode45` and reconstructs ideal/noisy sensor signals and diagnostic quantities. |
| `platform_dynamics_ode.m` | Nonlinear rotational dynamics with moving masses and reaction wheels. |
| `estimate_platform_parameters.m` | First-stage 10-parameter integrated least-squares estimator. |
| `estimate_inertia_parameters.m` | Second-stage reduced inertia/friction estimator. |
| `platform_balancing_test.m` | Balancing and settling logic used within the campaign. |
| `base_cubesat_experiment.m` | Convenience script for a single BASE/BASE+CubeSat experiment. |
| `base_cubesat_experiment_report.m` | Detailed diagnostic report/figure generator. |

## Reproducibility

For reproducible noisy estimates, initialize the random-number generator before each campaign, as shown in the five-spacecraft example. The BASE seed is `20261001`; the loaded campaign seeds are `20261002` through `20261006` in the listed spacecraft order. The default single-spacecraft script uses a fresh random realization, and the report script initializes its seed once before both campaigns. These modes are suitable for exploring the method, but are not necessarily identical to the fixed-seed batch workflow. Changes to the reference tensors, measurement-noise treatment, or simulation settings require regenerating the numerical results and updating the manuscript accordingly.

## Data acknowledgement

The manuscript acknowledgements identify the teams and researchers who shared or authorized use of the representative spacecraft mass-property information. Redistribution of third-party values should follow the permissions associated with those datasets.
