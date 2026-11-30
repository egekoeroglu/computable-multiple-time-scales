# A Computable Multiple Time Scales Framework for Large Systems of Differential and Difference Equations

MATLAB codes for the numerical examples in

> E. Koroglu, S. Jain, *A Computable Multiple Time Scales Framework for Large Systems of Differential and Difference Equations* (submitted).

Each example has an MTS script and a direct-integration script. The direct script takes the output of the MTS script, so both start from the same parameters and initial condition.

No toolboxes are needed.

```matlab
addpath('rayleigh', 'klein_gordon', 'network')
```

---

## Rayleigh oscillator (`rayleigh/`)

Weakly nonlinear oscillator

    u'' + om^2 u = eps (u' - u'^3/3),    om = pi,  eps = 0.01,  0 <= t <= 800.

### `run_rayleigh.m`

Continuous MTS for the Rayleigh oscillator.

```matlab
mts = run_rayleigh(IC_no);    % IC_no = 1..4 (default 4)
```

`IC_no` selects the initial amplitude from `[0.1 0.5 1 1.5]`; the initial phase is pi/4.

Figures:
1. eigenvalues and eigenvectors of the first-order linear operator
2. modal decomposition of the initial condition
3. slow amplitude and phase
4. reconstructed solution and phase portrait

### `direct_rayleigh.m`

Direct RK4 integration of the same equation, compared with the MTS result.

```matlab
d = direct_rayleigh(mts);           % RK4 step 1e-5 (default)
d = direct_rayleigh(mts, 1e-3);     % faster, larger RK4 step
```

Figures:
1. solution: direct vs MTS, and their difference
2. amplitude: direct vs MTS, and their difference

---

## Klein–Gordon equation (`klein_gordon/`)

Klein–Gordon equation with weak Rayleigh-type nonlinearity on 0 <= x <= 1 with fixed ends,

    u_tt - u_xx + u = eps (u_t - u_t^3/3),    eps = 0.01,  0 <= t <= 5000,

discretised with central differences in space (50 intervals) and time (step 0.01).

### `run_klein_gordon.m`

Discrete MTS on the master set.

```matlab
mts = run_klein_gordon(IC_id);          % default IC 8
mts = run_klein_gordon(IC_id, false);   % compute without figures
```

The initial conditions are numbered as in the paper: 1, 2, 3, 7, 8, 9 and 16–30. They are listed in `make_parameters` at the end of the file.

Figures:
1. spatial eigenvalues, eigenvalues of the linear map, and eigenvectors of the master set
2. initial modal amplitudes and initial displacement
3. slow modal amplitudes on the master set
4. solution at one node over the full time, and the solution on 0 <= t <= 10

### `direct_klein_gordon.m`

Direct integration of the full central-difference scheme (all 49 modes), compared with the MTS result.

```matlab
d = direct_klein_gordon(mts);
d = direct_klein_gordon(mts, false);    % compute without figures
```

Figures:
1. modal amplitudes of modes 1–9: direct (solid) vs MTS (dashed)
2. solution at one node: direct vs MTS, and their difference

### `phase_portrait_klein_gordon.m`

Phase portrait of the paper: trajectories in the first three modal amplitudes, MTS (orange) and direct (blue), with the stable (green) and unstable (red) equilibria.

```matlab
res = phase_portrait_klein_gordon();          % all initial conditions
res = phase_portrait_klein_gordon([1 8 23]);  % selected initial conditions
```

Each initial condition is run to t = 5000 with both solvers, so the full set takes a while.

---

## Oscillator network (`network/`)

27 unit masses on an L-shaped lattice, connected by springs with weak cubic nonlinearity, integrated with central differences in time (step 0.01, 0 <= t <= 100). The rigid-body mode is removed, leaving 26 modes.

### `run_network.m`

Discrete MTS on the master set, and MTS backbone curves.

```matlab
mts = run_network();
```

Parameters are set at the top of the file: the initial condition `par.IC` (modes 1–3 by default), `par.eps`, `par.kappa`, and the backbone settings `bb.modes`, `bb.eps`, `bb.A`.

Figures:
1. spatial eigenvalues, eigenvalues of the linear map, and mode shapes on the lattice
2. initial modal amplitudes and initial displacement on the lattice
3. slow modal amplitudes and phases on the master set
4. modal coordinates and the solution at one node
5. backbone curves of modes 1–3 for several eps (MTS only)

### `direct_network.m`

Direct integration of the full network, compared with the MTS result, including the backbone curves.

```matlab
d = direct_network(mts);
```

Figures:
1. modal coordinates: direct vs MTS, and their difference
2. backbone curves of modes 1–3: MTS vs direct
3. |omega_MTS - omega_direct| for each mode and eps

---

## Quick run

```matlab
addpath('rayleigh', 'klein_gordon', 'network')

mts = run_rayleigh(4);       d = direct_rayleigh(mts, 1e-3);
mts = run_klein_gordon(8);   d = direct_klein_gordon(mts);
mts = run_network();         d = direct_network(mts);
```

## Licence

See `LICENSE`.

## Note

This code is the original work of Ege Koroglu. AI assistance was used for code formatting.
