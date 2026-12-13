# Cenci Model: Four-Step Standalone Validation Report

## Scope

This report records the standalone C++ implementation and validation completed for the Cenci et al. (2021) warped-disc prescription. It does not claim that the model has been integrated into a full GIZMO checkout or that a hydrodynamical CND simulation has been reproduced.

## Step 1 — Physical regimes and timestep prescription

Implemented in `src/cenci_regime.hpp` and `src/gizmo_abeg_regime_adapter.hpp`:

- Critical black-hole mass for the compact-disc regime, equation (11).
- Alignment/counter-alignment criterion, equation (12).
- Conservative instantaneous vector reorientation for the compact-disc limit. The BH angular-momentum magnitude is held fixed and the disc vector is assigned the residual required to preserve the total vector. This is an explicit conservative closure choice; the paper specifies the final orientation but does not spell out this exact magnitude-redistribution algorithm.
- Self-gravity disc-mass estimate, equation (14).
- Warp propagation time evaluated as `R_warp^2 / nu_2(R_warp)`, using the paper's `nu_1=A_nu1 R^(3/4)` normalization and `nu_2/nu_1=xi/(2 alpha^2)`.
- Timestep admissibility interval from equation (13): `tau_nu2(R_warp) <= dt <= 0.1 min(tau_gm, tau_drain)`. The regime dispatcher rejects empty or violated intervals. The legacy evolution kernel still retains its additional, stricter explicit-step guard `dt/tau_gm <= 0.05`; this has not been relaxed.
- Regime-aware adapter entry point: `advance_particle_regime`.

The ISCO radiative efficiency is recomputed from signed spin and disc orientation for regime diagnostics.

## Step 2 — Edge-case and conservation tests

`tests/test_cenci_regime.cpp` tests the critical-mass and self-gravity scalings, aligned and counter-aligned criteria, finite warp propagation time, feasible/infeasible timestep intervals, zero-accretion handling, invalid zero angular momentum, both compact-disc transition branches, and conservation of total vector angular momentum.

## Step 3 — Time evolution and conservation

The conservative step ledger applies equal-and-opposite BH/disc angular-momentum exchange. The compact-disc transition separately checks vector closure. The adapter tests exercise the standalone bridge with GIZMO-shaped mock particles, not GIZMO's real particle lifecycle or restart I/O.

## Step 4 — Semi-analytic comparison

`tests/test_cenci_semianalytic.cpp` compares one-step and two-step evolutions against a 20-step reference integration over the same interval. The error decreases under step halving for the tested configuration. This is a numerical convergence check against a finer integration of the same implemented equations, not an independent reproduction of the authors' private code or a digitized match to a published figure.

The equations and normalizations are cross-checked against Cenci et al. (2021), especially equations (1)–(4), (8)–(14): https://doi.org/10.1093/mnras/staa3449.

## Test results

Run `tests/run_all_cenci_tests.sh` from the repository root. The current local run reports:

- Kerr spin core: 15 checks passed.
- Cenci/GIZMO-shaped regime adapter: 21 checks passed.
- Cenci regime and conservation: 22 checks passed.
- Semi-analytic step-halving comparison: passed; normalized error decreased from 5.44605e-4 to 2.57954e-4 of the initial BH angular momentum.
- Run manifest validation: 13 manifests (12 jet cases plus one shared no-jet control); configuration consistency passed.

These are standalone unit, consistency, and numerical-convergence tests. They do not validate GIZMO hydrodynamics, resolution convergence, feedback coupling, or astrophysical predictions.

## Remaining production gates

1. Apply the adapter to the exact GIZMO source revision and compile with the intended compiler/MPI/Kokkos configuration.
2. Add and test snapshot/restart serialization for both `ABEG_Spin_J` and `ABEG_Disc_J`.
3. Reproduce the Sala et al. idealized CND relaxation and spin-only runs at the published resolution before enabling feedback.
4. Compare time histories against author-provided reference outputs or digitized published curves, with identical initial conditions and parameters.
5. Validate wind mass, momentum, energy, and angular-momentum bookkeeping before any ABEG-S1 or Milky Way zoom run.

**Status: the four standalone code-validation tasks have been implemented and tested to the scope above. Full Cenci–Sala/GIZMO reproduction remains incomplete.**
