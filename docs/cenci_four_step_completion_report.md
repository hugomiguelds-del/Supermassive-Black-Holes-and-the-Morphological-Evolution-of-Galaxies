# Cenci Model: Four-Step Standalone Validation Report

## Scope

This report records standalone C++ implementation and validation for the Cenci et al. (2021) warped-disc prescription. It does not claim integration into a full GIZMO checkout or reproduction of a hydrodynamical CND simulation.

## Step 1 — Physical regimes and timestep prescription

Implemented in `src/cenci_regime.hpp` and `src/gizmo_abeg_regime_adapter.hpp`:

- Critical black-hole mass for the compact-disc regime, equation (11).
- Alignment/counter-alignment criterion, equation (12).
- Conservative instantaneous vector reorientation. The BH angular-momentum magnitude is held fixed and the disc vector receives the residual needed to preserve total vector angular momentum. This is an explicit conservative closure choice; the paper specifies the final orientation but not this exact magnitude-redistribution algorithm.
- Self-gravity disc-mass estimate, equation (14).
- Warp propagation time evaluated as `R_warp^2 / nu_2(R_warp)`, using equations (1)–(3).
- Timestep admissibility interval from equation (13): `tau_nu2(R_warp) <= dt <= 0.1 min(tau_gm, tau_drain)`. The dispatcher rejects empty or violated intervals. The legacy evolution kernel also retains its stricter `dt/tau_gm <= 0.05` guard.
- Exactly perpendicular orientation is rejected in the steady warped-disc branch because the published ISCO sign term is undefined at zero dot product.
- Regime-aware adapter entry point: `advance_particle_regime`.

## Step 2 — Edge cases and conservation

The regime tests cover equations (11) and (14), aligned/counter-aligned criteria, finite warp propagation time, feasible/infeasible timestep intervals, zero accretion, invalid zero angular momentum, both compact-disc transition branches, vector conservation, and the exactly perpendicular singular case.

## Step 3 — Time evolution and conservation

The conservative step ledger applies equal-and-opposite BH/disc angular-momentum exchange. The compact-disc transition separately checks vector closure. Adapter tests exercise GIZMO-shaped mock particles, not GIZMO's actual particle lifecycle or restart I/O.

## Step 4 — Semi-analytic reference comparison

The semi-analytic test independently evaluates the published equation (3) warp-radius and equation (9) gravito-magnetic timescale scalings, checks the ISCO efficiency from equation (4), and compares one-step and two-step evolution against a 20-step reference integration. This is an equation-level reference and numerical convergence check, not an independent reproduction of the authors' private source code or a digitized match to a published time-history curve.

Primary reference: Cenci et al. (2021), MNRAS 500, 3719–3727, https://doi.org/10.1093/mnras/staa3449.

## Test results

- Kerr spin core: 15 checks passed.
- Cenci/GIZMO-shaped adapter: 21 checks passed.
- Cenci regime and conservation: 23 checks passed.
- Semi-analytic equation checks and step-halving comparison: passed; normalized error decreased from 5.44605e-4 to 2.57954e-4 of initial BH angular momentum.
- Manifest validation: 13 manifests (12 jet cases plus one shared no-jet control); configuration consistency passed.

The same repository test runner also completed successfully in GitHub Actions on commit `f4030c3bcd3952747ae9f1e339a3250c9895950c` (run: https://github.com/hugomiguelds-del/Supermassive-Black-Holes-and-the-Morphological-Evolution-of-Galaxies/actions/runs/49164802885). These are standalone unit, equation-level, consistency, and numerical-convergence tests. They do not validate GIZMO hydrodynamics, resolution convergence, feedback coupling, or astrophysical predictions.

## Remaining production gates

1. Apply the adapter to the exact GIZMO source revision and compile with the intended compiler/MPI/Kokkos configuration.
2. Add and test snapshot/restart serialization for both `ABEG_Spin_J` and `ABEG_Disc_J`.
3. Reproduce the Sala et al. idealized CND relaxation and spin-only runs at the published resolution before enabling feedback.
4. Compare time histories against author-provided reference outputs or digitized published curves, with identical initial conditions and parameters.
5. Validate wind mass, momentum, energy, and angular-momentum bookkeeping before any ABEG-S1 or Milky Way zoom run.

**Status: the four standalone validation tasks are implemented and tested to the scope above. Full Cenci–Sala/GIZMO reproduction remains incomplete.**
