# Cenci Warped-Disc Model: Validation Audit

## Scope and status

This audit compares the repository implementation of the one-zone Cenci et al. (2021) warped-disc model with the published equations and the original project archive. It is a code and model audit, not a GIZMO simulation result.

**Status: NOT VALIDATED FOR PRODUCTION OR GIZMO INTEGRATION.**

The current implementation reproduces several published algebraic expressions, but it does not yet implement all regime changes and timestep controls described in the paper.

## Files inspected

- `src/bh_spin.hpp`
- `src/cenci_warped_disc.hpp`
- `tests/test_cenci_adapter.cpp` (original archive)
- `docs/cenci_sala_reproducibility_reference.md` (original archive)

The GitHub versions of the two source headers were fetched and compared with the original archive. The GitHub adapter test and reproducibility-reference paths were not present at the queried paths at the time of this audit.

## Confirmed correspondences

The implementation contains the published scaling relations for:

- Warp radius, Equation (3).
- Gravito-magnetic timescale, Equation (9).
- The vector Bardeen–Petterson torque, Equation (8).
- Black-hole mass growth and disc reservoir mass accounting, Equations (6) and (7).
- Equal-and-opposite angular-momentum exchange between the black hole and sub-grid disc, Equation (10).
- Kerr ISCO energy and specific angular momentum under the stated equatorial-orbit approximation.

These correspondences establish algebraic similarity, not full model validation.

## Blocking discrepancies

### 1. Warp radius larger than the disc outer radius

Cenci et al. describe a separate regime when the warp radius exceeds the disc outer radius. In that regime, the steady warped-disc torque prescription is not continued unchanged. The black-hole and disc angular-momentum vectors are reoriented relative to the total angular momentum, and the disc alignment/counter-alignment condition is applied:

`j_BH · j_disc >= -J_disc/(2 J_BH)`.

The current `cenci_warped_disc.hpp` has no implementation of this regime. It calculates the warp radius but never evaluates the critical-mass condition or switches to the instantaneous reorientation prescription.

### 2. Timestep criterion

The paper specifies a timestep no larger than 10 per cent of the minimum of the disc-draining timescale and the gravito-magnetic timescale:

`dt <= 0.1 min(tau_drain, tau_gm)`.

The current code checks only `dt/tau_gm <= 0.05`. It omits the drain timescale `tau_drain = M_disc / dot(M)_acc-BH`. This is not equivalent to the published criterion.

### 3. Exactly perpendicular angular-momentum vectors

Equation (8) contains the sign of the dot product divided by its absolute value. At exactly zero dot product this expression is undefined. The current implementation silently assigns the prograde sign through `alignment >= 0`. That is an arbitrary convention, not a treatment justified by the paper.

The implementation must either route the exact-perpendicular case through a physically specified regime with a documented limiting procedure, or reject it explicitly and flag it for special handling. It must not silently choose a sign.

### 4. Disc reservoir and inflow model

The step function accepts externally supplied mass and angular-momentum increments. It does not implement the complete disc episode/refill prescription, the self-gravity mass cap, the stochastic disc recreation rule, or the angular-momentum limiting procedure for resolved inflow described in the paper. These need a separately tested reservoir/fuelling layer.

### 5. Spin cap

The current code rejects a step if the spin exceeds the cap. This is safer than silently clipping angular momentum, but it is not by itself a complete reproduction of the paper's capped evolution. A validated implementation must demonstrate convergence as the timestep is reduced and document how the cap is handled without violating the angular-momentum budget.

## Existing test execution

The original archive was extracted and the following commands were run:

- `bash tests/run_spin_tests.sh`: PASS, 15 checks.
- `bash tests/run_cenci_adapter_tests.sh`: PASS, 19 checks.
- `python tests/validate.py`: PASS for run-manifest/configuration consistency; 13 manifests were read (12 jet cases and one shared no-jet control).

The validation script explicitly states that it validates configuration logic only, not GIZMO physics or numerical convergence. The existing tests do not cover the blocking discrepancies above.

## Required validation work before integration

1. Implement the warp-radius/outer-disc-radius regime transition, including the total-angular-momentum alignment/counter-alignment criterion.
2. Implement the published timestep bound using both `tau_drain` and `tau_gm`, with explicit handling of zero accretion and an empty reservoir.
3. Define and test the exactly perpendicular case without silently selecting a prograde or retrograde branch.
4. Implement and test the self-gravity mass cap, disc refill/episode logic, and resolved-inflow angular-momentum limiter as a separate layer.
5. Add reference-value tests for Equations (3), (9), (11), (12), and (14), plus vector conservation tests for all regime transitions.
6. Run timestep-refinement tests and compare semi-analytic spin magnitude and direction histories against the published validation cases.
7. Only after these tests pass, integrate the model into a GIZMO source tree and run the idealized circumnuclear-disc benchmark.

## Execution environment limitation

The available runtime has `g++`, but no `gizmo`, `mpirun`, or `mpicxx` executable was found during this audit. Therefore no GIZMO hydrodynamical run, MPI run, or resolution-convergence experiment has been performed.

## Scientific interpretation

Until the blocking items are addressed, the repository should describe this module as a **partial implementation of the Cenci et al. one-zone warped-disc prescription**, not as a fully reproduced or validated implementation. No ABEG scientific conclusion should be drawn from the current module tests alone.

## Primary references

- Cenci et al. (2021), *Black hole spin evolution in warped accretion discs*, MNRAS, 500, 3719–3727. https://doi.org/10.1093/mnras/staa3449
- Sala et al. (2021), *Non-isotropic feedback from accreting spinning black holes*, MNRAS, 500, 4788–4804. https://doi.org/10.1093/mnras/staa3552
