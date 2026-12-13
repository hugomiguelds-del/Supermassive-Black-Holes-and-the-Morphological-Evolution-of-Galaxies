# GIZMO Regime-Aware Adapter Integration Note

The regime-aware standalone bridge is `src/gizmo_abeg_regime_adapter.hpp`. It includes the existing unit-conversion bridge and adds `advance_particle_regime`, which dispatches between the steady warped-disc and compact-disc limits.

At the audited sink accretion update point, replace the baseline call:

```cpp
abeg::gizmo_bridge::advance_particle(P[n], flow, cu, cp);
```

with:

```cpp
abeg::gizmo_bridge::advance_particle_regime(P[n], flow, cu, cp);
```

The mock-particle tests validate code-unit conversion and state write-back for both branches. They do not establish that the call site is correctly placed in a real GIZMO revision.

## Important implementation qualifications

- The compact-disc transition preserves the total BH-plus-disc angular-momentum vector and keeps the BH angular-momentum magnitude fixed. The disc vector receives the residual. This is a conservative closure choice made explicit by this implementation; it is not claimed to be a byte-for-byte reproduction of the authors' private implementation.
- In the steady warped-disc branch, equation (13) is checked using the warp propagation time and the drain/gravito-magnetic timescales. The legacy kernel also retains its stricter `dt/tau_gm <= 0.05` guard.
- The adapter does not implement stochastic disc refilling, the resolved inflow circularization limiter, the low-`J_disc/M_disc` plunge branch, or complete outflow mass routing.
- The two new vector fields still require snapshot/restart serialization in GIZMO. Do not start production runs until round-trip I/O tests pass.
- A full GIZMO/MPI/Kokkos build and idealized CND hydrodynamic reproduction have not been performed in this environment.

See `docs/cenci_four_step_completion_report.md` for the standalone validation scope and remaining production gates.
