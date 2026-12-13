# ABEG–GIZMO State and Mass-Flow Integration Contract

## Status

Design contract only. This document does not modify upstream GIZMO and does not claim that the adapter is ready to be called from a production sink timestep. The contract must be checked against the exact GIZMO build configuration and its unit conventions before implementation.

## 1. Required state and semantic separation

The integration must keep the following quantities distinct:

| Quantity | Meaning | Candidate storage |
|---|---|---|
| Dynamical sink mass | Mass used by GIZMO for particle dynamics | Existing `P[i].Mass` |
| Physical black-hole mass | Relativistic mass entering the Kerr spin and ISCO equations | Explicit ABEG state, or an audited mapping to an existing sink field |
| Alpha-disc reservoir mass | GIZMO's unresolved accretion reservoir | Existing `Sink_Mass_Reservoir`, only if its semantics match the chosen Cenci reservoir |
| Cenci disc mass | Mass of the unresolved warped disc used in the Cenci equations | Explicit ABEG state unless equivalence to the GIZMO reservoir is demonstrated |
| BH angular momentum | Kerr spin vector `J_BH` | `ABEG_Spin_J[3]` |
| Sub-grid disc angular momentum | Warped-disc angular momentum vector `J_disc` | `ABEG_Disc_J[3]` |

Do not assume that `P[i].Mass`, `Sink_Mass`, and the physical black-hole mass are interchangeable. Likewise, do not assume that the full GIZMO alpha-disc reservoir and the Cenci warped-disc mass are identical. These mappings require source-level confirmation and an explicit mass ledger.

## 2. Flow ledger: one owner per transfer

For each sink and timestep, construct one accepted flow ledger with, at minimum:

- resolved gas mass transferred into the unresolved reservoir;
- rest mass drained from the unresolved disc toward the black hole;
- mass-energy radiated away;
- mass removed in winds/outflows;
- angular momentum carried by the resolved inflow;
- angular momentum carried away by outflows;
- timestep in physical units.

Every transfer must be applied exactly once. The Cenci kernel may either own the corresponding sub-grid mass update or receive already-accounted increments and update only the spin/torque state. Mixing both ownership models causes double counting.

The ledger must satisfy the mass bookkeeping convention selected for the GIZMO build. In particular, distinguish rest-mass supply from the increase in gravitational black-hole mass:
`dM_BH = E_ISCO dm_rest`, and
`dE_rad = (1-E_ISCO) dm_rest c^2`.

Do not infer the meaning of `Sink_Mdot` from its name alone. Confirm whether it represents rest-mass inflow, black-hole growth, or another rate in the selected code path.

## 3. Angular-momentum source contract

For the smoothed `SINK_ALPHADISK_ACCRETION` path, `set_sink_new_mass()` is called from `sink_properties_loop()`, before `sink_feed_loop()` and `sink_swallow_and_kick_loop()`. Its kernel-weighted angular-momentum estimate may be sampled as a candidate source for the unresolved disc, but it is not automatically the final accepted angular-momentum flux for the whole timestep.

Before using it, verify:

1. the coordinate frame of `Jgas_in_Kernel`;
2. whether it is physical or comoving;
3. the unit conversion to the Cenci SI state;
4. whether the same gas contribution is already represented by another sink update;
5. whether the selected accretion mode is the smoothed alpha-disc mode.

For stochastic swallowing, use a dedicated accumulator of the actual swallowed gas elements, with correct thread safety and MPI reduction. Do not substitute `Sink_Specific_AngMom` or `SinkTempInfo.accreted_J` without proving that their semantics match the required gas-to-disc flux.

## 4. Adapter interface gaps to resolve

The current standalone `advance_particle()` adapter reads and writes `Sink_Mass` and `Sink_Mass_Reservoir`, as well as the two ABEG angular-momentum vectors. This is a prototype interface, not proof that those GIZMO fields are the correct physical state variables.

Before a production call site is written:

- define the authoritative physical BH mass field and its relationship to the dynamical sink mass;
- decide whether the GIZMO alpha reservoir is exactly the Cenci disc reservoir or whether a separate Cenci disc mass is needed;
- select the regime-aware kernel and document whether the older `evolve_cenci_step()` path remains only for legacy tests;
- pass an accepted flow ledger, not raw pre-swallowing estimates that may later be changed by other sink routines;
- ensure the adapter cannot overwrite mass values that GIZMO has already updated;
- handle the exactly perpendicular BH/disc case explicitly, rather than silently selecting a prograde branch;
- apply the published timestep constraints, including both the drain and gravito-magnetic timescales and the warp-propagation lower bound where applicable.

## 5. Required invariants and tests

The production integration must demonstrate:

1. **Mass accounting:** initial mass plus accepted inflow equals final reservoir, BH growth, radiated mass-equivalent, and outflow according to the selected convention.
2. **Angular-momentum accounting:** BH plus sub-grid disc plus resolved inflow/outflow exchange closes to numerical tolerance.
3. **No duplicate update:** one and only one routine owns each mass transfer.
4. **Restart round-trip:** all ABEG state survives a write/read cycle.
5. **Snapshot round-trip:** all exported ABEG vectors have correct block names, widths, units, and values.
6. **Parallel consistency:** serial and MPI/threaded reductions agree within a documented tolerance.
7. **Mode isolation:** the ABEG path is inactive unless explicitly enabled; baseline GIZMO modes remain unchanged.
8. **Failure safety:** invalid units, non-finite state, reservoir overdraw, and timestep violations fail explicitly without partially mutating the particle state.

## 6. Implementation gate

Do not connect the ABEG spin vector to the jet axis until the state mapping, flow ledger, conservation tests, restart/snapshot I/O, and target-configuration build all pass. Keep the existing GIZMO jet-direction modes available as controls.

A passing standalone Cenci unit suite is necessary but does not validate GIZMO integration, MPI reductions, snapshot/restart compatibility, hydrodynamics, or astrophysical predictions.
