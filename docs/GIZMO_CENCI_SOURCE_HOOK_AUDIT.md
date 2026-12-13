# GIZMO Cenci Integration: Source-Level Hook Audit

## Audited upstream source

Repository: https://github.com/pfhopkins/gizmo-public  
Branch: `gizmo-cpp`  
Audited branch commit: `78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca`

This audit is pinned to the commit above. Re-audit the files before applying the integration to another GIZMO revision.

## 1. Confirmed sink execution order

In `sinks/sink.cc`, `sink_accretion()` runs the following sequence:

1. `sink_start()`
2. `sink_environment_loop()`
3. `sink_properties_loop()`
4. `sink_feed_loop()`
5. `sink_swallow_and_kick_loop()`
6. `sink_final_operations()`
7. `sink_end()`

The routine is called by GIZMO's non-standard physics path. The order matters: `sink_properties_loop()` (including `set_sink_new_mass()`) runs before `sink_feed_loop()` and `sink_swallow_and_kick_loop()`. Therefore, `set_sink_new_mass()` is an early source-estimation point for the smoothed alpha-disc mode, not a post-swallowing integration point. `sink_final_operations()` is the later serial stage where the accumulated swallowing results and radiative mass correction are applied. These are distinct responsibilities and must not be conflated.

## 2. Confirmed particle storage locations

In `declarations/particle_data.h`, within `struct particle_data` and under `SINK_PARTICLES`, the public source declares:

- `Sink_Mass`
- `Sink_Mass_Reservoir` under `SINK_ALPHADISK_ACCRETION`
- `Sink_Specific_AngMom[3]` under `SINK_FOLLOW_ACCRETED_ANGMOM`
- `Sink_Mdot`

The ABEG state therefore needs new particle members, guarded by a dedicated compile-time option and the sink-particle feature. Recommended storage is two three-component `MyFloat` vectors:

- `ABEG_Spin_J[3]`: physical BH angular momentum in GIZMO code units.
- `ABEG_Disc_J[3]`: unresolved sub-grid disc angular momentum in GIZMO code units.

Do not reuse `Sink_Specific_AngMom` for Kerr spin. It is the existing sink angular-momentum-following variable and has different semantics.

## 3. Correct integration boundary and mass-accounting hazard

In `sinks/sink.cc::sink_final_operations()`, the code first updates the sink's particle mass and sink subgrid masses from the accumulated swallowing results. It then applies radiative mass loss using `Sink_Mdot * dt`, and later handles wind-reservoir bookkeeping.

A Cenci hook must not independently add the same accreted mass to `Sink_Mass` a second time. Nor may it evolve the same continuous alpha-disc drain twice. The current standalone adapter accepts rest-mass increments and updates BH/disc state itself; it cannot safely be dropped into the public routine without refactoring the mass-flow ownership.

**Required refactor before enabling the hook:** define one authoritative owner for each of (a) resolved gas swallowed into the alpha reservoir, (b) reservoir-to-BH rest-mass transfer, (c) radiative mass-energy loss, and (d) wind/outflow removal. Pass those already-accounted increments to the spin kernel as diagnostics/torques, or make the kernel the sole owner of the corresponding subgrid mass update. Never do both.

## 4. Angular-momentum input is not yet a valid gas-inflow contract

The public source accumulates `SinkTempInfo[i].accreted_J` in the swallow pass when `SINK_FOLLOW_ACCRETED_ANGMOM` is enabled. Its update in `sink_final_operations()` mass-weights `Sink_Specific_AngMom` using the sink particle mass. This path is not a general resolved-gas angular-momentum flux into the alpha disc.

The environment pass also exposes local gas angular-momentum diagnostics such as `Jgas_in_Kernel`, but a kernel-wide angular momentum is not automatically the angular momentum of the material actually swallowed or fed to the unresolved disc during this timestep.

For the public `SINK_ALPHADISK_ACCRETION` smoothed-flow path, the closest existing contract is in `set_sink_new_mass()`, called from `sink_properties_loop()`: the code uses `dm_acc_for_j = mdot_reservoir * dt` and mass-weights `Sink_Specific_AngMom` with `Jgas_in_Kernel / Mgas_in_Kernel`. This provides an early resolved-inflow estimate for the alpha-disc source term. A Cenci extension can form the candidate increment `dJ_in = (mdot_reservoir * dt) * (Jgas_in_Kernel / Mgas_in_Kernel)` at this point, provided the frame, physical/comoving conversion, and precise meaning of the kernel angular momentum are verified for the target configuration. Because this occurs before `sink_feed_loop()` and `sink_swallow_and_kick_loop()`, it must not be described as the final accepted mass/angular-momentum ledger for the timestep.

This is not equivalent to the discrete swallowing accumulator `SinkTempInfo[i].accreted_J`, and the kernel-wide estimate must not be used for a different accretion mode without justification. If the chosen run uses stochastic gas swallowing rather than the smoothed alpha-disc source, add a dedicated thread-safe and MPI-reduced angular-momentum accumulator from the actual swallowed gas elements. In either case, do not silently substitute the pre-existing sink spin proxy for the unresolved disc inflow.

## 5. Snapshot output and restart persistence

### Restart

In `file_io/restart.cc`, the public code writes and reads the raw `particle_data` array using `sizeof(struct particle_data)`. Adding the two state vectors to that struct therefore places them in the binary restart payload automatically for a new build.

This does **not** make old restart files compatible with the changed struct layout. Restart compatibility/versioning must be handled explicitly, or production runs must start from fresh initial conditions. A restart round-trip test is mandatory.

### Snapshot output

In `file_io/io.cc`, snapshot output is block-based. Existing sink fields such as `IO_SINKMASS`, `IO_SINKMASSALPHA`, and `IO_SINK_ANGMOM` have explicit output cases, vector widths, availability checks, and block labels. The existing `IO_SINK_ANGMOM` is conditional on `SINK_FOLLOW_ACCRETED_ANGMOM`.

The two ABEG vectors need distinct output block identifiers and all corresponding handlers:
- enum entries in `declarations/allvars.h`;
- `fill_write_buffer()` cases in `file_io/io.cc`;
- three-component byte-width handling;
- availability checks;
- HDF5/format block-name mapping;
- read/input support if the chosen IC/restart workflow requires it.

Do not claim snapshot persistence until both HDF5 and any enabled binary snapshot formats are tested. Restart persistence and snapshot output are separate mechanisms.

## 6. Feedback axis

In `sinks/sink_swallow_and_kick.cc`, the wind-spawn routine constructs the collimation basis `jx,jy,jz`. Under `SINK_FOLLOW_ACCRETED_ANGMOM`, the default branch normalizes `P[i].Sink_Specific_AngMom`; the optional `JET_DIRECTION_FROM_KERNEL_AND_SINK` branch instead uses `P[i].Jgas_in_Kernel`. Neither is the evolved Kerr spin.

Once `ABEG_Spin_J` is evolved and validated, the ABEG feedback branch should initialize `jz` from the normalized `ABEG_Spin_J` vector and construct the orthonormal `jx,jy` basis with the same degeneracy safeguards used by the existing code. Keep the existing direction paths available as controlled comparison modes. The feedback implementation must account for zero spin, the sign symmetry of a bipolar jet, and whether precession is physical or externally prescribed. Do not enable this coupling before spin-state, conservation, and feedback momentum/energy tests pass.

## 7. Recommended implementation sequence

1. Add the two particle members behind `ABEG_CENCI_SPIN`.
2. Add snapshot output blocks for both vectors, with vector width and format handling.
3. Add a dedicated actual-accreted-gas angular-momentum accumulator to the swallow pass; verify thread/MPI reductions.
4. Refactor `sink_final_operations()` so mass transfer, radiative losses, reservoir changes, and wind losses have exactly one owner.
5. Call the Cenci kernel once per sink timestep after the accepted flow ledger is complete, with physical `dt`, code-unit conversions, and the correct mass/angular-momentum increments.
6. Add restart round-trip and snapshot round-trip tests, including a compatibility policy for old restart files.
7. Compile the exact target GIZMO configuration with MPI and any enabled Kokkos/OpenMP options.
8. Only then add the spin vector to the bipolar feedback axis and validate mass, momentum, energy, and angular-momentum conservation in idealized tests.

## 8. Current status

The upstream source has been inspected and the principal data structures, execution order, mass-update boundary, and snapshot/restart mechanisms are identified.

No upstream GIZMO files have been modified by this repository commit. No full GIZMO build, MPI run, restart round-trip, snapshot round-trip, or hydrodynamical CND test has been executed.

**Status: source-level hook audit complete; production integration remains blocked on the mass-flow refactor and a dedicated gas angular-momentum accumulator.**


## 9. Pinned upstream source references

All references below point to the audited `gizmo-cpp` commit `78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca`:

- [Sink orchestration and execution order](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink.cc#L34-L78)
- [Alpha-disc reservoir use in accretion-rate calculation](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink.cc#L214-L240)
- [Final sink mass, angular-momentum and radiative-loss updates](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink.cc#L693-L800)
- [Particle sink-state declarations](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/declarations/particle_data.h#L146-L200)
- [Sink swallowing and angular-momentum accumulation](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink_swallow_and_kick.cc#L134-L162)
- [Restart raw particle-structure serialization](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/file_io/restart.cc#L200-L220)
- [Snapshot sink-field output handlers](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/file_io/io.cc#L1154-L1197)
- [Snapshot vector field width handling](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/file_io/io.cc#L1828-L1836)
- [Snapshot block availability and naming](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/file_io/io.cc#L3053-L3095)

The source references are intended to make this audit reproducible and to prevent hook locations from being inferred from compile-time parameter comments alone.

- [Wind-spawn collimation basis and existing direction choices](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink_swallow_and_kick.cc#L929-L957)

- [Alpha-disc reservoir inflow and angular-momentum weighting](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink.cc#L538-L576)
- [Serial sink-properties loop and exact call to `set_sink_new_mass`](https://github.com/pfhopkins/gizmo-public/blob/78b66ffcfad6362f8aa0798f8a23a6c9ba5dd2ca/sinks/sink_util.cc#L169-L186)
