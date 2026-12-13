# Cenci Regime Diagnostics — Implementation Note

## Changes published

Two additive files have been published:

- `src/cenci_regime.hpp`
- `tests/test_cenci_regime.cpp`

The new header implements equation-based diagnostics without mutating the black-hole or disc angular-momentum vectors:

1. Critical black-hole mass for the (R_{warp}>R_{out}) regime, using Cenci et al. equation (11).
2. Alignment/counter-alignment decision using the King et al. criterion in equation (12).
3. Self-gravity disc mass estimate using equation (14).
4. The timestep prescription in equation (13), when the warp-propagation time is supplied by the caller.

## Important correction to the previous audit wording

The paper's equation (13) is:

`Delta t = max{ tau_nu2(Rwarp), 0.1 min(tau_gm, tau_drain) }`.

It is not simply an upper-bound condition `dt <= 0.1 tau_gm`. The current `evolve_cenci_step` still contains the old `dt/tau_gm <= 0.05` rejection guard and does not compute `tau_nu2(Rwarp)`. Therefore the new timestep helper is diagnostic only; the production step function has deliberately not been changed until the warp-propagation timescale and the intended coupling to the hydrodynamic timestep are fully specified.

## Tests executed

- Original spin suite: PASS, 15 checks.
- Original Cenci/adapter suite: PASS, 19 checks.
- Original manifest validation: PASS, 13 manifests (12 jet cases plus one shared no-jet control); configuration logic only.
- New regime diagnostics suite: PASS, 11 checks.

The new tests cover the equation (11) and (14) scalings, aligned and counter-aligned branches of equation (12), equation (13) max/min selection, zero accretion, and invalid zero angular-momentum input.

## Remaining blockers

- The instantaneous vector reorientation in the (R_{warp}>R_{out}) regime is not yet implemented. The criterion is exposed, but a conservative vector update must be designed and tested before it can modify state.
- The exact `tau_nu2(Rwarp)` calculation and the paper's timestep coupling need to be implemented from the published disc structure, not guessed.
- The zero-spin limit and exactly perpendicular configuration need dedicated physically justified handling in the full evolution model.
- The self-gravity estimate is exposed, but the inflow limiter, stochastic disc refill, angular-momentum circularization limiter, and low-`J_disc/M_disc` plunge branch are not implemented.
- No semi-analytic time-history comparison has yet been run.

## Current status

**Partial progress only. Not a complete Cenci et al. reproduction and not ready for GIZMO integration.**

Primary source: Cenci et al. (2021), *Black hole spin evolution in warped accretion discs*, MNRAS 500, 3719–3727, https://doi.org/10.1093/mnras/staa3449.
