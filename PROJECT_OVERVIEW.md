# Supermassive Black Holes and Their Influence

## Project objective

Investigate, with scientific rigour and openness to new hypotheses, how supermassive black holes and their activity may influence galaxy evolution, gas dynamics, star formation, and galactic morphology.

The research must attempt both to support and to refute its hypotheses. Contradictory results, observational uncertainties, and numerical limitations must remain documented. Correlation must not be confused with causation, nor simulation with observation.

## Working hypothesis and ABEG model

Working name: **Black Hole–Galactic Structure Coupling Model (ABEG)**.

The model considers, among other quantities:
- black-hole mass, $M_{BH}$;
- black-hole angular-momentum vector, $\mathbf J_{BH}$;
- dimensionless spin, $a_*=c|\mathbf J_{BH}|/(GM_{BH}^2)$;
- galaxy mass, angular momentum, and matter distribution;
- accretion-disc, gas, halo, and dynamical-history properties;
- feedback/outflow orientation and energy.

Dimensionless spin is derived from $M_{BH}$ and $\mathbf J_{BH}$; it is not a third independent free variable. The subgrid disc state and the black-hole spin vector must remain separate.

## Methodological principles

1. Distinguish direct dynamical measurements, scaling-relation estimates, indirect observations, and simulation predictions.
2. Compare galaxies with comparable stellar masses and, where possible, comparable total/halo masses; do not mix these quantities.
3. Quantify uncertainties and measurement methods.
4. Preserve counterexamples and negative results.
5. Check conservation of mass, energy, linear momentum, and angular momentum.
6. Distinguish effects on gas from changes in stellar orbits.
7. Never claim that a simulation was executed when only data were analysed or files were prepared.
8. New mathematical terms or mechanisms require a physical definition, consistent units, and falsifiable predictions.

## Provisional conclusions reached so far

- The black hole's direct gravity dominates only near its sphere of influence; it does not directly explain the rotation of an entire galaxy.
- Lense–Thirring frame dragging declines rapidly with distance and is not, by itself, a plausible mechanism for organising a galactic disc on kiloparsec scales.
- AGN feedback—jets, winds, radiation, and heating—can affect gas on scales of several kpc and alter cooling and star formation.
- Mergers, bulge growth, dark matter, and accretion history may be common causes that affect both the black hole and galaxy morphology.
- Published simulations suggest that AGN feedback can prevent a disc from being rebuilt after a merger. This does not demonstrate that the present-day mass or spin of the black hole alone determines morphology.
- In NGC 4258 there is evidence of energetic disturbance of gas associated with the AGN, but a sufficiently strong tangential torque to alter organised stellar rotation on galactic scales has not been demonstrated.

These conclusions are provisional and must be revised in light of new sources and analyses.

## Numerical and software work included

The package contains:
- analysis of public AGORA snapshots (not a new ABEG simulation);
- a high-resolution nuclear zoom plan;
- subgrid-model selection and documentation;
- a C++17 Kerr-spin core;
- Bardeen–Petterson torque based on the formulation of Cenci et al. (2021);
- a units/state bridge for a GIZMO-compatible particle structure;
- unit tests, scripts, configurations, and reports;
- a selective audit of public GIZMO code and an integration guide.

## Actual implementation status

**Implemented and tested as standalone modules:**
- black-hole state $M_{BH}$ and angular-momentum vector $\mathbf J_{BH}$;
- derived calculation of $a_*$;
- equatorial Kerr ISCO and prograde/retrograde accretion;
- radiated-energy accounting;
- subgrid Bardeen–Petterson torque and disc angular-momentum reaction;
- C++ bridge for units and a simulated particle structure;
- extraction of the feedback axis from the spin vector.

**Tests reported in the package:**
- spin module: 15 checks passed;
- torque/bridge: 19 checks passed;
- UndefinedBehaviorSanitizer: passed for the torque/bridge suite;
- C++17 compilation with `-Wall -Wextra -Werror -pedantic`: passed for the torque/bridge suite.

These are results reported by the supplied package; they must be independently rerun before being treated as current verification.

**Not yet completed:**
- the patch has not been applied to a complete GIZMO checkout;
- the full GIZMO executable has not been compiled with these changes;
- the new vectors still require complete integration into snapshot/restart writing and reading;
- round-trip I/O testing is still required;
- full quantitative reproduction of the published Cenci–Sala benchmarks is still outstanding;
- no ABEG nuclear or galactic simulation has been executed with the integrated module;
- the initial bridge assumes an outflow with no modelled net angular momentum unless `dJ_out` is explicitly supplied. The wind budget must not be considered closed without this term.

The module is a standalone implementation of a published/inspired subgrid model. It is not a GRMHD solver, a relativistic horizon simulation, or a complete Blandford–Znajek jet calculation.

## Mandatory next steps

1. Review the module equations and coefficients against the original Cenci et al. paper and reference tests; confirm sign conventions and units.
2. Obtain or use a fixed GIZMO checkout and apply the patch in a traceable manner.
3. Add `ABEG_Spin_J` and `ABEG_Disc_J` fields to the complete snapshot/restart I/O system.
4. Create read/write and restart tests proving that the vectors are preserved.
5. Compile GIZMO and run minimum tests, including conservation and no-feedback behaviour.
6. Reproduce the idealised Cenci–Sala circumnuclear-disc model and compare with published curves/results.
7. Only then run the high-resolution nuclear experiment and, after validation, the galactic feedback-orientation tests.

## Repository structure

- `docs/`: reports, hypotheses, references, and plans.
- `src/`: C++ modules and analysis scripts.
- `tests/`: tests and outputs.
- `config/` and `runs/`: experiment parameters and configurations.
- `results/`: diagnostics and tables.
- `gizmo_patch/`: GIZMO integration guide.

## Continuity rule

This document is the starting point for continuing work in the ChatGPT project **“Supermassive Black Holes and Their Influence”**. Update the project status after every change. Do not remove negative results or present an unexecuted step as completed.
