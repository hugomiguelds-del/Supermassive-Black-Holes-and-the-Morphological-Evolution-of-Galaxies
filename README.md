# Supermassive Black Holes and the Morphological Evolution of Galaxies

## Project overview

This repository contains the research framework, exploratory analyses, software prototypes, and documentation for the **ABEG (Black Hole–Galactic Structure Coupling) model**.

ABEG investigates whether, and under what physical conditions, supermassive black holes (SMBHs) can influence the structural and morphological evolution of their host galaxies. It considers four distinct channels: direct gravitational influence, spin-related frame dragging, active galactic nucleus (AGN) feedback, and angular-momentum exchange.

**Scientific status:** ABEG is a working hypothesis and research framework, not an established physical theory. The material in this repository is preliminary. Correlations between SMBH properties and galaxy morphology do not, by themselves, establish causation.

## Research questions

1. On what spatial scales can the direct gravitational field of an SMBH measurably affect galactic dynamics?
2. Can SMBH spin produce dynamically relevant effects beyond the central region of a galaxy?
3. Under what conditions can AGN feedback alter gas reservoirs, star formation, and the subsequent structural evolution of a galaxy?
4. Can feedback-driven processes produce measurable angular-momentum redistribution, and how can this be distinguished from gravitational torques, mergers, tidal interactions, and internal secular evolution?

## Physical channels

### 1. Direct gravity

The Newtonian acceleration due to a central black hole is

\[
g_{BH}(r)=\frac{GM_{BH}}{r^2}.
\]

Its relative dynamical importance can be explored through

\[
\mathcal{G}(r)=\frac{GM_{BH}}{rV_c(r)^2}.
\]

The influence is expected to decline with radius and must be evaluated against the total galactic potential.

### 2. Spin and frame dragging

For a rotating black hole, the leading weak-field Lense–Thirring scaling is

\[
\Omega_{LT}\simeq\frac{2GJ_{BH}}{c^2r^3}.
\]

This effect falls rapidly with distance. Its relevance to central accretion structures must not be conflated with a significant direct torque on a galaxy-wide stellar disc.

### 3. AGN feedback

A useful energy-budget diagnostic is

\[
E_{AGN,\,hist}=\int \epsilon_f\epsilon_r\dot{M}_{acc}c^2\,dt,
\qquad
\mathcal{E}=\frac{E_{AGN,\,hist}}{E_{bind,0}}.
\]

The coupling efficiencies, accretion history, gas geometry, and binding-energy estimate must be stated explicitly. Energy injection does not automatically imply a transformation of stellar orbits or morphology.

### 4. Angular-momentum exchange

The angular-momentum budget must distinguish feedback-related torques from gravitational, tidal, merger-driven, and internal torques:

\[
\frac{d\mathbf{J}_{gas}}{dt}
=
\boldsymbol{\tau}_{AGN}
+
\boldsymbol{\tau}_{grav}
+
\boldsymbol{\tau}_{tidal}
+
\boldsymbol{\tau}_{internal}.
\]

Total angular-momentum conservation and exchanges between gas, stars, dark matter, and outflows are central diagnostics. Energy transfer and torque are not interchangeable concepts.

## Working parameterisation

The exploratory framework considers

\[
\mathbf{D}_G =
F(\mu,a_*,j,\mathcal{G},\mathcal{E},\eta,\xi),
\]

where the galaxy morphology vector may include bulge-to-total ratio, disc fraction, Sérsic index, ellipticity, and spiral-arm structure. The variables represent SMBH-to-galaxy mass ratio, dimensionless black-hole spin, angular-momentum ratio, direct gravitational influence, feedback energy ratio, dark-matter distribution, and evolutionary history.

This is a research parameterisation, **not a closed or validated predictive equation**.

## Current scope and limitations

- The included snapshot diagnostics are reference analyses; they are not a completed ABEG jet-feedback simulation.
- The ABEG-S1 run matrix describes proposed experiments and parameter choices. It must not be presented as a set of completed simulation results unless corresponding runs and outputs are independently verified.
- The spin adapter tests use a mock particle interface. They do not establish a complete, production-ready integration with GIZMO.
- Any Cenci–Sala-related implementation or bridge must be checked against the relevant publications and source code before being described as a validated integration.
- Numerical outputs must be accompanied by provenance, units, methods, and reproducible commands.

## Research principles

- Preserve null, negative, and contradictory results.
- Separate observational measurements, derived estimates, analytical calculations, software tests, and simulation outputs.
- Do not infer causation from correlation alone.
- Do not describe planned simulations as completed.
- Report uncertainties, resolution limits, numerical convergence, and conservation diagnostics.
- Keep the framework falsifiable: evidence against the hypothesis is a valid and important result.

## Repository layout

- `docs/` — scientific notes, methods, audits, and reports.
- `src/` — analysis scripts and exploratory software components.
- `tests/` — test code and recorded test outputs.
- `config/` — experiment and analysis configurations.
- `runs/` — proposed run configurations and run matrices.
- `results/` — derived tabular data and diagnostics.
- `gizmo_patch/` — integration notes and patch-related documentation.
- `tools/` — supporting utilities.

## Reproducibility

Before interpreting a result, identify the exact input data, software version, configuration, command, units, and output file. Test logs included in the repository should be treated as records of the specific tests they document, not as proof that an entire simulation pipeline has been validated.

## Language

All repository content, including source code, comments, documentation, reports, tests, configuration descriptions, and commit messages, is maintained in English.

## License

No license has been assigned yet. Unless and until a license is added, standard copyright restrictions apply to this repository's contents.
