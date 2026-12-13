# Research Status and Publication Roadmap

**Project:** ABEG — Black Hole–Galaxy Structural Coupling  
**Status:** Preliminary research framework; not a validated physical theory  
**Last reviewed:** 2026-12-13

## 1. Current scientific status

ABEG is a falsifiable research framework for investigating possible links between supermassive black-hole properties, accretion-disc angular momentum, AGN feedback, and galaxy evolution. It is not presented as an established theory, and the current material does not demonstrate that black-hole spin or mass independently determines galaxy morphology.

The working framework distinguishes four channels:

1. Direct gravitational influence of the central black hole.
2. Relativistic frame dragging (Lense–Thirring precession).
3. Energy and momentum transfer through AGN feedback.
4. Angular-momentum exchange among the black hole, unresolved accretion disc, resolved gas, stars, and the wider galaxy.

The relative importance of these channels must be assessed at their relevant physical scales. In particular, energy injection into gas must not be described as a demonstrated torque on stellar orbits.

## 2. Evidence currently available

The project archive contains:
- Analyses of public AGORA Paper II snapshot data.
- C++17 standalone modules for Kerr spin and a subgrid warped-disc torque prescription.
- A particle-bridge interface intended for later GIZMO integration.
- Unit-test sources and recorded test outputs.
- Experiment manifests, configuration files, and a high-resolution nuclear-zoom plan.
- Technical reports on model selection, resolution limits, causal tests, and public-source inspection.

The AGORA snapshot analysis is a reference-data analysis. It is not an ABEG jet-feedback simulation.

The ABEG-S1 run matrix is a proposed controlled experiment. Its JSON manifests do not constitute GIZMO parameter files or simulation results.

The C++ modules and adapter are standalone components. Their successful unit tests do not establish that they compile inside an unmodified or modified production GIZMO checkout.

## 3. Verification performed for this repository preparation

On 2026-12-13, the source archive `Buracos_Negros_e_a_sua_Influencia.zip` was extracted and the following commands were run against its contents:

- `bash tests/run_spin_tests.sh` — PASS, 15 checks.
- `bash tests/run_cenci_adapter_tests.sh` — PASS, 19 checks.
- `python tests/validate.py` — PASS, 13 run-manifest consistency checks.

These checks validate the standalone test suites and configuration logic only. They do not validate astrophysical predictions, numerical convergence, or a full GIZMO integration. The test-output files in the archive are retained as historical records and should not be confused with this independently repeated run.

## 4. Required work before an academic submission

1. Audit every source file, data product, and report against the actual archive.
2. Reconcile the manuscript with the verified code and data; remove unsupported implementation claims.
3. Check all scientific references, equations, units, and numerical values against primary sources.
4. Reproduce the AGORA snapshot analysis from the archived inputs and document data provenance.
5. Separate measured quantities, derived diagnostics, literature results, proposed experiments, and hypotheses.
6. Obtain a full GIZMO source checkout and implement/validate the integration before claiming production simulation capability.
7. Run the planned simulations with controls, conservation diagnostics, resolution tests, and matched stochastic seeds where required.
8. Obtain independent scientific review before presenting any causal or morphological conclusion as established.

## 5. Publication policy

The GitHub repository is the public development and reproducibility record. It is not, by itself, peer-reviewed publication.

A first public release should be labelled as a **preliminary research framework** and should include explicit limitations. A citable archival release (for example, through Zenodo) should be made only after the repository contents, authorship, metadata, references, and release version have been checked.

No claim of peer review, journal acceptance, DOI assignment, completed GIZMO simulation, or independent replication should be made unless it has actually occurred.

## 6. Falsifiability and reporting commitments

- Preserve null, negative, and contradictory results.
- Do not select galaxies or measurements solely because they support ABEG.
- Do not infer causation from a correlation between black-hole mass and morphology.
- Report uncertainties, resolution limits, and model assumptions.
- Distinguish gas response from changes in stellar orbital structure.
- Treat ABEG as revisable and potentially falsifiable.
