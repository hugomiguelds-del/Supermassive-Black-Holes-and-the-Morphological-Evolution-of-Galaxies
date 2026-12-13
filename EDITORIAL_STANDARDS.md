# Editorial and Documentation Standards

This document defines the minimum editorial requirements for every public-facing file in this repository.

## 1. Repository language

All public repository content must be written in clear, idiomatic scientific English. This requirement applies to:
- Markdown documentation and manuscripts;
- source-code comments, identifiers, and docstrings;
- test names and diagnostic messages;
- configuration descriptions and metadata;
- figure titles, captions, table headings, and plot labels;
- release notes, issue templates, and commit messages.

Portuguese may be used in private working notes outside the public repository, but public files must be in English.

## 2. Language quality

Before publication, each text file must be reviewed for:
- grammar, spelling, punctuation, and sentence structure;
- natural academic phrasing rather than literal translation;
- consistent British or American English spelling within a document;
- consistent capitalisation, hyphenation, abbreviations, and terminology;
- readable paragraph structure and descriptive headings;
- clear definitions of specialist terms and acronyms at first use.

Prefer precise, direct sentences. Avoid inflated claims, promotional language, unnecessary repetition, ambiguous pronouns, and unexplained jargon.

## 3. Scientific terminology and notation

- Use standard astrophysical terminology and define non-standard terms.
- Define every symbol at first use or in a notation table.
- Keep vector, scalar, and dimensionless quantities distinct.
- State units for dimensional quantities and identify the unit system.
- Use consistent names for the black hole, accretion disc, gas, stellar component, dark-matter halo, and feedback channels.
- Distinguish black-hole spin from the angular momentum of the unresolved accretion disc.
- Distinguish energy injection, momentum transfer, and torque.
- Do not use "jet", "wind", "outflow", and "feedback" as interchangeable terms unless the context justifies it.

## 4. Evidence and claim discipline

Every public scientific claim must be traceable to one of the following:
- a cited primary or review source;
- a documented calculation;
- a reproducible analysis of identified data;
- a test whose scope and limitations are stated;
- a simulation with documented code, inputs, and outputs.

Use precise status language:
- "observed" for measured observational evidence;
- "reported in the literature" for published results;
- "calculated" for explicitly documented calculations;
- "tested" only for tests that were actually executed;
- "proposed" or "planned" for work not yet performed;
- "preliminary" where analysis or interpretation remains incomplete.

Do not describe a planned experiment as a completed simulation. Do not describe a standalone unit test as validation of a production code integration. Do not infer causation from correlation.

## 5. References and citations

- Prefer primary research papers for specific methods and results.
- Verify author names, title, journal, year, volume, pages, and DOI against the publisher or trusted bibliographic record.
- Cite the source nearest to the claim it supports.
- Do not invent references or DOI values.
- Make clear when a statement is a project interpretation rather than a conclusion stated by a cited paper.

## 6. Code and data documentation

- Use descriptive names and consistent formatting.
- Document public interfaces, units, assumptions, and failure conditions.
- Include reproducible commands and required software versions.
- Explain the provenance, format, and limitations of each dataset.
- Never commit secrets, access tokens, private keys, or personal data.
- Preserve original data and negative results; do not silently replace inconvenient outcomes.

## 7. Review checklist

A file is ready for public release only after the following checks are complete:

- [ ] English grammar, spelling, punctuation, and readability reviewed.
- [ ] Scientific terminology and notation checked for consistency.
- [ ] Equations, units, and numerical values independently checked.
- [ ] References and DOI metadata verified.
- [ ] Claims match the actual evidence and implementation status.
- [ ] Commands, links, filenames, and cross-references checked.
- [ ] No private information, credentials, or unintended data included.
- [ ] The file has been reviewed in its rendered GitHub presentation.

## 8. Editorial status of existing files

This policy applies immediately to all new and revised public files. Existing files are not automatically certified by the creation of this document. They must be reviewed and, where necessary, corrected before the first formal public research release.

The goal is clear, reproducible, scientifically cautious documentation—not merely fluent English.
