# Repository Guidelines

## Project Structure & Module Organization

This repository is a Java 21 Gradle project for directed-network SAR and percolation simulations, with supporting C and Python analysis code.

- `app/src/main/java/sim/`: Java application code. Main entry points are `App.java`, `SAR.java`, `GraphGen.java`, and `BondPercolation.java`.
- `app/src/main/java/sim/network/`: CSR-style graph representation and topology generators.
- `app/src/main/java/sim/simulation/`: SAR and bond-percolation simulators and result types.
- `app/src/main/java/sim/utils/`: shared utilities and topology dispatch logic.
- `app/src/test/java/`: JUnit tests, mirroring Java package names.
- `c-lang/ebcm/`: C EBCM numerical programs.
- `notebooks/`: Jupyter notebooks and Python EBCM helpers.
- `scripts/`: convenience wrappers for common Java and C runs.

Generated outputs go under `build/`, `app/out/`, or `out/`; keep them out of commits unless explicitly required.

## Build, Test, and Development Commands

- `./gradlew build`: compile, test, and assemble the project.
- `./gradlew test`: run all JUnit tests.
- `./gradlew :app:runSAR`: run the SAR simulation using `SAR.SimulationConfig`.
- `./gradlew :app:runGraphGen`: generate edge lists for later simulations.
- `./gradlew :app:runBondPercolation`: run bond-percolation simulations.
- `./gradlew run`: run the `sim.App` demo entry point.
- `bash scripts/run-c.sh`: compile and run the selected C EBCM program.

Use the Gradle wrapper rather than a system Gradle installation.

## Coding Style & Naming Conventions

Java code uses 4-space indentation, package-private tests, and descriptive `UpperCamelCase` class names. Methods, fields, and local variables use `lowerCamelCase`; constants use `UPPER_SNAKE_CASE`. Prefer deterministic seeds for simulation code and tests. Add new topology generators under `sim.network.topology` and wire them through `SwitchUtils.generateGraph` and `SwitchUtils.buildNetworkPath`.

## Testing Guidelines

Tests use JUnit Jupiter. Name test classes `*Test` and place them in the matching package under `app/src/test/java`. Focus tests on graph invariants, argument validation, reproducibility, and simulator edge cases. Run `./gradlew test` before submitting changes; use targeted tests during development, for example:

```bash
./gradlew :app:test --tests sim.network.topology.SchwartzDirectedSFTest
```

## Commit & Pull Request Guidelines

Git history follows concise conventional commits such as `feat: add bond percolation simulation`, `docs: update README`, and `chore: update SAR configs`. Use English, imperative subjects, and keep them under about 72 characters.

Open pull requests against `develop` unless instructed otherwise. Include a clear description, linked issue or experiment context, commands run, and notes about generated outputs or configuration changes. Add plots, notebook output, or screenshots only when they clarify scientific or user-facing results.

## Research Simulation Validation

### Current SF preference (user instruction, 2026-11-10)

- For newly started studies, use the new discrete-power-law configuration model (CM): sample integer degrees from normalized `p(k) proportional k^-gamma`, pair shuffled stubs, retain self-loops and parallel edges, and avoid forcing the sampled mean degree. Record `kmin`, `kmax`, `gamma`, actual mean degree, and graph provenance. For the existing N100000 SF4 reference, reuse the audited CM graph with `kmin=2`, `kmax=316`, `gamma=2.6119273018983824` when matching that study.
- Explicit exception: the already running dedicated critical-exponent study `out/critical_exponents_initial100_legacy_20261110/` remains unchanged with initial100 and legacy SF, as the user specifically requested that it continue as-is. Never mix new CM outcomes into its legacy-SF dataset.
- The user cancelled the initial100 legacy/new-CM 97-page comparison workers under `out/initial100_r1000_{legacy,cm}_20261110/`. Their STOP markers are intentional; do not restart them without a new instruction. Preserve their saved results.
- Existing studies retain their recorded graph definitions unless explicitly migrated as a separate dataset; do not replace their graphs midway through a sweep.

The user requires code review and recorded predictions before every production research simulation.

- Always start with a small system and a limited pilot, verify it before scaling up, and validate each completed stage before proceeding. Keep pilot and full-production results separate; stop on a failed check and investigate it.
- Small starts are validation gates, not substitutes for the requested production scale. Do not make pilot PDFs unless requested. After validation succeeds, use the original research settings for the main results unless the user explicitly changes them.

- State the model, event ordering, detection/quarantine rules, initial-seed policy, rates, sweep axes, and averaging unit before running. Distinguish infection probability P from observer fraction phi and the SPIR P state.
- Review the implementation against those definitions and verify meaningful edge cases or an independent small-system reference. Check generated graphs' actual mean degree, simplicity, and giant-component fraction before epidemic runs.
- Save predictions before production data are generated. Separate exact invariants from empirical hypotheses; investigate discrepancies without changing the code or selecting data just to force agreement with an expectation.
- Record raw counts, deterministic seeds, completed-run counts, exact graph/source provenance, and parameter settings. Never present partial calculations, interpolation points, or smoke trials as full production results.
- Specify the denominator of observer statistics. Verify mutually exclusive categories sum to the infected-observer count in every run; conditional fractions are undefined when no observers are infected.
- Define numerical onset criteria explicitly, refine the measured grid near onset, and report uncertainty and finite-size limitations. Distinguish operational mean-R crossings from an infinite-size critical point.

### Research execution performance (user request, 2026-11-19)

- Keep model, event ordering, graph/mask provenance, seeds, grid, and averaging counts fixed during performance changes. First compare complete per-trial outputs against the frozen baseline in a separate audit directory, including both small systems and requested production sizes. Record benchmarks and a frozen runtime amendment before resuming production. Never count benchmark/pilot repeats as additional production outcomes.
- For independent epidemic trials, use a bounded pool with a separate simulator and observation state per worker; share only immutable graph inputs. Preserve run-index output order. The default for the upgraded drivers is `RESEARCH_PARALLELISM=2`; budget the total across simultaneous jobs rather than giving every job all CPUs. On the current 8-core computer, start with at most 6 simulation workers total while other applications are in use, and measure before increasing it.
- Use `bash scripts/run-research-job.sh COMMAND [ARGS...]` for new long-running jobs. It supplies a bounded worker setting and job-scoped macOS `caffeinate -is`; it does not change global power settings. The `-s` assertion applies on AC power. Lid closure and forced system sleep can still suspend computation; use AC power and an open lid for uninterrupted long production runs.
- Prefer touched-node reset/audit lists to repeated full-N bookkeeping scans when exact equivalence has been validated. Preserve observer denominator checks, tie ordering/RNG, and quarantine/detection counters. Skipping already-completed quarantine work must retain detection callbacks and may only be done where permanent quarantine proves it adds no new effect; stochastic partial-quarantine/advice rules must not be changed by that shortcut.
