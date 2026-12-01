# Mac Studio: selected ER simulation jobs

This note records the requested jobs and their verified state before moving computation to another Mac. It is not a claim that the three jobs are already packaged as portable commands.

## Job status

| Requested item | Verified status on the current Mac | What remains |
|---|---|---|
| ER `(T,f)` large-outbreak map, `N=100,000` | The checked-in working tree has only the `N=10,000` study definition (`T=0, .05, ..., .95, .99`, `f=0, .1, ..., .9`, SIR and two SPIR duration ratios). Its coarse and peak-refinement analysis was marked complete on 2026-11-30. The saved `N=10,000` report path in the record is not present in the current output directory. | `N=100,000` is a new production study. It needs a reviewed portable driver, fresh graph/mask provenance, pilot/equivalence gates, and production output. Do not treat the `N=10,000` run as the requested `N=100,000` result. |
| ER Fig. 2-style `N=100,000` comparison | Already completed and raw-data verified on 2026-11-24: 5,340 rows, 1,000 trials per point, both infection-size definitions reclassified from trial records. The PDF is `本番_N10万_モデル1_SIR追加_T軸4指標_非隔離と感染総数.pdf` in the original machine's `out/ER_T_SIR_SPIR_two_R_20261124/production/`. No additional epidemic runs were added for the SIR extension because compatible data were reused. | It is not in this GitHub source snapshot. Copy the PDF/raw source data to the Mac Studio only if the user needs the artifact there. Re-running is a separate replication, not a continuation. |
| Selected-`Tc` infection-size scaling, “1 million samples” | The intended design is ER mean degree 4, SPIR public `alpha=2` (code parameter `0.5`), `f=0.1, Tc=0.315` and `f=0.3, Tc=0.46774583`, `N=10k,20k,40k,80k`, 100 graphs per size and 10,000 trials per graph/condition. Intended total: 1,000,000 trials per `(N,f)`. The production attempt stopped on 2026-12-01 with a pandas `Series._asdict()` error while packing the first new chunk. | Fix the row conversion, freeze a reviewed amendment, then run a fresh limited pilot and exact-output check on the Mac Studio before production. Existing reusable counts must pass graph/mask/seed/chunk SHA checks; do not count pilot trials as production. |

## CPU and run policy for the 14-core Mac Studio

The first benchmark should leave two cores for macOS and other work. A conservative initial ceiling is **12 simulation workers total**, not 14 workers per job. If the two new production studies are both active, start with 8 workers for the `(T,f)` job and 4 for the scaling job, then measure throughput, memory pressure, and temperature before changing that split. The already-completed Fig. 2 job should consume no CPU unless the user explicitly requests a replication.

Do not launch production directly after cloning. The study-specific production gates (code review, prediction record, limited pilot, graph/mask audit, complete-trial accounting, worker-equivalence check, and frozen runtime amendment) must pass first. Keep pilots in a separate directory from production.

## First-time Mac Studio setup

These steps prepare the source checkout; they do not start the three research jobs:

1. Sign in to GitHub in a browser with the account that has access to the private repository.
2. Install Xcode Command Line Tools (`xcode-select --install`) and Java 21.
3. Open Terminal and run:

   ```bash
   git clone https://github.com/nao1023/directed-network-simulations-research.git
   cd directed-network-simulations-research
   java -version
   ./gradlew :app:classes
   ```

4. Keep the Mac on AC power, leave the lid open, and do not start any production command until a study-specific, portable launcher and its validated configuration have been added to this repository.

Generated data and PDFs are intentionally not committed by the general repository policy. Store each Mac Studio run under a unique `out/mac_studio_<study>_<date>/` directory and copy back its settings, source hashes, graph/mask audit, progress marker, raw verification record, and final report.

## Portability limitation

The historic run drivers refer to helper modules and cached graph/count folders under the original machine's ignored `out/` directory. Those files are not included in this GitHub repository. Therefore cloning this repository alone does **not** make those historic drivers executable on a clean Mac. A portable launcher must either include the exact reviewed source dependencies and regenerate inputs, or replace the dependency with a reviewed implementation whose complete-trial outputs match the frozen baseline. Never copy only a PDF or summary and describe it as a runnable simulation.
