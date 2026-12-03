# Mac Studio: sequential ER studies

From the repository root on the `mac-studio-er-v2` branch:

```bash
bash scripts/mac-studio/run-er-sequential.sh
```

If the existing Java 21 or PDF environment is missing, run `bash scripts/mac-studio/setup.sh` first. Keep the existing local `results/mac-studio/` in place if present. The runner completes Fig. 2, the T–f map, and then scaling, rendering each PDF before starting the next job. It assigns up to 14 workers to one study at a time. Outputs and logs go under `results/mac-studio-er-v2/`. If interrupted, rerun the command to resume from verified checkpoints. Use AC power and keep the machine awake.

- **Fig. 2:** ER N=100,000, expected degrees 4 and 8, f=.10/.30, SIR and both SPIR models, 100,000 trials per measured T and model on the existing graph per degree. Retain the previous T grid and the measured fine neighborhoods. Produce the reference 2×4 panel arrangement per degree and infection definition.
- **T–f:** ER degree 4, N=100,000, f=0–.90 by .05 and T=0–.975 by .025 plus .99. Ten graph realizations and 10,000 trials on each graph per condition. Display SPIR α=2 large-outbreak size and the three model peak curves. Refine T around candidate peaks by .005; the heatmap uses only measured rectangular-grid cells.
- **Scaling:** ER degree 4, f=.10/.30, SPIR α=2. Reuse the previous selected T values (.315 and .46774583) and N=10,000/20,000/40,000/80,000. For each (N,f), use 100 networks × 10,000 trials. PDF shows P(S) and the finite-size rescaling at the selected T in each condition.

SPIR α is mean P duration divided by mean I duration. The onset rate is .5 for α=2 and 2 for α=.5; recovery rate is 1. The simulator uses continuous-time events, observer-triggered permanent quarantine, and one uniform non-observer seed. T is converted from the same rates passed to the simulator. Each job checks small and target sizes, zero-transmission behavior, identical outputs across worker counts, and a two-node analytical reference before launching production. Predictions are saved first. Qualitative trends, threshold existence and a scaling collapse depend on empirical measurements.

Reuse is restricted to old completed cells from the recognized driver/kernel version, matching the actual graph and mask hashes and model/T, with verified chunk sizes, hashes and run indices. Imported chunks have an origin record. Unavailable or incompatible chunks are recalculated. No old output is needed to run from scratch.
