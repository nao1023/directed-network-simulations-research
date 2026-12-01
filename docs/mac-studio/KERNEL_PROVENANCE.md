# Event-kernel provenance

The standalone Mac Studio driver uses `observermodel.comparison.MultigraphSimulator` with `Policy.QUARANTINE`. The source was copied into this repository from the previously reviewed equal-rates observer-extension source snapshot. The original snapshot SHA-256 is `1169704e6e60034eb6056f289c35a583bd5129b1f23301343f40667ee5bd0216`.

The only changes to the event kernel are additional accounting for `nonQuarantinedRecovered`: increment at recovery while not quarantined, decrement if an already recovered node is later quarantined, reset per trial, and expose the count in the result. Infection clocks, event rates, random draw order, detection ordering, quarantine membership, and transmission acceptance are unchanged.

Each study's `SETTINGS.json`, pilot gate, per-cell completion record, chunk sidecar, and final run status include a fingerprint over this driver and kernel. A code change makes the old pilot/checkpoints fail validation instead of silently mixing incompatible outputs.

The pilot also checks a two-node, one-edge network with no observers. For SIR, the exact probability of infecting the second node before recovery is `T=λ/(λ+μ)`. For SPIR it is `T=1−[μP/(μP+λ)][μI/(μI+λ)]`. The measured Bernoulli rate must fall within a six-standard-error bound for 20,000 independent trials per model. This validates the event kernel and transmissibility-to-rate conversion independently of the large-ER measurements.
