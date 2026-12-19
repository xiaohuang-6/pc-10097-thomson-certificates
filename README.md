# PC-10097. Forty certified Coulomb minima in six sizes

Read proof.md for the lower bounds and a local test that also covers small smooth radial perturbations. The proof uses only the integer centers and the verifier. The verification needs Python 3 with NumPy and python-flint (tested with python-flint 0.9.0). The file centers.json includes candidate search seeds for provenance. The checker uses only the coordinates. It prints rigorous Coulomb energy enclosures, including the uncertainty in the critical point.

The sizes are 65, 66, 67, 81, 82 and 83. The set of witnesses is deliberately nonexhaustive. See log.md for the previous contribution and the distinction between search and certification.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Some earlier batch commands cover several problems. Earlier screening results need not be part of the proof. Event names beginning with C refer to Codex, A to Antigravity. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
