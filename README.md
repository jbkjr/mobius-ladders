# A one-fifth density bound for odd bipartite Möbius ladders

These files accompany Jack Koch's *A one-fifth density bound for odd bipartite Möbius ladders*.

The paper treats every odd rung count at least five. The kernel is nonnegative, has both marginal integrals one and is bounded above by five. The result gives a one-fifth density threshold for biregular bipartite hosts.

## Scope

- `small.mjs` proves the three-variable inequality by outward-rounded integer subdivision. It accepts 14,921 boxes and discards 55 infeasible ones.
- `alternate.py` independently uses exact rational bounds, accepting 1,124 boxes and discarding two. It tests a deliberately false constant.
- `large.py` checks the univariate bounds and remaining scalar inequalities. The higher-cap failure is a control for the chosen certificate, not a graph counterexample.
- `checks/operators.py` tests finite kernel identities on examples.
- `lean/mm/Mm/CapFive/` verifies nine auxiliary scalar results. The operator argument and the three-variable subdivision remain outside the Lean development.

The first three programs can also be run individually with `node small.mjs`, `python3 -B large.py` and `python3 -B alternate.py`.

## Reproduction

In a clean extraction of the proof ZIP run

    sh check.sh

Use a POSIX shell, shasum and uv with Python 3.11 or newer. Keep assertions enabled. The subdivision program uses Node.js with BigInt support.

For the Lean checks, prepare the pinned Lean 4.37.0 toolchain and Mathlib dependencies under lean/mm, including the compiled Mathlib cache. From the top directory run

    CHECK_LEAN=1 sh check.sh

Each Challenge.lean file contains the statements. Main.lean supplies the proofs. The check compares printed axiom lists with the reference transcripts. Only propext, Classical.choice and Quot.sound occur.

## Credits and license

Jack Koch directed the research. AI agents developed the arguments and software and carried out internal checks. The original verification materials are available under [Apache 2.0](LICENSE). The separately distributed paper has its own terms.
