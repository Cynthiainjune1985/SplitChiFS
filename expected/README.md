# expected/

A snapshot of every table this package produces, taken from a clean verified run. After you re-run
anything, `diff` your `output/` against this directory to see exactly what moved.

`RESULTS_SUMMARY.target.md` is a second copy of the target document (identical to `../RESULTS_SUMMARY.md`),
kept here so the snapshot stays self-describing if the top-level copy is ever edited.

One caveat. `dissociation/dissociation.md` here is what `dissociation/scripts/01_dissociation.py`
produces, and it is what the target document quotes. The copy sitting in
`Pipeline260802/dissociation/output/` is a LATER rewrite of the same numbers (it reframes the result
as an equivalence test); the underlying `dissociation.tsv` is identical in both. If you diff against
Pipeline260802 rather than against this snapshot, that prose difference is the one thing you will see.
