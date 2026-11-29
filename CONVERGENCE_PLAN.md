# MassFlow Convergence Plan

## P0 — release/correctness blockers
1. #132 — reject non-finite precursor m/z at raw boundary; merge current branch fix.
2. #108 — reconcile RDKit transitive dependency contract.
3. Verify #95 closure (fragment window + processing fingerprint).

## P1 — next release
1. #124 — preserve polarity/adduct/charge in VF-NPL benchmark corpus.
2. #122 — retention-time units normalization.
3. #123 — mzTab-M export conformance or relabel non-conformant.
4. Remove generated artefacts from source control.
5. Remove dead/empty directories.

## Research — not release-gating
- FDR empirical calibration (#68, #91, #126)
- HNSW recall (#130)
- Molecular networking (#75, #81, #82)
- Benchmark harness (#60, #61, #97)

## Close/Archive candidates
- #118 (superseded)
- Duplicate tqdm/RT-filtering branches
- Yogimass scaffold PRs #3/#4
- Stale branches with no owner

## Deliberately not performed
- No scientific algorithm rewrites
- No tolerance changes
- No branch deletion
- No repository split
- No FDR semantics changes
