# Review: libBigWig N-float vector format (data + zoom)

Commits reviewed: `21bbf00` (vector data path) + `22e56b8` (vector zoom path).
Scope: the N-float-per-interval vector extension to bigWig, used by taffy
`depth --per-species` and per-species lift.

## Summary

All three confirmed issues are **error-only / OOM-path robustness gaps**. None
affect the happy path, none corrupt correctly-built output, none crash, and none
are double-frees. The vector data and zoom encoding paths are correct under
normal operation. There are **0 blocking** and **0 high** findings.

| # | Severity | Location | One-line nature |
|---|----------|----------|-----------------|
| 1 | medium | bwStats.c:618 | Vector zoom-stats path drops `accumZoomVec` error return -> silent partial data returned as success |
| 2 | low | bwWrite.c:1211 | `continue` on NULL (an error-only signal here) -> silently incomplete zoom pyramid + success return |
| 3 | low | bwValues.c:584-589 | Self-assigning `realloc` leaks the old (N x larger) block on OOM |

## 1. Confirmed bugs (prioritized)

### [medium] bwStatsVec discards `accumZoomVec` error return
- **Where:** `/home/hickey/dev/libBigWig/bwStats.c:618` (call site);
  `accumZoomVec` at `bwStats.c:552-591`; scalar peer guard at `bwStats.c:476`
  (`bwStatsFromZoom`).
- **What:** `accumZoomVec` is `static int` returning 1 on
  seek/read/uncompress/OOM failure, but only *after* it has already accumulated
  per-component partial sums into `out`/`cov` for earlier blocks. The call at
  618 is bare; the post-call logic (617-627, including the mean division at
  621-624) never inspects status, so a mid-iteration failure yields `out` with
  truncated sums while `bwStatsVec` returns 0 (success). The scalar
  `bwStatsFromZoom` guards every block with `if(errno) goto error` and returns
  NULL -- a real divergence: silent wrong data vs propagated failure.
- **Fix:** check the return: `if(accumZoomVec(...)) goto error;` (and/or have
  `accumZoomVec` set `errno` and mirror the scalar errno guard). Return NULL on
  failure instead of dividing and returning partial sums.
- **Impact:** only under genuine I/O/decompress/OOM error; happy path and scalar
  tests unaffected. Matters for taffy because `depth --per-species` reads zoom
  stats -- a silent partial result returned as success is the worst failure mode
  for a coverage track. Land before relying on vector zoom stats in production.

### [low] constructZoomLevelsVec: `continue` swallows a genuine read error
- **Where:** `/home/hickey/dev/libBigWig/bwWrite.c:1211`
  (`constructZoomLevelsVec`).
- **What:** `iv = bwGetOverlappingIntervalsVec(...); if(!iv) continue;`. In this
  write-back context NULL is an **error-only** signal: a benign empty window
  returns a non-NULL zero-length result (`overlapsLeaf` bwValues.c:157,185 and
  `bwGetOverlappingIntervalsVecCore` bwValues.c:617-618 return non-NULL n=0), and
  `tid`/`vecN` are always valid here. So `continue` cannot skip a benign case --
  it only ever drops a real R-tree/read/uncompress/OOM failure, silently
  omitting that whole window from every zoom level, then falls through to
  `rv = 0`; `bwFinalize` (line 1514) reports success with a silently incomplete
  pyramid.
- **Fix:** replace `continue` with `goto done` (rv is still 1 there), matching
  the scalar hard-error propagation.
- **Impact:** triggers only on a genuine read failure while re-reading data this
  same process just wrote; happy-path zoom build is correct.

### [low] pushIntervalsVec self-assigning realloc leak on OOM
- **Where:** `/home/hickey/dev/libBigWig/bwValues.c:584-589` (error path
  597-599).
- **What:** `o->start = realloc(o->start, ...)` (and `->end`, `->value`)
  overwrites the member with NULL on realloc failure without freeing the
  original block; `bwDestroyOverlappingIntervalsVec(o)` then frees only the
  now-NULL member, orphaning the old allocation. The N-float value array makes
  the leaked block N times the scalar case.
- **Fix:** realloc into a temp, assign only on success; free temp on the error
  path. (Mirrors the long-standing upstream scalar `pushIntervals` pattern --
  pre-existing idiom, not a regression.)
- **Impact:** OOM-only, single bounded buffer, no double-free, no correctness
  impact.

## 2. Uncertain items

None. No findings were left unresolved; all three confirmed via code reading.

## 3. Verdict

**The vector format (data + zoom) is sound enough to wire into taffy**
(`depth --per-species` + per-species lift). The encoding, the happy-path zoom
build, and the scalar-vs-vector numeric agreement are correct. All three defects
are confined to error/OOM paths and cannot be hit on a successful build/read.

Recommended before depending on vector zoom *stats* in production (small, local,
non-blocking):
- Land #1 (bwStats.c:618) -- a silent partial coverage stat returned as success
  is the most dangerous of the three for a per-species depth track.
- Land #2 (bwWrite.c:1211 `continue` -> `goto done`) -- one-liner, removes a
  silently-incomplete-pyramid-on-read-error footgun.
- #3 is optional (OOM-only leak).

None block initial integration; #1 and #2 are two near-trivial edits worth
landing in the same change.

### Known perf follow-ups (not bugs; noted for tracking)
- **Post-pass re-read:** `constructZoomLevelsVec` re-reads the just-written data
  blocks (50 MB windows) through the R-tree to build the pyramid -- an extra
  full read pass over the file. Fine for correctness; a candidate optimization
  (accumulate zoom sums in the forward write pass) if zoom-build time dominates.
- **determineZoomLevel > 2 Gb:** zoom-level base sizing needs validation for
  genomes/coordinate spans above 2 Gb (32-bit interim arithmetic risk in the
  level-step computation). Relevant for the 64-bit `BIGWIG64_MAGIC` fork; verify
  before building vector zoom on multi-Gb assemblies.
