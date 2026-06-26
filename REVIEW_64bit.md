# Adversarial Review: libBigWig 64-bit Fork

Scope: correctness of the 64-bit coordinate widening in the bigWig read/write/stats
paths. 24 raw findings deduplicated to 10 distinct bugs below. The recurring theme:
the data-block header was widened 24→32 bytes and several field types were widened
to `uint64_t`, but a handful of writer/alloc sites were never migrated, producing
silent truncation, record-stride desync, and one read-path heap overflow.

## 1. Prioritized confirmed bugs

### BLOCKING

**B1. `bwReadChromList`: chrom-length array under-allocated → heap overflow on read**
- `bwRead.c:260` allocates `calloc(itemCount, sizeof(uint32_t))` (4 B/elem), but
  `cl->len` is `uint64_t*` (`bigWig.h:165`) and `readChromLeaf` writes 8 B/elem at
  `bwRead.c:196`. Half-size buffer, `uint64_t`-indexed writes land OOB.
- Triggers on essentially every multi-chromosome bigWig **read** (and a 1-chrom file
  overflows by 4 B). This is the highest-impact bug: it is on the normal read path,
  not an opt-in writer.
- Fix: `bwRead.c:260` → `calloc(itemCount, sizeof(uint64_t))`.

**B2. varStep (type 2) writers emit 8-byte records; reader/flusher expect 12**
- `bwAddIntervalSpans` (`bwWrite.c:488-491`) and `bwAppendIntervalSpans`
  (`bwWrite.c:512-515`) write `start` via `sizeof(uint32_t)`@0, `value`@+4,
  `wb->l += 8`, guard `+8`. The reader decodes `start` u64@0, `value`@8, stride 12
  (`bwValues.c:450-454`) and `flushBuffer` counts `nItems = (wb->l-32)/12`
  (`bwWrite.c:335`).
- Truncates `start` >4 GB, misaligns every record after the first, undercounts
  nItems. Any bigWig written through the varStep/span API is corrupt.
- Fix (both functions): write `start` `sizeof(uint64_t)`@0, `value`@+8,
  `wb->l += 12`; change room checks `+8`→`+12`.

**B3. bedGraph append (type 1) writer emits 12-byte records; reader/flusher expect 20**
- `bwAppendIntervals` (`bwWrite.c:445-457`) writes `start` u32@0, `end` u32@4,
  `value`@8, `wb->l += 12`, guard `+12`. The sibling `bwAddIntervals`
  (`bwWrite.c:405-409,421-430`), the flusher `nItems = (wb->l-32)/20`
  (`bwWrite.c:332`), and the reader (`bwValues.c:444-448`, stride 20) all use
  `start` u64@0, `end` u64@8, `value`@16, stride 20.
- Appends into the same shared ltype==1 block, so its 12-B records are read back at
  20-B stride: truncated coords, wrong field offsets, nItems corruption.
- Reachable: `test/exampleWrite.c:47` calls it right after `bwAddIntervals`.
- Fix: write u64@0 / u64@8 / float@16, `wb->l += 20`, room check `+12`→`+20`.

**B4. fixedStep (type 3) `wb->end` arithmetic uses stale 24-byte header**
- `bwAddIntervalSpanSteps` and `bwAppendIntervalSpanSteps`:
  - Mid-flush `bwWrite.c:542,565`: `wb->end = wb->start + ((wb->l-24)>>2)*step`
    overcounts by 2 items → end inflated by `2*step`.
  - Final `bwWrite.c:550,573`: `wb->end = wb->start + (wb->l>>2)*step` omits the
    header subtraction entirely → overcounts by 8 items → end inflated by `8*step`.
- The fork's header is 32 B; flusher uses `nItems=(wb->l-32)/4` (`bwWrite.c:338`).
  Inflated `wb->end` is written to the block header (`bwWrite.c:324`), fed to the
  R-tree via `addIndexEntry` (`bwWrite.c:357`), and reused as the next block's
  `wb->start` (`bwWrite.c:544,567`) so the error accumulates. Read path trusts both
  (`bwValues.c:152/172/241/317`). Corrupts on-disk coordinates and the spatial index
  for every multi-block fixedStep track; can push `end` past chrom boundary.
- Classed blocking by some reviewers, high by others (records themselves still
  decode; only index bounds / reported ends are wrong). Treated as blocking here
  because it corrupts the on-disk R-tree.
- Fix: use `(wb->l-32)>>2` in all four sites (542, 550, 565, 573).

### HIGH

**H1. `makeZoomLevels`: chrom length truncated into `uint32_t maxZoom`**
- `bwWrite.c:840` `maxZoom = fp->cl->len[i]` truncates a `uint64_t` length
  (`bigWig.h:165`) to 32 bits; the cap/break at `:842/:845` then use the garbage
  value, breaking the zoom pyramid for any chrom >2^32 (and yielding 0 levels when
  the length is a multiple of 2^32). Author handled the analogous case correctly at
  `:871`, confirming intent.
- Not a crash; degrades the overview index used by viewers. Squarely on the 64-bit
  feature line.
- Fix: widen `maxZoom`/`zoom` to `uint64_t` (or compute the cap in u64).

**H2. `bwGetValues`: `includeNA=1` path heap overflow + `includeNA=0` truncation**
- `bwValues.c:720` `output->l = end-start` truncates u64 into the `uint32_t` field
  `bwOverlappingIntervals_t.l` (`bigWig.h:226`); `malloc(output->l*sizeof(float))`
  then under-allocates, while the fill loop indexes `output->value[j-start]` with
  `j` a full u64 (`:727`) → OOB heap write. The `includeNA=0` path (`n` u32 at
  `:711`, accumulated at `:735`) wraps silently → wrong/incomplete count (no
  overflow there, since malloc and fill use the same wrapped `n`).
- Requires a single query >4 Gbp — uncommon but exactly the case the fork exists for.
- Fix: widen `n` and the struct fields `l`/`m` to `uint64_t`.

**H3. `blockSum` returns NaN when accumulated sum is exactly 0.0**
- `bwStats.c:397` guards `if(o == 0.0) return NaN`, conflating "no data" with
  "data sums to 0". The full path `intSum` returns 0.0 for the same query
  (`bwStats.c:420`); the dispatcher routes large bins to the zoom path
  (`bwStats.c:533`), so a depth/coverage bigWig's uncovered bins (nBases>0, sum=0)
  silently return NaN from zoom but 0.0 from full. Sibling `blockMean` correctly
  guards on `coverage` (`:159`), proving this is a bug.
- Directly relevant to the taffy depth/coverage use case.
- Fix: guard on accumulated coverage/nBases (like `blockMean`), not on the sum `o`.

**H4. `getScalar` branch-1 overestimates overlap fraction (up to 2x)**
- `bwStats.c:52-53` returns `(b_end - i_start)/(b_end - b_start)` without capping the
  numerator at `i_end`. When a zoom record fully spans the query bin the fraction is
  inflated. Example `[10,20)` over block `[5,25)` → 0.75 vs correct 0.5. Feeds
  `blockSum` (`:392`, `o += sum*scalar`) and `blockCoverage` (`:346`,
  `o += nBases*scalar`), inflating both; mean/dev self-cancel. Inherited from
  upstream but newly impactful via the fork's sum() path.
- `determineZoomLevel` halves basesPerBin so the fully-spanning case is uncommon but
  reachable with large nBins / narrow bins.
- Fix: `if(b_end > i_start) rv = ((double)((b_end < i_end ? b_end : i_end) -
  i_start))/(b_end - b_start);`

### MEDIUM

**M1. Zoom pyramid sum/sumsq under-count the terminal record of every buffer chain**
- `updateInterval` writes ZSUM/ZSQ (offsets 32/36) only in the non-overlap branch for
  the just-completed record (`bwWrite.c:967-968`); the new-entry block
  (`:981-991`) accumulates but never flushes. The last record per buffer chain has no
  successor, so its ZSUM/ZSQ stay calloc'd 0.0; `constructZoomLevels` frees without a
  final flush (`:1052-1077`); rollover resets `*sum=0` without flushing (`:1022`).
  Read path consumes these (`bwStats.c:107-108,392,201-202`).
- Inherited from upstream; bounded under-count (~0.06% scale), wrong-value not crash;
  affects only queries hitting a terminal bin. min/max unaffected.
- Fix: flush ZSUM/ZSQ for the final record in `constructZoomLevels` and at rollover.

### LOW

**L1. R-tree header bounding box `baseStart`/`baseEnd` written as u32**
- `bwWrite.c:775,777` and `:1167,1169` write these as `sizeof(uint32_t)` though they
  are `uint64_t` in memory (`bwValues.h:25/27/43/45`) and the per-child entries are
  correctly u64 (`bwWrite.c:793/795,1186/1188`). Global box `endPos` truncated for
  chroms >4 Gbp.
- Latent only: the reader also reads them as u32 (`bwValues.c:43/45`) so the file
  round-trips and stays aligned, and the header value is never used in queries (all
  overlap decisions use the per-node u64 child arrays). Wrong value in a redundant,
  query-unused field.
- Fix: write both as `sizeof(uint64_t)` (and read as u64) for forward correctness.

## 2. Uncertain items

None. The reviewers returned an empty UNCERTAIN set; all 24 raw findings resolved to
confirmed bugs.

## 3. Overall verdict

**Not sound enough to wire into taffy as-is. Fix B1-B4 (blocking) plus H1-H3 first.**

- **B1** alone is disqualifying: it is a guaranteed heap overflow on the normal
  multi-chromosome **read** path, so even consuming third-party bigWigs is unsafe.
  One-line fix.
- **B2/B3/B4** silently corrupt the write paths (varStep, bedGraph-append, fixedStep
  index). Which ones matter depends on how taffy writes bigWigs: if the depth/tui
  pipeline uses `bwAddIntervals` (bedGraph, correctly migrated), the main write path
  is sound, but any use of the varStep/span or append APIs produces corrupt output
  with no error signal. All are mechanical fixes.
- **H1/H2** are the actual 64-bit feature line (>2^32 chroms, >4 Gbp queries) — the
  reason the fork exists — and must be fixed before claiming large-coordinate
  support; H2 includes a heap overflow.
- **H3** directly affects the coverage/depth bigWig use case (zoom sum/mean returns
  NaN for zero-valued bins) and will surface as wrong stats at browser zoom-out.
- **H4/M1/L1** are real but bounded; fix opportunistically (H4 and M1 produce wrong
  stats; L1 is a latent forward-compat issue).

Recommendation: land the B1-B4 + H1-H3 fixes (all small, localized to `bwRead.c`/
`bwWrite.c`/`bwStats.c`/`bwValues.c`), add a round-trip write/read test over a
>4 Gbp coordinate and a multi-chrom file, then wire into taffy.
