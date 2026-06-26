# 64-bit vector bigWig format (option D, phase 2)

A second extension of this fork: **N-float vector values per interval**, to serve
per-species coverage (~577 species) from one queryable, zoomable store. Builds on
the 64-bit coordinate format (`BIGWIG64_MAGIC`); scalar and vector files are told
apart by magic. Semantics (covered-counts, SUM aggregation, full-span denominator)
follow `~/dev/taffy/docs/universal_per_species_coverage_design.md`.

## Magic + vector width
- **`BIGWIG64VEC_MAGIC = 0x888FFC65`** (new). `BIGWIG64_MAGIC = 0x888FFC64` stays
  for scalar; `BIGWIG_MAGIC` (32-bit) is still rejected.
- **N** (vector width = #components/species): stored in the header `fieldCount`
  (uint16, unused by bigWig). `1 <= N <= 65535`. The reader loads N from the
  header; **every** data and zoom record in the file has exactly N components.
- `bwHdrRead`: accept `BIGWIG64VEC_MAGIC`; load N from `fieldCount`; set a vector
  flag. Scalar gating (reject `BIGWIG_MAGIC`) unchanged.

## Data record (bedGraph type 1 ONLY — vectors are sparse bedGraph)
- `start` u64 @0, `end` u64 @8, then **N x f32** @16. Stride = **16 + 4N** bytes.
- **N=1 is byte-identical to the scalar 64-bit bedGraph record (20B): the scalar
  format IS the N=1 vector.** The packer/decoder generalize on N; nItems =
  `(blockBytes - 32) / (16 + 4N)`.
- The 32B data-block header is unchanged (stride derives from N in the file
  header). varStep/fixedStep are NOT supported for vectors (only type 1).

## Zoom-summary record (per zoom bin)
- `chromId` u32 @0, `start` u64 @4, `end` u64 @12, `nBases` u32 @20, then
  **N x f32 (per-component SUM)** @24. Size = **24 + 4N** bytes.
- Reduction = per-component SUM: a zoom bin's component-c value =
  `sum over the bin's intervals of (value_c * overlap_bases)`. `nBases` = covered
  base count (shared; for an optional mean).
- **min/max/sumsq are deliberately NOT stored** (coverage needs sum/mean only) —
  the divergence from the scalar 40B zoom record. Keeps the vector zoom at
  `24 + 4N` (~2.3 KB/bin at N=577) instead of `24 + 16N`.

## API (additions; the scalar API is unchanged)
- Header: `int bwCreateHdrVec(bigWigFile_t *fp, int32_t maxZooms, uint32_t N)` —
  like `bwCreateHdr` but marks the file vector + sets N (so `bwWriteHdr` writes
  `BIGWIG64VEC_MAGIC` + `fieldCount=N`).
- Write: `int bwAddIntervalsVec(fp, const char* const* chrom, const uint64_t *start,
  const uint64_t *end, const float *values, uint32_t n)` — `values` is n*N
  flattened (interval i, component c at `values[i*N + c]`). `bwAppendIntervalsVec`
  likewise. Intervals must be sorted, non-overlapping (same as scalar).
- Read: `bwOverlappingIntervalsVec_t *bwGetOverlappingIntervalsVec(fp, const char
  *chrom, uint64_t start, uint64_t end)` -> `{uint64_t l; uint64_t *start, *end;
  float *value /* l*N flattened */; uint32_t N;}` + a destructor.
- Stats: `int bwStatsVec(fp, const char *chrom, uint64_t start, uint64_t end,
  uint32_t nBins, enum bwStatsType type, double *out)` — `out` is nBins*N (bin b,
  component c at `out[b*N + c]`). `type` in {`sum`, `mean`}. Uses the zoom
  per-component sums, falling back to the data level when no zoom applies.

## Coverage semantics (taffy per-species)
- `value_c` = per-base covered-COUNT for species c at that universal column
  (0, 1, or >1 for paralogs) — store COUNTS, not fractions.
- Zoom-out coverage fraction for species c over a window =
  `(sum value_c over the window, from bwStatsVec sum) / (FULL window span)`.
  The denominator is the full span (bin geometry), **NOT** `nBases` — correct
  under zero-suppression (uncovered columns omitted).

## v1 scope decisions
- **DENSE** (N floats per record, including zeros). A column present in only
  ~10-100 of 577 species makes most components 0, so dense is ~2x wasteful at the
  1kb-bin union level. Sparse (index+value pairs / variable-length records) is a
  FUTURE optimization, taken only if the 577-wide dense size (~150-170 GB for the
  full axis) proves prohibitive. Correct-first.
- **sum/mean only** at zoom (no min/max/dev for vectors).
- Reuse the existing 64-bit R-tree index + block machinery unchanged; only the
  record payload width and the zoom-record layout change.

## Gate: `test/test64_vec.c`
Write a vector bigWig (N=3, chrom `uni0` size 50e9) with intervals at >2^32
positions and known per-component values; enable zoom; then assert:
1. `bwGetOverlappingIntervalsVec` round-trips every per-component value + coord exactly;
2. `bwStatsVec(sum)` over a FINE range (data level) = the expected per-component sums;
3. `bwStatsVec(sum)` over a COARSE range (forces a zoom level) = the per-component
   sums, and an uncovered coarse bin returns 0 (not NaN);
4. a multi-level (twig) tree case (many intervals) like `test64_deep`.
And the scalar `test64` / `test64_deep` / `test64_multi` MUST still PASS (the N=1
path is unchanged).
