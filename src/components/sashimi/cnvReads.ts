/**
 * Reads behind a call: a patient made from an alignment (the CNV screen's read-depth scan) can register a "reads source"
 * for its key; the call view then draws, under the bins, the reads at the call's ends with the arcs that join them
 * (split reads, discordant pairs). A patient from imported files has none and shows nothing more. The module knows the
 * source only through this interface (who registers it reads the file). Evidence for the reviewer: nothing here changes
 * a call, its copies or its ISCN.
 */
import type { ReactNode } from 'react';
import type { CoverageRun, StructuralEvidence } from './types';

export interface ReadsWindowData { start: number; end: number; coverage: CoverageRun[]; structural?: StructuralEvidence }
export interface CghReadsSource {
  /** the alignment's name */
  label: string;
  /** the bins' size (a call's ends are known to ± one bin) */
  bin: number;
  /** at a URL: not loaded by itself, the bytes to download given first */
  remote: boolean;
  /** shallow sequencing (depth counted from the reads): junctions are rarely seen */
  shallow: boolean;
  /** the index's values are not bytes (a CRAM's index counts slices): the bytes of a stretch come from `cost` only */
  indexNotBytes?: boolean;
  /** bytes the reads of `bp` bases of this chromosome cost, by the index (an estimate) */
  cost: (chrom: string, bp: number) => number;
  /** coverage and structural evidence of a window (0-based half-open) */
  load: (chrom: string, start: number, end: number, signal: AbortSignal) => Promise<ReadsWindowData>;
  /** leave for the reads viewer, at this locus */
  openInViewer?: (l: { chrom: string; start: number; end: number }, pad: number) => void;
  /** the depth of a chromosome by the index alone (no read decoded); null when the index gives none (a .csi) */
  indexDepth?: (chrom: string, signal?: AbortSignal) => Promise<IndexBins | null>;
  /**
   * The reads themselves around a position (0-based `center` ± `half`), drawn by who registered the source with the
   * reads viewer's own display; `mark` (1-based, inclusive) is pinned in it, `id` is unique per panel shown.
   */
  readsPanel?: (p: { id: string; title: string; chrom: string; center: number; half: number; mark: { start: number; end: number } }) => ReactNode;
  /** the SV browser on an HGVS description (its own search box's entry) */
  openInSvBrowser?: (text: string) => void;
  /** copies of the chromosome outside an event at a position: 2, or 1 (a male's X and Y outside the PARs) */
  copiesAt?: (chrom: string, pos: number) => number;
}

const sources = new Map<string, CghReadsSource>(), cache = new Map<string, ReadsWindowData[]>();
export const cghReads = {
  /** the reads source of a patient (its key in the store); what was loaded for a patient of that key is forgotten */
  register(key: string, src: CghReadsSource) { sources.set(key, src); for (const k of [...cache.keys()]) if (k.startsWith(`${key}|`)) cache.delete(k); },
  of: (key: string | undefined | null): CghReadsSource | undefined => (key ? sources.get(key) : undefined),
  /** the windows loaded for a call, kept for the session */
  cached: (key: string, c: Span) => cache.get(`${key}|${c.chrom}:${c.start}-${c.end}`),
  keep(key: string, c: Span, d: ReadsWindowData[]) { cache.set(`${key}|${c.chrom}:${c.start}-${c.end}`, d); },
  /** a patient removed: its source and its windows let go */
  drop(key: string) { sources.delete(key); for (const k of [...cache.keys()]) if (k.startsWith(`${key}|`)) cache.delete(k); },
};

type Span = { chrom: string; start: number; end: number };

// ---- what is loaded ----

/** a call with its margins this long or less is read whole */
export const READS_WHOLE_MAX = 300_000;
/** else each end is read ± 1.5 bins (10 kb at least), in a window READS_END_MAX wide at most */
export const READS_END_MIN_HALF = 10_000, READS_END_MAX = 250_000;
/** two windows this close are read as one: the reader decodes a gap of 100 kb, or of the window's width, anyway */
export const READS_JOIN_GAP = 100_000;

/**
 * The windows read for a call (0-based half-open, within the chromosome). `margin`: the call view's margin each side
 * (CghProbePanel's callMargin). The call ± margin when that is READS_WHOLE_MAX or less; else one window around each
 * end, ± max(1.5 bins, 10 kb), READS_END_MAX wide at most (a call's ends are known to ± one bin: the breakpoint lies
 * in them); joined when they overlap or lie closer than the reader's own gap.
 */
export function readWindows(c: { start: number; end: number }, bin: number, margin: number, chromLen: number): { start: number; end: number }[] {
  const len = chromLen > 0 ? chromLen : Infinity, clamp = (a: number, b: number) => ({ start: Math.max(0, Math.round(a)), end: Math.min(len, Math.round(b)) });
  const s0 = c.start - 1, e0 = c.end;
  if (e0 - s0 + 2 * margin <= READS_WHOLE_MAX) return [clamp(s0 - margin, e0 + margin)];
  const half = Math.min(READS_END_MAX / 2, Math.max(1.5 * bin, READS_END_MIN_HALF));
  const a = clamp(s0 - half, s0 + half), b = clamp(e0 - half, e0 + half);
  if (b.start - a.end <= Math.max(READS_JOIN_GAP, b.end - b.start)) return [{ start: a.start, end: b.end }];
  return [a, b];
}

// ---- the depth by the index, and reading the whole call ----

/** a chromosome's depth by the index: a value per bp (bytes of reads) for each bin of `bin` bp from 0 */
export interface IndexBins { bin: number; v: ArrayLike<number> }

/** the compressed bytes of the reads of [start, end) by the index (its bins' values over the stretch), and a BGZF block at each end */
export function indexBytes(idx: IndexBins, start: number, end: number): number {
  let t = 0;
  for (let b = Math.max(0, Math.floor(start / idx.bin)); b < idx.v.length && b * idx.bin < end; b++) {
    const o = Math.min(end, (b + 1) * idx.bin) - Math.max(start, b * idx.bin);
    if (o > 0) t += (idx.v[b] || 0) * o;
  }
  return t + 2 * 65536;
}

/** the mean depth of [start, end) from coverage runs (bases no run covers count 0) */
export function meanOfRuns(runs: CoverageRun[], start: number, end: number): number {
  let lo = 0, hi = runs.length, t = 0;
  while (lo < hi) { const m = (lo + hi) >> 1; if (runs[m].end <= start) lo = m + 1; else hi = m; }
  for (let i = lo; i < runs.length && runs[i].start < end; i++) { const o = Math.min(runs[i].end, end) - Math.max(runs[i].start, start); if (o > 0) t += runs[i].depth * o; }
  return end > start ? t / (end - start) : 0;
}

/**
 * The depth (×) one unit of the index is worth, calibrated on the windows read: over the bases read, the mean exact
 * depth divided by the mean index value (each index bin counted for its bases read; bins without a value left out).
 * Null when nothing was read or the index is empty there: the index depth is then drawn on its own scale, without a
 * × value.
 */
export function indexScale(idx: IndexBins, wins: ReadsWindowData[]): { scale: number; bins: number } | null {
  let exact = 0, index = 0, bins = 0;
  for (const w of wins) for (let b = Math.max(0, Math.floor(w.start / idx.bin)); b * idx.bin < w.end && b < idx.v.length; b++) {
    const v = idx.v[b] || 0, s = Math.max(w.start, b * idx.bin), e = Math.min(w.end, (b + 1) * idx.bin);
    if (!(v > 0) || e <= s) continue;
    exact += meanOfRuns(w.coverage, s, e) * (e - s); index += v * (e - s); bins++;
  }
  return bins && index > 0 && exact > 0 ? { scale: exact / index, bins } : null;
}

/** "Load all reads": the call with this much on each side at most (the call view's margin when smaller) */
export const LOAD_ALL_MARGIN_MAX = 250_000;
/** ... offered up to this many bytes of reads by the index, and this many bases (the reader's largest window) */
export const LOAD_ALL_MAX_BYTES = 250e6, LOAD_ALL_MAX_BP = 5_000_000;
/** the window "Load all reads" reads: the call ± min(margin, LOAD_ALL_MARGIN_MAX), within the chromosome (0-based half-open) */
export function loadAllWindow(c: { start: number; end: number }, margin: number, chromLen: number): { start: number; end: number } {
  const m = Math.min(margin, LOAD_ALL_MARGIN_MAX), len = chromLen > 0 ? chromLen : Infinity;
  return { start: Math.max(0, Math.round(c.start - 1 - m)), end: Math.min(len, Math.round(c.end + m)) };
}
/** whether the whole call may be read: its window's bases and its bytes by the index (null: no estimate) against the limits; else why not */
export function loadAllRule(bp: number, bytes: number | null): { ok: boolean; why: string } {
  if (bp > LOAD_ALL_MAX_BP) return { ok: false, why: `${bpText(bp)} to read: over the reader's limit of ${bpText(LOAD_ALL_MAX_BP)} in one window` };
  if (bytes != null && bytes > LOAD_ALL_MAX_BYTES) return { ok: false, why: `≈ ${mbText(bytes)} of reads by the index: over the limit of ${mbText(LOAD_ALL_MAX_BYTES)}` };
  return { ok: true, why: '' };
}
/** whether the windows read cover the call whole */
export const coversCall = (c: { start: number; end: number }, wins: { start: number; end: number }[]) => wins.some(w => w.start <= c.start - 1 && w.end >= c.end);
export const mbText = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : b >= 1e6 ? `${Math.round(b / 1e6)} MB` : '< 1 MB');

// ---- arcs ----

export type ArcClass = 'deletion' | 'duplication' | 'inversion';
/** one junction seen in the reads: its two ends (0-based half-open), the reads that carry it (split, clipped, CIGAR) and the discordant pairs across it */
export interface ReadArc { cls: ArcClass; start: number; end: number; reads: number; pairs: number;
  /** an inversion's split reads by junction: leaving the + strand (`+/-`: the left junction) and the − strand (`-/+`: the right one) */ pm?: number; mp?: number }

/** arcs shorter than this are left out (deletions of a few hundred bases inside reads: not what a bin-wide call is) */
export const ARC_MIN_BP = 1000;
/** two windows give the same junction twice (each sees one end): same class, both ends this close */
const SAME_READS_BP = 100, SAME_PAIRS_BP = 1000;

/**
 * The junctions of the windows read, one per event: deletion-type (CIGAR deletions, split reads going on further),
 * duplication-type (split reads going back), inversions, and the discordant pairs by class. The same junction read
 * from both windows counts once (the larger count); pairs whose ends lie within `SAME_PAIRS_BP` (or three median
 * inserts) of a junction of their class are counted with it. Kept from `minSupport` reads and pairs together.
 */
export function arcsOfEvidence(parts: (StructuralEvidence | undefined)[], minSupport: number): ReadArc[] {
  const base: ReadArc[] = [], pairs: ReadArc[] = [];
  let insert = 0;
  const put = (list: ReadArc[], tol: number, a: ReadArc) => {
    if (a.end - a.start < ARC_MIN_BP) return;
    const same = list.find(x => x.cls === a.cls && Math.abs(x.start - a.start) <= tol && Math.abs(x.end - a.end) <= tol);
    if (!same) { list.push(a); return; }
    if (a.reads + a.pairs > same.reads + same.pairs) Object.assign(same, a);
  };
  for (const sv of parts) {
    if (!sv) continue;
    insert = Math.max(insert, sv.insertMedian ?? 0);
    for (const j of [...sv.deletions, ...sv.splits]) put(base, SAME_READS_BP, { cls: 'deletion', start: j.start, end: j.end, reads: j.count, pairs: 0 });
    for (const j of sv.duplications ?? []) put(base, SAME_READS_BP, { cls: 'duplication', start: j.start, end: j.end, reads: j.count, pairs: 0 });
    for (const j of sv.inversions ?? []) put(base, SAME_READS_BP, { cls: 'inversion', start: j.start, end: j.end, reads: j.count, pairs: 0, pm: j.sources?.['+/-'] ?? 0, mp: j.sources?.['-/+'] ?? 0 });
    for (const j of sv.discordant) put(pairs, SAME_PAIRS_BP, { cls: j.kind ?? 'deletion', start: j.start, end: j.end, reads: 0, pairs: j.count });
  }
  const near = Math.max(SAME_PAIRS_BP, 3 * insert);
  const out = base.map(a => ({ ...a }));
  for (const p of pairs) {
    const host = out.filter(a => a.cls === p.cls && Math.abs(a.start - p.start) <= near && Math.abs(a.end - p.end) <= near).sort((x, y) => y.reads - x.reads)[0];
    if (host) host.pairs += p.pairs; else out.push({ ...p });
  }
  return out.filter(a => a.reads + a.pairs >= minSupport).sort((a, b) => a.start - b.start || a.end - b.end);
}

/** how far from each end of a call a junction may lie to be the call's, in bins */
export const REBUILD_BINS = 1.5;
/**
 * The junction that rebuilds a call: among the arcs of the call's class (loss: deletion-type; gain: tandem
 * duplication-type) whose two ends each lie within REBUILD_BINS bins of the call's, the best supported (reads and
 * pairs together; then the one with reads, placed to the base; then the closest). Null when none.
 */
export function rebuildJunction(c: { start: number; end: number; kind: 'gain' | 'loss' }, bin: number, arcs: ReadArc[]): ReadArc | null {
  const cls: ArcClass = c.kind === 'loss' ? 'deletion' : 'duplication', tol = REBUILD_BINS * bin, s0 = c.start - 1, e0 = c.end;
  const dist = (a: ReadArc) => Math.abs(a.start - s0) + Math.abs(a.end - e0);
  const ok = arcs.filter(a => a.cls === cls && Math.abs(a.start - s0) <= tol && Math.abs(a.end - e0) <= tol);
  ok.sort((a, b) => b.reads + b.pairs - (a.reads + a.pairs) || (b.reads > 0 ? 1 : 0) - (a.reads > 0 ? 1 : 0) || dist(a) - dist(b));
  return ok[0] ?? null;
}

/**
 * When no junction rebuilds the call: the best supported junction of its class with one end within REBUILD_BINS bins of
 * one of the call's ends (the other end further off: a call cut short by its bins, or another event). Named, not used.
 */
export function nearJunction(c: { start: number; end: number; kind: 'gain' | 'loss' }, bin: number, arcs: ReadArc[]): ReadArc | null {
  const cls: ArcClass = c.kind === 'loss' ? 'deletion' : 'duplication', tol = REBUILD_BINS * bin, s0 = c.start - 1, e0 = c.end;
  const ok = arcs.filter(a => a.cls === cls && (Math.abs(a.start - s0) <= tol) !== (Math.abs(a.end - e0) <= tol));
  ok.sort((a, b) => b.reads + b.pairs - (a.reads + a.pairs));
  return ok[0] ?? null;
}

export const bpText = (bp: number) => (bp >= 1e6 ? `${(bp / 1e6).toFixed(2)} Mb` : bp >= 1e4 ? `${(bp / 1e3).toFixed(0)} kb` : bp >= 1e3 ? `${(bp / 1e3).toFixed(1)} kb` : `${bp} bp`);
/** "chr21:20,000,001-20,800,000" of an arc (1-based, inclusive) */
export const arcLocus = (chrom: string, a: { start: number; end: number }, sep = ',') =>
  `${chrom}:${sep ? (a.start + 1).toLocaleString('en-US') : a.start + 1}-${sep ? a.end.toLocaleString('en-US') : a.end}`;
/** "12 split reads, 9 pairs" */
export const supportText = (a: ReadArc) => [a.reads ? `${fmt(a.reads)} split read${a.reads === 1 ? '' : 's'}` : '', a.pairs ? `${fmt(a.pairs)} pair${a.pairs === 1 ? '' : 's'}` : ''].filter(Boolean).join(', ');
const fmt = (n: number) => (Number.isInteger(n) ? String(n) : n.toFixed(0));
