/**
 * Reads behind a call: a patient made from an alignment (the CNV screen's read-depth scan) can register a "reads source"
 * for its key; the call view then draws, under the bins, the reads at the call's ends with the arcs that join them
 * (split reads, discordant pairs). A patient from imported files has none and shows nothing more. The module knows the
 * source only through this interface (who registers it reads the file). Evidence for the reviewer: nothing here changes
 * a call, its copies or its ISCN.
 */
import type { CoverageRun, StructuralEvidence } from './types';

export interface ReadsWindowData { start: number; end: number; coverage: CoverageRun[]; structural?: StructuralEvidence }
export interface CghReadsSource {
  /** the alignment's name */
  label: string;
  /** the bins' size (a call's ends are known to ± one bin) */
  bin: number;
  /** at a URL: not loaded by itself, the cost given first */
  remote: boolean;
  /** shallow sequencing (depth counted from the reads): junctions are rarely seen */
  shallow: boolean;
  /** bytes the reads of `bp` bases of this chromosome cost, by the index (an estimate) */
  cost: (chrom: string, bp: number) => number;
  /** coverage and structural evidence of a window (0-based half-open) */
  load: (chrom: string, start: number, end: number, signal: AbortSignal) => Promise<ReadsWindowData>;
  /** leave for the reads viewer, at this locus */
  openInViewer?: (l: { chrom: string; start: number; end: number }, pad: number) => void;
}

const sources = new Map<string, CghReadsSource>(), cache = new Map<string, ReadsWindowData[]>();
export const cghReads = {
  /** the reads source of a patient (its key in the store); what was loaded for a patient of that key is forgotten */
  register(key: string, src: CghReadsSource) { sources.set(key, src); for (const k of [...cache.keys()]) if (k.startsWith(`${key}|`)) cache.delete(k); },
  of: (key: string | undefined | null): CghReadsSource | undefined => (key ? sources.get(key) : undefined),
  /** the windows loaded for a call, kept for the session */
  cached: (key: string, c: Span) => cache.get(`${key}|${c.chrom}:${c.start}-${c.end}`),
  keep(key: string, c: Span, d: ReadsWindowData[]) { cache.set(`${key}|${c.chrom}:${c.start}-${c.end}`, d); },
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

// ---- arcs ----

export type ArcClass = 'deletion' | 'duplication' | 'inversion';
/** one junction seen in the reads: its two ends (0-based half-open), the reads that carry it (split, clipped, CIGAR) and the discordant pairs across it */
export interface ReadArc { cls: ArcClass; start: number; end: number; reads: number; pairs: number }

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
    for (const j of sv.inversions ?? []) put(base, SAME_READS_BP, { cls: 'inversion', start: j.start, end: j.end, reads: j.count, pairs: 0 });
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
