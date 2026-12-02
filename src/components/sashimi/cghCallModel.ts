/**
 * A call rebuilt from the junctions its reads show: the junctions found at the call's ends (cghReads.ts) are given to
 * the SV model (svModel.ts: segments A, B, C…, the rebuilt chromosome, the copies each segment should have against
 * the read depth). The depth is the exact coverage of the windows read: where the call's middle was not read, each
 * segment is measured on its part that was (the windows put end to end, the segments' bounds moved with them), so
 * that no base without reads counts as depth 0. Pure; display only: nothing here changes a call.
 */
import type { CoverageRun } from './types';
import { REBUILD_BINS, rebuildJunction, type ReadArc, type ReadsWindowData } from './cghReads';
import { checkDepth, reconstruct, pathText, SV_SPLIT_PRECISION_BP, SV_PAIR_PRECISION_FALLBACK_BP, type DepthCheck, type SvJunction, type SvReconstruction } from './svModel';

type Call = { start: number; end: number; kind: 'gain' | 'loss' };
const keyOf = (a: ReadArc) => `${a.cls}:${a.start}-${a.end}`;

/** a junction offered for the reconstruction */
export interface CallJunction {
  key: string; arc: ReadArc;
  /** both of its ends lie within REBUILD_BINS bins of the call's ends (else one only) */
  both: boolean;
  /** both of its ends lie in the windows read (the model needs the depth on each side of a breakpoint) */
  usable: boolean;
  /** the junction that rebuilds the call (cghReads.rebuildJunction): ticked at first */
  best: boolean;
}

/**
 * The junctions offered for a call: every arc of the windows read (any class) with an end within REBUILD_BINS bins of
 * one of the call's ends. The one that rebuilds the call (its class, both ends near the call's, the best supported)
 * comes first and is the only one ticked at first; then those with both ends near, then by support.
 */
export function callJunctions(c: Call, bin: number, arcs: ReadArc[], wins: { start: number; end: number }[]): CallJunction[] {
  const tol = REBUILD_BINS * bin, s0 = c.start - 1, e0 = c.end;
  const near = (p: number) => Math.abs(p - s0) <= tol || Math.abs(p - e0) <= tol;
  const inWin = (p: number) => wins.some(w => p > w.start && p < w.end);
  const best = rebuildJunction(c, bin, arcs);
  return arcs.filter(a => near(a.start) || near(a.end)).map(a => ({ key: keyOf(a), arc: a, both: near(a.start) && near(a.end), usable: inWin(a.start) && inWin(a.end), best: a === best }))
    .sort((x, y) => Number(y.best) - Number(x.best) || Number(y.both) - Number(x.both) || y.arc.reads + y.arc.pairs - (x.arc.reads + x.arc.pairs) || x.arc.start - y.arc.start);
}

/**
 * The model's junctions of the arcs chosen (svModel's breakends: `tail` keeps the sequence left of a position, `head`
 * the sequence right of it): a deletion-type arc joins tail(start) to head(end); a tandem duplication-type arc
 * tail(end) to head(start); an inversion arc one junction per orientation read (`+/-`: tail–tail, `-/+`: head–head),
 * both assumed when no split read tells (pairs only). Reads: split reads and pairs together; breakpoints placed to
 * 5 bp by split reads, within an insert size by pairs alone. Named J1, J2… along the chromosome.
 */
export function modelJunctions(chrom: string, arcs: ReadArc[], insert: number | null): SvJunction[] {
  const out: Omit<SvJunction, 'id'>[] = [];
  const pairPrecision = insert && insert > 0 ? insert : SV_PAIR_PRECISION_FALLBACK_BP;
  for (const a of arcs) {
    const evidence = [a.reads ? `split ${a.reads}` : '', a.pairs ? `pairs ${a.pairs}` : ''].filter(Boolean).join(' · ');
    const base = { evidence, precision: a.reads ? SV_SPLIT_PRECISION_BP : pairPrecision, key: keyOf(a) }, n = a.reads + a.pairs;
    const pairsOnly = a.reads ? undefined : 'from pairs: breakpoints within an insert size';
    if (a.cls === 'deletion') out.push({ ...base, kind: 'deletion', a: { chrom, pos: a.start, side: 'tail' }, b: { chrom, pos: a.end, side: 'head' }, reads: n, assumed: pairsOnly });
    else if (a.cls === 'duplication') out.push({ ...base, kind: 'duplication', a: { chrom, pos: a.end, side: 'tail' }, b: { chrom, pos: a.start, side: 'head' }, reads: n, assumed: pairsOnly });
    else {
      const pm = a.pm ?? 0, mp = a.mp ?? 0, told = pm > 0 || mp > 0;
      const assumed = told ? undefined : 'orientation not read (no split read): both junctions of a simple inversion assumed';
      // the pairs cannot be told apart by junction: counted with each junction read
      if (pm > 0 || !told) out.push({ ...base, kind: 'inversion', a: { chrom, pos: a.start, side: 'tail' }, b: { chrom, pos: a.end, side: 'tail' }, reads: told ? pm + a.pairs : n, assumed });
      if (mp > 0 || !told) out.push({ ...base, kind: 'inversion', a: { chrom, pos: a.start, side: 'head' }, b: { chrom, pos: a.end, side: 'head' }, reads: told ? mp + a.pairs : n, assumed });
    }
  }
  out.sort((x, y) => Math.min(x.a.pos, x.b.pos) - Math.min(y.a.pos, y.b.pos) || Math.max(x.a.pos, x.b.pos) - Math.max(y.a.pos, y.b.pos) || (x.a.side === 'tail' ? 0 : 1) - (y.a.side === 'tail' ? 0 : 1));
  return out.map((j, i) => ({ ...j, id: `J${i + 1}` }));
}

/** the windows read, sorted and without overlap, clipped to [from, to) */
function tiles(wins: ReadsWindowData[], from: number, to: number): ReadsWindowData[] {
  const out: ReadsWindowData[] = [];
  let at = from;
  for (const w of wins.slice().sort((a, b) => a.start - b.start)) {
    const s = Math.max(w.start, at), e = Math.min(w.end, to);
    if (e > s) { out.push({ ...w, start: s, end: e }); at = e; }
  }
  return out;
}

/**
 * The windows read put end to end: `at(p)` is a position's place in them (a position not read falls on the seam that
 * follows it), `coverage` their runs moved the same way, `read(a, b)` the bases of [a, b) that were read.
 */
export function joinWindows(wins: ReadsWindowData[], from: number, to: number): { at: (p: number) => number; coverage: CoverageRun[]; read: (a: number, b: number) => number; length: number } {
  const ts = tiles(wins, from, to), off: number[] = [];
  let len = 0;
  for (const t of ts) { off.push(len); len += t.end - t.start; }
  const at = (p: number) => { let x = 0; for (const [i, t] of ts.entries()) { if (p <= t.start) return off[i]; x = off[i] + Math.min(p, t.end) - t.start; if (p <= t.end) return x; } return x; };
  const coverage: CoverageRun[] = [];
  for (const [i, t] of ts.entries()) for (const r of t.coverage) {
    const s = Math.max(r.start, t.start), e = Math.min(r.end, t.end);
    if (e > s && r.depth > 0) coverage.push({ start: off[i] + s - t.start, end: off[i] + e - t.start, depth: r.depth });
  }
  coverage.sort((a, b) => a.start - b.start);
  return { at, coverage, read: (a, b) => Math.max(0, at(b) - at(a)), length: len };
}

export interface CallRebuild {
  rec: SvReconstruction; depth: DepthCheck; path: string;
  /** the model's window: from the first base read to the last (0-based half-open) */
  window: { start: number; end: number };
  /** per segment (the model's order): the bases its depth was measured on (those read), of its length */
  read: number[];
  /** the windows read cover the model's window whole */
  whole: boolean;
}

/**
 * The call rebuilt from the junctions chosen, over the stretch read (from the first window's start to the last
 * window's end), and its depth check on the exact coverage of the windows read (svModel.checkDepth, the flanks as the
 * reference level, `flankCopies` copies there). Null when nothing was read or no junction is given.
 */
export function rebuildCall(chrom: string, junctions: SvJunction[], wins: ReadsWindowData[], opts: { zygosity: 'het' | 'hom'; flankCopies: number }): CallRebuild | null {
  if (!wins.length || !junctions.length) return null;
  const window = { start: Math.min(...wins.map(w => w.start)), end: Math.max(...wins.map(w => w.end)) };
  const rec = reconstruct([{ chrom, ...window }], junctions);
  const j = joinWindows(wins, window.start, window.end);
  // the segments on the windows put end to end: same ids (the visits are counted by id), bounds moved
  const moved: SvReconstruction = { ...rec, segs: rec.segs.map(s => ({ ...s, start: j.at(s.start), end: j.at(s.end) })) };
  const d = checkDepth(moved, { name: '', coverage: j.coverage }, [], opts);
  const depth: DepthCheck = { ...d, segments: d.segments.map((x, i) => ({ ...x, seg: rec.segs[i] })) };
  return { rec, depth, path: pathText(rec), window, read: rec.segs.map(s => j.read(s.start, s.end)), whole: j.length >= window.end - window.start };
}

/**
 * The HGVS description the SV browser's search box reads, for the arcs chosen: `chr20:g.10000001_10800000del`, `…dup`,
 * `…inv`; several arcs in the allele form `chr20:g.[…;…]` when they do not overlap. Null (with the reason) otherwise.
 */
export function svBrowserText(chrom: string, arcs: ReadArc[]): { text: string | null; why: string } {
  if (!arcs.length) return { text: null, why: 'no junction chosen' };
  const s = arcs.slice().sort((a, b) => a.start - b.start), word = { deletion: 'del', duplication: 'dup', inversion: 'inv' } as const;
  for (let i = 1; i < s.length; i++) if (s[i].start < s[i - 1].end) return { text: null, why: 'the junctions chosen overlap: one HGVS description cannot hold them (choose one, or pick the arcs in the reads viewer)' };
  const parts = s.map(a => `${a.start + 1}_${a.end}${word[a.cls]}`);
  return { text: `${chrom}:g.${parts.length > 1 ? `[${parts.join(';')}]` : parts[0]}`, why: '' };
}
