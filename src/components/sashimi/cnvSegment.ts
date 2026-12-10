/**
 * Copy-number events detected from a sample's probes, a second opinion beside the file's calls. Segmentation: Circular
 * Binary Segmentation (Olshen AB et al., Biostatistics 2004;5:557-72; DNAcopy), with a fixed threshold on the statistic
 * instead of its permutation p-value (no permutations: under a second for 60k probes), the noise taken once per
 * sample. Segments are then called by their mean log ratio and number of probes; adjacent same-direction ones merged.
 * Pure: no React, no store (unit-tested on invented data, scripts/cnv-probe-fixture.mjs).
 */
import type { CghProbeChrom, CghProbes } from './cnvProbes';
import { parOf } from './cnvMosaic';
import type { GenomeBuild } from '../../standalone/ensembl';

export interface SegOpts {
  /** fewest probes of an event */
  minProbes: number;
  /** smallest |mean log ratio| of an event */
  minLr: number;
  /** the split threshold: the segment-vs-rest difference in noise units (higher: fewer, surer segments) */
  t: number;
  /** "Include chromosome Y regardless of declared sex" (off by default): chrY segmented for a patient not declared male too, its events listed without any copy-number or mosaic estimate */
  includeY?: boolean;
}
/** sensitivity → split threshold. 8 calibrated locally on real arrays against ADM-2 calls (ARRAY-CGH.md) */
export const SENSITIVITY = { high: 6, normal: 8, low: 10 } as const;
export type Sensitivity = keyof typeof SENSITIVITY;
export const SEG_DEFAULTS: SegOpts = { minProbes: 3, minLr: 0.25, t: SENSITIVITY.normal, includeY: false };
export const INCLUDE_Y_LABEL = 'Include chromosome Y regardless of declared sex';

/** a segment: probes i0..i1 of the chromosome (indices into its arrays, NaN ones inside not counted) */
export interface ProbeSeg { chrom: string; i0: number; i1: number; start: number; end: number; n: number; mean: number }
export interface ProbeEvent extends ProbeSeg { kind: 'gain' | 'loss'; /** read outside the standard model (chrY, patient not declared male): no copy-number / mosaic estimate */ noEst?: boolean }
/**
 * How the segmentation ended: `completed` (every chromosome meant to be read was; an empty list of events then means no
 * event), `partial` (a chromosome failed: named in `excluded`), `notPerformed` (nothing could be segmented: no noise
 * estimate; `reason`), `failed` (an error: kept by the store, cnvStore.ts `probeErrors`). Only `completed` allows a
 * "no event" conclusion.
 */
export type SegStatus = 'completed' | 'partial' | 'notPerformed' | 'failed';
export interface ProbeCalls { sigma: number; segs: Map<string, ProbeSeg[]>; events: ProbeEvent[]; ms: number;
  status: SegStatus; reason?: string;
  /** the chromosomes segmented, and those left out with the reason (chrY of a patient not said male, no probe with a value, an error) */
  analysed: string[]; excluded: { chrom: string; why: string; failed?: boolean }[];
  /** chrY read although the patient is not declared male (the setting): its events are not interpretable with the standard model */
  yForced?: boolean }
/** the coverage of an analysis in words: `24 chromosomes analysed` / `23 chromosomes analysed; not analysed: chrY (…)` */
export const coverageText = (r: Pick<ProbeCalls, 'analysed' | 'excluded' | 'yForced'>) =>
  `${r.analysed.length} chromosome${r.analysed.length === 1 ? '' : 's'} analysed${r.excluded.length ? `; not analysed: ${r.excluded.map(x => `${x.chrom} (${x.why})`).join(', ')}` : ''}${r.yForced ? '; chrY included regardless of the declared sex: its events are not interpretable with the standard model (no copy number, no mosaic estimate)' : ''}`;

/**
 * The noise per probe, robust to the events and to slow waves: MAD of consecutive differences / √2.
 * Assumptions, stated: the estimator is 1.4826 × median(|d|) / √2 with d the differences between consecutive valued
 * probes. (1) It takes the median of |d|, not of |d − median(d)| (the strictly centred MAD): the two agree when the
 * differences are centred near zero, which holds for consecutive probes of a profile (an event shifts only the two
 * differences at its ends). (2) 1.4826 = 1 / Φ⁻¹(0.75) makes the MAD an estimate of the standard deviation for
 * Gaussian errors. (3) The division by √2 takes the errors of two consecutive probes as independent with the same
 * variance (Var(d) = 2σ²); correlated neighbours (waves) make it under-estimate σ a little. Not changed: no defect shown.
 */
export function noiseOf(byChrom: Map<string, CghProbeChrom>): number {
  const d: number[] = [];
  for (const { lr } of byChrom.values()) {
    let prev = NaN;
    for (let i = 0; i < lr.length; i++) { const v = lr[i]; if (Number.isNaN(v)) continue; if (!Number.isNaN(prev)) d.push(Math.abs(v - prev)); prev = v; }
  }
  if (!d.length) return NaN;
  d.sort((a, b) => a - b);
  return (d[d.length >> 1] * 1.4826) / Math.SQRT2;
}

/** stretches up to this many probes get the exact O(n²) arc search (a 60k array's largest chromosome has under 8,000) */
export const EXACT_MAX = 10000;
/** a longer stretch is searched on this many blocks first (block sums), then exactly around the best block arc */
const COARSE = 2500;

/** the best arc (i, j] of x[l, l + n) over i in [i0, i1], j in [j0, j1] (0 < j - i < n, j - i ≤ kmax), its |Z| */
function bestArc(S: Float64Array, n: number, m: number, w: Float64Array, i0: number, i1: number, j0: number, j1: number, step: number, kmax = n) {
  let best = 0, bi = 0, bj = 0;
  for (let i = i0; i <= i1; i += step) {
    const si = S[i];
    for (let j = Math.max(i + 1, j0); j <= j1; j += step) {
      const k = j - i; if (k >= n || k > kmax) break;
      const z = Math.abs(S[j] - si - k * m) * w[k];
      if (z > best) { best = z; bi = i; bj = j; }
    }
  }
  return { best, bi, bj };
}

/**
 * CBS of x[l, r): the arc (i, j] whose mean differs most from the rest, as Z = (S_j - S_i - k·T/n)·√(n / (k(n-k))) / σ
 * (k = j - i); split there when |Z| ≥ t, and recurse on the up-to-three pieces. Returns the breakpoints. A stretch
 * longer than EXACT_MAX (arrays of 180k probes and more) is searched in two passes, as DNAcopy's hybrid does in its way:
 * the arcs between block edges first (COARSE blocks), then every arc whose ends lie within a block of the best one's,
 * and every arc of up to two blocks (2b probes) exactly, so O(COARSE² + b² + n·b) instead of O(n²): a short event inside
 * one block, diluted in the block sums, is still found; a stretch up to EXACT_MAX is searched exactly, as before.
 */
function cbs(x: Float64Array, l: number, r: number, sigma: number, t: number, out: number[]) {
  const n = r - l;
  if (n >= 2) {
    const S = new Float64Array(n + 1);
    for (let i = 0; i < n; i++) S[i + 1] = S[i] + x[l + i];
    const T = S[n], w = new Float64Array(n);
    for (let k = 1; k < n; k++) w[k] = Math.sqrt(n / (k * (n - k))) / sigma;
    const m = T / n;
    let a: { best: number; bi: number; bj: number };
    if (n <= EXACT_MAX) a = bestArc(S, n, m, w, 0, n - 1, 1, n, 1);
    else {
      const b = Math.ceil(n / COARSE), c = bestArc(S, n, m, w, 0, n - 1, b, n, b);
      a = bestArc(S, n, m, w, Math.max(0, c.bi - b), Math.min(n - 1, c.bi + b), Math.max(1, c.bj - b), Math.min(n, c.bj + b), 1);
      // the ends of the stretch (one breakpoint) searched exactly too: O(n); and every short arc (up to two blocks),
      // which the block sums dilute (a 5-probe loss in a 32-probe block): O(n·2b)
      for (const e of [bestArc(S, n, m, w, 0, 0, 1, n, 1), bestArc(S, n, m, w, 0, n - 1, n, n, 1), bestArc(S, n, m, w, 0, n - 1, 1, n, 1, 2 * b)]) if (e.best > a.best) a = e;
    }
    const { best, bi, bj } = a;
    if (best >= t) {
      const cuts = [0, bi, bj, n].filter((v, q, a) => q === 0 || v !== a[q - 1]);
      for (let q = 0; q + 1 < cuts.length; q++) {
        cbs(x, l + cuts[q], l + cuts[q + 1], sigma, t, out);
        if (q + 2 < cuts.length) out.push(l + cuts[q + 1]);
      }
      return;
    }
  }
}

/** one chromosome's segments (NaN probes skipped) */
export function segmentChrom(chrom: string, p: CghProbeChrom, sigma: number, t: number): ProbeSeg[] {
  const idx: number[] = [];
  for (let i = 0; i < p.lr.length; i++) if (!Number.isNaN(p.lr[i])) idx.push(i);
  if (!idx.length) return [];
  const x = Float64Array.from(idx, i => p.lr[i]), cuts: number[] = [];
  cbs(x, 0, x.length, sigma, t, cuts);
  const bounds = [0, ...cuts.sort((a, b) => a - b), x.length], segs: ProbeSeg[] = [];
  for (let q = 0; q + 1 < bounds.length; q++) {
    const a = bounds[q], b = bounds[q + 1];
    let s = 0; for (let i = a; i < b; i++) s += x[i];
    const i0 = idx[a], i1 = idx[b - 1];
    segs.push({ chrom, i0, i1, start: p.start[i0], end: p.end[i1], n: b - a, mean: s / (b - a) });
  }
  return segs;
}

/** the events of a chromosome's segments: adjacent ones of the same direction merged, then kept by size and mean */
export function callSegs(segs: ProbeSeg[], o: SegOpts): ProbeEvent[] {
  const dirOf = (s: ProbeSeg) => (s.mean >= o.minLr ? 1 : s.mean <= -o.minLr ? -1 : 0);
  const ds = segs.map(dirOf);
  // a segment of under minProbes probes between two of one direction is noise inside one event (one stray probe split a gain in two)
  for (let k = 1; k + 1 < segs.length; k++) if (segs[k].n < o.minProbes && ds[k - 1] && ds[k - 1] === ds[k + 1]) ds[k] = ds[k - 1];
  const merged: ProbeSeg[] = [], md: number[] = [];
  segs.forEach((s, k) => {
    const last = merged[merged.length - 1], d = ds[k];
    if (d && last && md[md.length - 1] === d) {
      const n = last.n + s.n;
      merged[merged.length - 1] = { ...last, i1: s.i1, end: s.end, n, mean: (last.mean * last.n + s.mean * s.n) / n };
    } else { merged.push({ ...s }); md.push(d); }
  });
  const ev: ProbeEvent[] = [];
  for (const [k, s] of merged.entries()) {
    const d = md[k];
    if (d && Math.abs(s.mean) >= o.minLr && s.n >= o.minProbes) ev.push({ ...s, kind: d > 0 ? 'gain' : 'loss' });
  }
  return ev;
}

const inPar = (chrom: string, pos: number, build: GenomeBuild | null) => (parOf(build)[chrom] ?? []).some(([a, b]) => pos >= a && pos <= b);
/**
 * chrY: its PAR probes are the chrX PAR ones again (same values), so left out (else each PAR event twice). Its other
 * probes are cross-hybridisation noise in a female (many false events), so chrY is read
 * only for a patient said male.
 */
export const chrYPart = (p: CghProbeChrom, male: boolean, build: GenomeBuild | null): CghProbeChrom =>
  ({ ...p, lr: male ? p.lr.map((v, i) => (inPar('chrY', p.start[i], build) ? NaN : v)) : p.lr.map(() => NaN) });

/** a sample's segments (kept for drawing) and events */
export function detect(pr: CghProbes, o: SegOpts = SEG_DEFAULTS, male = false): ProbeCalls {
  const t0 = performance.now();
  const sigma = noiseOf(pr.byChrom), segs = new Map<string, ProbeSeg[]>(), events: ProbeEvent[] = [];
  const analysed: string[] = [], excluded: ProbeCalls['excluded'] = [];
  // no noise estimate: nothing is segmented and no other noise is put in its place; said as such, never as "no event"
  if (!Number.isFinite(sigma) || !(sigma > 0)) {
    const reason = !pr.byChrom.size ? 'no probe on chr1-22, X, Y' : !Number.isFinite(sigma) ? 'too few probes with a value (no two consecutive ones to estimate the noise)'
      : 'noise estimate is zero (at least half of the consecutive probes have the same log ratio: flat or constant data)';
    return { sigma, segs, events, ms: performance.now() - t0, status: 'notPerformed', reason, analysed, excluded: [...pr.byChrom.keys()].map(chrom => ({ chrom, why: 'segmentation not performed' })) };
  }
  // chrY of a patient not declared male: left out by default; on request, segmented by the same path as a male's
  // (PAR probes left out, the sample's noise, no baseline forced), its events marked: no estimate is made from them
  const yForced = !male && !!o.includeY && pr.byChrom.has('chrY');
  for (const [chrom, p] of pr.byChrom) {
    try {
      const s = segmentChrom(chrom, chrom === 'chrY' ? chrYPart(p, male || yForced, pr.build) : p, sigma, o.t);
      segs.set(chrom, s); events.push(...(chrom === 'chrY' && yForced ? callSegs(s, o).map(e => ({ ...e, noEst: true })) : callSegs(s, o)));
      if (s.length) analysed.push(chrom);
      // chrY read on request (`yForced`) and still empty: its probes hold no value (or lie in the PARs), not the sex rule
      else excluded.push({ chrom, why: chrom === 'chrY' && !male && !yForced ? 'patient not declared male' : 'no probe with a value' });
    } catch (x) { excluded.push({ chrom, why: `error: ${(x as Error)?.message || String(x)}`, failed: true }); }
  }
  const bad = excluded.filter(x => x.failed);
  // every chromosome failed: an error (the store says it, `failed`), not a partial result
  if (bad.length && !analysed.length) throw new Error(bad[0].why.replace(/^error: /, ''));
  return { sigma, segs, events, ms: performance.now() - t0, analysed, excluded, ...(yForced ? { yForced } : {}),
    ...(bad.length ? { status: 'partial' as const, reason: `${bad.map(x => x.chrom).join(', ')} could not be segmented (${bad[0].why})` } : { status: 'completed' as const }) };
}

/**
 * The elementary segments of an event, as the segmentation cut them before adjacent ones of one direction were merged
 * (and a short one between two of one direction absorbed): bounds, probes, mean each. For the call's detail only (a
 * gain holding a higher focal part shows it): never calls of their own, not exported, no change to the event, its
 * mean, the ISCN or any count.
 */
export const subSegments = (r: Pick<ProbeCalls, 'segs'> | null | undefined, c: { chrom: string; start: number; end: number }): ProbeSeg[] =>
  (r?.segs.get(c.chrom) ?? []).filter(s => s.start >= c.start && s.end <= c.end);

/** reciprocal overlap of two intervals (the overlap over the longer one) */
export const recip = (a: { start: number; end: number }, b: { start: number; end: number }) => {
  const ov = Math.min(a.end, b.end) - Math.max(a.start, b.start) + 1;
  return ov <= 0 ? 0 : ov / Math.max(a.end - a.start + 1, b.end - b.start + 1);
};
/** two calls agree: same chromosome, same direction, reciprocal overlap ≥ 50 % */
export const RECIP_MIN = 0.5;
type Iv = { chrom: string; kind: string; start: number; end: number };
/** a chrY PAR interval as its chrX twin (the PARs have equal lengths on X and Y, in both builds): a file's chrY PAR call meets the chrX event */
const asX = (c: Iv, build: GenomeBuild | null): Iv => {
  const P = parOf(build), k = P.chrY.findIndex(([a, b]) => c.start >= a && c.end <= b);
  if (c.chrom !== 'chrY' || k < 0) return c;
  const d = P.chrX[k][0] - P.chrY[k][0];
  return { ...c, chrom: 'chrX', start: c.start + d, end: c.end + d };
};
export const agrees = (a: Iv, b: Iv, build: GenomeBuild | null = 'GRCh37') => { const x = asX(a, build), y = asX(b, build); return x.chrom === y.chrom && x.kind === y.kind && recip(x, y) >= RECIP_MIN; };
