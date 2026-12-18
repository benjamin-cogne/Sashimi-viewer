/**
 * Recurrence of the calls in the series: for each call, the patients having a call of the same kind on the same
 * chromosome with a reciprocal overlap of at least SERIES_OVERLAP. Every call of every patient counts, those under the
 * probe or size minimum too (a recurrent call is worth knowing even when not analysed in the other patient).
 * The series is every patient seen since the page was emptied: a patient removed stays in it (the recurrence does not
 * fall when a patient is closed), a patient added joins it; resetSeries() counts again from the patients loaded.
 */
import type { CghFile, CghCnv, CghSex } from './cnvIntervals';

/** a call hidden because it is the normal one for the patient's sex (a chrX row typed by copy number in a file without the sex: x1 male, x2 female) */
export const hiddenBySex = (c: CghCnv, sex: CghSex | undefined) => !!c.cnSex && !!sex && c.copies === (sex === 'male' ? 1 : 2);

/** reciprocal overlap: the shared part is at least this share of each of the two calls */
export const SERIES_OVERLAP = 0.7;
export interface SeriesHit { name: string; key: string; pct: number; /** closed since: kept in the series */ gone?: boolean }
export interface SeriesInfo { hits: SeriesHit[]; /** the other patients of the series (loaded, or closed and kept) */ others: number }

type SeenCall = { chrom: string; kind: string; start: number; end: number };
/** the series, by patient name: its calls when last seen (kept after it is closed) */
const pool = new Map<string, { name: string; key: string; calls: SeenCall[] }>();
let poolGen = 0;
/** count the series again from the patients loaded only (the page emptied, or asked) */
export function resetSeries() { pool.clear(); poolGen++; }
/** patients of the series (after seriesOf), and those of them no longer loaded */
export const seriesSize = () => pool.size;
export const seriesGone = (files: CghFile[]) => { const on = new Set(files.flatMap(f => f.samples.map(x => nameKey(x.name)))); return [...pool.keys()].filter(k => !on.has(k)).length; };

/** a sample name compared: trimmed, case-insensitive */
export const nameKey = (n: string) => n.trim().toLowerCase();
/** the sample names loaded more than once, with the files holding them: "26X0001 loaded twice (file A, file B)" */
export function duplicateNames(files: CghFile[]): string[] {
  const by = new Map<string, { name: string; files: string[] }>();
  for (const f of files) for (const x of f.samples) { const k = nameKey(x.name), e = by.get(k) ?? { name: x.name.trim(), files: [] }; e.files.push(f.name); by.set(k, e); }
  return [...by.values()].filter(e => e.files.length > 1).map(e => `${e.name} loaded ${e.files.length === 2 ? 'twice' : `${e.files.length} times`} (${e.files.join(', ')}): not counted as another patient in Series`);
}
let memoFiles: CghFile[] | null = null, memoSex: Record<string, CghSex> | null = null, memoGen = -1, memo = new Map<string, SeriesInfo>();
/** by call id, computed once per list of files, sexes and series; a call hidden for its patient's sex neither counts nor gets a value */
export function seriesOf(files: CghFile[], sex: Record<string, CghSex> = {}): Map<string, SeriesInfo> {
  if (files === memoFiles && sex === memoSex && memoGen === poolGen) return memo;
  const samples = files.flatMap(f => f.samples);
  // the patients loaded refresh their entry (calls detected again, sex changed); a patient loaded twice (same name) is one
  // patient, never its own recurrence; a patient closed keeps its last entry
  const fresh = new Map<string, { name: string; key: string; calls: SeenCall[] }>();
  for (const x of samples) {
    const k = nameKey(x.name), e = fresh.get(k) ?? { name: x.name, key: x.key, calls: [] };
    for (const c of x.cnvs) if (!hiddenBySex(c, sex[x.key])) e.calls.push({ chrom: c.chrom, kind: c.kind, start: c.start, end: c.end });
    fresh.set(k, e);
  }
  for (const [k, e] of fresh) pool.set(k, e);
  const groups = new Map<string, { start: number; end: number; key: string; name: string; gone: boolean }[]>();
  let maxLen = 0;
  for (const [k, e] of pool) for (const c of e.calls) {
    const g = `${c.chrom}|${c.kind}`; let l = groups.get(g); if (!l) groups.set(g, l = []);
    l.push({ start: c.start, end: c.end, key: e.key, name: e.name, gone: !fresh.has(k) }); maxLen = Math.max(maxLen, c.end - c.start + 1);
  }
  for (const l of groups.values()) l.sort((a, b) => a.start - b.start);
  const out = new Map<string, SeriesInfo>();
  for (const x of samples) for (const c of x.cnvs) {
    if (hiddenBySex(c, sex[x.key])) continue;
    const l = groups.get(`${c.chrom}|${c.kind}`) ?? [], len = c.end - c.start + 1, best = new Map<string, SeriesHit>(), me = nameKey(x.name);
    // first call starting late enough to reach the call (start >= c.start - maxLen), by bisection
    let lo = 0, hi = l.length; while (lo < hi) { const m = (lo + hi) >> 1; if (l[m].start < c.start - maxLen) lo = m + 1; else hi = m; }
    for (let i = lo; i < l.length && l[i].start <= c.end; i++) {
      const o = l[i], nk = nameKey(o.name); if (nk === me) continue;
      const ov = Math.min(c.end, o.end) - Math.max(c.start, o.start) + 1;
      if (ov <= 0) continue;
      const pct = ov / Math.max(len, o.end - o.start + 1);
      if (pct < SERIES_OVERLAP) continue;
      const p = best.get(nk); if (!p || pct > p.pct) best.set(nk, { name: o.name, key: o.key, pct, ...(o.gone ? { gone: true } : {}) });
    }
    out.set(c.id, { hits: [...best.values()].sort((a, b) => b.pct - a.pct), others: pool.size - (pool.has(me) ? 1 : 0) });
  }
  memoFiles = files; memoSex = sex; memoGen = poolGen; memo = out;
  return out;
}

/**
 * Trio: the best reciprocal overlap of a call with a parent's calls of the same type on the same chromosome, when it
 * reaches SERIES_OVERLAP (as the series counts); null when the parent has no such call. Every call of the parent counts,
 * those under the minimums too.
 */
export function bestOverlap(c: { chrom: string; kind: string; start: number; end: number }, calls: { chrom: string; kind: string; start: number; end: number }[]): number | null {
  let best: number | null = null;
  for (const o of calls) {
    if (o.chrom !== c.chrom || o.kind !== c.kind) continue;
    const ov = Math.min(c.end, o.end) - Math.max(c.start, o.start) + 1; if (ov <= 0) continue;
    const pct = ov / Math.max(c.end - c.start + 1, o.end - o.start + 1);
    if (pct >= SERIES_OVERLAP && (best == null || pct > best)) best = pct;
  }
  return best;
}
/** an index call against its parents' calls: in both, from one, or in neither (de novo? to confirm on the parents' plots) */
/** a duo (one parent chosen): a call not in that parent is `notMother` / `notFather`, never de novo (the other parent is not tested) */
export type TrioVerdict = 'both' | 'mother' | 'father' | 'denovo' | 'notMother' | 'notFather';
export const trioVerdict = (m: number | null, f: number | null): TrioVerdict => (m != null && f != null ? 'both' : m != null ? 'mother' : f != null ? 'father' : 'denovo');
