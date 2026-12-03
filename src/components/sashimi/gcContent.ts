/**
 * GC content and the read-depth scan (depthScan.ts): the GC content of any bin from the embedded table of the reference
 * (gcContentData.ts: cells of 16,384 bp, GRCh38 and GRCh37), and one sample's depth as a function of GC content.
 *
 * The bias: fragments of extreme GC content are under-represented after PCR and sequencing, each library with its own
 * curve (Benjamini Y, Speed TP. Nucleic Acids Res 2012;40(10):e72), so the depth follows the GC content along the
 * genome ("waves", and whole GC-rich chromosomes offset). The bias acts on fragments; here it is corrected per bin, the
 * usual approximation of copy-number tools: the depth expected at a bin's GC content is estimated from the sample's own
 * bins and divided out. QDNAseq does so with a LOESS surface of the median counts on GC content and mappability
 * (Scheinin I, Sie D, Bengtsson H, et al. Genome Res 2014;24(12):2022-32). This is NOT that method: a curve on GC
 * content alone (mappability is handled apart: masked bands, segmental duplications, blacklist), medians per 1 % GC
 * class joined by straight lines, lightly smoothed; no fragment model, no LOESS.
 *
 * The method is this page's own; the principle is published. Read-depth CNV detection with the count of each window
 * multiplied by the overall median over the median of the windows of the same G+C percentage (0, 1, ... 100 %): Yoon S,
 * Xuan Z, Makarov V, Ye K, Sebat J. Genome Res 2009;19(9):1586-92. The same factor on 1 kb bins of genomes, GC content
 * in 1 % intervals, "based on the approach of Yoon et al.": Garg P, et al. Am J Hum Genet 2026,
 * doi:10.1016/j.ajhg.2026.04.013. A rolling median of the bins' log2 ratios ordered by GC content, subtracted: CNVkit,
 * Talevich E, Shain AH, Botton T, Bastian BC. PLoS Comput Biol 2016;12(4):e1004873. Here: the median per 1 % class as
 * in Yoon et al., on log2 depth, with small classes merged and the points joined into a curve.
 * Known limits (said in the Methods and the manual): GC only; with the index, the depth is bytes of compressed reads
 * (the curve also takes what compression owes to sequence composition); flat beyond its ends; large or many CNVs can
 * pull it; checked on a synthetic genome only.
 * Pure, but for the table decoded on first use.
 */
import { inflateSync } from 'fflate';
import type { GenomeBuild } from '../../standalone/ensembl';
import { GC_CELL, GC_DATA } from './gcContentData';

/** a chromosome's cells: 0-250 = 250 × GC fraction, 255 = no value (under half the cell is sequenced) */
export interface GcChrom { length: number; gc: Uint8Array }
export interface GcTable { cell: number; chroms: Map<string, GcChrom> }
const NO_VALUE = 255, NAMES = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), 'chrX', 'chrY'];

const tables = new Map<GenomeBuild, GcTable>();
/** the table of a build, decoded once (base64 → raw deflate → differences summed back) */
export function gcTable(build: GenomeBuild): GcTable {
  const had = tables.get(build);
  if (had) return had;
  const d = GC_DATA[build], bin = atob(d.z), z = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) z[i] = bin.charCodeAt(i);
  const all = inflateSync(z);
  for (let i = 1; i < all.length; i++) all[i] = (all[i] + all[i - 1]) & 255;
  const t: GcTable = { cell: GC_CELL, chroms: new Map() };
  let at = 0;
  NAMES.forEach((c, i) => { const n = Math.ceil(d.lengths[i] / GC_CELL); t.chroms.set(c, { length: d.lengths[i], gc: all.subarray(at, at + n) }); at += n; });
  if (at !== all.length) throw new Error(`GC table of ${build}: ${all.length} cells, ${at} expected`);
  tables.set(build, t);
  return t;
}

/**
 * The GC fraction (0-1) of the bin [start, end) of a chromosome: the mean of the cells it overlaps, each weighted by
 * the length shared (cells without value ignored); NaN when under half the bin (cut at the chromosome's end) has a
 * value. A bin made of whole cells gets their mean (each cell counted for its length, not for its sequenced bases); a
 * bin off the grid takes its two edge cells for their share of length, as if their GC were even along them.
 */
export function binGc(c: GcChrom | undefined, cell: number, start: number, end: number): number {
  if (!c) return NaN;
  const s = Math.max(0, start), e = Math.min(end, c.length);
  if (!(e > s)) return NaN;
  let w = 0, sum = 0;
  for (let k = Math.floor(s / cell); k * cell < e && k < c.gc.length; k++) {
    const v = c.gc[k]; if (v === NO_VALUE) continue;
    const ov = Math.min(e, (k + 1) * cell) - Math.max(s, k * cell);
    w += ov; sum += ov * v;
  }
  return w >= (e - s) / 2 && w > 0 ? sum / w / 250 : NaN;
}
/** the GC fraction of a bin in a build (chr-prefixed names, chr1-22, X, Y; NaN elsewhere) */
export const gcOfBuild = (build: GenomeBuild) => { const t = gcTable(build); return (chrom: string, start: number, end: number) => binGc(t.chroms.get(chrom), t.cell, start, end); };

/**
 * The file against the table: the chromosomes (chr1-22, X, Y; with or without `chr`) of an alignment header whose
 * length differs from the build's table. A difference means another assembly: the GC of a bin would be that of another
 * sequence, and nothing is to be corrected. Chromosomes absent from the file, or without a length, are ignored.
 * Null when none differs; else the reason, in words (the first one, and how many others).
 */
export function gcAssemblyMismatch(build: GenomeBuild, contigs: { name: string; length: number }[]): string | null {
  const want = new Map(NAMES.map((c, i) => [c, GC_DATA[build].lengths[i]] as const)), bad: { c: string; got: number }[] = [], seen = new Set<string>();
  for (const x of contigs) {
    const c = `chr${x.name.replace(/^chr/i, '').toUpperCase()}`, w = want.get(c);
    if (w === undefined || seen.has(c) || !(x.length > 0)) continue;
    seen.add(c);
    if (x.length !== w) bad.push({ c, got: x.length });
  }
  if (!bad.length) return null;
  const n = (v: number) => v.toLocaleString('en-US');
  return `the file's ${bad[0].c} is ${n(bad[0].got)} bp, the ${build} table's ${n(want.get(bad[0].c)!)}${bad.length > 1 ? ` (and ${bad.length - 1} other chromosome${bad.length > 2 ? 's' : ''} differ${bad.length > 2 ? '' : 's'})` : ''}: not the same assembly`;
}

/** GC classes of 1 % */
export const GC_CLASS = 0.01;
/**
 * Bins a point of the curve needs. A point is the median of its bins: with 100 bins its standard error is 1.25 σ / √100,
 * an eighth of the noise per bin (0.02 log2 at a noise of 0.15, when a call needs 0.3 or 0.4); and one event cannot
 * move it: it would have to hold over half the bins of the class (50 bins of one 1 % class).
 * Classes with fewer bins (the two tails) are merged with their neighbours until they hold as many.
 */
export const GC_MIN_CLASS = 100;
/** points a curve needs (so 500 bins or more): fewer describe no curve, and nothing is corrected */
export const GC_MIN_POINTS = 5;
/** depth as a function of GC content: points (GC fraction, log2 depth over the autosomal median, bins), GC rising */
export interface GcCurve { gc: number[]; lr: number[]; n: number[]; /** bins behind it */ bins: number }

const med = (a: number[]) => { const s = a.sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
/**
 * The curve of one sample from its bins (`gc` fraction, `lr` log2 of the depth over the sample's autosomal median; the
 * caller gives only the bins to trust: autosomal, not masked, with reads and a GC value). Classes of 1 % GC, from the
 * lowest up; a class under GC_MIN_CLASS bins is joined to the next ones until the group holds as many (what is left at
 * the top joins the last group). A point per group: the median GC of its bins and the median of their log2 depth (in
 * a wide merged group of a tail, where the curve only rises or only falls, the two medians are the same bin's). Then
 * each inner point is smoothed: the mean of itself and of the straight line between its two neighbours at its GC
 * (weights 1, 2, 1 when the points are evenly spaced; the end points are kept). Null under GC_MIN_POINTS points.
 * Limit: the end points are the medians of the two end groups, so half of each (50 to 100 bins, the most GC-poor and
 * GC-rich of the genome) lie beyond them, where the curve is held flat: under-corrected when the bias is steep there.
 */
export function gcFit(gc: ArrayLike<number>, lr: ArrayLike<number>): GcCurve | null {
  const K = Math.round(1 / GC_CLASS), cls: { g: number[]; v: number[] }[] = Array.from({ length: K }, () => ({ g: [], v: [] }));
  let bins = 0;
  for (let i = 0; i < gc.length; i++) {
    if (!Number.isFinite(gc[i]) || !Number.isFinite(lr[i])) continue;
    const c = cls[Math.max(0, Math.min(K - 1, Math.floor(gc[i] / GC_CLASS)))];
    c.g.push(gc[i]); c.v.push(lr[i]); bins++;
  }
  const groups: { g: number[]; v: number[] }[] = [];
  let cur = { g: [] as number[], v: [] as number[] };
  for (const c of cls) {
    if (!c.v.length) continue;
    cur = cur.v.length ? { g: cur.g.concat(c.g), v: cur.v.concat(c.v) } : c;
    if (cur.v.length >= GC_MIN_CLASS) { groups.push(cur); cur = { g: [], v: [] }; }
  }
  if (cur.v.length && groups.length) { const last = groups[groups.length - 1]; groups[groups.length - 1] = { g: last.g.concat(cur.g), v: last.v.concat(cur.v) }; }
  if (groups.length < GC_MIN_POINTS) return null;
  const x = groups.map(g => med(g.g)), raw = groups.map(g => med(g.v));
  // half itself, half the straight line between its neighbours at its own GC (1, 2, 1 for even spacing; no pull towards the nearer one otherwise)
  const y = raw.map((v, i) => (i === 0 || i === raw.length - 1 ? v : (v + raw[i - 1] + ((raw[i + 1] - raw[i - 1]) * (x[i] - x[i - 1])) / (x[i + 1] - x[i - 1])) / 2));
  return { gc: x, lr: y, n: groups.map(g => g.v.length), bins };
}
/** the curve at a GC fraction: straight lines between its points, flat before the first and after the last */
export function gcAt(c: GcCurve, gc: number): number {
  const x = c.gc, n = x.length;
  if (!(gc > x[0])) return c.lr[0];
  if (gc >= x[n - 1]) return c.lr[n - 1];
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (x[m] <= gc) lo = m; else hi = m; }
  return c.lr[lo] + ((c.lr[hi] - c.lr[lo]) * (gc - x[lo])) / (x[hi] - x[lo]);
}
