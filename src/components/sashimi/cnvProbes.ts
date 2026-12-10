/**
 * The probes' log ratios of an array (CytoGenomics' CGH_Log_Ratio.txt: `AMADID <design> hg19`, then Probe Name, ChrName,
 * Start, Stop, FeatureNum, Description, Name of Gene, Normalized log ratio(<sample>); NaN for a probe left out). Kept
 * as the file's bytes and read on first use into typed arrays per chromosome (about 12 bytes a probe), for a probe
 * the probe panel above the browser (CnvProbePanel.tsx) and the DLRS.
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { decodeText } from './cnvFormats';
import { cghBuild, cghChrom, leafOf } from './cnvIntervals';
import { norm, splitDelimited, lrColumnSample, lrSignalOf, toLog2, type SignalType } from './cnvMapping';
import { chromLength } from '../../standalone/assembly';

export interface CghProbeChrom { start: Uint32Array; end: Uint32Array; lr: Float32Array; name: string[];
  /** a z-score per measure, when the file gives one (WisecondorX bins): NaN where it gives none */
  z?: Float32Array }
export interface CghProbes {
  sample: string; build: GenomeBuild | null;
  /** probes read (NaN included) */
  n: number;
  /** chr1…chrY, each sorted by start */
  byChrom: Map<string, CghProbeChrom>;
  /** derivative log ratio spread over all chromosomes (null: under 10 probes): SD of consecutive differences / √2 */
  dlrs: number | null;
  /** the design id a header line gives (`AMADID 031746 hg19`), else null */
  design?: string | null;
  /** rows left out for their coordinates (empty, not an integer, negative, start after end, beyond the chromosome's end when the build is known); never repaired */
  badCoords?: number;
  /** what the file's values were given as when not log2 (converted once at reading) */
  signal?: SignalType;
}

const LR_HEAD = /normalized\s+log\s*ratio\s*\(([^)]*)\)/i;
/** the sample a probe log-ratio file is of (its `Normalized log ratio(<sample>)` header), or null when the bytes are not one */
export function probeSampleOf(bytes: Uint8Array): string | null {
  const head = decodeText(bytes.subarray(0, 8192));
  for (const l of head.split(/\r\n|\n|\r/).slice(0, 30)) if (/^probe\s*name\t/i.test(l)) return l.match(LR_HEAD)?.[1].trim() ?? null;
  return null;
}

/** the file read: probes per chromosome, sorted by start (`spec`: any other layout, by its columns) */
export function parseProbes(bytes: Uint8Array, spec?: ProbeSpec): CghProbes {
  if (spec) return parseBySpec(bytes, spec);
  const lines = decodeText(bytes).split(/\r\n|\n|\r/);
  const hi = lines.findIndex(l => /^probe\s*name\t/i.test(l));
  if (hi < 0) throw new Error('not a probe log-ratio file');
  const h = lines[hi].split('\t').map(x => x.trim().toLowerCase());
  const cChr = h.findIndex(x => x === 'chrname' || x === 'chr' || x === 'chromosome'), cS = h.indexOf('start'), cE = h.indexOf('stop'), cL = h.findIndex(x => LR_HEAD.test(x));
  const sample = lines[hi].match(LR_HEAD)?.[1].trim() ?? '';
  const build = cghBuild(lines.slice(0, hi).join(' '));
  const acc = new Map<string, { s: number[]; e: number[]; v: number[]; p: string[] }>();
  const cName = Math.max(0, h.findIndex(x => x === 'probe name' || x === 'probename'));
  let n = 0, bad = 0;
  for (let i = hi + 1; i < lines.length; i++) {
    const f = lines[i].split('\t');
    const chrom = cghChrom(f[cChr] ?? '');
    if (!chrom || chrom === 'chrM') continue;
    // the text checked before it is a number (Number('') is 0): a row with a bad place is left out, counted, never repaired
    const s = posOf(f[cS]), e = posOf(f[cE]);
    if (!placeOk(chrom, s, e, build)) { bad++; continue; }
    let a = acc.get(chrom); if (!a) acc.set(chrom, a = { s: [], e: [], v: [], p: [] });
    // an empty, blank or missing cell is a probe without a value (NaN), never a 0; a written 0 stays 0
    a.s.push(s); a.e.push(e); a.v.push(lrOf(f[cL] ?? '', false)); a.p.push(f[cName] ?? ''); n++;
  }
  const design = lines.slice(0, hi).map(l => l.match(/^\s*amadid\s*[\t:,;= ]\s*([^\t,; ]+)/i)?.[1]).find(Boolean) ?? null;
  return { ...sorted(acc, sample, build, n), design, badCoords: bad };
}
type Acc = Map<string, { s: number[]; e: number[]; v: number[]; p: string[]; z?: number[] }>;
const CHR_RANK = (c: string) => { const x = c.slice(3); return x === 'X' ? 23 : x === 'Y' ? 24 : Number(x); };
/** each chromosome's probes sorted by start; `ordered`: the chromosomes too (chr1…chr22, X, Y), for a file in any order */
function sorted(acc: Acc, sample: string, build: GenomeBuild | null, n: number, ordered = false): CghProbes {
  const byChrom = new Map<string, CghProbeChrom>();
  for (const [chrom, a] of ordered ? [...acc].sort((x, y) => CHR_RANK(x[0]) - CHR_RANK(y[0])) : acc) {
    const order = a.s.map((_, i) => i).sort((x, y) => a.s[x] - a.s[y]);
    const z = a.z;
    byChrom.set(chrom, { start: Uint32Array.from(order, i => a.s[i]), end: Uint32Array.from(order, i => a.e[i]), lr: Float32Array.from(order, i => a.v[i]), name: order.map(i => a.p[i]), ...(z ? { z: Float32Array.from(order, i => z[i]) } : {}) });
  }
  return { sample, build, n, byChrom, dlrs: dlrsOf(byChrom) };
}

/**
 * Any other probe-level layout (Agilent Feature Extraction-like, Illumina Log R Ratio, Affymetrix ChAS-like, CNVkit .cnr,
 * DNAcopy / CBS inputs, a column per sample): the columns of one sample. `end` -1: one position column (start = end);
 * `zeroBased`: BED-like starts (CNVkit), moved to 1-based.
 */
export interface ProbeSpec { delim: string; headerRow: number; chrom: number; start: number; end: number; lr: number; name: number; sample: string; zeroBased: boolean; build: GenomeBuild | null; layout: string;
  /** what the log-ratio column holds (cnvMapping.ts `SignalType`): converted to log2 once here. Absent: log2 (a layout read by itself whose header does not state it is asked first, `needsSignal`) */
  signal?: SignalType;
  /** a z-score column (WisecondorX bins), kept beside the log ratio */
  z?: number }
/** a layout recognised by its header whose log-ratio column does not state its base (`lrSignalOf`: a bare LogRatio, log10 in Agilent Feature Extraction's feature files): asked in the column dialog, never read silently as log2 */
export const needsSignal = (specs: ProbeSpec[]) => specs.some(x => !x.signal);
/** a log ratio as a cell writes it: empty, NA, NaN, null, '.' are NaN (a probe left out); a decimal comma when the delimiter is not one */
const lrOf = (t: string, dec: boolean) => { const v = t.trim().replace(/^"|"$/g, ''); if (!v || /^(na|nan|null|none|\.|-|inf|-inf)$/i.test(v)) return NaN; const n = Number(dec ? v.replace(',', '.') : v); return Number.isFinite(n) ? n : NaN; };
const posOf = (t: string | undefined) => { const v = (t ?? '').trim().replace(/^"|"$/g, ''); return /^\d+(\.0+)?$/.test(v) ? Number(v) : NaN; };
/** a probe's place (1-based, ends included) is usable: whole numbers, start ≥ 1, start ≤ end, within the chromosome when the build is known (else within the typed arrays' 32 bits) */
const placeOk = (chrom: string, s: number, e: number, build: GenomeBuild | null) =>
  Number.isSafeInteger(s) && Number.isSafeInteger(e) && s >= 1 && e >= s && e <= ((build && chromLength(build, chrom)) || 0xffffffff);
function parseBySpec(bytes: Uint8Array, sp: ProbeSpec): CghProbes {
  const lines = decodeText(bytes).replace(/^\uFEFF/, '').split(/\r\n|\n|\r/), acc: Acc = new Map(), dec = sp.delim !== ',', shift = sp.zeroBased ? 1 : 0;
  let n = 0, bad = 0;
  for (let i = sp.headerRow + 1; i < lines.length; i++) {
    const l = lines[i];
    if (!l || l[0] === '#') continue;
    const f = splitDelimited(l, sp.delim);
    const chrom = cghChrom((f[sp.chrom] ?? '').replace(/^"|"$/g, '')), s = posOf(f[sp.start]), e = sp.end >= 0 ? posOf(f[sp.end]) : s;
    if (!chrom || chrom === 'chrM') continue;
    // as written: a 0 start is a place only in a 0-based layout (moved to 1); a start after its end, or a place beyond the chromosome, is left out, counted
    const s1 = s + shift, e1 = Math.max(s1, e + (sp.end >= 0 ? 0 : shift));
    if (!(e >= s) || !placeOk(chrom, s1, e1, sp.build)) { bad++; continue; }
    let a = acc.get(chrom); if (!a) acc.set(chrom, a = { s: [], e: [], v: [], p: [], ...(sp.z != null ? { z: [] } : {}) });
    if (sp.z != null) a.z!.push(lrOf(f[sp.z] ?? '', dec));
    a.s.push(s1); a.e.push(e1); a.v.push(toLog2(lrOf(f[sp.lr] ?? '', dec), sp.signal)); a.p.push(sp.name >= 0 ? (f[sp.name] ?? '').replace(/^"|"$/g, '') : ''); n++;
  }
  return { ...sorted(acc, sp.sample, sp.build, n, true), badCoords: bad, ...(sp.signal && sp.signal !== 'log2' ? { signal: sp.signal } : {}) };
}

export { lrColumnSample };
const SYN = {
  chrom: ['chromosome', 'chrom', 'chr', 'chrname', 'chromosomename', 'seqnames', 'seqname', 'contig'],
  start: ['start', 'position', 'pos', 'startposition', 'chromstart', 'chrstart', 'physicalposition', 'maploc', 'locstart', 'coordinate'],
  end: ['stop', 'end', 'endposition', 'chromend', 'chrend', 'locend'],
  name: ['probename', 'probeid', 'probesetname', 'probesetid', 'probe', 'probeset', 'name', 'snpname', 'snp', 'marker', 'markername', 'id'],
};
/** columns of a table of calls, never of probes: a type, a size, a number of probes / markers, a segment mean */
const CALL_COLS = new Set(['type', 'cnvtype', 'aberrationtype', 'call', 'calls', 'size', 'sizekb', 'sizebp', 'length', 'probes', 'nprobes', 'numprobes', 'numberofprobes', 'nummark', 'nummarkers', 'nbprobes', 'segmean', 'aberrationno']);
/** fewer data rows than this: a table of calls (a probe file has tens of thousands) */
export const PROBE_MIN_ROWS = 2000;
const countRows = (b: Uint8Array) => { let n = 0; for (let i = 0; i < b.length; i++) if (b[i] === 10) n++; return n; };
/** the file name without folders and extensions: a probe file's sample when nothing else names one */
const baseName = (fileName: string) => leafOf(fileName).replace(/(\.gz)?$/i, '').replace(/\.(txt|tsv|csv|cnr|cnn|tab|dat|bedgraph|bdg|bg)$/i, '');

/**
 * The samples of a probe-level file other than CytoGenomics' CGH_Log_Ratio.txt: the columns chosen once in the mapping
 * dialog for this header (remembered by its column names), else recognised by its header (any delimiter; `#` comments or
 * `key: value` lines before it): a chromosome, a position (or start / end) and one or several log-ratio columns, at least
 * PROBE_MIN_ROWS rows and no column of a calls table; one spec per sample. Null: not one.
 */
export function probeLayoutOf(bytes: Uint8Array, fileName: string): ProbeSpec[] | null {
  const lines = decodeText(bytes.subarray(0, 65536)).replace(/^\uFEFF/, '').split(/\r\n|\n|\r/).slice(0, 80);
  const kept = findProbeMap(lines, fileName);
  if (kept) return kept;
  const bg = bedGraphSpec(lines, fileName);
  if (bg) return [bg];
  if (countRows(bytes) < PROBE_MIN_ROWS) return null;
  for (let hi = 0; hi < lines.length - 1; hi++) {
    const l = lines[hi];
    if (!l.trim() || l[0] === '#') continue;
    for (const delim of ['\t', ';', ',']) {
      if (!l.includes(delim)) continue;
      const raw = splitDelimited(l, delim), h = raw.map(norm);
      if (h.length < 3 || h.some(x => CALL_COLS.has(x))) continue;
      const col = (names: string[], not: number[] = []) => { for (const s of names) { const i = h.findIndex((x, j) => x === s && !not.includes(j)); if (i >= 0) return i; } return -1; };
      const chrom = col(SYN.chrom), start = col(SYN.start, [chrom]), end = col(SYN.end, [chrom, start]), name = col(SYN.name, [chrom, start, end]);
      if (chrom < 0 || start < 0) continue;
      const lrs = raw.map((x, j) => ({ j, s: [chrom, start, end, name].includes(j) ? null : lrColumnSample(x) })).filter((x): x is { j: number; s: string } => x.s != null);
      if (!lrs.length) continue;
      const cnvkit = h.includes('log2') && (h.includes('depth') || h.includes('weight')) || /\.(cnr|cnn)(\.gz)?$/i.test(fileName);
      const zeroBased = cnvkit || h[start] === 'chromstart';
      const layout = cnvkit ? 'CNVkit (.cnr)' : raw.some(x => /log\s*r\s*ratio/i.test(x)) ? 'Illumina-like (Log R Ratio)' : raw.some(x => /log2\s*ratio/i.test(x)) && h.some(x => x.startsWith('probeset')) ? 'Affymetrix ChAS-like' : h.includes('probename') ? 'Agilent-like' : 'generic (chromosome, position, log ratio)';
      return specsOf(lines, hi, delim, raw, { chrom, start, end, name, zeroBased, layout }, lrs, fileName);
    }
  }
  return null;
}
/**
 * A bedGraph of log ratios (UCSC: chrom, start 0-based, end, value; `track` / `browser` lines first), told by its `track
 * type=bedGraph` line or its extension: one sample (the track's name, else the file's), its bins read as probes. The value
 * is log2 when the track or the file names it (log2, L2R, LRR: a bare "log ratio" may be log10, as Agilent's); otherwise its type is asked, as for any unnamed column.
 * shortcut: tab-separated only (UCSC also allows spaces), add a space delimiter if such files turn up.
 */
function bedGraphSpec(lines: string[], fileName: string): ProbeSpec | null {
  let hi = -1, track = '';
  for (let i = 0; i < lines.length; i++) {
    const l = lines[i];
    if (!l.trim() || l[0] === '#') continue;
    if (/^(track|browser)\b/.test(l)) { hi = i; if (l.startsWith('track')) track = l; continue; }
    const f = l.split('\t');
    if (!(/\btype=bedGraph\b/i.test(track) || /\.(bedgraph|bdg|bg)(\.gz)?$/i.test(fileName)) || f.length !== 4 || !/^\d+$/.test(f[1]) || !/^\d+$/.test(f[2])) return null;
    const m = track.match(/\bname=(?:"([^"]*)"|(\S+))/), named = (m?.[1] ?? m?.[2] ?? '').trim();
    return { delim: '\t', headerRow: hi, chrom: 0, start: 1, end: 2, lr: 3, name: -1, sample: named || baseName(fileName), zeroBased: true, build: cghBuild(track),
      layout: 'bedGraph', ...(/log[\s_-]?2|\bl2r\b|\blrr\b/i.test(`${named} ${fileName}`) ? { signal: 'log2' as const } : {}) };
  }
  return null;
}
/** one spec per sample: columns naming no sample (Log2Ratio and WeightedLog2Ratio of one array) give one, the plain one first */
function specsOf(lines: string[], hi: number, delim: string, raw: string[], c: Pick<ProbeSpec, 'chrom' | 'start' | 'end' | 'name' | 'zeroBased' | 'layout'> & { build?: ProbeSpec['build']; signal?: SignalType }, lrs: { j: number; s: string }[], fileName: string): ProbeSpec[] {
  const pre = lines.slice(0, hi), build = cghBuild(pre.join(' ')) ?? c.build ?? null;
  // a `Sample: …` line before the header, else the file's name, for a column naming none
  const named = pre.map(l => l.replace(/^#+\s*/, '').match(/^(?:sample|sample\s*name|sample\s*id|patient|array\s*name|barcode)\s*[:=\t]\s*(.+?)\s*$/i)?.[1]).find(Boolean);
  const anon = lrs.filter(x => !x.s).sort((a, b) => Number(/weight|smooth/i.test(raw[a.j])) - Number(/weight|smooth/i.test(raw[b.j])))[0];
  const seen = new Set<string>(), out: ProbeSpec[] = [];
  for (const x of [...(anon ? [anon] : []), ...lrs.filter(y => y.s)]) {
    const sample = x.s || named || baseName(fileName);
    if (seen.has(sample)) continue;
    seen.add(sample);
    // the type chosen in the dialog (a remembered mapping), else the one the column's header states (CNVkit's log2 by its layout); none: asked
    const signal = c.signal ?? lrSignalOf(raw[x.j] ?? '', 'probes') ?? undefined;
    out.push({ delim, headerRow: hi, chrom: c.chrom, start: c.start, end: c.end, lr: x.j, name: c.name, sample, zeroBased: c.zeroBased, build, layout: c.layout, ...(signal ? { signal } : {}) });
  }
  return out;
}

// ---- remembered probe mappings (the dialog's "probe log ratios" mode): by the header's column names only ----
const PROBE_MAPS_KEY = 'sashimi.cghProbeMaps';
/** what is kept: the columns' indexes and the options; never a row, never a sample name typed */
export interface StoredProbeMap { sig: string; delim: string; chrom: number; start: number; end: number; lr: number[]; name: number; zeroBased: boolean; build: GenomeBuild | null; /** what the log-ratio columns hold (absent in mappings saved before it) */ signal?: SignalType }
const loadProbeMaps = (): StoredProbeMap[] => { try { const v = JSON.parse(localStorage.getItem(PROBE_MAPS_KEY) ?? '[]'); return Array.isArray(v) ? v : []; } catch { return []; } };
/** a header's signature: the log-ratio columns' names left out (they name the sample: never stored, and the mapping fits the next sample's file) */
const sigOf = (cells: string[], lr: number[]) => cells.map((c, j) => (lr.includes(j) ? '*' : norm(c))).join('|');
/** the signature stored before the log-ratio columns were masked (still recognised; replaced when the mapping is saved again) */
const legacySig = (cells: string[]) => cells.map(norm).join('|');
export function rememberProbeMap(header: string[], m: Omit<StoredProbeMap, 'sig'>) {
  const sig = sigOf(header, m.lr);
  try { localStorage.setItem(PROBE_MAPS_KEY, JSON.stringify([{ ...m, sig }, ...loadProbeMaps().filter(x => x.sig !== sig && x.sig !== legacySig(header))].slice(0, 20))); } catch { /* storage blocked */ }
}
/** the sample a log-ratio column is named for: the name in its header, else the header itself when there are several, else the file's */
export const sampleOfColumn = (h: string, several: boolean, fileName: string) => lrColumnSample(h) || (several ? h.trim() : '') || baseName(fileName);
function findProbeMap(lines: string[], fileName: string): ProbeSpec[] | null {
  for (const m of loadProbeMaps()) {
    if (!m?.delim || !Array.isArray(m.lr)) continue;
    const hi = lines.findIndex(l => { if (!l.includes(m.delim)) return false; const c = splitDelimited(l, m.delim); return sigOf(c, m.lr) === m.sig || legacySig(c) === m.sig; });
    if (hi < 0) continue;
    const raw = splitDelimited(lines[hi], m.delim);
    // a mapping saved before the signal type was asked, on a header that does not state it: asked again (not read silently as log2)
    if (!m.signal && m.lr.some(j => !lrSignalOf(raw[j] ?? '', 'probes'))) continue;
    return specsOf(lines, hi, m.delim, raw, { ...m, layout: 'columns chosen before', build: m.build ?? undefined }, m.lr.map(j => ({ j, s: sampleOfColumn(raw[j] ?? '', m.lr.length > 1, fileName) })), fileName);
  }
  return null;
}

/**
 * DLRS (derivative log ratio spread, Agilent's QC metric): the spread of the differences between consecutive probes (by
 * position, within a chromosome, NaN skipped), as their interquartile range / 1.349 (the SD of a normal noise, outliers
 * ignored), divided by √2 (the difference of two noises doubles the variance). On the normalised log ratios of the probe
 * file it gives CytoGenomics' DerivativeLR_Spread_Norm (0.14398 vs 0.143983 on a real array; a plain SD read 0.27). Its
 * DerivativeLR_Spread (0.148 there) is computed before normalisation, from values the probe file does not hold.
 */
/** the interquartile range of a normal law in standard deviations (2 × 0.6745) */
const IQR_SD = 1.3489795003921634;
export function dlrsOf(byChrom: Map<string, CghProbeChrom>): number | null {
  let n = 0;
  for (const { lr } of byChrom.values()) { let k = 0; for (let i = 0; i < lr.length; i++) if (!Number.isNaN(lr[i])) k++; n += Math.max(0, k - 1); }
  if (n < 10) return null;
  const d = new Float64Array(n); let m = 0;
  for (const { lr } of byChrom.values()) {
    let prev = NaN;
    for (let i = 0; i < lr.length; i++) { const v = lr[i]; if (Number.isNaN(v)) continue; if (!Number.isNaN(prev)) d[m++] = v - prev; prev = v; }
  }
  d.sort();
  const q = (f: number) => { const x = (n - 1) * f, lo = Math.floor(x); return d[lo] + (d[Math.min(lo + 1, n - 1)] - d[lo]) * (x - lo); };
  return (q(0.75) - q(0.25)) / IQR_SD / Math.SQRT2;
}
export const dlrsNum = (v: number | null | undefined) => (v == null ? 'N/A' : v.toFixed(2));
/** Agilent guidance on the DLRS */
export const dlrsWord = (d: number) => (d < 0.2 ? 'excellent' : d <= 0.25 ? 'good' : 'poor');
export const DLRS_TIP = 'DLRS (derivative log ratio spread): the spread (interquartile range / 1.349, outliers ignored) of the normalised log-ratio differences between consecutive probes, divided by √2 (CytoGenomics\' DerivativeLR_Spread_Norm); the noise of the array. below 0.2 excellent, 0.2 to 0.25 good, above 0.25 poor (the 0.25 limit is the laboratory\'s diagnostic standard, not a published Agilent value).';

/** the first probe whose start is ≥ pos (binary search) */
export function lowerBound(a: Uint32Array, pos: number): number {
  let lo = 0, hi = a.length;
  while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < pos) lo = m + 1; else hi = m; }
  return lo;
}
/**
 * the mean log ratio of the probes in [from, to] (NaN skipped), and their number: a probe counts when its midpoint lies in
 * [from, to], ends included, so a probe straddling an end counts on the side holding most of it, never twice nor never
 * (CytoGenomics' calls run from their first probe's start to their last probe's stop: its #Probes, on every real call)
 */
export function meanIn(p: CghProbeChrom, from: number, to: number): { mean: number | null; n: number } {
  let n = 0, sum = 0, i = lowerBound(p.start, from);
  while (i > 0 && p.end[i - 1] >= from) i--;
  for (; i < p.start.length && p.start[i] <= to; i++) {
    const v = p.lr[i], m = (p.start[i] + p.end[i]) / 2;
    if (m >= from && m <= to && !Number.isNaN(v)) { n++; sum += v; }
  }
  return { mean: n ? sum / n : null, n };
}
/** the non-NaN probes of [from, to] (those starting before `from` but reaching into it too), with k/2 more on each side for the median's edges */
export function visible(p: CghProbeChrom, from: number, to: number, k: number) {
  let i0 = lowerBound(p.start, from), extra = 0;
  while (i0 > 0 && p.end[i0 - 1] >= from) i0--;
  while (i0 > 0 && extra < k >> 1) { i0--; if (!Number.isNaN(p.lr[i0])) extra++; }
  const idx: number[] = [];
  let after = 0;
  for (let i = i0; i < p.start.length; i++) {
    if (Number.isNaN(p.lr[i])) continue;
    idx.push(i);
    if (p.start[i] > to && ++after > k >> 1) break;
  }
  return idx;
}
/** the running median of k probes (k odd), centred; at the ends of the list over the probes there are (fewer) */
export function runningMedian(v: number[], k: number): number[] {
  const h = k >> 1, out = new Array<number>(v.length), w: number[] = [];
  for (let i = 0; i < v.length; i++) {
    w.length = 0;
    for (let j = Math.max(0, i - h); j <= Math.min(v.length - 1, i + h); j++) w.push(v[j]);
    w.sort((a, b) => a - b);
    out[i] = w.length % 2 ? w[w.length >> 1] : (w[w.length / 2 - 1] + w[w.length / 2]) / 2;
  }
  return out;
}

/** the probe columns of a table by names, then by content (the mapping dialog's probe mode): chromosome, position, end, probe name, log ratio(s) */
export function guessProbeCols(header: string[], rows: string[][]): { chrom: number; start: number; end: number; name: number; lr: number[] } {
  const h = header.map(norm), sample = rows.slice(0, 50), used = new Set<number>();
  const col = (names: string[]) => { for (const s of names) { const i = h.findIndex((x, j) => x === s && !used.has(j)); if (i >= 0) { used.add(i); return i; } } return -1; };
  const cells = (j: number) => sample.map(r => (r[j] ?? '').trim().replace(/^"|"$/g, '')).filter(Boolean);
  const share = (j: number, ok: (v: string) => boolean) => { const v = cells(j); return v.length ? v.filter(ok).length / v.length : 0; };
  const free = (ok: (j: number) => boolean) => { for (let j = 0; j < header.length; j++) if (!used.has(j) && ok(j)) { used.add(j); return j; } return -1; };
  const isInt = (v: string) => /^\d{3,}$/.test(v), isLr = (v: string) => /^(na|nan|null)$/i.test(v) || (/^[-+]?\d*[.,]?\d+(e[-+]?\d+)?$/i.test(v) && Math.abs(Number(v.replace(',', '.'))) <= 10);
  let chrom = col(SYN.chrom); if (chrom < 0) chrom = free(j => share(j, v => /^(chr)?(\d{1,2}|X|Y)$/i.test(v)) >= 0.8);
  let start = col(SYN.start); if (start < 0) start = free(j => share(j, isInt) >= 0.95);
  let end = col(SYN.end); if (end < 0 && start >= 0 && start + 1 < header.length && !used.has(start + 1) && share(start + 1, isInt) >= 0.95 && sample.every(r => !isInt(r[start + 1] ?? '') || Number(r[start + 1]) >= Number(r[start]))) { end = start + 1; used.add(end); }
  const name = col(SYN.name);
  let lr = header.flatMap((x, j) => (!used.has(j) && lrColumnSample(x) != null ? [j] : []));
  if (!lr.length) lr = header.flatMap((_, j) => (!used.has(j) && share(j, isLr) >= 0.9 && cells(j).some(v => /[.,]/.test(v)) ? [j] : []));
  return { chrom, start, end, name, lr };
}
