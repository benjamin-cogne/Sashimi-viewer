/**
 * Shallow whole-genome sequencing read through WisecondorX's own output files (Raman L, et al. Nucleic Acids Res
 * 2019;47(4):1605-1614), tab-separated with a header line:
 *  - `<stem>_bins.bed`: chr, start, end, id, ratio, zscore (one row per bin; `nan` for a bin without a value);
 *  - `<stem>_aberrations.bed`: chr, start, end, ratio, zscore, type (gain / loss): the tool's calls;
 *  - `<stem>_segments.bed`: chr, start, end, ratio, zscore: the tool's segments (drawn as lines, optional);
 *  - `<stem>_statistics.txt`: recognised by its name only, not read.
 * A file is recognised by its header line, not by its name; the files of one patient go together by their common stem
 * (the name without its folders, a `.gz`, its extension and the suffix). Ratios, z-scores and calls are the tool's own:
 * nothing is corrected, rescaled nor called again here. The bins are pooled in fixed blocks for the drawings only.
 * Pure: no React, no store (scripts/cnv-wisecondor-check.ts, invented data).
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { chromLength } from '../../standalone/assembly';
import { decodeText } from './cnvFormats';
import { CBS_WORDS, cghBuild, cghChrom, leafOf, nextFileId, type CghCnv, type CghFile } from './cnvIntervals';
import type { CghProbeChrom, ProbeSpec } from './cnvProbes';
import type { ProbeSeg } from './cnvSegment';
import { MASKED_STAINS, type Band } from './depthScan';

export type WcxKind = 'bins' | 'aberrations' | 'segments' | 'statistics' | 'export';
export const WCX = 'WisecondorX';
/** the note every WisecondorX patient carries (its tab, the export's header) */
export const WCX_WARNING = 'Ratios, z-scores and calls are WisecondorX\'s own, read from its files and not recomputed by this page: to confirm in the reference software.';
const HEADS: Record<string, WcxKind> = { 'chr\tstart\tend\tid\tratio\tzscore': 'bins', 'chr\tstart\tend\tratio\tzscore\ttype': 'aberrations', 'chr\tstart\tend\tratio\tzscore': 'segments' };
const EXPORT_MARK = /^# Source: WisecondorX\b/;
const firstLines = (bytes: Uint8Array, n = 4096) => decodeText(bytes.subarray(0, n)).replace(/^﻿/, '').split(/\r\n|\n|\r/);

/** what a file is among WisecondorX's outputs (its bytes, a gzip already unpacked), by its header line; the statistics file by its name; null: not one */
export function wcxKindOf(bytes: Uint8Array, fileName: string): WcxKind | null {
  if (/_statistics\.txt(\.gz)?$/i.test(leafOf(fileName))) return 'statistics';
  // a zip (an .xlsx) or another binary file is never one
  if (bytes[0] === 0x50 && bytes[1] === 0x4b) return null;
  const lines = firstLines(bytes), head = lines.find(l => l.trim() !== '') ?? '';
  if (EXPORT_MARK.test(head)) return 'export';
  const h = head.trim().toLowerCase().split('\t').map(x => x.trim()), at = (n: number) => HEADS[h.slice(0, n).join('\t')];
  // the tool's columns first, other columns after them kept (an HPO column added by a pipeline): the longest known start wins
  return at(h.length) ?? (h.length > 6 ? at(6) : undefined) ?? (h.length > 5 ? at(5) : undefined) ?? null;
}
/** the patient a file is of: its name without folders, `.gz`, extension, the suffix of the four files, and an upload prefix (8 hexadecimal characters, one a letter at least, and a dash) */
export function wcxStem(fileName: string): string {
  const leaf = leafOf(fileName).replace(/\.gz$/i, '').replace(/\.(bed|txt|tsv)$/i, '').replace(/\.wisecondorx-calls$/i, '').replace(/_(bins|aberrations|segments|statistics)$/i, '');
  const cut = leaf.replace(/^(?=\d*[a-f])[0-9a-f]{8}-(?=.)/i, ''); // never eight digits alone: a date in front of the name is the patient's
  return cut || leaf;
}
/** the bin size of a bins file: the commonest end − start + 1 of its first rows (null: no row read) */
export function wcxBinSize(bytes: Uint8Array): number | null {
  const count = new Map<number, number>();
  for (const l of firstLines(bytes, 16384).slice(1, 200)) {
    const f = l.split('\t'), a = Number(f[1]), b = Number(f[2]);
    if (f.length >= 6 && Number.isInteger(a) && Number.isInteger(b) && b >= a) count.set(b - a + 1, (count.get(b - a + 1) ?? 0) + 1);
  }
  let best: number | null = null, n = 0;
  for (const [k, v] of count) if (v > n) { best = k; n = v; }
  return best;
}
/** 10 kb, 2.5 kb, 1 Mb, 500 bp */
export const binSizeText = (bp: number) => (bp >= 1e6 ? `${+(bp / 1e6).toFixed(2)} Mb` : bp >= 1000 ? `${+(bp / 1000).toFixed(1)} kb` : `${bp} bp`);
/** the tab's chip: WGS 10 kb (WGS alone while no bins file gives the size) */
export const wcxChip = (bin: number | null | undefined) => (bin ? `WGS ${binSizeText(bin)}` : 'WGS');
/** how a bins file is read (cnvProbes.ts `parseProbes`): 1-based starts, the ratio as it is (log2), the z-score kept beside it */
export const wcxBinsSpec = (sample: string): ProbeSpec => ({ delim: '\t', headerRow: 0, chrom: 0, start: 1, end: 2, name: -1, lr: 4, z: 5, sample, zeroBased: false, build: null, layout: 'WisecondorX bins', signal: 'log2' });

const num = (t: string | undefined) => { const v = (t ?? '').trim(); if (!v || /^(nan|na|null|none|\.|-|inf|-inf)$/i.test(v)) return null; const n = Number(v); return Number.isFinite(n) ? n : null; };
const pos = (t: string | undefined) => { const v = (t ?? '').trim(); return /^\d+$/.test(v) ? Number(v) : NaN; };
/** a call's id by its place: a class or a note stays on it when its file is read again */
const callId = (key: string, chrom: string, start: number, end: number) => `wx|${key}|${chrom}:${start}-${end}`;
export { CBS_WORDS };
/** an event of the page's segmentation of a WisecondorX patient's bins, made one of its calls by the reader (`fromCbs`) */
export const wcxCbsCall = (key: string, sample: string, line: number, e: { chrom: string; start: number; end: number; kind: 'gain' | 'loss'; mean: number; n: number; noEst?: boolean }): CghCnv =>
  ({ ...wcxCall(key, sample, line, { chrom: e.chrom, start: e.start, end: e.end, kind: e.kind, ratio: Math.round(e.mean * 1e4) / 1e4, z: null, probes: e.n, cbs: true }), ...(e.noEst ? { noEst: true } : {}) });
export interface WcxCalls { cnvs: CghCnv[]; skipped: number; firstSkip: string | null; /** the file's columns after the tool's (or after the export's own), kept as they are: each call's values in `CghCnv.extra` */ extraCols: string[] }
/** the aberrations file's rows as calls: the tool's ratio (log2) and z-score, the type from its `type` column (gain / loss) */
export function parseWcxAberrations(text: string, key: string, sample: string): WcxCalls {
  const lines = text.replace(/^﻿/, '').split(/\r\n|\n|\r/), cnvs: CghCnv[] = [];
  let skipped = 0, firstSkip: string | null = null;
  const skip = (i: number, why: string) => { skipped++; firstSkip ??= `line ${i + 1}: ${why}`; };
  const hi = lines.findIndex(l => l.trim() !== ''), extraCols = (lines[hi] ?? '').split('\t').slice(6).map(x => x.trim());
  for (let i = hi + 1; i < lines.length; i++) {
    if (!lines[i].trim()) continue;
    const f = lines[i].split('\t'), chrom = cghChrom(f[0] ?? ''), start = pos(f[1]), end = pos(f[2]), t = (f[5] ?? '').trim().toLowerCase();
    if (!chrom || chrom === 'chrM') { skip(i, `chromosome "${(f[0] ?? '').trim()}" not read`); continue; }
    if (!(start >= 1 && end >= start)) { skip(i, 'invalid coordinates'); continue; }
    const ratio = num(f[3]), kind = t === 'gain' ? 'gain' as const : t === 'loss' ? 'loss' as const : null;
    if (!kind) { skip(i, `type "${t}" is neither gain nor loss`); continue; }
    cnvs.push({ ...wcxCall(key, sample, cnvs.length, { chrom, start, end, kind, ratio, z: num(f[4]) }), ...(extraCols.length ? { extra: extraCols.map((_, j) => (f[6 + j] ?? '').trim()) } : {}) });
  }
  return { cnvs, skipped, firstSkip, extraCols };
}
function wcxCall(key: string, sample: string, line: number, r: { chrom: string; start: number; end: number; kind: 'gain' | 'loss'; ratio: number | null; z: number | null; probes?: number | null; classification?: string; note?: string; cbs?: boolean }): CghCnv {
  if (r.cbs) return { ...wcxCall(key, sample, line, { ...r, cbs: false }), id: `${callId(key, r.chrom, r.start, r.end)}|cbs`, typeText: `${r.kind === 'loss' ? 'Loss' : 'Gain'} (${CBS_WORDS})`, fromCbs: true };
  return { id: callId(key, r.chrom, r.start, r.end), sample, sampleKey: key, chrom: r.chrom, start: r.start, end: r.end, cytoband: '', genes: [], sizeKb: (r.end - r.start + 1) / 1000, kind: r.kind,
    typeText: `${r.kind === 'loss' ? 'Loss' : 'Gain'} (${WCX})`, probes: r.probes ?? null, logRatio: r.ratio, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false,
    classification: r.classification ?? '', classRest: '', note: r.note ?? '', line, ...(r.z != null ? { z: r.z } : {}) };
}
/** a segment of the tool: its ratio (`mean`) and its z-score against the reference samples */
export type WcxSeg = ProbeSeg & { z?: number | null };
/** the segments file's rows, per chromosome, sorted: drawn as lines (their ratio), never called */
export function parseWcxSegments(text: string): Map<string, WcxSeg[]> {
  const out = new Map<string, WcxSeg[]>(), lines = text.replace(/^﻿/, '').split(/\r\n|\n|\r/), hi = lines.findIndex(l => l.trim() !== '');
  for (let i = hi + 1; i < lines.length; i++) {
    const f = lines[i].split('\t'), chrom = cghChrom(f[0] ?? ''), start = pos(f[1]), end = pos(f[2]), mean = num(f[3]);
    if (!chrom || chrom === 'chrM' || !(start >= 1 && end >= start) || mean == null) continue;
    let a = out.get(chrom); if (!a) out.set(chrom, a = []);
    a.push({ chrom, i0: 0, i1: 0, start, end, n: 0, mean, z: num(f[4]) });
  }
  for (const a of out.values()) a.sort((x, y) => x.start - y.start);
  return out;
}

/**
 * The tool's segment lying under an interval (an event of the page's own segmentation): the one covering most of it,
 * with the share of the interval it covers and how many segments touch it. Null when none does.
 * Nothing is computed from it: the segment's ratio and z-score are the tool's.
 */
export function wcxSegUnder(segs: WcxSeg[] | undefined, start: number, end: number): { seg: WcxSeg; share: number; n: number } | null {
  let best: WcxSeg | null = null, bo = 0, n = 0;
  for (const s of segs ?? []) { const o = Math.min(end, s.end) - Math.max(start, s.start) + 1; if (o <= 0) continue; n++; if (o > bo) { bo = o; best = s; } }
  return best ? { seg: best, share: bo / (end - start + 1), n } : null;
}
/** that segment in words: `ratio -0.12 · z -1.3 · covers 96 %` (`2 segments` when several touch the interval) */
export const wcxSegText = (u: { seg: WcxSeg; share: number; n: number } | null): string => (!u ? 'no segment in the file'
  : `ratio ${(Math.round(u.seg.mean * 100) / 100 || 0).toFixed(2)} · z ${u.seg.z == null ? 'not given' : u.seg.z.toFixed(1)} · covers ${Math.round(Math.min(1, u.share) * 100)} %${u.n > 1 ? ` · ${u.n} segments` : ''}`);

/** a WisecondorX patient: its calls (the aberrations file's, none while only the bins are given), its bins kept by the store as any patient's probes */
export function wcxFile(stem: string, fileName: string, build: GenomeBuild | null = null): CghFile {
  const id = nextFileId('wcx'), safe = stem.replace(/[\\/:*?"<>|]+/g, '_');
  return {
    id, name: leafOf(fileName), saveAs: `${safe}.wisecondorx-calls.txt`, format: 'interval', build, buildText: null, meta: [['Source', `${WCX} files (shallow whole-genome sequencing)`]],
    lines: [], eol: '\n', classCol: null, classSuffix: '', headerLine: null, commentCol: null,
    samples: [{ key: `${id}:${stem}`, name: stem, fileId: id, declaredCalls: null, cnvs: [], sex: null }],
    warnings: [], delim: '\t', spec: null, skipped: 0, firstSkip: null, wcx: { stem, bin: null, calls: null, bins: null },
  };
}
/** the header lines of the patient's tab tooltip */
export const wcxMeta = (w: NonNullable<CghFile['wcx']>): [string, string][] => [['Source', `${WCX} files (shallow whole-genome sequencing)`], ['Calls file', w.calls ?? 'none (bins only)'], ['Bins file', w.bins ?? 'none'], ...(w.bin ? [['Bin size', binSizeText(w.bin)] as [string, string]] : []), ...(w.segs ? [['Segments', 'given (drawn as lines)'] as [string, string]] : [])];
export const isWcx = (f: CghFile | undefined | null): boolean => !!f?.wcx;

// ---- the bins: counts, noise, pooling (display only) ----
/** the bins with a value lying wholly inside [start, end] */
export function countBins(p: CghProbeChrom | undefined, start: number, end: number): number | null {
  if (!p) return null;
  let lo = 0, hi = p.start.length;
  while (lo < hi) { const m = (lo + hi) >> 1; if (p.start[m] < start) lo = m + 1; else hi = m; }
  let n = 0;
  for (let i = lo; i < p.start.length && p.start[i] <= end; i++) if (p.end[i] <= end && !Number.isNaN(p.lr[i])) n++;
  return n;
}
// ---- the mask of the centromeres and heterochromatin: the read-depth scan's own (depthScan.ts MASKED_STAINS) ----
/** the cytobands per chromosome (UCSC, 0-based half-open), of the build chosen for the patient */
export type MaskBands = Map<string, Band[]>;
/** the mask in words */
export const MASK_WORDS = `cytobands ${[...MASKED_STAINS].join(', ')}`;
/** a call of the tool is marked (a chip; listed as any other) when at least this share of its length lies in masked bands */
export const MASK_CALL_SHARE = 0.5;
/** the masked stretches of a chromosome (0-based half-open), sorted and joined */
export function maskSpans(bands: Band[] | undefined): [number, number][] {
  const out: [number, number][] = [];
  for (const b of (bands ?? []).filter(b => MASKED_STAINS.has(b.stain)).sort((a, b) => a.start - b.start)) {
    const last = out[out.length - 1];
    if (last && b.start <= last[1]) last[1] = Math.max(last[1], b.end); else out.push([b.start, b.end]);
  }
  return out;
}
export interface MaskedBins { byChrom: Map<string, CghProbeChrom>; /** the bins overlapping a masked band, and those of them the file gives a value */ masked: number; maskedValued: number }
/**
 * The bins as the page uses them under the mask: a bin overlapping a masked band (any overlap, the scan's rule) has no
 * value (ratio and z-score NaN). The file's arrays are not written: masked chromosomes get new ones, the others are shared.
 */
export function maskBins(byChrom: Map<string, CghProbeChrom>, bands: MaskBands): MaskedBins {
  const out = new Map<string, CghProbeChrom>();
  let masked = 0, maskedValued = 0;
  for (const [chrom, p] of byChrom) {
    const spans = maskSpans(bands.get(chrom));
    let lr: Float32Array | null = null, z: Float32Array | undefined, done = 0;
    for (const [a, b] of spans) {
      // the first bin ending after the span's start (ends rise with the starts); a bin reached by two spans is counted once
      let lo = done, hi = p.end.length;
      while (lo < hi) { const m = (lo + hi) >> 1; if (p.end[m] <= a) lo = m + 1; else hi = m; }
      for (let i = lo; i < p.start.length && p.start[i] - 1 < b; i++) {
        if (!lr) { lr = Float32Array.from(p.lr); z = p.z && Float32Array.from(p.z); }
        masked++; if (!Number.isNaN(p.lr[i])) maskedValued++;
        lr[i] = NaN; if (z) z[i] = NaN;
        done = i + 1;
      }
    }
    out.set(chrom, lr ? { ...p, lr, ...(z ? { z } : {}) } : p);
  }
  return { byChrom: out, masked, maskedValued };
}
/** the share of a call's length (1-based, ends included) lying in masked bands */
export function maskedShare(c: { chrom: string; start: number; end: number }, bands: MaskBands): number {
  let n = 0;
  for (const [a, b] of maskSpans(bands.get(c.chrom))) n += Math.max(0, Math.min(c.end, b) - Math.max(c.start - 1, a));
  return n / (c.end - c.start + 1);
}
export const inMask = (c: { chrom: string; start: number; end: number }, bands: MaskBands) => maskedShare(c, bands) >= MASK_CALL_SHARE;
/** the mask of a patient as it stands: applied, switched off, or not applicable (and why) */
export type MaskState = { on: true; masked: number; maskedValued: number } | { on: false; why: 'off' | 'no-build' | 'reading' | 'failed' };
export const maskStateText = (m: MaskState): string => (m.on ? `on (${MASK_WORDS}: ${m.masked} bins left out, ${m.maskedValued} of them with a value in the file)`
  : m.why === 'off' ? 'off (every bin and call shown)' : `not applied (${m.why === 'failed' ? 'cytobands not read' : m.why === 'no-build' ? 'no build chosen' : 'cytobands being read'})`);

export interface WcxStats { n: number; noValue: number; /** MAD of the differences between neighbouring bins × 1.4826 / √2 (cnvSegment.ts `noiseOf`) */ noise: number | null; noY: boolean; chroms: number }
/** `byChrom`: the file's bins (their number, those it gives no value); `used`: the bins under the mask (the noise), the file's when absent */
export function wcxStats(byChrom: Map<string, CghProbeChrom>, noiseOf: (m: Map<string, CghProbeChrom>) => number, used: Map<string, CghProbeChrom> = byChrom): WcxStats {
  let n = 0, noValue = 0;
  for (const p of byChrom.values()) { n += p.lr.length; for (let i = 0; i < p.lr.length; i++) if (Number.isNaN(p.lr[i])) noValue++; }
  const s = noiseOf(used);
  return { n, noValue, noise: Number.isFinite(s) ? s : null, noY: !byChrom.has('chrY'), chroms: byChrom.size };
}
/** the builds whose chromosomes hold every bin (a bin may end past the chromosome's end by less than a bin) */
export function wcxBuildFit(byChrom: Map<string, CghProbeChrom>, bin: number): Record<GenomeBuild, boolean> {
  const fit = (b: GenomeBuild) => [...byChrom].every(([c, p]) => { const len = chromLength(b, c); return !len || !p.end.length || p.end[p.end.length - 1] < len + bin; });
  return { GRCh37: fit('GRCh37'), GRCh38: fit('GRCh38') };
}

/** bins pooled in fixed blocks of `width` bp, for the drawings only: each pool the mean of its bins with a value, `n` their number */
export interface PooledChrom extends CghProbeChrom { n: Uint16Array; width: number }
/** a pool is drawn when at least this share of the bins it can hold (width / bin size) has a value */
export const POOL_MIN_SHARE = 0.2;
/** the widths of the three views: the whole genome, a chromosome, the call window */
export const POOL_GENOME = 1_000_000, POOL_CHROM = 100_000, POOL_CALL = 50_000;
/** bins in the moving median of the call window's pools */
export const POOL_MEDIAN = 5;
/**
 * Fixed blocks from the chromosome's first base: block k holds the bins starting in (k·width, (k + 1)·width]. Its value
 * is the mean of the ratios of its bins with a value; a block with fewer than POOL_MIN_SHARE of its nominal bins
 * (width / bin) valued is left out. The z-score is not pooled (the mean of z-scores is not a z-score).
 */
export function poolBins(p: CghProbeChrom, width: number, bin: number): PooledChrom {
  const need = Math.max(1, Math.ceil(POOL_MIN_SHARE * Math.max(1, Math.round(width / Math.max(1, bin)))));
  const s: number[] = [], v: number[] = [], k: number[] = [];
  let cur = -1, sum = 0, n = 0;
  const flush = () => { if (cur >= 0 && n >= need) { s.push(cur * width + 1); v.push(sum / n); k.push(n); } sum = 0; n = 0; };
  for (let i = 0; i < p.start.length; i++) {
    const b = Math.floor((p.start[i] - 1) / width);
    if (b !== cur) { flush(); cur = b; }
    const x = p.lr[i];
    if (!Number.isNaN(x)) { sum += x; n++; }
  }
  flush();
  return { start: Uint32Array.from(s), end: Uint32Array.from(s, a => a + width - 1), lr: Float32Array.from(v), name: [], n: Uint16Array.from(k, x => Math.min(65535, x)), width };
}
/** the pooling of a view for a bin size: none (0) when the bins are already about that wide */
export const poolWidth = (target: number, bin: number | null | undefined) => (bin && target >= bin * 1.5 ? target : 0);
/** the window a call opens on: 10 Mb around it on whole megabases, or twice its size for a call over 5 Mb; kept on the chromosome */
export function wcxWindow(c: { start: number; end: number }, chromLen: number): [number, number] {
  const size = c.end - c.start + 1, mid = (c.start + c.end) / 2, half = Math.max(5e6, size);
  let a = Math.round((mid - half) / 1e6) * 1e6, b = a + 2 * half;
  if (chromLen > 0) { if (b > chromLen) { a -= b - chromLen; b = chromLen; } if (a < 0) { b = Math.min(chromLen, b - a); a = 0; } } else if (a < 0) { b -= a; a = 0; }
  return [Math.round(a), Math.round(b)];
}

// ---- the export, and its reading back ----
const flat = (t: string) => t.replace(/[\t\r\n]+/g, ' ').trim();
const COLS = ['Chromosome', 'Start', 'Stop', 'Cytoband', 'Size(kb)', 'Type', '#Bins', 'Ratio (log2)', 'z-score', 'Copies', 'ISCN', 'Classification', 'Comment'];
/** a WisecondorX patient's calls as a tab-separated table: header lines (#: source, files, bin size, build as chosen, date), then one row per call */
/** the column saying which calls lie in masked bands */
export const SRC_COL = 'Call source', GROUP_COL = 'CNV group', MASK_COL = 'In masked bands', MASK_HEAD = 'Centromere / heterochromatin mask';
export function exportWcx(file: CghFile, at: Date, o: { stats?: WcxStats | null; sex?: string | null; mask?: MaskState | null; /** the settings of the page's segmentation, said when calls come from it */ cbs?: string }, cell: { band: (c: CghCnv) => string; copies: (c: CghCnv) => string; iscn: (c: CghCnv) => string; cls: (c: CghCnv) => string; note: (c: CghCnv) => string; group?: (c: CghCnv) => string }): string {
  const w = file.wcx!, st = o.stats;
  const cs = file.samples.flatMap(x => x.cnvs), grp = cell.group && cs.some(c => cell.group!(c)) ? cell.group : undefined;
  const out = [
    `# Source: ${WCX} files (shallow whole-genome sequencing)`,
    `# Calls file: ${w.calls ? flat(w.calls) : `none (bins only): calls detected by this page from the bins (${o.cbs ?? 'settings not recorded'}), not by ${WCX}`}`,
    `# Bins file: ${w.bins ? flat(w.bins) : 'none'}`,
    `# Bin size: ${w.bin ? `${binSizeText(w.bin)}${w.bin >= 1000 ? ` (${w.bin} bp)` : ''}` : 'not known (no bins file)'}`,
    ...(st ? [`# Bins: ${st.n} (${st.noValue} without value); bin noise ${st.noise != null ? st.noise.toFixed(3) : 'N/A'}${st.noY ? '; no chrY bins' : ''}`] : []),
    ...(o.mask ? [`# ${MASK_HEAD}: ${maskStateText(o.mask)}${o.mask.on ? `; calls with ${MASK_CALL_SHARE * 100} % or more of their length in these bands say yes in the column "${MASK_COL}" (marked on the page, listed as any other)` : ''}`] : []),
    `# Sample: ${file.samples.map(x => x.name).join(', ')}`,
    `# Build: ${file.build ?? 'none chosen'}${file.build ? (file.buildPicked ? ' (chosen at import: the WisecondorX files state none)' : '') : ''}`,
    ...(o.sex ? [`# Sex: ${o.sex}`] : []),
    `# Date: ${at.toISOString().slice(0, 19).replace('T', ' ')}`,
    ...(w.calls ? [`# ${WCX_WARNING}`] : []),
    `# Copies are estimated by this page from the ratio (log2), as for an array: indicative only.`,
  ];
  const nCbs = cs.filter(c => c.fromCbs).length;
  if (nCbs) out.push(`# Calls ${CBS_WORDS}: ${nCbs}, added by the reader from this page's segmentation of the bins (${o.cbs ?? 'settings not recorded'}); not called by ${WCX}`);
  const noBand = cs.filter(c => !cell.band(c)).length;
  if (noBand) out.push(`# Rows without a cytoband (UCSC cytobands not read): ${noBand}`);
  const xc = w.extraCols ?? [];
  out.push([...COLS, MASK_COL, SRC_COL, ...(grp ? [GROUP_COL] : []), ...xc].join('\t'));
  for (const c of cs) out.push([c.chrom, c.start, c.end, cell.band(c), c.sizeKb.toFixed(2), c.kind === 'loss' ? 'Loss' : 'Gain', c.probes ?? '', c.logRatio ?? '', c.z ?? '',
    cell.copies(c), cell.iscn(c), flat(cell.cls(c)), flat(cell.note(c)), c.maskShare != null ? 'yes' : 'no', c.fromCbs || !w.calls ? CBS_WORDS : WCX, ...(grp ? [flat(grp(c))] : []), ...xc.map((_, j) => flat(c.extra?.[j] ?? ''))].join('\t'));
  return out.join('\n') + '\n';
}
export interface WcxExportRead extends WcxCalls { stem: string; build: GenomeBuild | null; bin: number | null; calls: string | null; sex: 'male' | 'female' | null;
  /** the mask the table was exported with: on, off; null: not stated, or not applied then */ mask: boolean | null; /** its rows marked as lying in masked bands */ inMask: number }
/** the bin size a header line gives (10 kb, 1 Mb, 500 bp) */
const binOfText = (t: string): number | null => { const x = t.match(/\((\d+) bp\)/); if (x) return Number(x[1]); const m = t.match(/([\d.]+)\s*(bp|kb|Mb)\b/); return m ? Math.round(Number(m[1]) * (m[2] === 'Mb' ? 1e6 : m[2] === 'kb' ? 1000 : 1)) : null; };
/** an exported table read back: the calls with their classes and notes, the sample, the build and the bin size its header states */
export function parseWcxExport(text: string, key: (stem: string) => string, fileName: string): WcxExportRead {
  const lines = text.replace(/^﻿/, '').split(/\r\n|\n|\r/), meta = new Map<string, string>();
  let hi = -1;
  for (let i = 0; i < lines.length; i++) { const l = lines[i]; if (l[0] === '#') { const m = l.match(/^#\s*([^:]+):\s*(.*)$/); if (m && !meta.has(m[1])) meta.set(m[1], m[2].trim()); continue; } if (l.trim()) { hi = i; break; } }
  if (hi < 0) throw new Error('no table under the header lines');
  const h = lines[hi].split('\t').map(x => x.trim()), col = (n: string) => h.indexOf(n);
  const cC = col('Chromosome'), cS = col('Start'), cE = col('Stop'), cT = col('Type'), cN = col('#Bins'), cR = col('Ratio (log2)'), cZ = col('z-score'), cK = col('Classification'), cM = col('Comment'), cX = col(MASK_COL), cF = col(SRC_COL);
  const own = new Set<string>([...COLS, MASK_COL, SRC_COL, GROUP_COL]), xi = h.map((n, i) => (own.has(n) ? -1 : i)).filter(i => i >= 0), extraCols = xi.map(i => h[i]);
  if (cC < 0 || cS < 0 || cE < 0 || cT < 0) throw new Error('columns Chromosome, Start, Stop, Type not found');
  const stem = meta.get('Sample')?.trim() || wcxStem(fileName), k = key(stem), cnvs: CghCnv[] = [];
  let skipped = 0, firstSkip: string | null = null, marked = 0;
  for (let i = hi + 1; i < lines.length; i++) {
    if (!lines[i].trim()) continue;
    const f = lines[i].split('\t'), chrom = cghChrom(f[cC] ?? ''), start = pos(f[cS]), end = pos(f[cE]), t = (f[cT] ?? '').trim().toLowerCase();
    const inMask = cX >= 0 && /^yes$/i.test((f[cX] ?? '').trim()); if (inMask) marked++;
    const kind = t === 'gain' ? 'gain' as const : t === 'loss' ? 'loss' as const : null;
    if (!chrom || !(start >= 1 && end >= start) || !kind) { skipped++; firstSkip ??= `line ${i + 1}: chromosome, coordinates or type not read`; continue; }
    const n = cN >= 0 ? num(f[cN]) : null;
    cnvs.push(wcxCall(k, stem, cnvs.length, { chrom, start, end, kind, ratio: cR >= 0 ? num(f[cR]) : null, z: cZ >= 0 ? num(f[cZ]) : null, probes: n != null && Number.isInteger(n) && !inMask ? n : null, // a row in masked bands: its count left the masked bins out, so it is not a count of the call's bins (counted again with the bins file)
      classification: cK >= 0 ? (f[cK] ?? '').trim() : '', note: cM >= 0 ? (f[cM] ?? '').trim() : '', cbs: cF >= 0 && /\bcbs\b/i.test(f[cF] ?? '') }));
    if (xi.length) cnvs[cnvs.length - 1] = { ...cnvs[cnvs.length - 1], extra: xi.map(i => (f[i] ?? '').trim()) };
  }
  const calls = meta.get('Calls file') ?? null, sx = meta.get('Sex')?.toLowerCase(), mk = meta.get(MASK_HEAD) ?? '';
  return { cnvs, skipped, firstSkip, extraCols, stem, build: cghBuild(meta.get('Build')), bin: binOfText(meta.get('Bin size') ?? ''), calls: calls && !/^none\b/.test(calls) ? calls : null, sex: sx === 'male' || sx === 'female' ? sx : null,
    mask: /^on\b/.test(mk) ? true : /^off\b/.test(mk) ? false : null, inMask: marked };
}
