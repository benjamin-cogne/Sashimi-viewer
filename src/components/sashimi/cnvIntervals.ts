/**
 * Array-CGH calls for the SV browser: the interval tables exported per sample by Agilent CytoGenomics (a few header
 * lines, `Genome hg19`, `Record Name …`, then one row per call: Chromosome, Start, Stop, Cytoband, Gene Name, Size(kb),
 * Type, #Probes, Mean Log Ratio, ISCN, Suppress, Classification), any other table once its columns are mapped, or a BED
 * file (chrom, start, end, name). The SV VCF is read in cnvVcf.ts, the bytes (encodings, .xlsx, .gz) in cnvFormats.ts.
 *
 * Columns are found by their header, not by their place. Positions of the interval table are read as the ISCN of the
 * same row writes them (1-based, the first and last probe of the call); a BED's start is 0-based and moved to 1-based.
 * The copy number comes from the ISCN (x0, x1, x3, x4…; `amp` for a high-level gain), the type from the Type column
 * (else from the copy number, else from the log ratio's sign). A file is never sent anywhere: the calls stay in this
 * tab, with the classification typed in the table, and can be written back as the same table.
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { parOf } from './cnvMosaic';
import { chromLength } from '../../standalone/assembly';
import { norm, parseNum, parsePos, parseRegion, copiesOf, splitDelimited, joinDelimited, splitRecords, eolOf, OWN_ISCN_HEADER, isOwnIscnHeader, OWN_GROUP_HEADER, isOwnGroupHeader, detectTable, autoCols, AUTO_OPTS, SIZE_MULT, NeedsMapping, lrSignalOf, isLrName, signalWord, toLog2, type MapSpec } from './cnvMapping';

/** a position with thousands commas; a call's size from kb (2.61 Mb, 450 kb, 12.5 kb, 800 bp): shared by the page's parts */
export const fmtBp = (n: number) => Math.round(n).toLocaleString('en-US');
export const sizeText = (kb: number) => (kb >= 1000 ? `${(kb / 1000).toFixed(2)} Mb` : kb >= 1 ? `${kb.toFixed(kb >= 100 ? 0 : 1)} kb` : `${Math.round(kb * 1000)} bp`);
export type CghKind = 'loss' | 'gain';
export type CghSex = 'male' | 'female';
/** a sex as the tabs and the Compare heads show it */
export const SEX_MARK: Record<CghSex, string> = { male: '♂', female: '♀' };
/** a sex as a header line may write it (Gender / Sex: Male, F, Femme…) */
const sexOf = (v: string | null | undefined): CghSex | null => (!v ? null : /^\s*(m|male|homme|masculin)\b/i.test(v) ? 'male' : /^\s*(f|female|femme|f[ée]minin)\b/i.test(v) ? 'female' : null);
export interface CghCnv {
  /** unique within the tab: file, row */
  id: string;
  sample: string;
  /** the sample's key (its file and name) */
  sampleKey: string;
  /** chr1…chr22, chrX, chrY */
  chrom: string;
  /** 1-based inclusive, as in the file's ISCN */
  start: number; end: number;
  /** as written: p31.1, p11.2 - p11.1 */
  cytoband: string;
  genes: string[];
  /** the file's Size(kb), else (end - start) / 1000 */
  sizeKb: number;
  kind: CghKind;
  /** the Type column as written (Deletion, Amplification), or the BED name */
  typeText: string;
  /** null when the file gives no probe count (a BED) */
  probes: number | null;
  logRatio: number | null;
  iscn: string | null;
  /** copies from the ISCN (x1 → 1); null for `amp` or no ISCN; `copiesHi` for a range (x1~2, mosaic) */
  copies: number | null; copiesHi: number | null; amp: boolean;
  suppressed: boolean;
  /** the classification as given (the text before `;;`), and what followed it, kept for the export */
  classification: string; classRest: string;
  /** the file's comment on the call (a Comment / Note column), else '' */
  note: string;
  /** the file's line of this call (0-based), for the export */
  line: number;
  /** the call's p-value, when the file gives one (CytoGenomics' interval-based report) */
  pval?: number | null;
  /** detected from the probes (cnvSegment.ts), not in the file: drawn, never exported */
  fromProbes?: boolean;
  /** a WisecondorX patient's call added by the reader from this page's segmentation of the bins (CBS): in the table, classified, annotated and exported like the tool's, marked "from CBS" */
  fromCbs?: boolean;
  /** a WisecondorX call's values of the calls file's other columns (`wcx.extraCols`, e.g. HPO): not used, written back at export */
  extra?: string[];
  /** typed by its copy number on chrX outside the PARs (x1 / x2, with or without a sex in the file): x1 kept as a loss, x2 as a gain; the one normal for the patient's current sex is not listed (`passes`) */
  cnSex?: boolean;
  /** a probe event read on request outside the standard model (chrY of a patient not declared male): listed, with no copy-number nor mosaic estimate */
  noEst?: boolean;
  /** the call's z-score, when its file gives one (WisecondorX aberrations) */
  z?: number;
  /** a WisecondorX call with half its length or more in masked cytobands (centromeres, heterochromatin) while the mask is on: that share (0.5–1), shown as a chip; the call is listed as any other (set by the store) */
  maskShare?: number;
}
export interface CghSample { key: string; name: string; fileId: string; declaredCalls: number | null; cnvs: CghCnv[];
  /** the sex a header line gives (Gender, Sex), else null */
  sex: CghSex | null }
export interface CghFile {
  /** the file's name (for a file of a zip: zip › path inside), and the name its export is saved under */
  id: string; name: string; saveAs: string; format: 'interval' | 'bed' | 'vcf' | 'probes';
  /** the build the file states (Genome hg19 → GRCh37), null when it states none */
  build: GenomeBuild | null; buildText: string | null;
  /** the file states no build and the user chose one in the import question (the select stays, to change it) */
  buildPicked?: boolean;
  /** the file states no build and took the one its probe file states (shown in the question's build select, with a note; changed there like a chosen one) */
  buildFrom?: 'probes';
  /** the header lines as key / value (Array Design Info, Creation Date…) */
  meta: [string, string][];
  lines: string[]; eol: string;
  /** each line's own ending when the file mixes them (a CR LF title line, LF after), written back as read */
  eols?: string[];
  /** the Classification column (interval table), or null (a BED: the class is added as a last column; a VCF: in INFO) */
  classCol: number | null;
  /** whether the file's classifications end with `;;` (written the same way back) */
  classSuffix: string;
  /** the header line (interval table) and its Comment / Note column, if any (else one is added at the export) */
  headerLine: number | null; commentCol: number | null;
  samples: CghSample[];
  warnings: string[];
  /** the delimiter (tab for the software's own export), and the columns this file was read with (null for a BED and an interval-based report) */
  delim: string; spec: MapSpec | null;
  /** the zip's patient name, to read the file again with other columns */
  fallback?: string;
  /** rows not read (unreadable, or a Type value set to ignore) and the first reason; whether a remembered mapping was used */
  skipped: number; firstSkip: string | null; remembered?: boolean;
  /** a probes-only patient whose "probes" are sequencing bins (a bedGraph or CNVkit .cnr of log2 ratios): not an array's */
  seq?: true;
  /** a patient made by a read-depth scan (cgh.addComputed), not from a probe file: its bin size (bp) and its own detection settings */
  scan?: { bin: number | null; minProbes?: number; minLr?: number; /** the depth from the index (its chromosome view opens at ±0.2), or from counted reads (shallow sequencing) */ source?: 'index' | 'reads' };
  /** a patient read from WisecondorX's files (cnvWisecondor.ts): the stem its files share, its bin size (bp, null without a bins file), the names of its aberrations and bins files, the tool's segments when given */
  wcx?: { stem: string; bin: number | null; calls: string | null; bins: string | null; /** the calls file's columns after the tool's, kept for the export */ extraCols?: string[]; segs?: Map<string, { chrom: string; i0: number; i1: number; start: number; end: number; n: number; mean: number; /** the tool's z-score of the segment (against its reference samples), null when not given */ z?: number | null }[]> };
}

/** chr1, 1, CHR1, Chr1, chrX, X, 23, 24 → chr1, chrX, chrY; chrM for M / MT (skipped by the readers); null for anything else */
export function cghChrom(s: string): string | null {
  const m = s.trim().match(/^(?:chr)?(\d{1,2}|X|Y|M|MT)$/i);
  if (!m) return null;
  const c = m[1].toUpperCase();
  if (c === '23') return 'chrX';
  if (c === '24') return 'chrY';
  if (/^\d+$/.test(c) && (+c < 1 || +c > 22)) return null;
  return `chr${c === 'MT' ? 'M' : c}`;
}
export function cghBuild(s: string | null | undefined): GenomeBuild | null {
  if (!s) return null;
  if (/hg19|grch37|b37/i.test(s)) return 'GRCh37';
  if (/hg38|grch38/i.test(s)) return 'GRCh38';
  return null;
}
/** copies from an ISCN: …(72523846_72667555)x1, x1~2, amp */
function iscnCopies(iscn: string | null): { copies: number | null; copiesHi: number | null; amp: boolean } {
  const m = iscn?.match(/\)\s*x\s*(\d+)(?:\s*~\s*(\d+))?/i);
  if (m) return { copies: +m[1], copiesHi: m[2] ? +m[2] : null, amp: false };
  return { copies: null, copiesHi: null, amp: !!iscn && /\)\s*amp\b/i.test(iscn) };
}
/** a loss or a gain as a Type cell says it (deletion, CN loss, hemizygous, perte, x1, CN=1, 1 copy; dup, amp, trip, CN gain, x3…) */
/** how a call added from the page's segmentation (CBS) is named (table, export) and recognised when its export is read back */
export const CBS_WORDS = 'from CBS';
export const kindOfText = (raw: string): CghKind | null => {
  const t = raw.normalize('NFD').replace(/[\u0300-\u036f]/g, '');
  return /del|loss|perte|hemi|\bx[01]\b|\bcn\s*[=:]?\s*[01]\b|\b[01]\s*cop/i.test(t) ? 'loss'
    : /amp|gain|dup|trip|\bx[3-9]\b|\bcn\s*[=:]?\s*([3-9]|\d\d)\b|\b[3-9]\s*cop/i.test(t) ? 'gain' : null;
};
/** a copy-neutral call (LOH, ROH, AOH, cnLOH, UPD): skipped, counted */
export const isLohText = (t: string) => /\b(?:cn-?)?loh\b|\b[ar]oh\b|heterozygosity|homozygosity|copy[- ]?neutral|uniparental|\bupd\b/i.test(t);
/** a call's coordinates as read are usable: whole numbers, not negative, and within the chromosome when the file states its build; else the row is left out, counted, never repaired */
const coordsOk = (chrom: string, a: number, b: number, build: GenomeBuild | null) =>
  Number.isSafeInteger(a) && Number.isSafeInteger(b) && a >= 0 && b >= 0 && Math.max(a, b) <= ((build && chromLength(build, chrom)) || Number.MAX_SAFE_INTEGER);
const BAD_COORDS = 'ignored: invalid coordinates (negative, not a whole number, or beyond the chromosome\'s end)';
/** a count said in a warning: 3 rows, 1 row */
const count = (n: number, one: string, many = `${one}s`) => `${n} ${n === 1 ? one : many}`;
/** the classification cell: the class before `;;`, and the rest */
function splitClass(cell: string): { classification: string; classRest: string } {
  const i = cell.indexOf(';;');
  return i < 0 ? { classification: cell.trim(), classRest: '' } : { classification: cell.slice(0, i).trim(), classRest: cell.slice(i) };
}

/** the name an export is saved under: `.classified` before the extension, once (a file exported here and read back keeps its name) */
export const classifiedName = (leaf: string) => leaf.replace(/(\.classified)?(\.[^.]+)?$/i, (_m, _c, ext?: string) => `.classified${ext || '.txt'}`);
let fileSeq = 0;
/** a file's id, unique within the tab */
export const nextFileId = (prefix = 'cgh') => `${prefix}${++fileSeq}`;
/** a BED of three columns: no type to read */
class UntypedBed extends Error {}
/** the file's name without its folders (a zip's path) */
export const leafOf = (fileName: string) => fileName.split(/[›/\\]/).pop()!.trim();
/**
 * One file's text: an interval table (CytoGenomics, or mapped by `spec`) or a BED. Throws when no call can be read,
 * NeedsMapping when it is a delimited table whose columns are not recognised. The sample is the table's Record Name,
 * else `fallbackSample` (a zip's name: one patient per zip), else the file's name. An .xlsx (read as tab-separated
 * text) is exported as .classified.txt.
 */
export function parseCghFile(text: string, fileName: string, fallbackSample?: string, spec?: MapSpec): CghFile {
  const eol = eolOf(text), lines = splitRecords(text);
  const id = nextFileId();
  const leaf = leafOf(fileName);
  const base = fallbackSample ?? leaf.replace(/\.(txt|tsv|csv|bed|xlsx?)$/i, '');
  let f: Omit<CghFile, 'saveAs'>;
  const ab = spec ? -1 : aberrationHeader(lines);
  if (ab >= 0) f = parseAberrations(lines, id, fileName, base, eol, ab);
  else if (spec) f = parseInterval(lines, id, fileName, base, eol, spec);
  else {
    const hi = lines.findIndex(l => { const c = l.split('\t').map(norm); return c.includes('chromosome') && c.includes('start') && (c.includes('stop') || c.includes('end')); });
    try {
      // a log-ratio column whose header states no base and is not the software's own (`lrSignalOf`: LogRatio, Log Ratio, LR, ratio…;
      // log10 in Agilent Feature Extraction's files) is asked in the column dialog, never read silently as log2 nor left out
      if (hi >= 0) { const raw = lines[hi].split('\t'), lrc = autoCols(raw.map(norm)).lr; if (raw.some((h, j) => (j === lrc || isLrName(h)) && !lrSignalOf(h, 'calls', raw))) { const e = new NeedsMapping(`${fileName}: the log-ratio column does not say what it holds (log2, log10 or a linear ratio)`); e.signal = true; throw e; } }
      f = hi >= 0 ? parseInterval(lines, id, fileName, base, eol, { cols: autoCols(lines[hi].split('\t').map(norm)), opts: AUTO_OPTS(hi) }) : parseBed(lines, id, fileName, base, eol);
    } catch (e) {
      // a delimited table whose columns are not recognised (or with no header row): the caller asks which column is which
      if (e instanceof NeedsMapping) throw e;
      if (!(e instanceof UntypedBed) && detectTable(lines)) throw new NeedsMapping((e as Error).message);
      throw e;
    }
  }
  const ends = text.replace(/^\uFEFF/, '').match(/\r\n|\n|\r/g) ?? [];
  const eols = !text.includes('"') && ends.length === lines.length - 1 && ends.some(e => e !== eol) ? ends : undefined;
  return { ...f, ...(eols ? { eols } : {}), fallback: fallbackSample, saveAs: classifiedName(leaf.replace(/\.xlsx$/i, '.txt')) };
}

function parseInterval(lines: string[], id: string, fileName: string, base: string, eol: string, spec: MapSpec): Omit<CghFile, 'saveAs'> {
  const { cols: c, opts } = spec, hi = opts.headerRow, d = opts.delim;
  const sp = (l: string) => splitDelimited(l, d);
  // a decimal comma only where the delimiter is not the comma (a log ratio, a size, a copy number)
  const dec = d !== ',', nn = (s: string | undefined) => parseNum(s, dec);
  const meta: [string, string][] = [];
  for (const l of lines.slice(0, Math.max(0, hi))) {
    const [k, ...v] = sp(l);
    // `Key: value` in one cell (a CSV's header lines) as well as Key, value
    const kv = !v.join('').trim() && k?.match(/^\s*([^:]+?)\s*:\s*(.+)$/);
    if (kv) meta.push([kv[1], kv[2].trim()]);
    else if (k?.trim()) meta.push([k.trim().replace(/:$/, ''), v.join(' ').trim()]);
  }
  const metaOf = (re: RegExp) => meta.find(([k]) => re.test(k))?.[1] || null;
  const buildText = metaOf(/^genome$/i);
  // the patient: Record Name, else a header line naming the patient / sample (Patient;NAME, Sample: NAME, Patient ID,NAME), else the file's name
  const record = metaOf(/^record name$/i) ?? meta.find(([k, v]) => v.trim() && /^(patient|sample)(\s*(name|id|no\.?|number))?$/i.test(k.trim()))?.[1].trim() ?? null;
  const warnings: string[] = [];
  let skipped = 0, firstSkip: string | null = null, ignored = 0, loh = 0, mito = 0, swapped = 0, untyped = 0, normal = 0, xSexless = 0, badPos = 0, iscnBuild: GenomeBuild | null = null;
  // the log-ratio columns (one, or gain / loss ones): each with the type its name says (Gain, Loss…), else the sign's
  const head = hi >= 0 ? sp(lines[hi]) : [];
  const lrCols = [c.lr, ...(spec.lrMore ?? [])].filter((j, k, a) => j >= 0 && a.indexOf(j) === k).map(j => { const h = head[j] ?? ''; return { j, kind: /del|loss|perte/i.test(h) && /dup|gain|amp/i.test(h) ? null : kindOfText(h), name: h.trim() }; });
  const sex = sexOf(meta.find(([k]) => /^(gender|sex|sexe)$/i.test(k))?.[1]);
  const skip = (why: string) => { skipped++; firstSkip ??= why; };
  if (c.probes < 0) warnings.push('no #Probes column: the minimum number of probes cannot be applied');
  // stored mappings from before the one-cell position have no `pos`
  const posCol = c.pos ?? -1;
  const samples = new Map<string, CghSample>();
  const declared = new Map<string, number>();
  let suffixYes = 0, suffixNo = 0;
  for (let i = hi + 1; i < lines.length; i++) {
    const l = lines[i];
    if (!l.trim()) continue;
    // the footer's count per sample (26X0001=36): a line of one cell, not a call's CN=1
    const foot = sp(l).filter(x => x.trim()).length === 1 ? l.match(/^\s*([^\t=]+?)\s*=\s*(\d+)\s*$/) : null;
    if (foot) { declared.set(foot[1], +foot[2]); continue; }
    if (/^number of calls/i.test(l)) continue;
    const f = sp(l);
    const iscnRaw = c.iscn >= 0 ? (f[c.iscn] ?? '').trim() : '';
    const iscn = iscnRaw && !/^na$/i.test(iscnRaw) ? iscnRaw : null;
    // the position: Chromosome / Start / End, else one cell (chr1:1-2), else the ISCN's (1-based as written)
    let chromText = c.chrom >= 0 ? f[c.chrom] ?? '' : '', s0 = c.start >= 0 ? parsePos(f[c.start]) : null, end = c.stop >= 0 ? parsePos(f[c.stop]) : null, shift = opts.zeroBased;
    if (!cghChrom(chromText) || s0 == null || end == null) {
      const r = (posCol >= 0 ? parseRegion(f[posCol]) : null) ?? (iscn ? parseRegion(iscn) : null);
      if (r) { chromText = r.chrom; s0 = r.start; end = r.end; shift = opts.zeroBased && !r.iscn; }
    }
    const chrom = cghChrom(chromText);
    if (chrom === 'chrM') { mito++; skip(`line ${i + 1}: chrM`); continue; }
    if (chrom && s0 != null && end != null && !coordsOk(chrom, s0, end, cghBuild(buildText))) { badPos++; skip(`line ${i + 1}: invalid coordinates (${l.slice(0, 40)})`); continue; }
    if (s0 != null && end != null && end < s0) { [s0, end] = [end, s0]; swapped++; }
    const start = s0 != null && shift ? s0 + 1 : s0;
    if (!chrom || start == null || end == null || end < start) { skip(`line ${i + 1}: ${!chrom ? 'chromosome' : 'start / end'} not a position (${l.slice(0, 40)})`); warnings.push(`line ${i + 1} not read: ${l.slice(0, 60)}`); continue; }
    if (iscn) iscnBuild ??= cghBuild(iscn.match(/(?:arr|s?seq)\s*\[([^\]]+)\]/i)?.[1]);
    const typeText = c.type >= 0 ? (f[c.type] ?? '').trim() : '';
    let cn = iscnCopies(iscn);
    if (cn.copies == null && !cn.amp) { const n = c.copies >= 0 ? copiesOf(f[c.copies]) : null; if (n != null) cn = { copies: n, copiesHi: null, amp: false }; }
    // the non-zero one (the largest in absolute value if several), as in the interval-based report
    let lr: number | null = null, lrBy: (typeof lrCols)[number] | null = null;
    // a log10 or linear ratio is made a log2 ratio here, once (a linear ratio ≤ 0 has none)
    for (const x of lrCols) { const v0 = nn(f[x.j]), v = v0 == null ? null : toLog2(v0, opts.signal); if (v != null && Number.isFinite(v) && (lr == null || Math.abs(v) > Math.abs(lr))) { lr = v; lrBy = x; } }
    const choice = typeText ? opts.typeMap[typeText.toLowerCase()] ?? (opts.ignoreOtherTypes && !kindOfText(typeText) && !isLohText(typeText) ? 'ignore' : undefined) : undefined;
    if (choice === 'ignore') { ignored++; skip(`line ${i + 1}: type "${typeText}" ignored`); continue; }
    if (!choice && isLohText(typeText)) { loh++; skip(`line ${i + 1}: copy-neutral (${typeText})`); continue; }
    // no type: the copy number against the normal one (a male's X, and a Y, have one), else the log ratio's sign (0: none)
    // the PARs are diploid in a male too
    const par = (parOf(cghBuild(buildText) ?? opts.build)[chrom] ?? []).some(([a, b]) => start >= a && end <= b);
    const cn2 = !par && (chrom === 'chrY' || (chrom === 'chrX' && sex === 'male')) ? 1 : 2;
    // chrX outside the PARs, x1 or x2: x2 is a male's gain, x1 a female's loss; both kept (the sex stated in the file
    // too: it can be corrected), the one normal for the patient's current sex hidden (`hiddenBySex`)
    const xCn = chrom === 'chrX' && !par && !cn.amp && cn.copiesHi == null && (cn.copies === 1 || cn.copies === 2);
    // a range (x2~3, a male's X x1~2: mosaic) is a change, never the normal: a gain when it reaches above the normal, else a loss
    const byCn = cn.amp ? 'gain' : xCn ? (cn.copies === 1 ? 'loss' : 'gain')
      : cn.copies != null && cn.copiesHi != null ? (cn.copies < cn2 ? 'loss' : 'gain')
      : cn.copies != null ? (cn.copies < cn2 ? 'loss' : cn.copies > cn2 ? 'gain' : 'normal') : null;
    const kindRaw = choice ?? kindOfText(typeText) ?? byCn ?? (lr ? lrBy?.kind ?? (lr < 0 ? 'loss' : 'gain') : null);
    if (kindRaw === 'normal') { normal++; skip(`line ${i + 1}: copy number ${cn.copies}, the normal one`); continue; }
    if (!kindRaw) { untyped++; skip(`line ${i + 1}: no type, copy number or non-zero log ratio`); continue; }
    const kind: CghKind = kindRaw;
    const cnSex = xCn && !choice && !kindOfText(typeText) ? true : undefined;
    if (cnSex && !sex) xSexless++;
    const cell = c.cls >= 0 ? (f[c.cls] ?? '') : '';
    if (cell.trim()) { if (cell.includes(';;')) suffixYes++; else suffixNo++; }
    const name = (c.sample >= 0 && f[c.sample]?.trim()) || record || base;
    let s = samples.get(name);
    if (!s) { s = { key: `${id}:${name}`, name, fileId: id, declaredCalls: null, cnvs: [], sex }; samples.set(name, s); }
    const size = c.size >= 0 ? nn(f[c.size]) : null;
    s.cnvs.push({
      id: `${id}:${i}`, sample: name, sampleKey: s.key, chrom, start, end,
      cytoband: c.band >= 0 ? (f[c.band] ?? '').trim() : '',
      genes: c.genes >= 0 ? (f[c.genes] ?? '').split(/[,;]/).map(g => g.trim()).filter(Boolean) : [],
      sizeKb: size != null ? size * SIZE_MULT[opts.sizeUnit] : (end - start) / 1000, kind, typeText: typeText || (lrBy?.kind && lr ? lrBy.name : kind === 'loss' ? 'Deletion' : 'Gain'),
      probes: c.probes >= 0 ? nn(f[c.probes]) : null, logRatio: lr, iscn, ...cn,
      suppressed: c.sup >= 0 && /^(true|yes|1)$/i.test((f[c.sup] ?? '').trim()),
      ...splitClass(cell), note: c.note >= 0 ? (f[c.note] ?? '').trim() : '', line: i, ...(cnSex ? { cnSex } : {}), ...(typeText.includes(CBS_WORDS) ? { fromCbs: true } : {}),
    });
  }
  for (const s of samples.values()) {
    s.declaredCalls = declared.get(s.name) ?? (samples.size === 1 && declared.size === 1 ? [...declared.values()][0] : null);
    // the footer counts the calls the software made; a different count is said, not corrected
    if (s.declaredCalls != null && s.declaredCalls !== s.cnvs.filter(c => !c.fromCbs).length) warnings.push(`${s.name}: the file announces ${s.declaredCalls} calls, ${s.cnvs.filter(c => !c.fromCbs).length} were read`);
  }
  if (untyped) warnings.push(`${count(untyped, 'row')} skipped: no type could be deduced (no type, no copy number, log ratio 0 or missing)`);
  if (normal) warnings.push(`${count(normal, 'row')} skipped: copy number normal (2; 1 on a male's X or a Y)`);
  if (xSexless) warnings.push(`${count(xSexless, 'chrX row')} typed by copy number with no sex in the file: x1 kept as a loss, x2 as a gain; set the sex to hide the one normal for it`);
  if (ignored) warnings.push(`${count(ignored, 'row')} ignored by their type`);
  if (loh) warnings.push(`${count(loh, 'LOH / ROH row')} skipped (copy-neutral)`);
  if (mito) warnings.push(`${count(mito, 'call')} on chrM skipped`);
  if (swapped) warnings.push(`${count(swapped, 'row')} with start after end: the two swapped`);
  if (badPos) warnings.push(`${count(badPos, 'row')} ${BAD_COORDS}`);
  // the type the values came in, kept with the file; the export writes the file's own values back
  if (opts.signal && opts.signal !== 'log2' && lrCols.length) { meta.push(['Log ratios given as', signalWord(opts.signal)]); warnings.push(`log ratios given as ${signalWord(opts.signal)}: converted to log2 at reading (the export keeps the file's own values)`); }
  if (!samples.size) throw new Error(`${fileName}: no call could be read (an interval table needs Chromosome, Start, Stop, or a position in one column, and a Type, a copy number, an ISCN or a log ratio).`);
  return { id, name: fileName, format: 'interval', build: cghBuild(buildText) ?? iscnBuild ?? opts.build, buildText, meta, lines, eol, classCol: c.cls >= 0 ? c.cls : null, classSuffix: suffixYes > suffixNo ? ';;' : '', headerLine: hi >= 0 ? hi : null, commentCol: c.note >= 0 ? c.note : null, samples: [...samples.values()], warnings, delim: d, spec, skipped, firstSkip };
}

/** the four columns of CytoGenomics' interval-based report holding a call's log ratio, and the type each one says */
const ABERR_COLS: [string, CghKind][] = [['amplification', 'gain'], ['gain', 'gain'], ['loss', 'loss'], ['deletion', 'loss']];
/**
 * The header line of CytoGenomics' automated interval-based report (IntervalBasedReport, often named .xls although it is
 * tab-separated text): AberrationNo, Chr, Start, Stop, #Probes and Amplification / Gain / Loss / Deletion; -1 when none.
 */
export function aberrationHeader(lines: string[]): number {
  for (let i = 0; i < Math.min(lines.length, 300); i++) {
    if (!/aberrationno/i.test(lines[i])) continue;
    const c = lines[i].split('\t').map(norm);
    if (['aberrationno', 'chr', 'start', 'stop', 'probes'].every(k => c.includes(k)) && ABERR_COLS.some(([k]) => c.includes(k))) return i;
  }
  return -1;
}
/**
 * The interval-based report: `Key: value` header lines (Genome: hg19, Array Design Info: sample[design]…), the table's
 * header, then for each sample a line holding only its name and its calls, each with its log ratio in ONE of
 * Amplification / Gain / Loss / Deletion (the others 0): the non-zero one (the largest in absolute value if several),
 * the type from its column (Amplification / Gain: gain; Loss / Deletion: loss), else from its sign. No copy number.
 */
function parseAberrations(lines: string[], id: string, fileName: string, base: string, eol: string, hi: number): Omit<CghFile, 'saveAs'> {
  const meta: [string, string][] = [];
  for (const l of lines.slice(0, hi)) {
    const m = l.match(/^\s*([^:\t]+?)\s*(?::|\t)\s*(.*)$/);
    if (m) meta.push([m[1].trim(), m[2].replace(/\t+/g, ' ').trim()]);
  }
  const metaOf = (re: RegExp) => meta.find(([k]) => re.test(k))?.[1] || null;
  // the build: the Genome line, else any header line naming one (hg19, GRCh38…); none: GRCh37 assumed, said in the question
  const buildText = metaOf(/^genome$/i) ?? meta.find(([, v]) => cghBuild(v))?.[1] ?? null;
  // Array Design Info: 26X0001[012345_20200101]: the sample before its design
  const design = metaOf(/^array design info$/i)?.match(/^\s*([^[\],;]+?)\s*\[/)?.[1] ?? null;
  const head = lines[hi].split('\t').map(norm), col = (k: string) => head.indexOf(k);
  // Classification and Comment: added by this page's export (a classified table read again keeps its classes and notes)
  const cCls = col('classification'), cNote = col('comment');
  const cChr = col('chr'), cBand = col('cytoband'), cStart = col('start'), cStop = col('stop'), cProbes = col('probes'), cP = col('pval'), cGenes = head.findIndex(h => h === 'genenames' || h === 'genename' || h === 'genes');
  const lrCols = ABERR_COLS.map(([k, kind]) => ({ i: col(k), kind, name: k[0].toUpperCase() + k.slice(1) })).filter(x => x.i >= 0);
  const warnings: string[] = [], samples = new Map<string, CghSample>(), declared = new Map<string, number>();
  let skipped = 0, firstSkip: string | null = null, mito = 0, badPos = 0, current: string | null = null;
  const skip = (why: string) => { skipped++; firstSkip ??= why; };
  for (let i = hi + 1; i < lines.length; i++) {
    const l = lines[i];
    if (!l.trim() || /^number of calls/i.test(l)) continue;
    const f = l.split('\t'), filled = f.filter(x => x.trim());
    if (filled.length === 1) {
      // the footer's count per sample (26X0001 =12), else the name of the sample whose calls follow
      const foot = l.match(/^\s*([^\t=]+?)\s*=\s*(\d+)\s*$/);
      if (foot) declared.set(foot[1], +foot[2]); else current = filled[0].trim();
      continue;
    }
    const chrom = cghChrom(f[cChr] ?? ''), start = parsePos(f[cStart]), end = parsePos(f[cStop]);
    if (chrom === 'chrM') { mito++; skip(`line ${i + 1}: chrM`); continue; }
    if (chrom && start != null && end != null && !coordsOk(chrom, start, end, cghBuild(buildText))) { badPos++; skip(`line ${i + 1}: invalid coordinates (${l.slice(0, 40)})`); continue; }
    if (!chrom || start == null || end == null || end < start) { skip(`line ${i + 1}: not a position (${l.slice(0, 40)})`); warnings.push(`line ${i + 1} not read: ${l.slice(0, 60)}`); continue; }
    let best: (typeof lrCols)[number] | null = null, lr: number | null = null;
    for (const x of lrCols) { const v = parseNum(f[x.i]); if (v != null && v !== 0 && (lr == null || Math.abs(v) > Math.abs(lr))) { lr = v; best = x; } }
    const kind = best?.kind ?? (lr != null ? (lr < 0 ? 'loss' : 'gain') : null);
    if (!kind) { skip(`line ${i + 1}: no log ratio in Amplification / Gain / Loss / Deletion`); warnings.push(`line ${i + 1}: no log ratio, not read`); continue; }
    const name = current ?? design ?? base, cbs = col('aberrationno') >= 0 && (f[col('aberrationno')] ?? '').trim() === CBS_WORDS;
    let s = samples.get(name);
    if (!s) { s = { key: `${id}:${name}`, name, fileId: id, declaredCalls: null, cnvs: [], sex: sexOf(metaOf(/^(gender|sex|sexe)$/i)) }; samples.set(name, s); }
    s.cnvs.push({
      id: `${id}:${i}`, sample: name, sampleKey: s.key, chrom, start, end,
      cytoband: cBand >= 0 ? (f[cBand] ?? '').trim() : '',
      genes: cGenes >= 0 ? (f[cGenes] ?? '').split(/[,;]/).map(g => g.trim()).filter(Boolean) : [],
      sizeKb: (end - start) / 1000, kind, typeText: `${best?.name ?? (kind === 'loss' ? 'Loss' : 'Gain')}${cbs ? ` (${CBS_WORDS})` : ''}`, ...(cbs ? { fromCbs: true } : {}),
      probes: cProbes >= 0 ? parseNum(f[cProbes]) : null, logRatio: lr, iscn: null, copies: null, copiesHi: null, amp: false,
      suppressed: false, ...(cCls >= 0 ? splitClass(f[cCls] ?? '') : { classification: '', classRest: '' }), note: cNote >= 0 ? (f[cNote] ?? '').trim() : '', line: i, pval: cP >= 0 ? parseNum(f[cP]) : null,
    });
  }
  for (const s of samples.values()) {
    s.declaredCalls = declared.get(s.name) ?? null;
    if (s.declaredCalls != null && s.declaredCalls !== s.cnvs.filter(c => !c.fromCbs).length) warnings.push(`${s.name}: the file announces ${s.declaredCalls} calls, ${s.cnvs.filter(c => !c.fromCbs).length} were read`);
  }
  if (mito) warnings.push(`${count(mito, 'call')} on chrM skipped`);
  if (badPos) warnings.push(`${count(badPos, 'row')} ${BAD_COORDS}`);
  if (!cghBuild(buildText)) warnings.push('the report states no genome build (no Genome: line): GRCh37 assumed');
  if (!samples.size) throw new Error(`${fileName}: an interval-based report with no call that could be read.`);
  return { id, name: fileName, format: 'interval', build: cghBuild(buildText), buildText, meta, lines, eol, classCol: cCls >= 0 ? cCls : null, classSuffix: '', headerLine: hi, commentCol: cNote >= 0 ? cNote : null, samples: [...samples.values()], warnings, delim: '\t', spec: null, skipped, firstSkip };
}

/** A BED: chrom, start (0-based), end, then an optional name telling the type (del, dup, loss, gain, x1, x3…). */
function parseBed(lines: string[], id: string, fileName: string, base: string, eol: string): Omit<CghFile, 'saveAs'> {
  const s: CghSample = { key: `${id}:${base}`, name: base, fileId: id, declaredCalls: null, cnvs: [], sex: null };
  const warnings: string[] = [];
  let noType = 0, loh = 0, mito = 0, swapped = 0, badPos = 0, wide = false;
  for (let i = 0; i < lines.length; i++) {
    const l = lines[i];
    if (!l.trim() || /^(track|browser|#)/i.test(l)) continue;
    const f = l.split(/\t/).length >= 3 ? l.split('\t') : l.trim().split(/\s+/);
    const chrom = cghChrom(f[0] ?? '');
    let a = parsePos(f[1]), b = parsePos(f[2]);
    if (chrom === 'chrM') { mito++; continue; }
    if (chrom && a != null && b != null && !coordsOk(chrom, a, b, null)) { badPos++; continue; }
    if (a != null && b != null && b < a) { [a, b] = [b, a]; swapped++; }
    if (!chrom || a == null || b == null || b <= a) { warnings.push(`line ${i + 1} not read: ${l.slice(0, 60)}`); continue; }
    const name = (f[3] ?? '').trim();
    if (f.slice(3).some(x => x.trim())) wide = true;
    if (isLohText(name)) { loh++; continue; }
    // an ISCN as name, else x1 / x3 / x1~2 alone, else amp
    const bare = name.match(/(?:^|[^a-z])x(\d+)(?:~(\d+))?(?![a-z0-9])/i);
    const cn = name.includes('(') ? iscnCopies(name) : bare ? { copies: +bare[1], copiesHi: bare[2] ? +bare[2] : null, amp: false } : { copies: null, copiesHi: null, amp: /\bamp/i.test(name) };
    const kind = kindOfText(`${name} ${f.slice(4).join(' ')}`) ?? (cn.copies != null ? (cn.copies < 2 ? 'loss' : 'gain') : null);
    if (!kind) { noType++; continue; }
    s.cnvs.push({ id: `${id}:${i}`, sample: base, sampleKey: s.key, chrom, start: a + 1, end: b, cytoband: '', genes: [], sizeKb: (b - a) / 1000, kind, typeText: name || kind, probes: null, logRatio: null, iscn: null, ...cn, suppressed: false, classification: '', classRest: '', note: '', line: i, ...(name.includes(CBS_WORDS) ? { fromCbs: true } : {}) });
  }
  if (noType) warnings.push(`${count(noType, 'interval')} without a type (the 4th column should say del / dup, loss / gain or x1 / x3), not read`);
  if (loh) warnings.push(`${count(loh, 'LOH / ROH interval')} skipped (copy-neutral)`);
  if (mito) warnings.push(`${count(mito, 'interval')} on chrM skipped`);
  if (swapped) warnings.push(`${count(swapped, 'interval')} with start after end: the two swapped`);
  if (badPos) warnings.push(`${count(badPos, 'interval')} ${BAD_COORDS}`);
  if (!s.cnvs.length && noType && !wide) throw new UntypedBed(`${fileName}: a BED of three columns (chrom, start, end) says no type: add a 4th column saying del / dup, loss / gain or x1 / x3.`);
  if (!s.cnvs.length) throw new Error(`${fileName}: neither an interval table (no Chromosome / Start / Stop header) nor a BED with typed intervals.`);
  warnings.unshift('BED: no probe count, the minimum number of probes does not apply');
  return { id, name: fileName, format: 'bed', build: null, buildText: null, meta: [], lines, eol, classCol: null, classSuffix: '', headerLine: null, commentCol: null, samples: [s], warnings, delim: '\t', spec: null, skipped: noType + badPos, firstSkip: noType ? 'no type in the 4th column' : badPos ? 'invalid coordinates' : null };
}

/**
 * The file written back, each call with the class and the note given in the browser, the other lines as they were. An
 * interval table gets its Classification column filled and a Comment column (added after the last one when it has none);
 * a BED gets the class, the note and the ISCN as three last columns; a VCF gets them in INFO (CGH_CLASS, CGH_NOTE, CGH_ISCN, percent-encoded).
 * The ISCN column added (`OWN_ISCN_HEADER`, when the file has none) is rewritten at a later export of the file read back.
 */
export function exportCghFile(file: CghFile, classOf: (cnv: CghCnv) => string, noteOf: (cnv: CghCnv) => string = c => c.note, iscnOf?: (cnv: CghCnv) => string, groupOf?: (cnv: CghCnv) => string): string {
  const out = file.lines.slice(), d = file.delim, sp = (l: string) => splitDelimited(l, d);
  const flat = (t: string) => t.replace(/[\t\r\n]+/g, ' ').trim();
  // calls added from the page's segmentation (cbsRows): written before the file's trailing blank lines, then filled as the others
  const own = file.samples.flatMap(s => s.cnvs), added = own.filter(c => c.fromCbs && c.line < 0);
  let at = out.length; while (at > 0 && !out[at - 1].trim()) at--;
  const placed = added.map(c => { const rows = cbsRows(file, c, own); out.splice(at, 0, ...rows); at += rows.length; return { ...c, line: at - 1 }; });
  // shortcut: a file mixing line endings (`eols`) is written with its main one once rows are added; keep them per line if it matters
  if (placed.length) file = { ...file, eols: undefined };
  const byLine = new Map([...own.filter(c => !added.includes(c)), ...placed].map(c => [c.line, c]));
  // the CNV group column (cnvGroups.ts): only when a call of the file is in a group, or the column is there from an earlier export
  const ownGroup = file.headerLine != null ? sp(out[file.headerLine]).findIndex(isOwnGroupHeader) : -1;
  if (groupOf && ownGroup < 0 && ![...byLine.values()].some(c => groupOf!(c))) groupOf = undefined;
  if (file.format === 'vcf') return exportVcf(file, out, byLine, classOf, c => flat(noteOf(c)), iscnOf, groupOf && (c => flat(groupOf!(c))));
  // an interval table: its Classification and Comment columns, added after the last one when missing; an ISCN column
  // only when the file has none (a CytoGenomics interval table keeps its own)
  let classCol = file.classCol, noteCol = file.commentCol, iscnCol: number | null = null;
  // the page's own ISCN column (a file exported here before) is written again, never taken for the file's
  const ownIscn = file.headerLine != null ? sp(out[file.headerLine]).findIndex(isOwnIscnHeader) : -1;
  const hasIscn = ownIscn >= 0 || (file.headerLine != null ? sp(out[file.headerLine]).some(x => /^\s*iscn\s*$/i.test(x)) : file.samples.some(x => x.cnvs.some(c => c.iscn)));
  if (iscnOf && ownIscn >= 0) iscnCol = ownIscn;
  let groupCol: number | null = groupOf && ownGroup >= 0 ? ownGroup : null;
  if (file.headerLine != null && (classCol == null || noteCol == null || (iscnOf && !hasIscn) || (groupOf && groupCol == null))) {
    const h = sp(out[file.headerLine]);
    while (h.length && h[h.length - 1] === '') h.pop();
    if (classCol == null) { classCol = h.length; h.push('Classification'); }
    if (noteCol == null) { noteCol = h.length; h.push('Comment'); }
    if (iscnOf && !hasIscn) { iscnCol = h.length; h.push(OWN_ISCN_HEADER); }
    if (groupOf && groupCol == null) { groupCol = h.length; h.push(OWN_GROUP_HEADER); }
    out[file.headerLine] = joinDelimited(h, d);
  }
  // a table without a header row: the missing columns after the widest call row (the ISCN too, never over a data cell)
  const wide = () => Math.max(0, ...[...byLine.keys()].map(i => { const f = sp(out[i]); let n = f.length; while (n > 0 && !f[n - 1].trim()) n--; return n; }));
  if (file.headerLine == null && file.format === 'interval' && (classCol == null || noteCol == null)) {
    const w = wide();
    if (classCol == null) classCol = noteCol === w ? w + 1 : w;
    if (noteCol == null) noteCol = Math.max(w, classCol + 1);
  }
  if (iscnOf && !hasIscn && iscnCol == null && classCol != null && noteCol != null) iscnCol = Math.max(wide(), classCol + 1, noteCol + 1);
  if (groupOf && groupCol == null && classCol != null && noteCol != null) groupCol = Math.max(wide(), classCol + 1, noteCol + 1, (iscnCol ?? -1) + 1);
  for (const [i, cnv] of byLine) {
    const cls = classOf(cnv).trim(), note = flat(noteOf(cnv));
    const cell = cls ? `${cls}${cnv.classRest || file.classSuffix}` : '';
    if (classCol != null && noteCol != null) {
      const f = sp(out[i]);
      while (f.length <= Math.max(classCol, noteCol, iscnCol ?? 0, groupCol ?? 0)) f.push('');
      f[classCol] = cell; f[noteCol] = note; if (iscnCol != null) f[iscnCol] = iscnOf!(cnv); if (groupCol != null) f[groupCol] = flat(groupOf!(cnv)); out[i] = joinDelimited(f, d);
    } else out[i] = `${out[i].replace(/\t+$/, '')}\t${cell}\t${note}${iscnOf && !hasIscn ? `\t${iscnOf(cnv)}` : ''}${groupOf ? `\t${flat(groupOf(cnv))}` : ''}`;
  }
  return file.eols?.length === out.length - 1 ? out.map((l, k) => l + (file.eols![k] ?? '')).join('') : out.join(file.eol);
}
/** an added call (`fromCbs`) as rows of the file's own form, read back as a call marked from CBS: a VCF record (CGH_SOURCE=CBS), a BED
 * interval named by its type, a mapped table's row (its type `Loss (from CBS)`), an interval-based report's row under the sample's
 * name (AberrationNo `from CBS`) */
function cbsRows(file: CghFile, c: CghCnv, own: CghCnv[]): string[] {
  const d = file.delim, sp = (l: string) => splitDelimited(l, d), r4 = (v: number) => String(Math.round(v * 1e4) / 1e4);
  // the chromosome written as the file writes it (chr1 or 1)
  const ref = own.find(y => y.line >= 0), refText = ref ? file.lines[ref.line] : '';
  const chr = (cell: string | undefined) => (/^\s*chr/i.test(cell ?? 'chr') ? c.chrom : c.chrom.replace(/^chr/, ''));
  if (file.format === 'vcf') {
    const n = (file.lines.find(l => l.startsWith('#CHROM'))?.split('\t').length ?? 8) - 9;
    return [[chr(refText.split('\t')[0]), c.start - 1, '.', 'N', c.kind === 'loss' ? '<DEL>' : '<DUP>', '.', '.', `SVTYPE=${c.kind === 'loss' ? 'DEL' : 'DUP'};END=${c.end};CGH_SOURCE=CBS`, ...(n > 0 ? ['GT', ...Array(n).fill('./.')] : [])].join('\t')];
  }
  if (file.format === 'bed') return [[chr(refText.split('\t')[0]), c.start - 1, c.end, c.typeText].join('\t')];
  const head = file.headerLine != null ? sp(file.lines[file.headerLine]) : [], row: string[] = Array(Math.max(head.length, sp(refText).length)).fill('');
  if (!file.spec) {
    // the interval-based report: the log ratio in its Loss / Deletion or Gain / Amplification column, the others 0
    const h = head.map(norm), put = (k: string, v: string | number) => { const j = h.indexOf(k); if (j >= 0) row[j] = String(v); };
    for (const k of ['amplification', 'gain', 'loss', 'deletion']) put(k, 0);
    put('aberrationno', CBS_WORDS); put('chr', chr(sp(refText)[h.indexOf('chr')])); put('start', c.start); put('stop', c.end); put('probes', c.probes ?? '');
    put(c.kind === 'loss' ? (h.includes('loss') ? 'loss' : 'deletion') : (h.includes('gain') ? 'gain' : 'amplification'), r4(c.logRatio ?? 0));
    return [c.sample, joinDelimited(row, d)];
  }
  const { cols: k, opts } = file.spec, put = (j: number, v: string | number) => { if (j >= 0) row[j] = String(v); };
  if (k.chrom >= 0 && k.start >= 0 && k.stop >= 0) { put(k.chrom, chr(sp(refText)[k.chrom])); put(k.start, opts.zeroBased ? c.start - 1 : c.start); put(k.stop, c.end); }
  else put(k.pos ?? -1, `${chr(sp(refText)[k.pos ?? -1])}:${c.start}-${c.end}`);
  put(k.type, c.typeText); put(k.probes, c.probes ?? ''); put(k.sample, c.sample); put(k.size, r4(c.sizeKb / SIZE_MULT[opts.sizeUnit]));
  // the log ratio in the file's own signal (log2 at reading)
  if (c.logRatio != null) put(k.lr, r4(opts.signal === 'log10' ? c.logRatio / Math.log2(10) : opts.signal === 'ratio' ? 2 ** c.logRatio : c.logRatio));
  return [joinDelimited(row, d)];
}
/** INFO values: no blank, `;`, `=`, `,` or `%` as such */
export const vcfEncode = (t: string) => t.replace(/[%;=,\s]/g, ch => `%${ch.charCodeAt(0).toString(16).toUpperCase().padStart(2, '0')}`);
function exportVcf(file: CghFile, out: string[], byLine: Map<number, CghCnv>, classOf: (cnv: CghCnv) => string, noteOf: (cnv: CghCnv) => string, iscnOf?: (cnv: CghCnv) => string, groupOf?: (cnv: CghCnv) => string): string {
  for (const [i, cnv] of byLine) {
    const f = out[i].split('\t'), cls = classOf(cnv).trim(), note = noteOf(cnv), iscn = iscnOf?.(cnv) ?? '', grp = groupOf?.(cnv) ?? '';
    const info = (f[7] ?? '').split(';').filter(x => x && x !== '.' && !/^CGH_(CLASS|NOTE|ISCN|GROUP)=/.test(x));
    if (grp) info.push(`CGH_GROUP=${vcfEncode(grp)}`);
    if (cls) info.push(`CGH_CLASS=${vcfEncode(cls)}`);
    if (note) info.push(`CGH_NOTE=${vcfEncode(note)}`);
    if (iscn) info.push(`CGH_ISCN=${vcfEncode(iscn)}`);
    while (f.length < 8) f.push('.');
    f[7] = info.join(';') || '.';
    out[i] = f.join('\t');
  }
  const h = out.findIndex(l => l.startsWith('#CHROM'));
  const add = [['CGH_CLASS', 'Classification given in the CNVs page'], ['CGH_NOTE', 'Note given in the CNVs page'], ...(iscnOf ? [['CGH_ISCN', 'Array ISCN (ISCN 2024) written in the CNVs page']] : []), ...(groupOf ? [['CGH_GROUP', 'CNV group of the call in the CNVs page (calls covering a whole arm or chromosome): label, suggestion, class']] : [])]
    .filter(([id]) => !out.some(l => l.startsWith(`##INFO=<ID=${id},`)))
    .map(([id, d]) => `##INFO=<ID=${id},Number=1,Type=String,Description="${d} (percent-encoded)">`);
  if (h >= 0) out.splice(h, 0, ...add);
  return out.join(file.eol);
}

/** The CNV-Hub result page of a CNV (Dijon University Hospital's platform: AnnotSV, ClassifyCNV, ISV, X-CNV and the
 * AChro-Puce criteria). The address is the one of its result pages, cnvhub.net/CNV/Result/hg19-chr16-24700000-36600000-loss;
 * only hg19 addresses have been seen, so GRCh38 gets none. */
export function cnvHubUrl(cnv: Pick<CghCnv, 'chrom' | 'start' | 'end' | 'kind'>, build: GenomeBuild): string | null {
  if (build !== 'GRCh37') return null;
  return `https://cnvhub.net/CNV/Result/hg19-${cnv.chrom}-${cnv.start}-${cnv.end}-${cnv.kind}`;
}

/** The copy number as the ISCN writes it, for the table: x1, x0, x3, x1~2, amp, else the type. */
export const copyText = (c: CghCnv) => (c.copies != null ? `x${c.copies}${c.copiesHi != null ? `~${c.copiesHi}` : ''}` : c.amp ? 'amp' : c.kind === 'loss' ? 'loss' : 'gain');

// ---- classes ----
/** The classes, as the laboratory writes them (and as they are exported). */
export const CGH_CLASSES: { value: string; color: string; hint?: string }[] = [
  { value: 'Benign', color: '#15803d' },
  { value: 'Likely benign', color: '#22a35a' },
  { value: 'Uncertain significance', color: '#64748b' },
  { value: 'Likely pathogenic', color: '#ea580c' },
  { value: 'Pathogenic', color: '#b91c1c' },
  { value: 'PIEV', color: '#7c3aed', hint: 'susceptibility: incomplete penetrance, variable expressivity' },
  { value: 'Male Reference', color: '#0284c7', hint: 'a call of the male reference' },
  { value: 'Female Reference', color: '#db2777', hint: 'a call of the female reference' },
  { value: 'NS', color: '#94a3b8', hint: 'non significant: recurring technical artifact / atypical log ratio' },
];
/** a class a file writes in other words (French or English, with or without its number), as one of the classes; null if none */
export function toClass(v: string): string | null {
  const t = norm(v);
  if (!t) return null;
  const known = CGH_CLASSES.find(c => norm(c.value) === t);
  if (known) return known.value;
  if (/probablementpathog|likelypathog|classe?4/.test(t)) return 'Likely pathogenic';
  if (/pathog|classe?5/.test(t)) return 'Pathogenic';
  if (/probablementbenin|likelybenign|classe?2/.test(t)) return 'Likely benign';
  if (/benin|benign|classe?1/.test(t)) return 'Benign';
  if (/vsi|vus|incertain|uncertain|inconnu|classe?3/.test(t)) return 'Uncertain significance';
  if (/piev|susceptib/.test(t)) return 'PIEV';
  if (/temoinfeminin|referencefeminine?|femalereference|femalecontrol/.test(t)) return 'Female Reference';
  if (/temoinmasculin|referencemasculine?|malereference|malecontrol/.test(t)) return 'Male Reference';
  if (/^ns$|nonsignificati|nonsignificant|artefact|artifact/.test(t)) return 'NS';
  return null;
}
export const classColor = (v: string): string | null => (v.trim() ? CGH_CLASSES.find(c => c.value === v)?.color ?? '#94a3b8' : null);
