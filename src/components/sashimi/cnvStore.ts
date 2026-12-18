/**
 * The array-CGH samples of the SV browser, kept for the tab's life (the SV browser can be closed and opened again):
 * the files read, the class given to each call, the filter, the call shown. Nothing of a patient is written to the
 * browser's storage: only the filter here (the lab's benign list and the column mappings in their own modules).
 */
import { useSyncExternalStore } from 'react';
import { unzipSync } from 'fflate';
import { packCgh, unpackCgh } from './cnvSnapshot';
import { parseCghFile, aberrationHeader, leafOf, toClass, type CghFile, type CghCnv, type CghSample, type CghSex } from './cnvIntervals';
import type { GenomeBuild } from '../../standalone/ensembl';
import { NeedsMapping, findMap, splitRecords, splitDelimited, lrSignalOf, signalWord, type MapSpec } from './cnvMapping';
import { decodeText, gunzip, isGzip, isOle, isZip, xlsxText, OLE_MESSAGE, UNPACK_MAX, TOO_BIG } from './cnvFormats';
import { isVcf, parseVcf } from './cnvVcf';
import { parseProbes, probeSampleOf, probeLayoutOf, needsSignal, type CghProbes, type CghProbeChrom, type ProbeSpec } from './cnvProbes';
import { seriesOf, hiddenBySex, resetSeries, bestOverlap, trioVerdict, nameKey } from './cnvSeries';
import { detect, SEG_DEFAULTS, type ProbeCalls, type ProbeEvent, type SegOpts } from './cnvSegment';
import ProbeWorker from './cnvProbeWorker?worker&inline';
import { isPageCall, isProbeOnly, isScan, pageCalls, probeBuildOf, probeOnlyCnvs, probeOnlyFile } from './cnvProbeOnly';
import { labHits, loadStoredLab, storeLab, type LabBenign } from './cnvLabBenign';
import type { CnvAnn } from './cnvAnnotate';
import { cnvGroups, type CnvGroup } from './cnvGroups';
import type { GeneModes } from '../../standalone/panelapp';
import { wcxCbsCall, wcxKindOf, wcxStem, wcxBinSize, wcxBinsSpec, wcxFile, wcxMeta, parseWcxAberrations, parseWcxSegments, parseWcxExport, countBins, wcxStats, poolBins, maskBins, maskedShare, MASK_CALL_SHARE, type MaskBands, type MaskState, type WcxKind, type WcxCalls, type WcxExportRead, type WcxStats, type PooledChrom } from './cnvWisecondor';
import { noiseOf } from './cnvSegment';

export interface CghFilter {
  /** calls with fewer probes are not analysed (a BED's calls, without a count, are kept) */
  minProbes: number;
  kind: 'all' | 'loss' | 'gain';
  /** smallest size shown, kb */
  minKb: number;
  classed: 'all' | 'unclassified' | 'classified';
  hideSuppressed: boolean;
  /** a gene, a band or a chromosome typed */
  query: string;
  /** the column the calls are sorted by (a click on its header; again, the other way) */
  sort: CnvSortKey;
  sortDesc?: boolean;
  /** recurrence in the series: the number of OTHER patients carrying the call (the Series column) compared to seriesN */
  series: SeriesOp;
  seriesN: number;
  /** the laboratory's benign list: any call, those not in it, those in it */
  lab: 'any' | 'not' | 'in';
}
export type CnvSortKey = 'position' | 'size' | 'type' | 'probes' | 'logr' | 'series' | 'priority' | 'class';
export const CNV_SORT_KEYS: CnvSortKey[] = ['position', 'size', 'type', 'probes', 'logr', 'series', 'priority', 'class'];
/** a column's first click: the largest first for sizes, counts, priority and class; genomic order and type ascending */
export const SORT_DESC_FIRST: Record<CnvSortKey, boolean> = { position: false, size: true, type: false, probes: true, logr: false, series: true, priority: true, class: true };
export type SeriesOp = 'any' | '=' | '≥' | '≤' | '>' | '<';
export const SERIES_OPS: SeriesOp[] = ['any', '=', '≥', '≤', '>', '<'];
const seriesOk = (op: SeriesOp, n: number, k: number) =>
  op === '=' ? n === k : op === '≥' ? n >= k : op === '≤' ? n <= k : op === '>' ? n > k : op === '<' ? n < k : true;
export interface CghState {
  files: CghFile[];
  /** the class given in the browser, by call id (else the file's own) */
  classes: Record<string, string>;
  /** the sample listed (its key), or null for every sample */
  sample: string | null;
  /** the technique whose pill is chosen (its patients shown while none is picked) */
  tech: CghTech;
  /** the patients picked in the pills' menus (sample keys, any technique): shown instead of the technique's; this tab only, never stored */
  picked: string[];
  filter: CghFilter;
  /** the call drawn in the browser */
  shown: string | null;
  /** files read, waiting for the minimum number of probes; the files that could not be read */
  pending: { files: CghFile[]; errors: string[]; notes: string[]; replaces?: string[] } | null;
  /** tables whose columns were not recognised (or whose columns are changed), waiting for the column mapping; `orig` is kept when it is cancelled */
  toMap: { name: string; text: string; fallback?: string; spec?: MapSpec; orig?: CghFile; probes?: LooseProbes[];
    /** only the signal type is asked (a log-ratio header that does not state it): the columns are those found by their names, or `spec`, a mapping remembered without its signal type; the dialog opens prefilled with them, the Signal preselected from the values, to confirm */ ask?: 'signal';
    /** a zip's probe file whose signal is asked: the zip it came in, and the sample (key) of that zip's only table, which takes its probes after the dialog as it takes a native probe file's */ zip?: string; target?: string }[];
  /** classes changed since the last export */
  dirty: boolean;
  /** the patients (sample keys) with classes or notes not exported yet */
  dirtyKeys: Record<string, true>;
  /** the CNVs page is open (its own page, over the viewer) */
  open: boolean;
  /** what each call holds (genes, dosage, constraint, AChro-Puce), by call id; PanelApp's entries by gene */
  ann: Record<string, CnvAnn>;
  modes: Record<string, GeneModes | 'loading' | 'error'>;
  /** each patient's sex, by sample key (absent: not given) */
  sex: Record<string, CghSex>;
  /** a note on each call, by call id (else the file's) */
  notes: Record<string, string>;
  /** the laboratory's list of benign CNVs (a reference, kept in localStorage), and whether it could be stored */
  lab: LabBenign | null; labStored: boolean;
  /** the patients (sample keys) whose calls under the minimums are listed too (this tab only) */
  revealed: Record<string, true>;
  /** the quick guide is open (Esc closes it, not the page) */
  help: boolean;
  /** the question "Leave Array-CGH?" is open (the bar's ← back, or Esc on the page's base view) */
  leaving: boolean;
  /** where the page was opened from when not from the SV browser (a view of the reads viewer, after a CNV screen): its back control goes there */
  back: { label: string; go: () => void } | null;
  /** counts the page's views cleared by Esc: the page's parts fold what they hold open when it changes */
  viewReset: number;
  /** the settings of the probe calls (cnvSegment.ts), kept in localStorage */
  probeOpts: SegOpts;
  /** events detected from each patient's probes, by sample key (computed in the background, for these settings and sex) */
  probeCalls: Record<string, ProbeCalls & { key: string }>;
  /** probe calls that failed, by sample key (for these settings and probes: not asked again until they change) */
  probeErrors: Record<string, { key: string; gen: number; msg: string }>;
  /** the patients whose probe calls not in the file are listed */
  probeOpen: Record<string, true>;
  /** how the probes are drawn (kept in localStorage): the whole genome's layout, the log-ratio range ±scale (shared by the genome, chromosome and probe panels) */
  view: CghView;
  /** the CNV groups split back into their calls (this tab only), by group id */
  ungrouped: Record<string, true>;
  /** calls added by hand to a CNV group (this tab only): call id → group id */
  manual: Record<string, string>;
  /** the CNV groups folded to their summary row (this tab only), by group id; unfolded by default */
  collapsed: Record<string, true>;
  /** the WisecondorX patients (sample keys) whose bins are not segmented by this page: switched off by the reader (on by default, as for an array's probes) */
  binOff: Record<string, true>;
  /** the cytobands of each build as read for the WisecondorX patients' mask (absent: not asked yet) */
  cenBands: Partial<Record<GenomeBuild, 'reading' | 'ok' | 'failed'>>;
  /** the Compare tab: on or not, stacked or trio, the patients picked or the trio's roles (sample keys; this tab only, never stored) */
  cmp: CghCompare;
}
/** `iscnClasses`: the classes whose calls make the patient's ISCN */
/** a probe log-ratio file not given with a table read by itself (alone, or in a zip whose table waits for its columns) */
export type LooseProbes = { name: string; sample: string; bytes: Uint8Array; /** a layout other than CGH_Log_Ratio.txt: its columns */ spec?: ProbeSpec; /** why it was not attached to the table of its name (builds differ): said on its probes-only patient */ clash?: string };
export interface CghView { layout: 'horizontal' | 'vertical'; scale: number; /** the chromosome view's own range for a read-depth scan made from the index (±0.2 by default; an array's and a counted-reads scan's chromosome view follow `scale`) */ scanChromScale: number; iscnClasses: string[]; /** the probes drawn as dots (off: the median line, segments and calls only) */ /** the range of a WisecondorX patient's whole genome and chromosome views, whose points are pools of bins (±0.5 by default) */ wgsScale: number; /** WisecondorX patients: the bins and calls in centromeres and heterochromatin (the read-depth scan's masked cytobands) left out (on by default) */ cenMask: boolean; /** WisecondorX bins drawn one by one (raw) instead of pooled in fixed blocks; off by default */ wgsRaw: boolean; dots: boolean; /** probes in the moving median of the probe plots (3 by default), shared by every probe panel */ median: number; /** the call's folded parts, opened or not (all folded at first): the priority's other rules, the reconstruction's details, the browser's legend and notes */ rulesOpen: boolean; reconOpen: boolean; legendOpen: boolean }
/** the log-ratio ranges (±): presets ±0.5, ±1 (default), ±2; ⊖ goes further out */
export const LR_SCALES = [0.5, 1, 2, 3, 4, 6, 8];
export const LR_PRESETS = [0.5, 1, 2];
/** the chromosome view of a read-depth scan made from the index: its bins lie within a few tenths, ±0.2 added */
export const SCAN_CHROM_SCALES = [0.2, ...LR_SCALES], SCAN_CHROM_PRESETS = [0.2, ...LR_PRESETS];
const VIEW_KEY = 'sashimi.cghView';
const loadView = (): CghView => {
  const d: CghView = { layout: 'horizontal', scale: 1, scanChromScale: 0.2, wgsScale: 0.5, cenMask: true, wgsRaw: false, iscnClasses: ['Pathogenic', 'Likely pathogenic', 'Uncertain significance'], dots: true, median: 3, rulesOpen: false, reconOpen: false, legendOpen: false };
  try { const v = { ...d, ...(JSON.parse(localStorage.getItem(VIEW_KEY) ?? 'null') as Partial<CghView> | null) }; return { layout: v.layout === 'vertical' ? 'vertical' : 'horizontal', scale: LR_SCALES.includes(v.scale) ? v.scale : 1, scanChromScale: SCAN_CHROM_SCALES.includes(v.scanChromScale) ? v.scanChromScale : 0.2, wgsScale: LR_SCALES.includes(v.wgsScale) ? v.wgsScale : 0.5, cenMask: v.cenMask !== false, wgsRaw: v.wgsRaw === true, iscnClasses: Array.isArray(v.iscnClasses) ? v.iscnClasses.filter(x => typeof x === 'string') : d.iscnClasses, dots: v.dots !== false, median: [3, 7, 15].includes(v.median) ? v.median : 3, rulesOpen: v.rulesOpen === true, reconOpen: v.reconOpen === true, legendOpen: v.legendOpen === true }; } catch { return d; }
};

const FILTER_KEY = 'sashimi.cghFilter';
export const CGH_MIN_PROBES_DEFAULT = 3;
/** at most this many calls are annotated by themselves (genes, PanelApp, ClinGen, gnomAD, DGV), the largest first; the others on demand, as many a click */
export const CGH_MAX_ANNOTATED = 200;
/** the largest first, ties in file order (Array.sort is stable) */
export const largestFirst = <T extends { sizeKb: number }>(cs: T[]) => cs.slice().sort((a, b) => b.sizeKb - a.sizeKb);
/** a call is analysed (listed and annotated) when it has enough probes (a BED's calls have no count; a WisecondorX call in masked bands has its bins left out, so their count is not held against it) and is large enough */
export const isAnalysed = (c: CghCnv, minProbes: number, minKb: number) => (c.probes == null || c.probes >= minProbes || c.maskShare != null) && c.sizeKb >= minKb;
/** under the page's filter: a call this page detected already has its patient's own minimum of probes / bins */
export const analysedBy = (c: CghCnv, f: { minProbes: number; minKb: number }) => isAnalysed(c, isPageCall(c) ? 1 : f.minProbes, f.minKb);
const PROBE_OPTS_KEY = 'sashimi.cghProbeCalls';
const loadProbeOpts = (): SegOpts => { try { return { ...SEG_DEFAULTS, ...(JSON.parse(localStorage.getItem(PROBE_OPTS_KEY) ?? 'null') as Partial<SegOpts> | null) }; } catch { return SEG_DEFAULTS; } };
const loadFilter = (): CghFilter => {
  const d: CghFilter = { minProbes: CGH_MIN_PROBES_DEFAULT, kind: 'all', minKb: 0, classed: 'all', hideSuppressed: true, query: '', sort: 'position', series: 'any', seriesN: 1, lab: 'any' };
  try { const v = JSON.parse(localStorage.getItem(FILTER_KEY) ?? 'null') as Partial<CghFilter> | null; return v ? { ...d, ...v, query: '', series: 'any', lab: 'any', ...(CNV_SORT_KEYS.includes(v.sort as CnvSortKey) ? {} : { sort: 'position', sortDesc: false }) } : d; } catch { return d; }
};

const CMP0: CghCompare = { on: false, trio: false, picked: [], roles: { index: '', mother: '', father: '' } };
let state: CghState = { files: [], classes: {}, sample: null, tech: 'all', picked: [], filter: loadFilter(), shown: null, pending: null, toMap: [], dirty: false, dirtyKeys: {}, open: false, ann: {}, modes: {}, sex: {}, notes: {}, lab: loadStoredLab(), labStored: true, revealed: {}, help: false, leaving: false, back: null, viewReset: 0, probeOpts: loadProbeOpts(), probeCalls: {}, probeErrors: {}, probeOpen: {}, view: loadView(), ungrouped: {}, manual: {}, collapsed: {}, binOff: {}, cenBands: {}, cmp: CMP0 };
const subs = new Set<() => void>();
const set = (patch: Partial<CghState>) => {
  state = { ...state, ...patch };
  // a patient opened from elsewhere (an import, a scan, a link) that is not among those picked: the picks are dropped
  if (state.picked.length && state.sample && !state.picked.includes(state.sample)) state = { ...state, picked: [] };
  wcxSync(); subs.forEach(f => f());
};

export type CghTech = 'all' | 'cgh' | 'wgs' | 'scan';
export const CGH_TECHS: [CghTech, string][] = [['all', 'All'], ['cgh', 'Array-CGH'], ['wgs', 'Sequencing'], ['scan', 'CNV screen']];
export const techOf = (f: CghFile): CghTech => f.wcx || f.seq ? 'wgs' : isScan(f) ? 'scan' : 'cgh';
export type CghEntry = { x: CghSample; f: CghFile };
export type CmpRole = 'index' | 'mother' | 'father';
export const CMP_ROLES: CmpRole[] = ['index', 'mother', 'father'];
export interface CghCompare { on: boolean; trio: boolean; picked: string[]; roles: Record<CmpRole, string> }
/** the patients compared (Compare tab): the trio's index, mother, father; else those picked (none until picked) */
export function compared(s: CghState): CghEntry[] {
  const all = entriesOf(s), c = s.cmp, keys = c.trio ? CMP_ROLES.map(r => c.roles[r]) : c.picked;
  return [...new Set(keys)].flatMap(k => all.filter(e => e.x.key === k));
}
/** trio: each call of the index against all the calls of each parent (same type, reciprocal overlap, as the series), by call id; null without an index and a parent */
export function trioOf(s: CghState) {
  if (!s.cmp.trio) return null;
  const of = (r: CmpRole) => entriesOf(s).find(e => e.x.key === s.cmp.roles[r]), idx = of('index'), mo = of('mother'), fa = of('father');
  if (!idx || (!mo && !fa)) return null;
  return { mo: !!mo, fa: !!fa, rows: new Map(idx.x.cnvs.map(c => { const m = mo ? bestOverlap(c, mo.x.cnvs) : null, f = fa ? bestOverlap(c, fa.x.cnvs) : null; const v = trioVerdict(m, f); return [c.id, { m, f, v: v !== 'denovo' || (mo && fa) ? v : mo ? 'notMother' as const : 'notFather' as const }]; })) };
}
export const entriesOf = (s: CghState, t: CghTech = 'all'): CghEntry[] => s.files.flatMap(f => f.samples.map(x => ({ x, f }))).filter(e => t === 'all' || techOf(e.f) === t);
/**
 * The patients shown (the tabs, the table, the whole genome): those picked, whatever their technique; none picked, the
 * chosen technique's (the current patient's own when it is of another; All when the technique has none left).
 */
export function displayed(s: CghState): { list: CghEntry[]; tech: CghTech | null; cur: CghEntry | undefined } {
  const all = entriesOf(s), cur = s.sample ? all.find(e => e.x.key === s.sample) : undefined;
  if (s.picked.length) return { list: all.filter(e => s.picked.includes(e.x.key)), tech: null, cur };
  // one set of entries: `cur` is one of `list`
  const of = (t: CghTech) => all.filter(e => t === 'all' || techOf(e.f) === t);
  const tech = cur && s.tech !== 'all' && techOf(cur.f) !== s.tech ? techOf(cur.f) : of(s.tech).length ? s.tech : 'all';
  return { list: of(tech), tech, cur };
}
const subscribe = (f: () => void) => { subs.add(f); return () => { subs.delete(f); }; };
export const useCgh = () => useSyncExternalStore(subscribe, () => state);

// a tab closed with classes typed and not exported asks first
const onUnload = (e: BeforeUnloadEvent) => { if (state.dirty) { e.preventDefault(); e.returnValue = ''; } };
if (typeof window !== 'undefined') window.addEventListener('beforeunload', onUnload);

/** the files a zip's entries are read from (a .xls may be a text export, or an old binary refused with a message) */
const TABLE = /\.(txt|tsv|csv|cnr|xlsx?|bed|vcf)(\.gz)?$/i;
/** the file pickers' list (kept in step with what `add` reads) */
export const CGH_ACCEPT = '.txt,.tsv,.csv,.cnr,.bed,.bedgraph,.bdg,.bg,.xls,.xlsx,.vcf,.gz,.zip,text/plain,application/zip';
/** what the pickers take, in words (the page's help and the buttons' tooltips) */
export const CGH_FILES_TEXT = 'the interval table of each patient exported by CytoGenomics (.txt, or its automated IntervalBasedReport .xls), any other table of calls (.txt, .tsv, .csv, .xlsx: its columns are asked when not recognised; a position in one cell such as chr1:72523846-72667555 or an ISCN is read), BED files, SV / CNV VCF files (.vcf, .vcf.gz: DEL, DUP, CNV), probe log ratios (CytoGenomics CGH_Log_Ratio.txt, or any table of chromosome, position and log ratio(s) per probe: Agilent-like, Illumina Log R Ratio, ChAS-like, CNVkit .cnr, a bedGraph of log2 ratios; its columns asked when not recognised), or zip files of them (one patient per zip); shallow whole-genome sequencing as the files WisecondorX writes (<name>_bins.bed, <name>_aberrations.bed, optionally <name>_segments.bed; recognised by their header line, put together by <name>; alone, together or zipped, several patients in one zip too; the build is asked). Text in UTF-8, UTF-16 or Windows-1252; an old binary .xls must be saved as .xlsx, .csv or tab-separated text first';
/** a file's text read with the mapping remembered for its header when there is one, else by its header's names */
function readTable(text: string, name: string, fallback?: string): CghFile {
  const recs = splitRecords(text);
  // CytoGenomics' interval-based report is read by its own layout, never by a remembered mapping
  if (aberrationHeader(recs) >= 0) return parseCghFile(text, name, fallback);
  const hit = findMap(recs);
  if (hit) {
    const spec: MapSpec = { ...hit.spec, opts: { ...hit.spec.opts, headerRow: hit.row } };
    let file: CghFile | null = null;
    try { file = parseCghFile(text, name, fallback, spec); } catch { /* the remembered columns do not fit: by names */ }
    // a mapping saved before the signal type was asked, whose log-ratio header does not say it (`lrSignalOf`): neither read
    // silently as log2 nor forgotten: the column dialog opens with the remembered columns, the Signal preselected from
    // the values, to confirm (the mapping is then stored with its signal)
    if (file && !spec.opts.signal) { const h = splitDelimited(recs[hit.row] ?? '', spec.opts.delim); if ([spec.cols.lr, ...(spec.lrMore ?? [])].some(j => j >= 0 && !lrSignalOf(h[j] ?? '', 'calls', h))) { const e = new NeedsMapping(`${name}: the remembered columns do not say what the log-ratio column holds (log2, log10 or a linear ratio)`); e.spec = spec; e.signal = true; throw e; } }
    if (file) return { ...file, remembered: true };
  }
  return parseCghFile(text, name, fallback);
}
type ReadOne = { file: CghFile; note?: string } | { toMap: CghState['toMap'][number] };
/** one file's bytes: gzip unpacked, an .xlsx's first worksheet, a VCF, else a table or a BED (its columns asked when not recognised) */
function readBytes(bytes: Uint8Array, name: string, fallback?: string): ReadOne {
  const b = isGzip(bytes) ? gunzip(bytes) : bytes;
  if (isOle(b)) throw new Error(OLE_MESSAGE);
  // a zip here is a workbook (zips themselves are opened by `add`)
  const xlsx = isZip(b);
  const text = xlsx ? xlsxText(b) : decodeText(b);
  if (!xlsx && isVcf(text)) return { file: parseVcf(text, name, fallback) };
  try {
    const file = readTable(text, name, fallback);
    return { file, note: xlsx ? `${leafOf(name)}: first worksheet read; exported as tab-separated text (${file.saveAs})` : undefined };
  } catch (x) { if (x instanceof NeedsMapping) return { toMap: { name, text, fallback, ...(x.spec ? { spec: x.spec } : {}), ...(x.signal ? { ask: 'signal' as const } : {}) } }; throw x; }
}
/** the tables of a zip, and of the zips inside it (one level): macOS's resource files left out, the other files counted */
function zipEntries(data: Uint8Array, depth = 0, budget = { left: UNPACK_MAX }): { entries: { path: string; bytes: Uint8Array }[]; skipped: string[] } {
  const skipped: string[] = [];
  const files = unzipSync(data, { filter: f => {
    if (f.name.endsWith('/') || /(^|\/)__MACOSX\/|(^|\/)\._/.test(f.name)) return false;
    const keep = (TABLE.test(f.name) || (depth === 0 && /\.zip$/i.test(f.name))) && f.originalSize < 200e6;
    if (!keep) skipped.push(f.name);
    else if ((budget.left -= f.originalSize) < 0) throw new Error(TOO_BIG);
    return keep;
  } });
  const entries: { path: string; bytes: Uint8Array }[] = [];
  for (const [path, bytes] of Object.entries(files)) {
    if (/\.zip$/i.test(path)) { const inner = zipEntries(bytes, depth + 1, budget); skipped.push(...inner.skipped); entries.push(...inner.entries.map(e => ({ path: `${path} › ${e.path}`, bytes: e.bytes }))); }
    else entries.push({ path, bytes });
  }
  return { entries, skipped };
}

/** a patient's classes or notes changed / exported: the patients still to export, and whether any is */
/** the WisecondorX patients' keys */
// the patients whose bins the mask may leave out: WisecondorX's and sequencing log-ratio files'
const wcxKeys = () => state.files.filter(f => f.wcx || f.seq).flatMap(f => f.samples.map(x => x.key));
const touched = (key: string) => { const dirtyKeys = { ...state.dirtyKeys, [key]: true as const }; return { dirtyKeys, dirty: true }; };
/**
 * The probes' log ratios of each patient (CGH_Log_Ratio.txt), by sample key: the file's bytes until first asked, then
 * read once into typed arrays. Kept out of the state (no redraw), in this tab only: drawn by the probe panel, their DLRS in the import question.
 */
const probeBytes = new Map<string, Uint8Array>(), probeRead = new Map<string, CghProbes | null>();
/** the columns of a probe file other than CGH_Log_Ratio.txt, by sample key (one file may hold several samples) */
const probeSpec = new Map<string, ProbeSpec>();
/** the build each patient's probe file states (hg19 / GRCh37, hg38 / GRCh38 read as one), null when it states none */
const probeBuild = new Map<string, GenomeBuild | null>();
const looseBuild = (p: { bytes: Uint8Array; spec?: ProbeSpec }): GenomeBuild | null => (p.spec ? p.spec.build : probeBuildOf(decodeText(p.bytes.subarray(0, 8192))));
/** two builds that are both stated and differ: their data are never put together (no liftover) */
export const buildClash = (a: GenomeBuild | null | undefined, b: GenomeBuild | null | undefined) => !!a && !!b && a !== b;
/** the name of each patient's probe file (its probes may become a probes-only patient later: a build chosen that differs from theirs) */
const probeName = new Map<string, string>();
/**
 * The build of a table for a probe file that states one. The table's own (stated, or chosen in the question); when it has
 * none: unknown while the table waits in the question (it then takes the probe file's, `withProbeBuild`), GRCh37 once
 * loaded (its calls were annotated and are drawn on the assumed build: probes of another build are never put on them).
 */
const tableBuildFor = (f: CghFile | undefined, adopted?: Map<string, GenomeBuild>): GenomeBuild | null => (!f ? null : adopted?.get(f.id) ?? f.build ?? (state.files.includes(f) ? 'GRCh37' : null));
/** a waiting table that states no build, given the build its probe file states: nothing of it is drawn on an assumed other build */
const withProbeBuild = (f: CghFile, b: GenomeBuild): CghFile => ({ ...f, build: b, buildPicked: true, buildFrom: 'probes' });
const clashText = (p: { name: string; bytes: Uint8Array; spec?: ProbeSpec }, sample: string, f: CghFile | undefined, adopted?: Map<string, GenomeBuild>) =>
  `build mismatch: this probe file is on ${looseBuild(p)}, the table of "${sample}" on ${tableBuildFor(f, adopted)}${f && !f.build && !adopted?.get(f.id) ? ' (assumed when it was loaded: it states none)' : ''}: not attached, kept as a separate probes-only patient (no liftover, nothing computed across builds)`;
const putProbes = (k: string, p: { bytes: Uint8Array; spec?: ProbeSpec; name?: string }) => { probeBytes.set(k, p.bytes); if (p.spec) probeSpec.set(k, p.spec); else probeSpec.delete(k); probeBuild.set(k, looseBuild(p)); if (p.name) probeName.set(k, p.name); else probeName.delete(k); };
/** probes taken off a waiting table by a build chosen in the question that differs from theirs: the table's sample key → the probes-only patient (its key) holding them meanwhile */
const detached = new Map<string, string>();
/** the build of a patient's file, loaded or waiting in the question (null: none stated nor chosen) */
const fileBuildOf = (k: string): GenomeBuild | null => [...state.files, ...(state.pending?.files ?? [])].find(f => f.samples.some(x => x.key === k))?.build ?? null;
/** each patient's probe data version: bumped when its probes are replaced or dropped (memos over the probes, results computed on older ones) */
const probeGen = new Map<string, number>();
const bump = (k: string) => probeGen.set(k, (probeGen.get(k) ?? 0) + 1);
/** a WisecondorX patient's bins pooled for the drawings (by width), and its bins' figures: made on first use, for the bins as read now */
const pooledMemo = new Map<string, { gen: number; by: Map<number, Map<string, PooledChrom>> }>(), statsMemo = new Map<string, { gen: number; v: WcxStats }>();
/** the file of a patient, loaded or waiting in the question */
const fileOfKey = (k: string): CghFile | undefined => [...state.files, ...(state.pending?.files ?? [])].find(f => f.samples.some(x => x.key === k));
// ---- WisecondorX patients: the mask of the centromeres and heterochromatin (cnvWisecondor.ts `maskBins`) ----
/** the cytobands read per build (given by the page: the store reads nothing itself), each numbered for the memos */
const bandsBy = new Map<GenomeBuild, MaskBands>(), bandsSeq = new Map<MaskBands, number>();
/** the bands masking a patient's bins and calls now: a WisecondorX or sequencing log-ratio patient, the mask on, a build chosen, its cytobands read; else null */
function maskBandsOf(k: string): MaskBands | null {
  if (!state.view.cenMask) return null;
  const f = fileOfKey(k);
  return ((f?.wcx || f?.seq) && f.build && bandsBy.get(f.build)) || null;
}
const maskMemo = new Map<string, { raw: CghProbes; bands: MaskBands; v: CghProbes; masked: number; maskedValued: number }>();
function maskedOf(k: string, raw: CghProbes, bands: MaskBands) {
  let m = maskMemo.get(k);
  if (!m || m.raw !== raw || m.bands !== bands) { const r = maskBins(raw.byChrom, bands); maskMemo.set(k, m = { raw, bands, v: { ...raw, byChrom: r.byChrom }, masked: r.masked, maskedValued: r.maskedValued }); }
  return m;
}
/** a patient's probes as the page uses them: the file's, a WisecondorX patient's bins in masked bands without value (the file's values stay in `probeRead`) */
function viewOf(k: string, raw: CghProbes | null): CghProbes | null {
  const bands = raw && maskBandsOf(k);
  return raw && bands ? maskedOf(k, raw, bands).v : raw;
}
/** the version of what `viewOf` gives: the probes' own, and the mask applied */
const viewGen = (k: string) => (probeGen.get(k) ?? 0) + 1e6 * (bandsSeq.get(maskBandsOf(k) as MaskBands) ?? 0);
const syncMemo = new Map<string, { cnvs: CghCnv[]; pr: CghProbes | null; bands: MaskBands | null }>();
/**
 * Each WisecondorX patient's calls kept in step with its bins and the mask, at every change of the state: the bins with
 * a value inside each call (masked bins have none), and the calls lying in masked bands marked (`maskShare`). No call is removed or hidden.
 */
function wcxSync() {
  let changed = false;
  const upd = (fs: CghFile[]) => { let any = false; const out = fs.map(f => { if (!f.wcx) return f; let fAny = false; const samples = f.samples.map(x => {
    const bands = maskBandsOf(x.key), pr = viewOf(x.key, probeRead.get(x.key) ?? null), m = syncMemo.get(x.key);
    if (m && m.cnvs === x.cnvs && m.pr === pr && m.bands === bands) return x;
    let diff = false;
    const cnvs = x.cnvs.map(c => {
      const n = pr ? countBins(pr.byChrom.get(c.chrom), c.start, c.end) ?? c.probes : c.probes, sh = bands ? maskedShare(c, bands) : 0, mk = sh >= MASK_CALL_SHARE ? sh : undefined;
      if (n === c.probes && mk === c.maskShare) return c;
      diff = true; const { maskShare: _m, ...rest } = c; return { ...rest, probes: n, ...(mk != null ? { maskShare: mk } : {}) };
    });
    syncMemo.set(x.key, { cnvs: diff ? cnvs : x.cnvs, pr, bands });
    if (!diff) return x; fAny = true; return { ...x, cnvs };
  }); if (!fAny) return f; any = true; return { ...f, samples }; }); if (any) changed = true; return any ? out : fs; };
  const files = upd(state.files), pend = state.pending ? upd(state.pending.files) : null;
  if (changed) state = { ...state, files, ...(state.pending && pend !== state.pending.files ? { pending: { ...state.pending, files: pend! } } : {}) };
}
// a reading in flight is forgotten too: a later `probesAsync` reads the new bytes instead of waiting for the old ones
const dropProbes = (keys: string[]) => { for (const k of keys) { probeBytes.delete(k); probeSpec.delete(k); probeRead.delete(k); probeParsing.delete(k); probeBuild.delete(k); probeName.delete(k); pooledMemo.delete(k); statsMemo.delete(k); maskMemo.delete(k); bump(k); } callsQueue = callsQueue.filter(k => !keys.includes(k)); };
/** what a patient's probe calls depend on: the settings and the sex (chrY read for a male only) */
/** a patient's own detection settings over the page's (a depth scan's: more bins and a larger log ratio than an array's) */
const optsOver = new Map<string, Partial<SegOpts>>();
/** the detection settings of a patient: the page's, with its own over them */
export const probeOptsOf = (k: string): SegOpts => ({ ...state.probeOpts, ...(optsOver.get(k) ?? {}) });
const callsKey = (k: string) => { const o = probeOptsOf(k); return `${state.sex[k] ?? ''}|${o.minProbes}|${o.minLr}|${o.t}${o.includeY ? '|Y' : ''}${probeBuild.get(k) ? '' : `|${fileBuildOf(k) ?? ''}`}${maskBandsOf(k) ? '|cen' : ''}`; };
let callsQueue: string[] = [], callsBusy = false;
/** the worker computing the probe calls (cnvProbeWorker.ts); null: none could be made, they are computed on the page */
let segWorker: Worker | null | undefined, segReq = 0;
const segWaiting = new Map<number, (r: any, error?: string) => void>();
function worker(): Worker | null {
  if (segWorker !== undefined) return segWorker;
  try {
    segWorker = new ProbeWorker();
    segWorker.onmessage = (e: MessageEvent<{ id: number; result?: unknown; error?: string }>) => { const f = segWaiting.get(e.data.id); segWaiting.delete(e.data.id); f?.(e.data.result ?? null, e.data.error); };
    segWorker.onerror = () => { segWorker?.terminate(); segWorker = null; for (const f of segWaiting.values()) f(null); segWaiting.clear(); };
  } catch { segWorker = null; }
  return segWorker;
}
/** a patient's probe calls: in the worker (a 1M-probe array takes seconds), else on the page */
function detectOff(pr: CghProbes, o: SegOpts, male: boolean): Promise<ProbeCalls> {
  const w = worker();
  if (!w) return Promise.resolve(detect(pr, o, male));
  const id = ++segReq, byChrom = new Map([...pr.byChrom].map(([c, p]) => [c, { start: p.start, end: p.end, lr: p.lr, name: [] as string[] }]));
  // the worker's error: tried again on the page; settled either way (a throw here would leave the queue waiting)
  return new Promise((res, rej) => {
    segWaiting.set(id, (r: ProbeCalls | null, error?: string) => { if (r) { res(r); return; } try { res(detect(pr, o, male)); } catch (x) { rej(new Error((x as Error)?.message || error || 'unknown error')); } });
    w.postMessage({ id, byChrom, build: pr.build, opts: o, male });
  });
}
/** probe files being read in the worker, by sample key */
const probeParsing = new Map<string, Promise<CghProbes | null>>();
const parseSync = (b: Uint8Array, spec?: ProbeSpec) => { try { return parseProbes(b, spec); } catch { return null; } };
/** a patient's probes read (in the worker when there is one: 1M probes take over a second); the page redrawn when they are */
function probesAsync(k: string): Promise<CghProbes | null> {
  if (probeRead.has(k)) return Promise.resolve(probeRead.get(k) ?? null);
  const b = probeBytes.get(k); if (!b) return Promise.resolve(null);
  const had = probeParsing.get(k); if (had) return had;
  const w = worker(), gen = probeGen.get(k), spec = probeSpec.get(k);
  const pr: Promise<CghProbes | null> = !w ? Promise.resolve(parseSync(b, spec)) : new Promise(res => {
    const id = ++segReq;
    segWaiting.set(id, (r: (Omit<CghProbes, 'byChrom'> & { byChrom: Map<string, Omit<CghProbeChrom, 'name'> & { name: string }> }) | null) =>
      res(r ? { ...r, byChrom: new Map([...r.byChrom].map(([c, x]) => [c, { ...x, name: x.name.split('\n') }])) } : parseSync(b, spec)));
    w.postMessage({ id, parse: b, spec });
  });
  const done = pr.then(p => {
    if (probeParsing.get(k) === done) probeParsing.delete(k);
    // the probes replaced or dropped meanwhile: this reading is dropped
    if (probeGen.get(k) !== gen || probeBytes.get(k) !== b) {
      if (probeRead.has(k)) return probeRead.get(k) ?? null;
      // new bytes meanwhile: those are read (and the page redrawn when they are)
      if (probeBytes.has(k)) return probesAsync(k);
      set({}); return null;
    }
    probeRead.set(k, p); probeBytes.delete(k); bump(k); set({});
    return p;
  });
  probeParsing.set(k, done);
  return done;
}
/** one patient at a time, in the worker, so the page stays usable while they are computed */
async function nextCalls() {
  if (callsBusy) return;
  const k = callsQueue.shift(); if (k == null) return;
  callsBusy = true;
  const key0 = callsKey(k);
  try {
    // a WisecondorX patient: its bins under the mask
    const pr = viewOf(k, await probesAsync(k)), key = callsKey(k), gen = probeGen.get(k);
    if (pr && state.probeCalls[k]?.key !== key) {
      // a probe file stating no build: the one chosen for its patient in the import question (the PARs), else GRCh37 as before
      const r = await detectOff(pr.build ? pr : { ...pr, build: fileBuildOf(k) }, probeOptsOf(k), state.sex[k] === 'male');
      // kept only when the settings, sex and probes are still those it was computed for (else asked again)
      if (callsKey(k) === key && probeGen.get(k) === gen && cgh.hasProbes(k) && !state.binOff[k]) { const probeErrors = { ...state.probeErrors }; delete probeErrors[k]; set({ probeCalls: { ...state.probeCalls, [k]: { ...r, key } }, probeErrors }); applyProbeOnly(k); }
      else if (cgh.hasProbes(k) && !callsQueue.includes(k) && !state.binOff[k]) callsQueue.push(k);
    }
  } catch (x) {
    // said on the patient's *Probe calls* line; not asked again until the settings, sex or probes change
    set({ probeErrors: { ...state.probeErrors, [k]: { key: key0, gen: probeGen.get(k) ?? 0, msg: (x as Error)?.message || String(x) } } });
  } finally { callsBusy = false; }
  if (callsQueue.length) setTimeout(nextCalls, 0);
}
/** a probe-only patient's calls made from its current probe calls (ids by position: classes and notes of unchanged calls kept) */
function applyProbeOnly(k: string) {
  const r = cgh.probeCallsOf(k); if (!r) return;
  let changed = false;
  const upd = (fs: CghFile[]) => fs.map(f => (!pageCalls(f) || !f.samples.some(x => x.key === k) ? f : { ...f, samples: f.samples.map(x => {
    if (x.key !== k) return x;
    const cnvs = probeOnlyCnvs(r.events, k, x.name, !!f.scan || !!f.seq || !!f.wcx);
    if (cnvs.length === x.cnvs.length && cnvs.every((c, i) => c.id === x.cnvs[i].id && c.logRatio === x.cnvs[i].logRatio && c.probes === x.cnvs[i].probes && !!c.noEst === !!x.cnvs[i].noEst)) return x;
    changed = true; return { ...x, cnvs };
  }) }));
  const files = upd(state.files), pend = state.pending && { ...state.pending, files: upd(state.pending.files) };
  if (changed) set({ files, pending: pend });
}
/** a patient's probes given to another one too (the same bytes or reading) */
function copyProbes(from: string, to: string) {
  dropProbes([to]);
  const b = probeBytes.get(from), r = probeRead.get(from), name = probeName.get(from);
  if (b) putProbes(to, { bytes: b, spec: probeSpec.get(from), name }); else if (r) { probeRead.set(to, r); probeBuild.set(to, probeBuild.get(from) ?? r.build); if (name) probeName.set(to, name); }
}
/** a patient's probes moved to another key (a table read again with other columns: new file id, same sample name) */
function moveProbes(from: string, to: string) {
  if (from === to || !cgh.hasProbes(from)) return;
  copyProbes(from, to); dropProbes([from]);
}
/** a probe file of another layout: one loose probe set per sample, its layout and positions said */
function looseOf(name: string, bytes: Uint8Array, specs: ProbeSpec[], notes: string[]): LooseProbes[] {
  const s = specs[0];
  notes.push(`${leafOf(name)}: probe log ratios, ${s.layout}${specs.length > 1 ? `, ${specs.length} samples (one patient each)` : ''}; positions read as ${s.zeroBased ? '0-based (BED-like), moved to 1-based' : '1-based'}${s.signal && s.signal !== 'log2' ? `; values given as ${signalWord(s.signal)}, converted to log2 at reading` : ''}`);
  return specs.map(spec => ({ name, sample: spec.sample, bytes, spec }));
}
/** a probe file with no table: a probes-only patient, its probes kept */
function probeOnlyOf(p: LooseProbes): CghFile {
  const po = probeOnlyFile(p.name, p.sample, p.spec ? p.spec.build : probeBuildOf(decodeText(p.bytes.subarray(0, 8192))), p.spec ?? null);
  dropProbes([po.samples[0].key]); putProbes(po.samples[0].key, p);
  if (p.clash) po.warnings.push(p.clash);
  return po;
}
/** a probe-only event as a call, to be drawn like one (never in a file, never exported) */
export const probeCnv = (e: ProbeEvent, sampleKey: string, sample: string): CghCnv => ({
  id: `probe|${sampleKey}|${e.chrom}:${e.start}-${e.end}`, sample, sampleKey, chrom: e.chrom, start: e.start, end: e.end, cytoband: '', genes: [],
  sizeKb: (e.end - e.start + 1) / 1000, kind: e.kind, typeText: 'from probes', probes: e.n, logRatio: e.mean, iscn: null, copies: null, copiesHi: null,
  amp: false, suppressed: false, classification: '', classRest: '', note: '', line: -1, fromProbes: true, ...(e.noEst ? { noEst: true } : {}) });
/** a few names of the files left aside in a zip */
const someNames = (names: string[]) => names.map(n => leafOf(n)).slice(0, 4).join(', ') + (names.length > 4 ? ', …' : '');
const exportedOf = (keys: string[]) => { const dirtyKeys = { ...state.dirtyKeys }; for (const k of keys) delete dirtyKeys[k]; return { dirtyKeys, dirty: Object.keys(dirtyKeys).length > 0 }; };

export interface ComputedSnap { read: CghProbes; calls: ProbeCalls & { key: string } }
/** whether the page holds something open beyond its base view (a call drawn, the whole genome expanded): told by the page */
let viewBusy: () => boolean = () => false;
/** the chromosome the whole-genome panel opens with (addComputed) */
let focusChrom: string | null = null;

/** what an exported page keeps of the store (cnvSnapshot.ts): the patients and everything done on them */
type SavedState = Pick<CghState, 'files' | 'classes' | 'sample' | 'shown' | 'notes' | 'sex' | 'ungrouped' | 'manual' | 'collapsed' | 'binOff' | 'dirtyKeys' | 'dirty' | 'probeOpts' | 'ann' | 'modes'> & { optsOver: [string, Partial<SegOpts>][] };

export const cgh = {
  get: () => state,
  /**
   * The patients and all done on them, packed for an exported page (cnvSnapshot.ts): their files and calls, classes,
   * notes, sexes, groups, the annotations read, and each one's probes or bins as columns. Null when there is none.
   */
  async snapshot(): Promise<Uint8Array | null> {
    if (!state.files.length) return null;
    const keys = state.files.flatMap(f => f.samples.map(x => x.key));
    const probes: { key: string; name?: string; probes: CghProbes }[] = [];
    for (const k of keys) { const pr = await probesAsync(k); if (pr) probes.push({ key: k, ...(probeName.get(k) ? { name: probeName.get(k) } : {}), probes: pr }); }
    const ann = Object.fromEntries(Object.entries(state.ann).filter(([, a]) => a.state === 'done').map(([id, a]) => [id, { ...a, asking: [] }]));
    const modes = Object.fromEntries(Object.entries(state.modes).filter(([, m]) => m !== 'loading'));
    const saved: SavedState = { files: state.files, classes: state.classes, sample: state.sample, shown: state.shown, notes: state.notes, sex: state.sex, ungrouped: state.ungrouped, manual: state.manual,
      collapsed: state.collapsed, binOff: state.binOff, dirtyKeys: state.dirtyKeys, dirty: state.dirty, probeOpts: state.probeOpts, ann, modes, optsOver: [...optsOver] };
    return packCgh({ state: saved, probes });
  },
  /** An exported page's patients put back (cgh.snapshot): the page as it was, closed; their probe calls computed again on first use. */
  restore(packed: Uint8Array) {
    const { state: s, probes } = unpackCgh<SavedState>(packed);
    for (const p of probes) { dropProbes([p.key]); probeRead.set(p.key, p.probes); probeBuild.set(p.key, p.probes.build); if (p.name) probeName.set(p.key, p.name); bump(p.key); }
    for (const [k, o] of s.optsOver ?? []) optsOver.set(k, o);
    // a page saved before the segmentation of WisecondorX bins was on by default has `binCalls` and no `binOff`: every patient segmented
    const { optsOver: _o, binCalls: _b, ...rest } = s as SavedState & { binCalls?: unknown };
    set({ ...rest, binOff: rest.binOff ?? {}, probeCalls: {}, probeErrors: {}, pending: null, toMap: [], open: false });
  },
  /** told at each change of the state (who is not a component: the scan's own check of its calls) */
  subscribe,
  setOpen(open: boolean) { set({ open, leaving: false, back: null }); },
  /** the page opened on a patient from elsewhere than the SV browser: its back control is `← label` and runs `go` (no question: the patients stay) */
  openFrom(key: string | null, back: { label: string; go: () => void }) { set({ open: true, leaving: false, back, ...(key && state.files.some(f => f.samples.some(x => x.key === key)) ? { sample: key } : {}) }); },
  /** the page left: back to where it was opened from, else to the viewer under it */
  leave() { const b = state.back; set({ open: false, leaving: false, back: null }); b?.go(); },
  setViewBusy(f: (() => boolean) | null) { viewBusy = f ?? (() => false); },
  /** Esc on the page: back to its base view (the list, no call selected, the whole genome folded, no call window); there, the question to leave */
  escape() {
    if (state.shown || viewBusy()) { set({ shown: null, viewReset: state.viewReset + 1 }); return; }
    cgh.askLeave();
  },
  /** leave the page: asked first when patients are loaded (they stay in the store) */
  askLeave() { if (state.files.length) set({ leaving: true }); else cgh.leave(); },
  setLeaving(leaving: boolean) { set({ leaving }); },
  setHelp(help: boolean) { set({ help }); },
  setAnn(id: string, a: CnvAnn) { set({ ann: { ...state.ann, [id]: a } }); },
  /** many calls' annotations at once (the queue's placeholders: one redraw) */
  setAnns(m: Record<string, CnvAnn>) { set({ ann: { ...state.ann, ...m } }); },
  /** a patient's calls under the minimums listed, or hidden again */
  setRevealed(key: string, on: boolean) { const revealed = { ...state.revealed }; if (on) revealed[key] = true; else delete revealed[key]; set({ revealed }); },
  setModes(m: Record<string, GeneModes | 'loading' | 'error'>) { set({ modes: { ...state.modes, ...m } }); },
  /** whether a patient has its probes' log ratios (CGH_Log_Ratio.txt) */
  hasProbes: (sampleKey: string) => probeBytes.has(sampleKey) || !!probeRead.get(sampleKey),
  /** the build a patient's probe file states (also probes set aside by a build chosen in the question that differs), else null */
  probeBuildOf: (sampleKey: string): GenomeBuild | null => probeBuild.get(sampleKey) ?? probeBuild.get(detached.get(sampleKey) ?? '') ?? null,
  /** a patient's probes are being read (in the worker) */
  probesReading: (sampleKey: string) => probeParsing.has(sampleKey),
  /** a patient's probe data version (a memo over its probes depends on it) */
  probeGen: (sampleKey: string) => viewGen(sampleKey),
  /** a patient's probes' log ratios, read on first use in the worker (null: none, not readable, or being read: the page is redrawn when they are) */
  probes(sampleKey: string): CghProbes | null {
    if (!probeRead.has(sampleKey)) void probesAsync(sampleKey);
    return viewOf(sampleKey, probeRead.get(sampleKey) ?? null);
  },
  /** the probe calls of these patients, computed in the background when missing or out of date */
  runProbeCalls(keys: string[]) {
    // a WisecondorX patient's calls are the tool's: its bins are segmented here only on request
    const todo = keys.filter(k => cgh.hasProbes(k) && !state.binOff[k] && state.probeCalls[k]?.key !== callsKey(k) && !callsQueue.includes(k) && !cgh.probeErrorOf(k));
    if (!todo.length) return;
    callsQueue.push(...todo); if (!callsBusy) setTimeout(nextCalls, 0);
  },
  /** the current probe calls of a patient (null: none yet, or out of date) */
  probeCallsOf: (k: string): ProbeCalls | null => (state.probeCalls[k]?.key === callsKey(k) ? state.probeCalls[k] : null),
  /** why a patient's probe calls failed (for the current settings, sex and probes), else null */
  probeErrorOf: (k: string): string | null => { const e = state.probeErrors[k]; return e && e.key === callsKey(k) && e.gen === (probeGen.get(k) ?? 0) ? e.msg : null; },
  /** a page-detected patient's own minimum of probes / bins (the filter row's box when it is the tab shown): its calls detected again */
  setOwnMin(k: string, n: number) { optsOver.set(k, { ...optsOver.get(k), minProbes: n }); cgh.runProbeCalls([k]); set({}); },
  setProbeOpts(patch: Partial<SegOpts>) {
    const probeOpts = { ...state.probeOpts, ...patch };
    try { localStorage.setItem(PROBE_OPTS_KEY, JSON.stringify(probeOpts)); } catch { /* storage blocked */ }
    set({ probeOpts });
  },
  setView(patch: Partial<CghView>) {
    const view = { ...state.view, ...patch };
    try { localStorage.setItem(VIEW_KEY, JSON.stringify(view)); } catch { /* storage blocked */ }
    set({ view });
  },
  /** a WisecondorX patient's bins segmented by this page (on by default), or not any more (its calls added from it stay) */
  setBinCalls(key: string, on: boolean) {
    const binOff = { ...state.binOff }, probeCalls = { ...state.probeCalls }, probeOpen = { ...state.probeOpen };
    if (on) delete binOff[key]; else { binOff[key] = true; delete probeCalls[key]; delete probeOpen[key]; callsQueue = callsQueue.filter(k => k !== key); }
    set({ binOff, probeCalls, probeOpen });
    if (on) cgh.runProbeCalls([key]);
  },
  /** an event of the page's segmentation (a WisecondorX patient's bins, an array's probes) made one of the patient's calls (`fromCbs`):
   * listed, annotated, classified, exported; returned to be drawn. Not for a probes-only patient (its calls are those events). */
  addCbsCall(e: { chrom: string; start: number; end: number; kind: 'gain' | 'loss'; mean: number; n: number; noEst?: boolean }, key: string): CghCnv | null {
    const f = fileOfKey(key); if (!f || pageCalls(f)) return null;
    // an array's added call has no line in its file until the export writes one (cbsRows)
    const x = f.samples.find(y => y.key === key)!, c = wcxCbsCall(key, x.name, f.wcx ? x.cnvs.length : -1, e);
    if (x.cnvs.some(y => y.id === c.id)) return x.cnvs.find(y => y.id === c.id)!;
    set({ files: state.files.map(g => (g !== f ? g : { ...g, samples: g.samples.map(y => (y.key !== key ? y : { ...y, cnvs: [...y.cnvs, c] })) })), ...touched(key) });
    return fileOfKey(key)!.samples.find(y => y.key === key)!.cnvs.find(y => y.id === c.id) ?? c;
  },
  /** a call added from the page's segmentation taken off the calls again (its event is listed with the segmentation's own again) */
  removeCbsCall(c: CghCnv) {
    if (!c.fromCbs) return;
    const classes = { ...state.classes }; delete classes[c.id];
    // a call read back from an export has its row in the file: blanked, so the next export leaves it out
    set({ files: state.files.map(g => (!g.samples.some(y => y.key === c.sampleKey) ? g : { ...g, ...(!g.wcx && c.line >= 0 ? { lines: g.lines.map((l, i) => (i === c.line ? '' : l)) } : {}), samples: g.samples.map(y => (y.key !== c.sampleKey ? y : { ...y, cnvs: y.cnvs.filter(z => z.id !== c.id) })) })), classes, shown: state.shown === c.id ? null : state.shown, ...touched(c.sampleKey) });
  },
  /** a WisecondorX patient's bins pooled in fixed blocks of `width` bp, per chromosome, for the drawings (null: no bins read yet, or no bin size) */
  pooled(key: string, width: number): Map<string, PooledChrom> | null {
    // a bedGraph / .cnr: bins of varying size, no nominal count per block: a block is kept with one valued bin
    const f = fileOfKey(key), pr = viewOf(key, probeRead.get(key) ?? null), bin = f?.wcx?.bin ?? (f?.seq ? width : null); if (!pr || !bin || !width) return null;
    const gen = viewGen(key);
    let m = pooledMemo.get(key); if (!m || m.gen !== gen) pooledMemo.set(key, m = { gen, by: new Map() });
    let r = m.by.get(width); if (!r) { r = new Map([...pr.byChrom].map(([c, p]) => [c, poolBins(p, width, bin)])); m.by.set(width, r); }
    return r;
  },
  /** the bin size a patient's drawings pool from: WisecondorX's, else (a bedGraph / .cnr) the median width of its bins (one in 16 measured) */
  binSize(key: string): number | null {
    const f = fileOfKey(key); if (f?.wcx) return f.wcx.bin;
    const pr = f?.seq ? probeRead.get(key) : null, w: number[] = []; if (!pr) return null;
    for (const p of pr.byChrom.values()) for (let i = 0; i < p.start.length; i += 16) w.push(p.end[i] - p.start[i] + 1);
    return w.length ? w.sort((a, b) => a - b)[w.length >> 1] : null;
  },
  /** a WisecondorX patient's bins in figures (their number, those without value, the bin noise), once read */
  binStats(key: string): WcxStats | null {
    const pr = probeRead.get(key); if (!pr) return null;
    const gen = viewGen(key), m = statsMemo.get(key);
    if (m?.gen === gen) return m.v;
    // the bins counted in the file; the noise among those the page uses (masked bins left out)
    const v = wcxStats(pr.byChrom, noiseOf, viewOf(key, pr)!.byChrom); statsMemo.set(key, { gen, v }); return v;
  },
  /** the cytobands of a build, read by the page for the WisecondorX patients' mask: being read, read (`bands`), or not readable (null) */
  setMaskBands(build: GenomeBuild, bands: MaskBands | null | 'reading') {
    if (bands && bands !== 'reading') { bandsBy.set(build, bands); bandsSeq.set(bands, bandsSeq.size + 1); } else bandsBy.delete(build);
    set({ cenBands: { ...state.cenBands, [build]: bands === 'reading' ? 'reading' : bands ? 'ok' : 'failed' } });
    cgh.runProbeCalls(wcxKeys());
  },
  /** the cytobands of a build asked again (after a failure) */
  retryMaskBands(build: GenomeBuild) { const cenBands = { ...state.cenBands }; delete cenBands[build]; bandsBy.delete(build); set({ cenBands }); },
  /** the mask on or off (a setting, kept): the bin noise, the calls' bins, the page's own segmentation and the drawings follow */
  setCenMask(on: boolean) { cgh.setView({ cenMask: on }); cgh.runProbeCalls(wcxKeys()); },
  /** a WisecondorX patient's mask as it stands (null: not such a patient) */
  maskOf(key: string): MaskState | null {
    const f = fileOfKey(key); if (!f?.wcx && !f?.seq) return null;
    if (!state.view.cenMask) return { on: false, why: 'off' };
    if (!f.build) return { on: false, why: 'no-build' };
    const bands = bandsBy.get(f.build);
    if (!bands) return { on: false, why: state.cenBands[f.build] === 'failed' ? 'failed' : 'reading' };
    const pr = probeRead.get(key), m = pr ? maskedOf(key, pr, bands) : null;
    return { on: true, masked: m?.masked ?? 0, maskedValued: m?.maskedValued ?? 0 };
  },
  /** the bins of a window (1-based, ends included) that have a value in the file and none under the mask */
  maskedIn(key: string, chrom: string, from: number, to: number): number {
    const raw = probeRead.get(key), v = raw && viewOf(key, raw), p = raw?.byChrom.get(chrom), q = v?.byChrom.get(chrom);
    if (!p || !q || p.lr === q.lr) return 0;
    let lo = 0, hi = p.end.length, n = 0;
    while (lo < hi) { const m = (lo + hi) >> 1; if (p.end[m] < from) lo = m + 1; else hi = m; }
    for (let i = lo; i < p.start.length && p.start[i] <= to; i++) if (Number.isNaN(q.lr[i]) && !Number.isNaN(p.lr[i])) n++;
    return n;
  },
  setProbeOpen(key: string, on: boolean) { const probeOpen = { ...state.probeOpen }; if (on) probeOpen[key] = true; else delete probeOpen[key]; set({ probeOpen }); },
  /** read the files picked; they wait for the minimum number of probes */
  async add(list: FileList | File[]) {
    const files: CghFile[] = [], errors: string[] = [], notes: string[] = [], toMap: CghState['toMap'] = [];
    const seen = new Map([...state.files, ...(state.pending?.files ?? [])].filter(f => !isProbeOnly(f)).map(f => [f.lines.join('\n'), f] as const));
    /** the file accepted, or the one already loaded with the same content (its samples get the zip's probes) */
    const take = (f: CghFile): CghFile => { const k = f.lines.join('\n'), had = seen.get(k); if (had) { notes.push(`${f.name}: already added`); return had; } seen.set(k, f); files.push(f); return f; };
    // probe log-ratio files given alone (or in a zip without a table): matched to a sample by name after the loop
    const loose: LooseProbes[] = [];
    // new probes for a patient: its probe calls of the former ones dropped, out of the queue
    const stale: string[] = [];
    /** waiting tables stating no build that take the build their probe file states (applied when the question is set) */
    const adopted = new Map<string, GenomeBuild>();
    const fileOf = (x: CghSample, pool: CghFile[]) => pool.find(f => f.samples.includes(x));
    const keep = (xs: CghSample[], p: LooseProbes, pool: CghFile[]) => {
      const keys = xs.map(x => x.key), pb = looseBuild(p);
      dropProbes(keys); for (const k of keys) { putProbes(k, p); stale.push(k); }
      if (pb) for (const x of xs) { const f = fileOf(x, pool); if (f && !f.build && !isProbeOnly(f) && !state.files.includes(f)) adopted.set(f.id, pb); }
    };
    /** a probe file may go to this sample: not when its build and the sample's table's (`tableBuildFor`) are both known and differ */
    const fits = (x: CghSample, p: LooseProbes, pool: CghFile[]) => !buildClash(tableBuildFor(fileOf(x, pool), adopted), looseBuild(p));
    let zipSeq = 0;
    // WisecondorX's files (recognised by their header): put together by their stem after the loop
    const wcxIn: { kind: WcxKind; name: string; bytes: Uint8Array }[] = [];
    for (const f of Array.from(list)) {
      try {
        if (f.size > UNPACK_MAX) throw new Error(TOO_BIG);
        const buf = new Uint8Array(await f.arrayBuffer());
        if (/\.zip$/i.test(f.name)) {
          // one patient per zip: its interval tables (a .txt must be one: other text files are skipped), its BED files
          const { entries, skipped } = zipEntries(buf);
          const patient = f.name.replace(/\.zip$/i, '');
          // the tables are found by their content; the other files (images, XML, QC tables…) are left aside, counted
          const other = [...skipped], asks: CghState['toMap'] = [], read: CghFile[] = [], probesIn: LooseProbes[] = [], askProbes: CghState['toMap'] = [];
          let wcxN = 0;
          for (const e of entries) {
            const path = `${f.name} › ${e.path}`;
            try {
              const raw = isGzip(e.bytes) ? gunzip(e.bytes) : e.bytes;
              const wk = wcxKindOf(raw, e.path);
              if (wk) { wcxIn.push({ kind: wk, name: path, bytes: raw }); wcxN++; continue; }
              const ps = probeSampleOf(raw), lay = ps == null ? probeLayoutOf(raw, path) : null;
              if (ps != null) { probesIn.push({ name: path, sample: ps, bytes: raw }); continue; }
              // its log-ratio header does not say log2 / log10 / ratio: asked (the column dialog, probe mode), never read silently as log2
              if (lay && needsSignal(lay)) { askProbes.push({ name: path, text: decodeText(raw), fallback: patient, ask: 'signal' }); continue; }
              if (lay) { probesIn.push(...looseOf(path, raw, lay, notes)); continue; }
              const r = readBytes(raw, path, patient);
              if ('toMap' in r) { asks.push(r.toMap); continue; }
              if (r.file.format === 'bed' && !/\.bed$/i.test(e.path)) { other.push(e.path); continue; }
              read.push(take(r.file));
              if (r.note) notes.push(r.note);
            } catch (x) { if ((x as Error).message === OLE_MESSAGE) errors.push(`${path}: ${OLE_MESSAGE}`); else other.push(e.path); }
          }
          const n = read.length;
          // a table whose columns are not recognised is asked only when the zip holds no table read by itself
          // one patient per zip: its probe log ratios go with its sample(s) (by name when several)
          const ss = read.filter(x => !x.wcx).flatMap(x => x.samples);
          // a probe file whose signal is asked goes, after its dialog, where a native one goes: to the zip's only table (`target`;
          // a table waiting for its columns is asked first, and names its sample then: `mapped`), else by sample name
          const zip = `${f.name}#${++zipSeq}`;
          for (const a of askProbes) { if (ss.length === 1) a.target = ss[0].key; else if (!n && asks.length === 1) a.zip = asks[0].zip = zip; }
          if (n) other.push(...asks.map(a => a.name)); else toMap.push(...asks);
          toMap.push(...askProbes);
          // no table read by itself, one waiting for its columns: its probes wait with it (`mapped` gives them to its samples)
          if (!n && asks.length && probesIn.length) { asks[0].probes = probesIn.splice(0); notes.push(`${f.name}: probe log ratios kept for the table whose columns are asked`); }
          for (const p of probesIn) {
            const named = ss.length === 1 ? ss : ss.filter(x => nameKey(x.name) === nameKey(p.sample)), to = named.filter(x => fits(x, p, read));
            // builds stated and different: never attached (kept apart, said in the question)
            if (named.length && !to.length) { loose.push({ ...p, clash: clashText(p, named[0].name, fileOf(named[0], read), adopted) }); continue; }
            if (to.length) { keep(to, p, read); notes.push(`${f.name}: probe log ratios (${leafOf(p.name)}) kept for ${to[0].name}`); }
            else loose.push(p);
          }
          const total = entries.length + skipped.length;
          if (!n && !asks.length && !probesIn.length && !askProbes.length && !wcxN) errors.push(`${f.name}: no interval table or BED inside (${total} file${total > 1 ? 's' : ''})`);
          else if (other.length) notes.push(`${f.name}: ${n} table${n !== 1 ? 's' : ''} read; ignored: ${other.length} other file${other.length > 1 ? 's' : ''} (${someNames(other)})`);
        } else {
          const raw = isGzip(buf) ? gunzip(buf) : buf, wk = wcxKindOf(raw, f.name);
          if (wk) { wcxIn.push({ kind: wk, name: f.name, bytes: raw }); continue; }
          const ps = probeSampleOf(raw), lay = ps == null && !isZip(raw) && !isOle(raw) ? probeLayoutOf(raw, f.name) : null;
          if (ps != null) { loose.push({ name: f.name, sample: ps, bytes: raw }); continue; }
          if (lay && needsSignal(lay)) { toMap.push({ name: f.name, text: decodeText(raw), ask: 'signal' }); continue; }
          if (lay) { loose.push(...looseOf(f.name, raw, lay, notes)); continue; }
          const r = readBytes(buf, f.name);
          if ('toMap' in r) toMap.push(r.toMap); else { take(r.file); if (r.note) notes.push(r.note); }
        }
      } catch (e) { errors.push(`${f.name}: ${(e as Error).message.replace(`${f.name}: `, '')}`); }
    }
    // a table of a probe-only patient (loaded or waiting): the table takes its probes; a waiting one is dropped now, a
    // loaded one is replaced when the question is accepted (its classes and notes are not carried over: said first)
    const replaces = [...(state.pending?.replaces ?? [])];
    let waiting = state.pending?.files ?? [];
    for (const x of files.flatMap(f => f.samples.map(y => ({ y, f })))) {
      for (const po of [...state.files, ...waiting].filter(isProbeOnly)) for (const o of po.samples) {
        if (nameKey(o.name) !== nameKey(x.y.name)) continue;
        // a probes-only patient on another build is not this table's: both kept, apart
        if (buildClash(tableBuildFor(x.f, adopted), po.build)) { if (!x.f.warnings.some(w => /^build mismatch/.test(w))) x.f.warnings.push(`build mismatch: this table is on ${tableBuildFor(x.f, adopted)}, the probes-only patient "${o.name}" on ${po.build}: its probes are not attached (kept separate; no liftover, nothing computed across builds)`); continue; }
        // a table stating no build takes the one the probe file states
        if (!cgh.hasProbes(x.y.key) && cgh.hasProbes(o.key)) { copyProbes(o.key, x.y.key); stale.push(x.y.key); const pb = probeBuild.get(o.key); if (pb && !x.f.build) adopted.set(x.f.id, pb); }
        if (waiting.includes(po)) { waiting = waiting.filter(w => w !== po); dropProbes([o.key]); notes.push(`${leafOf(x.f.name)}: the table of ${o.name} replaces its probe-only patient (probes kept)`); }
        else if (!replaces.includes(o.key)) {
          replaces.push(o.key);
          x.f.warnings.push(`the table of ${o.name} replaces its probe-only patient (its probes kept)${state.dirtyKeys[o.key] ? '; the classes and notes given to its probe calls are not exported and will be lost: Cancel to export them first' : '; the classes and notes of its probe calls are not carried over'}`);
        }
      }
    }
    // the same patient's table twice (a table and its classified export: one name, one build, the same calls): one
    // patient, the table with classes or notes giving the calls (else the first), the other its probes; tables whose
    // calls differ stay apart (said in the question), nothing of either dropped
    const plain = (f: CghFile) => !isProbeOnly(f) && !f.wcx && !f.seq && !isScan(f);
    const callSet = (x: CghSample) => x.cnvs.map(c => `${c.chrom}:${c.start}-${c.end}:${c.kind}`).sort().join();
    const classed = (x: CghSample) => x.cnvs.some(c => c.classification.trim() || c.note.trim());
    for (const f of files.filter(plain)) for (const x of [...f.samples]) {
      const prior = [...state.files.filter(g => plain(g) && !g.samples.some(y => replaces.includes(y.key))), ...waiting.filter(plain), ...files.slice(0, files.indexOf(f)).filter(plain)]
        .flatMap(g => g.samples.map(y => ({ y, g })))
        .find(({ y, g }) => nameKey(y.name) === nameKey(x.name) && (tableBuildFor(g, adopted) ?? 'GRCh37') === (tableBuildFor(f, adopted) ?? 'GRCh37') && callSet(y) === callSet(x));
      if (!prior) continue;
      const { y, g } = prior, keepNew = classed(x), [keep, drop, keepF, dropF] = keepNew ? [x, y, f, g] : [y, x, g, f];
      if (!cgh.hasProbes(keep.key) && cgh.hasProbes(drop.key)) { copyProbes(drop.key, keep.key); stale.push(keep.key); }
      if (keepNew && !x.sex) x.sex = state.sex[y.key] ?? y.sex ?? null;
      if (state.files.includes(dropF)) {
        replaces.push(drop.key);
        if (state.dirtyKeys[drop.key]) f.warnings.push(`${y.name}: the classes and notes given here to the patient loaded before are not exported and will be lost: Cancel to export them first`);
      } else {
        dropProbes([drop.key]);
        const less = { ...dropF, samples: dropF.samples.filter(z => z !== drop) };
        if (waiting.includes(dropF)) waiting = waiting.map(w => (w === dropF ? less : w)).filter(w => w.samples.length);
        else { const i = files.indexOf(dropF); if (less.samples.length) files[i] = less; else files.splice(i, 1); }
      }
      notes.push(`${x.name}: ${leafOf(g.name)} and ${leafOf(f.name)} hold the same calls: one patient, the calls${classed(keep) ? ' and classes' : ''} of ${leafOf(keepF.name)}${cgh.hasProbes(keep.key) ? ' with the probes' : ''}`);
    }
    // a probe log-ratio file alone: the sample(s) of that name, loaded, waiting or read now; none: a probe-only patient
    const pool = [...state.files, ...waiting, ...files], all = pool.filter(x => !x.wcx).flatMap(x => x.samples); // never a WisecondorX patient: its bins are its own
    for (const p0 of loose) {
      let p = p0;
      const named = p.clash ? [] : all.filter(x => nameKey(x.name) === nameKey(p.sample)), to = named.filter(x => fits(x, p, pool));
      if (to.length) { keep(to, p, pool); notes.push(`${leafOf(p.name)}: probe log ratios kept for ${p.sample}`); continue; }
      if (named.length) p = { ...p, clash: clashText(p, named[0].name, fileOf(named[0], pool), adopted) };
      const po = probeOnlyOf(p);
      files.push(po); all.push(po.samples[0]); stale.push(po.samples[0].key);
      notes.push(`${leafOf(p.name)}: no table of "${po.samples[0].name}": a probes-only patient, its calls detected from the probes with the settings below`);
    }
    // WisecondorX files: each goes to the patient of its stem (loaded, waiting or read now), else makes one. The calls
    // first, then the bins, then the segments, whatever the order they were given in
    let loadedFiles = state.files;
    let maskSaid: { on: boolean; leaf: string } | null = null;
    const wcxRead: string[] = [], rank: Record<WcxKind, number> = { export: 0, aberrations: 0, bins: 1, segments: 2, statistics: 3 };
    const swap = (f: CghFile, nf0: CghFile): CghFile => {
      const nf = { ...nf0, name: nf0.wcx!.calls ?? nf0.wcx!.bins ?? nf0.name, meta: wcxMeta(nf0.wcx!) };
      if (loadedFiles.includes(f)) loadedFiles = loadedFiles.map(x => (x === f ? nf : x)); else if (waiting.includes(f)) waiting = waiting.map(x => (x === f ? nf : x)); else { const i = files.indexOf(f); if (i >= 0) files[i] = nf; }
      return nf;
    };
    const findWcx = (stem: string) => [...loadedFiles, ...waiting, ...files].find(f => f.wcx?.stem === stem);
    for (const w of wcxIn.slice().sort((a, b) => rank[a.kind] - rank[b.kind])) {
      const leaf = leafOf(w.name);
      try {
        if (w.kind === 'statistics') { notes.push(`${leaf}: a WisecondorX statistics file (by its name): recognised, not read`); continue; }
        if (w.kind === 'segments') {
          const stem = wcxStem(w.name), f = findWcx(stem);
          if (!f) { notes.push(`${leaf}: WisecondorX segments of "${stem}": no bins or aberrations file of that name is loaded: left aside (add it with them, or after them)`); continue; }
          swap(f, { ...f, wcx: { ...f.wcx!, segs: parseWcxSegments(decodeText(w.bytes)) } });
          notes.push(`${leaf}: WisecondorX segments kept for ${stem} (drawn as lines; they are not calls)`); continue;
        }
        if (w.kind === 'bins') {
          const stem = wcxStem(w.name), had = findWcx(stem), f = had ?? wcxFile(stem, w.name);
          if (!had) files.push(f);
          const key = f.samples[0].key;
          dropProbes([key]); putProbes(key, { bytes: w.bytes, spec: wcxBinsSpec(stem), name: w.name });
          swap(f, { ...f, wcx: { ...f.wcx!, bin: wcxBinSize(w.bytes), bins: leaf } });
          stale.push(key); wcxRead.push(key);
          notes.push(had ? `${leaf}: WisecondorX bins kept for ${stem}` : `${leaf}: WisecondorX bins of "${stem}": a patient with its bins only until its aberrations file is added (calls detected by this page meanwhile)`); continue;
        }
        const text = decodeText(w.bytes);
        let f: CghFile | undefined, made = false;
        const keyOf = (stem: string) => { f = findWcx(stem); if (!f) { f = wcxFile(stem, w.name); files.push(f); made = true; } return f.samples[0].key; };
        let r: WcxCalls, exp: WcxExportRead | null = null;
        if (w.kind === 'export') r = exp = parseWcxExport(text, keyOf, w.name); else { const stem = wcxStem(w.name); r = parseWcxAberrations(text, keyOf(stem), stem); }
        const f0 = f!, x0 = f0.samples[0];
        if (exp && exp.mask != null) maskSaid = { on: exp.mask, leaf };
        if (exp?.build && f0.build && exp.build !== f0.build) { errors.push(`${leaf}: this table is on ${exp.build}, the patient ${x0.name} is loaded on ${f0.build}: not read (nothing is lifted over)`); continue; }
        if (!made && f0.wcx!.calls && x0.cnvs.length === r.cnvs.length && x0.cnvs.every((c, i) => c.id === r.cnvs[i].id)) { notes.push(`${leaf}: already added`); continue; }
        const pr = probeRead.get(x0.key), cnvs = pr ? r.cnvs.map(c => ({ ...c, probes: countBins(pr.byChrom.get(c.chrom), c.start, c.end) ?? c.probes })) : r.cnvs;
        const replaced = !made && !!f0.wcx!.calls;
        swap(f0, { ...f0, build: f0.build ?? exp?.build ?? null, wcx: { ...f0.wcx!, calls: leaf, bin: f0.wcx!.bin ?? exp?.bin ?? null, extraCols: r.extraCols }, samples: [{ ...x0, cnvs, sex: x0.sex ?? exp?.sex ?? null }], skipped: r.skipped, firstSkip: r.firstSkip,
          warnings: [...f0.warnings.filter(t => !/not read \(/.test(t)), ...(r.skipped ? [`${r.skipped} row${r.skipped > 1 ? 's' : ''} of the calls not read (${r.firstSkip})`] : [])] });
        notes.push(`${leaf}: ${exp ? 'a table of WisecondorX calls exported by this page' : 'WisecondorX aberrations'}, ${r.cnvs.length} call${r.cnvs.length === 1 ? '' : 's'}${made ? '' : replaced ? ` (replace the calls of ${x0.name}; classes and notes stay on the calls whose position is unchanged)` : x0.cnvs.some(isPageCall) ? ` for ${x0.name} (they replace the calls this page detected in its bins, with their classes and notes)` : ` for ${x0.name}`}`);
      } catch (x) { errors.push(`${leaf}: ${(x as Error).message}`); }
    }
    // files dropped while the question is open join it
    const withBuild = (f: CghFile) => { const b = adopted.get(f.id); return b && !f.build ? withProbeBuild(f, b) : f; };
    const p = state.pending, next = { files: [...waiting, ...files].map(withBuild), errors: [...(p?.errors ?? []), ...errors], notes: [...(p?.notes ?? []), ...notes], replaces };
    const probeCalls = { ...state.probeCalls }; for (const k of stale) delete probeCalls[k];
    set({ ...(loadedFiles !== state.files ? { files: loadedFiles } : {}), pending: next.files.length || next.errors.length || next.notes.length ? next : null, toMap: [...state.toMap, ...toMap], probeCalls });
    // a WisecondorX patient's bins are read at once (300,000 bins take a moment, in the worker): its calls' bins are counted when they are
    for (const k of wcxRead) void probesAsync(k);
    // a table exported by this page states the mask it was made with: said when it differs from the switch, which is left as it is
    const ms = maskSaid as { on: boolean; leaf: string } | null;
    if (ms && ms.on !== state.view.cenMask) { const q = state.pending; if (q) set({ pending: { ...q, notes: [...q.notes, `${ms.leaf}: exported with the centromere / heterochromatin mask ${ms.on ? 'on' : 'off'}; the switch is ${ms.on ? 'off' : 'on'} here and is not changed`] } }); }
    // probes given to patients already listed: their probe calls now (the list's effect runs only when the files change)
    cgh.runProbeCalls(stale.filter(k => state.files.some(f => f.samples.some(x => x.key === k)) || next.files.some(f => isProbeOnly(f) && f.samples.some(x => x.key === k))));
  },
  /**
   * Probe log ratios made by the page itself (a read-depth scan, depthScan.ts): a CNVkit-like table (`#` lines, then
   * chromosome, start, end, gene, depth, log2; 0-based starts), added at once as a probes-only patient, without the
   * question of a file dropped: it replaces the patient of the same name added before (a scan run again), its sex set,
   * the page opened on it.
   */
  addComputed(p: { name: string; sample: string; build: GenomeBuild; text: string; sex: CghSex | null; meta?: [string, string][]; /** the chromosome to open in the whole-genome panel (a scan of one) */ chrom?: string;
    /** its own detection settings over the page's */ opts?: Partial<SegOpts>; /** its bins' size (bp) */ bin?: number; /** the depth from the index, or from counted reads */ source?: 'index' | 'reads'; /** the CNVs page opened on it (default); false: opened by the caller */ open?: boolean;
    /** of the patient replaced, a call's note is carried over only when this says so (a note the scan wrote itself is made again) */ keepNote?: (note: string) => boolean }): string {
    const bytes = new TextEncoder().encode(p.text), headerRow = p.text.split('\n').findIndex(l => l && l[0] !== '#');
    const spec: ProbeSpec = { delim: '\t', headerRow, chrom: 0, start: 1, end: 2, name: 3, lr: 5, sample: p.sample, zeroBased: true, build: p.build, layout: 'read depth', signal: 'log2' };
    const old = state.files.filter(x => isProbeOnly(x) && x.name === p.name).flatMap(f => f.samples.map(x => x.key)), wasDirty = old.some(k => state.dirtyKeys[k]);
    for (const k of old) cgh.remove(k, true);
    const po = probeOnlyOf({ name: p.name, sample: p.sample, bytes, spec });
    // not a probe file: the first header line names the scan's table of bins
    po.meta = [['Bins table', p.name], ...(p.meta ?? [])];
    po.scan = { bin: p.bin ?? null, minProbes: p.opts?.minProbes, minLr: p.opts?.minLr, ...(p.source ? { source: p.source } : {}) };
    const key = po.samples[0].key, sex = { ...state.sex };
    if (p.sex) sex[key] = p.sex; else delete sex[key];
    const probeCalls = { ...state.probeCalls }; delete probeCalls[key];
    if (p.opts) optsOver.set(key, p.opts); else optsOver.delete(key);
    // the patient replaced (a scan run again): the classes and notes of its calls follow to the calls of the same
    // coordinates (ids by position: pc|key|chr:start-end), the others are dropped with their calls
    const classes = { ...state.classes }, notes = { ...state.notes };
    let carried = 0;
    for (const k of old) for (const [m, keep] of [[classes, undefined], [notes, p.keepNote]] as const) for (const id of Object.keys(m)) {
      if (!id.startsWith(`pc|${k}|`)) continue;
      const v = m[id]; delete m[id];
      if (v && (!keep || keep(v))) { m[`pc|${key}|${id.slice(k.length + 4)}`] = v; carried++; }
    }
    set({ files: [...state.files, po], sample: key, sex, probeCalls, shown: null, classes, notes, ...(carried && wasDirty ? touched(key) : {}), ...(p.open === false ? {} : { open: true, leaving: false, back: null }) });
    cgh.runProbeCalls([key]);
    // the chromosome opened: by the panel shown (its event), or by the panel when it mounts (takeChrom)
    focusChrom = p.chrom ?? null;
    if (p.chrom) setTimeout(() => window.dispatchEvent(new CustomEvent('cgh-chrom', { detail: p.chrom })), 0);
    return key;
  },
  /**
   * A computed patient's bins replaced by the same scan under another setting (its GC correction switched): same key, so
   * the classes and notes stay on the calls whose coordinates do not change (ids by position); the calls are detected
   * again. `snap`: what `computedSnapshot` gave for these very bins before (nothing is read or detected again).
   */
  replaceComputed(key: string, p: { text: string; meta?: [string, string][]; snap?: ComputedSnap | null }) {
    const f = state.files.find(x => isProbeOnly(x) && x.samples.some(y => y.key === key)); if (!f) return;
    const spec = probeSpec.get(key), name = probeName.get(key);
    const files = state.files.map(x => (x === f ? { ...x, meta: [x.meta[0], ...(p.meta ?? x.meta.slice(1))] } : x));
    const probeCalls = { ...state.probeCalls }, probeErrors = { ...state.probeErrors }; delete probeCalls[key]; delete probeErrors[key];
    callsQueue = callsQueue.filter(k => k !== key);
    if (p.snap) { probeBytes.delete(key); probeParsing.delete(key); probeRead.set(key, p.snap.read); if (p.snap.calls.key === callsKey(key)) probeCalls[key] = p.snap.calls; }
    else { probeRead.delete(key); probeParsing.delete(key); probeBytes.set(key, new TextEncoder().encode(p.text)); }
    if (spec) probeSpec.set(key, spec); if (name) probeName.set(key, name);
    bump(key);
    set({ files, probeCalls, probeErrors });
    if (probeCalls[key]) applyProbeOnly(key); else cgh.runProbeCalls([key]);
  },
  /** a computed patient's bins as read and its calls as detected, to put back later (replaceComputed); null while either is not there */
  computedSnapshot(key: string): ComputedSnap | null { const read = probeRead.get(key), calls = cgh.probeCallsOf(key); return read && calls ? { read, calls: state.probeCalls[key] } : null; },
  /** the chromosome a scan asked to open, once */
  takeChrom() { const c = focusChrom; focusChrom = null; return c; },
  /** the table at the head of the queue read with the columns chosen (null: skipped, or kept as it was) */
  mapped(file: CghFile | null) {
    const [head, ...toMap] = state.toMap;
    let add = file ?? head?.orig;
    const pending = state.pending ?? { files: [], errors: [], notes: [] };
    const files = [...pending.files], notes = [...pending.notes], run: string[] = [];
    // read again with other columns: a new file id, so new sample keys; the probes go to the samples of the same name
    if (file && head?.orig) for (const o of head.orig.samples) {
      const to = file.samples.find(x => x.name === o.name) ?? (file.samples.length === 1 && head.orig.samples.length === 1 ? file.samples[0] : null);
      if (to && cgh.hasProbes(o.key)) { moveProbes(o.key, to.key); run.push(to.key); }
    }
    // a zip's probes waiting with this table: its sample(s) (by name when several); skipped, or no sample of that name: a probes-only patient
    for (const p of head?.probes ?? []) {
      const ss = add?.samples ?? [], named = ss.length === 1 ? ss : ss.filter(x => x.name === p.sample), pb = looseBuild(p), to = named.filter(() => !buildClash(add?.build, pb));
      // a table left without a build takes the one its probe file states
      if (to.length) { for (const x of to) { dropProbes([x.key]); putProbes(x.key, p); } if (add && !add.build && pb) add = withProbeBuild(add, pb); notes.push(`${leafOf(p.name)}: probe log ratios kept for ${to[0].name}`); continue; }
      const po = probeOnlyOf(named.length ? { ...p, clash: clashText(p, named[0].name, add) } : p); files.push(po); run.push(po.samples[0].key);
      notes.push(`${leafOf(p.name)}: no table of "${po.samples[0].name}": a probes-only patient, its calls detected from the probes with the settings below`);
    }
    if (add) files.splice(pending.files.length, 0, add);
    // the zip's probe file whose signal is asked next: this table's only sample takes its probes (as it takes a native probe file's)
    if (head?.zip && add?.samples.length === 1) for (const t of toMap) if (t.zip === head.zip && !t.spec) t.target = add.samples[0].key;
    const next = { ...pending, files, notes };
    const probeCalls = { ...state.probeCalls }; if (head?.orig) for (const o of head.orig.samples) if (file) delete probeCalls[o.key];
    set({ toMap, probeCalls, pending: toMap.length || next.files.length || next.errors.length || next.notes.length ? next : null });
    cgh.runProbeCalls(run.filter(k => files.some(f => isProbeOnly(f) && f.samples.some(x => x.key === k))));
  },
  /** the table at the head of the queue read as probe log ratios (the dialog's probe mode): one patient per log-ratio column, attached to a loaded or waiting patient of that name, else a probes-only patient */
  mappedProbes(specs: ProbeSpec[]) {
    const [head, ...toMap] = state.toMap; if (!head) return;
    const pending = state.pending ?? { files: [], errors: [], notes: [] };
    const files = [...pending.files], notes = [...pending.notes], run: string[] = [];
    const bytes = new TextEncoder().encode(head.text);
    const own = looseOf(head.name, bytes, specs, notes), loose = [...own, ...(head.probes ?? [])];
    /** the tables loaded or waiting (a waiting one may take a probe file's build meanwhile: looked up each time) */
    const pool = () => [...state.files, ...files].filter(f => !isProbeOnly(f)), fileOf = (x: CghSample) => pool().find(f => f.samples.includes(x));
    const all = pool().flatMap(f => f.samples);
    // a zip's probe file (one sample): the zip's only table, as a native probe file of that zip; else the sample(s) of its name
    const target = head.target && own.length === 1 ? all.find(x => x.key === head.target) : undefined;
    for (const p of loose) {
      const named = target && p === own[0] ? [target] : all.filter(x => x.name === p.sample), pb = looseBuild(p), to = named.filter(x => !buildClash(tableBuildFor(fileOf(x)), pb));
      if (to.length) {
        for (const x of to) {
          dropProbes([x.key]); putProbes(x.key, p); run.push(x.key);
          // a waiting table stating no build takes the one the probe file states
          const f = fileOf(x), i = f ? files.indexOf(f) : -1; if (f && i >= 0 && !f.build && pb) files[i] = withProbeBuild(f, pb);
        }
        notes.push(`${leafOf(p.name)}: probe log ratios kept for ${to[0].name}`); continue;
      }
      const po = probeOnlyOf(named.length ? { ...p, clash: clashText(p, named[0].name, fileOf(named[0])) } : p); files.push(po); run.push(po.samples[0].key);
      notes.push(`${leafOf(p.name)}: no table of "${po.samples[0].name}": a probes-only patient, its calls detected from the probes with the settings below`);
    }
    const probeCalls = { ...state.probeCalls }; for (const k of run) delete probeCalls[k];
    set({ toMap, probeCalls, pending: { ...pending, files, notes } });
    cgh.runProbeCalls(run.filter(k => state.files.some(f => f.samples.some(x => x.key === k)) || files.some(f => isProbeOnly(f) && f.samples.some(x => x.key === k))));
  },
  /** a file read, to be read again with other columns */
  remap(f: CghFile) {
    const p = state.pending; if (!p || !f.spec) return;
    set({ pending: { ...p, files: p.files.filter(x => x !== f) }, toMap: [...state.toMap, { name: f.name, text: f.lines.join(f.eol), fallback: f.fallback, spec: f.spec, orig: f }] });
  },
  /** the files accepted with this minimum and the sexes chosen (by sample key; the file's own when not chosen) */
  accept(minProbes: number, sexes: Record<string, CghSex | null> = {}, minKb = state.filter.minKb) {
    const p = state.pending; if (!p) return;
    // WisecondorX and sequencing log-ratio files state no build: none is assumed, the question must be answered first
    if (p.files.some(f => (f.wcx || f.seq) && !f.build)) return;
    const sex = { ...state.sex };
    for (const x of p.files.flatMap(f => f.samples)) { const v = x.key in sexes ? sexes[x.key] : x.sex; if (v) sex[x.key] = v; else delete sex[x.key]; }
    const filter = { ...state.filter, minProbes, minKb };
    try { localStorage.setItem(FILTER_KEY, JSON.stringify({ ...filter, query: '' })); } catch { /* storage blocked */ }
    const files = [...state.files, ...p.files];
    detached.clear();
    set({ files, pending: null, filter, sex, sample: p.files[0]?.samples[0]?.key ?? state.sample });
    // probe-only patients whose table came: taken off (their probes kept by the table)
    for (const k of p.replaces ?? []) cgh.remove(k, true);
    // the calls the page detects take the question's minimum as their patient's own (a scan keeps the one set when scanning)
    for (const f of p.files) if (pageCalls(f) && !isScan(f)) for (const x of f.samples) cgh.setOwnMin(x.key, minProbes);
  },
  /**
   * The build chosen in the import question for a waiting file that states none (null: back to "GRCh37 assumed", or to the
   * build its probe file states). Probes whose own build differs are never dropped: they become a separate probes-only
   * patient (as a probe file of another build does when added), and go back to their patient when a build that fits is chosen again.
   */
  setPendingBuild(fileId: string, build: GenomeBuild | null) {
    const p = state.pending; if (!p) return;
    const probeCalls = { ...state.probeCalls }, run: string[] = [], made: CghFile[] = [], gone: string[] = [];
    const files = p.files.map(f => {
      if (f.id !== fileId) return f;
      const warnings = f.warnings.filter(w => !/^build chosen|^its probe file is on/.test(w));
      let b = build, from: 'probes' | undefined;
      for (const x of f.samples) {
        delete probeCalls[x.key];
        // probes set aside by an earlier choice: back with their patient now that the builds no longer differ
        const held = detached.get(x.key);
        if (held && cgh.hasProbes(held) && !buildClash(probeBuild.get(held), build)) { copyProbes(held, x.key); dropProbes([held]); delete probeCalls[held]; gone.push(held); detached.delete(x.key); }
        const pb = probeBuild.get(x.key);
        if (cgh.hasProbes(x.key) && buildClash(pb, build)) {
          const po = probeOnlyFile(probeName.get(x.key) ?? `${x.name} (probe file)`, x.name, pb ?? null, probeSpec.get(x.key) ?? null), k = po.samples[0].key;
          po.warnings.push(`build mismatch: this probe file is on ${pb}, the build chosen for the table of "${x.name}" is ${build}: not attached, kept as a separate probes-only patient (no liftover, nothing computed across builds)`);
          copyProbes(x.key, k); dropProbes([x.key]); detached.set(x.key, k); made.push(po); run.push(k);
          warnings.push(`its probe file is on ${pb}, the build chosen is ${build}: the probes of ${x.name} are not attached while the builds differ (kept as a separate probes-only patient; choose ${pb} again to attach them)`);
        } else if (cgh.hasProbes(x.key)) { run.push(x.key); if (build == null && pb) { b = pb; from = 'probes'; } }
      }
      return { ...f, build: b, buildPicked: b != null, buildFrom: from, warnings };
    });
    const next = [...files.filter(f => !f.samples.some(x => gone.includes(x.key))), ...made];
    set({ pending: { ...p, files: next }, probeCalls });
    cgh.runProbeCalls(run.filter(k => next.some(f => isProbeOnly(f) && f.samples.some(x => x.key === k))));
  },
  cancel() { dropProbes(state.pending?.files.flatMap(f => f.samples.map(x => x.key)) ?? []); detached.clear(); set({ pending: null }); },
  setLab(lab: LabBenign | null) { set({ lab, labStored: storeLab(lab), filter: lab ? state.filter : { ...state.filter, lab: 'any' } }); },
  setFilter(patch: Partial<CghFilter>) {
    const filter = { ...state.filter, ...patch };
    try { localStorage.setItem(FILTER_KEY, JSON.stringify({ ...filter, query: '' })); } catch { /* storage blocked */ }
    set({ filter });
  },
  setSample(key: string | null) { set({ sample: key, cmp: { ...state.cmp, on: false } }); },
  /** the Compare tab's settings; turned on, no single patient's tab */
  setCmp(p: Partial<CghCompare>) { set({ cmp: { ...state.cmp, ...p }, ...(p.on ? { sample: null } : {}) }); },
  /** a technique's pill: its patients (its only one opened), the picks dropped */
  pickTech(t: CghTech) { const ps = entriesOf(state, t); set({ tech: t, picked: [], sample: ps.length === 1 ? ps[0].x.key : null }); },
  /** a patient picked in a pill's menu, or unpicked: the picks shown together (one: opened; one more: all of them); none left, the technique's patients */
  togglePick(key: string) {
    const add = !state.picked.includes(key), picked = add ? [...state.picked, key] : state.picked.filter(k => k !== key);
    if (!picked.length) { cgh.pickTech(state.tech); return; }
    set({ picked, sample: picked.length === 1 ? picked[0] : !add && state.sample && picked.includes(state.sample) ? state.sample : null });
  },
  setClass(cnv: CghCnv, v: string) { set({ classes: { ...state.classes, [cnv.id]: v }, ...touched(cnv.sampleKey) }); },
  /** a CNV group's class and note, kept under its id (`grp|…`), never exported as a call's */
  setGroupClass(g: CnvGroup, v: string) { set({ classes: { ...state.classes, [g.id]: v }, ...touched(g.sampleKey) }); },
  setGroupNote(g: CnvGroup, v: string) { set({ notes: { ...state.notes, [g.id]: v }, ...touched(g.sampleKey) }); },
  /** the group's class given to each of its calls (on demand) */
  applyGroupClass(g: CnvGroup) { const v = state.classes[g.id] ?? ''; const classes = { ...state.classes }; for (const c of g.members) classes[c.id] = v; set({ classes, ...touched(g.sampleKey) }); },
  /** a group split back into its calls, or made again */
  setUngrouped(id: string, on: boolean) { const ungrouped = { ...state.ungrouped }; if (on) ungrouped[id] = true; else delete ungrouped[id]; set({ ungrouped }); },
  /** a call added by hand to a CNV group (its metrics, suggestion and ISCN recomputed with it), or taken out again (null) */
  setManual(c: CghCnv, groupId: string | null) { const manual = { ...state.manual }; if (groupId) manual[c.id] = groupId; else delete manual[c.id]; set({ manual }); },
  /** a CNV group folded to its summary row, or unfolded */
  setCollapsed(id: string, on: boolean) { const collapsed = { ...state.collapsed }; if (on) collapsed[id] = true; else delete collapsed[id]; set({ collapsed }); },
  setNote(cnv: CghCnv, v: string) { set({ notes: { ...state.notes, [cnv.id]: v }, ...touched(cnv.sampleKey) }); },
  setShown(id: string | null) { set({ shown: id }); },
  /** a probes-only patient's probes given by the reader to a table's patient of the same build without probes (names that do not match); the probes-only patient closed */
  attachProbes(from: string, to: string) {
    if (!cgh.hasProbes(from) || cgh.hasProbes(to)) return;
    moveProbes(from, to); cgh.remove(from); set({ sample: to });
  },
  setSex(key: string, v: CghSex | null) { const sex = { ...state.sex }; if (v) sex[key] = v; else delete sex[key]; set({ sex }); },
  /** a sample taken off the list (its file too when it was the file's only sample) */
  remove(sampleKey: string, carried = false) {
    // its classes, notes and annotations go with it (else written into the page's export), unless the same patient
    // comes back under another key and takes them (a scan again, a probe file whose table came)
    const ids = new Set(state.files.flatMap(f => f.samples).filter(x => x.key === sampleKey).flatMap(x => x.cnvs.map(c => c.id)));
    const omit = <T,>(r: Record<string, T>) => carried ? r : Object.fromEntries(Object.entries(r).filter(([k]) => !ids.has(k) && k !== sampleKey && !k.startsWith(`grp|${sampleKey}|`))) as Record<string, T>;
    const files = state.files.map(f => ({ ...f, samples: f.samples.filter(s => s.key !== sampleKey) })).filter(f => f.samples.length);
    const left = files.flatMap(f => f.samples);
    dropProbes([sampleKey]); syncMemo.delete(sampleKey); optsOver.delete(sampleKey);
    const probeCalls = { ...state.probeCalls }; delete probeCalls[sampleKey];
    const picked = state.picked.filter(k => k !== sampleKey);
    // under two patients nothing is left to compare: the Compare tab goes, and its view with it
    set({ ...(left.length < 2 && state.cmp.on ? { cmp: { ...state.cmp, on: false } } : {}), classes: omit(state.classes), notes: omit(state.notes), ann: omit(state.ann), files, probeCalls, picked, sample: picked.length === 1 ? picked[0] : state.sample !== sampleKey ? state.sample : picked.length ? null : left[0]?.key ?? null, ...exportedOf([sampleKey]) });
  },
  /** the page's Clear: every patient off the list (and a file being read), the view back to its base */
  /** the series counted again from the patients loaded (those closed leave it) */
  recountSeries() { resetSeries(); set({}); },
  clear() {
    if (state.pending) cgh.cancel();
    resetSeries();
    for (const k of state.files.flatMap(f => f.samples.map(x => x.key))) cgh.remove(k);
    set({ shown: null, viewReset: state.viewReset + 1, cmp: CMP0 });
  },
  /** these patients' classes and notes written to a file */
  exported(keys: string[]) { set(exportedOf(keys)); },
};

/** a call's class: the one given in the browser, else the file's (in the laboratory's words when recognised) */
export const classOf = (s: CghState, c: CghCnv) => s.classes[c.id] ?? toClass(c.classification) ?? c.classification;
/** the build of a patient's file (GRCh37 when it states none) */
export const buildOfKey = (s: CghState, key: string) => s.files.find(f => f.samples.some(x => x.key === key))?.build ?? 'GRCh37';
/** a call's note: the one written in the browser, else the file's */
export const noteOf = (s: CghState, c: CghCnv) => s.notes[c.id] ?? c.note;

/** whether a call is listed; `belowToo`: the minimums left aside (a patient's calls under them, revealed on demand) */
export function passes(s: CghState, c: CghCnv, belowToo = false): boolean {
  const f = s.filter;
  // a call the page detected already has its patient's own minimum of probes / bins
  if (!belowToo && !analysedBy(c, f)) return false;
  if (f.kind !== 'all' && c.kind !== f.kind) return false;
  // a chrX row typed by copy number in a file without the sex: hidden when it is the normal one for the sex set (x1 male, x2 female)
  if (hiddenBySex(c, s.sex[c.sampleKey])) return false;
  if (f.hideSuppressed && c.suppressed) return false;
  const cls = classOf(s, c).trim();
  if (f.classed === 'unclassified' && cls) return false;
  if (f.classed === 'classified' && !cls) return false;
  if (f.series !== 'any') { const n = seriesOf(s.files, s.sex).get(c.id)?.hits.length ?? 0; if (!seriesOk(f.series, n, f.seriesN)) return false; }
  if (f.lab !== 'any' && (labHits(s.files, s.lab).has(c.id) !== (f.lab === 'in'))) return false;
  const q = f.query.trim().toLowerCase();
  if (q) {
    // a chromosome (3, chrX) exactly; a band from its start (1p3, 16p11); a gene by part of its name
    const qc = q.replace(/^chr/, '');
    const hit = /^(\d{1,2}|x|y)$/.test(qc) ? c.chrom.toLowerCase() === `chr${qc}`
      : `${c.chrom.replace(/^chr/, '')}${c.cytoband || s.ann[c.id]?.band || ''}`.toLowerCase().startsWith(qc)
        // the file's Gene Name and the RefSeq genes read for the call
        || c.genes.some(g => g.toLowerCase().includes(q)) || !!s.ann[c.id]?.genes.some(g => g.symbol.toLowerCase().includes(q));
    if (!hit) return false;
  }
  return true;
}

/** every patient's CNV groups (cnvGroups.ts) among its analysed calls, by sample key; an arm's span from the patient's probes once read */
let groupMemo: { files: CghFile[]; sex: CghState['sex']; manual: CghState['manual']; minProbes: number; minKb: number; gens: string; out: Map<string, CnvGroup[]> } | null = null;
export function groupsOf(s: CghState): Map<string, CnvGroup[]> {
  const f = s.filter, keys = s.files.flatMap(fl => fl.samples.map(x => x.key));
  const gens = keys.map(k => (probeRead.get(k) ? probeGen.get(k) ?? 0 : -1)).join(',');
  if (groupMemo && groupMemo.files === s.files && groupMemo.sex === s.sex && groupMemo.manual === s.manual && groupMemo.minProbes === f.minProbes && groupMemo.minKb === f.minKb && groupMemo.gens === gens) return groupMemo.out;
  const out = new Map<string, CnvGroup[]>(), man = new Map(Object.entries(s.manual));
  for (const fl of s.files) for (const x of fl.samples) {
    const sex = s.sex[x.key];
    const gs = cnvGroups(x.cnvs, { build: fl.build ?? 'GRCh37', sex, probes: probeRead.get(x.key)?.byChrom, manual: man, eligible: c => analysedBy(c, f) && !hiddenBySex(c, sex) && !c.suppressed });
    if (gs.length) out.set(x.key, gs);
  }
  groupMemo = { files: s.files, sex: s.sex, manual: s.manual, minProbes: f.minProbes, minKb: f.minKb, gens, out };
  return out;
}
/** a call of a group read as a reference mismatch (a male's whole X near −1…): no copy or mosaic estimate assuming a sex-matched reference */
export function refMismatch(s: CghState, c: CghCnv): 'top' | 'nested' | null {
  const g = groupsOf(s).get(c.sampleKey)?.find(x => x.mismatch && x.members.some(m => m.id === c.id));
  return g ? (g.nested.has(c.id) ? 'nested' : 'top') : null;
}
/** the groups in force (not split back), and the one each call belongs to */
export function activeGroups(s: CghState): { list: CnvGroup[]; byCall: Map<string, CnvGroup> } {
  const list = [...groupsOf(s).values()].flat().filter(g => !s.ungrouped[g.id]), byCall = new Map<string, CnvGroup>();
  for (const g of list) for (const c of g.members) byCall.set(c.id, g);
  return { list, byCall };
}
