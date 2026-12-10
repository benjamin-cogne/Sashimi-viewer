/**
 * "Probes only": a CGH_Log_Ratio.txt added with no matching patient becomes a patient of its own, whose calls are the
 * probe calls (cnvSegment.ts, the current settings) made into ordinary calls (annotated, classified, exported to a new
 * tab-separated file `<name>.probe-calls.txt`). Call ids are position-based (`pc|<key>|chr:start-end`): a class or a
 * note stays on a call whose position is unchanged when the calls are computed again (settings, sex). Pure.
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { cghBuild, nextFileId, leafOf, type CghCnv, type CghFile } from './cnvIntervals';
import type { ProbeEvent, SegOpts } from './cnvSegment';
import type { IscnTech } from './cnvIscn';
import type { ProbeSpec } from './cnvProbes';

/** the banner of a probe-only patient (its tab and the export's header) */
export const PROBE_ONLY_WARNING = 'Calls detected from the probes by this page (CBS), not by the array software: to confirm in the dedicated software.';
export const isProbeOnly = (f: CghFile) => f.format === 'probes';
/** a patient whose calls this page detects (no call table): a probe / log-ratio file alone, a CNV screen, WisecondorX bins without aberrations file */
export const pageCalls = (f: CghFile) => isProbeOnly(f) || (!!f.wcx && !f.wcx.calls);
/** a call this page detected for a patient without call table (its minimum is the patient's own, not the filter row's) */
export const isPageCall = (c: { id: string }) => c.id.startsWith('pc|');
/** the banner of a probes-only patient of sequencing bins (a bedGraph or CNVkit .cnr of log2 ratios) */
export const SEQ_ONLY_WARNING = 'Calls detected by this page from the bins of a sequencing log-ratio file (CBS), not by the pipeline that made it: to confirm by another method.';
/** a probes-only patient's banner and tag: an array's probes or sequencing bins */
export const WCX_BINS_ONLY_WARNING = 'No aberrations file: the calls are detected by this page from the WisecondorX bins (CBS), not by WisecondorX: to confirm in the reference software.';
export const onlyWarning = (f: CghFile) => f.seq ? SEQ_ONLY_WARNING : f.wcx ? WCX_BINS_ONLY_WARNING : PROBE_ONLY_WARNING;
export const onlyTag = (f: CghFile) => f.seq || f.wcx ? 'bins only' : 'probes only';
/** a probes-only patient made by a read-depth scan (cgh.addComputed): its "probes" are bins of an alignment's depth, not an array's */
export const isScan = (f: CghFile) => f.format === 'probes' && !!f.scan;
/** the banner of a read-depth scan patient (its tab and the export's header) */
export const SCAN_WARNING = 'Calls detected by this page from the read depth of an alignment (bins, CBS): to confirm by another method.';
/** a scan's bins in words: 98 kb bins */
export const binsText = (bp: number) => `${bp >= 1e6 ? `${+(bp / 1e6).toFixed(1)} Mb` : `${+(bp / 1000).toFixed(bp < 10_000 ? 1 : 0)} kb`} bins`;

/** how a patient's measurements are named: an array's probes, a read-depth scan's or a WisecondorX patient's bins; patients of both kinds shown together: "probes / bins" */
export interface UnitWords { one: string; many: string; Many: string }
export const PROBE_WORDS: UnitWords = { one: 'probe', many: 'probes', Many: 'Probes' }, BIN_WORDS: UnitWords = { one: 'bin', many: 'bins', Many: 'Bins' },
  MIXED_WORDS: UnitWords = { one: 'probe / bin', many: 'probes / bins', Many: 'Probes / bins' };
export const unitWords = (files: (CghFile | undefined)[]): UnitWords => {
  const fs = files.filter((f): f is CghFile => !!f), n = fs.filter(f => isScan(f) || !!f.wcx || !!f.seq).length;
  return !n ? PROBE_WORDS : n === fs.length ? BIN_WORDS : MIXED_WORDS;
};
/** the ISCN prefix of one patient: `sseq` for WisecondorX files, `seq` for other sequencing bins (a read-depth scan, a bedGraph / .cnr), `arr` for an array */
export const iscnTechOfKey = (files: CghFile[], key: string | null | undefined): IscnTech => {
  const f = files.find(y => y.samples.some(x => x.key === key));
  return f?.wcx ? 'sseq' : f && (isScan(f) || f.seq) ? 'seq' : 'arr';
};
/** the words of one patient (its key in the store) */
export const unitOfKey = (files: CghFile[], key: string | null | undefined): UnitWords => unitWords([files.find(f => f.samples.some(x => x.key === key))]);

/** the build an AMADID / header line of a probe file names (hg19 / hg38), else null */
export function probeBuildOf(head: string): GenomeBuild | null {
  for (const l of head.split(/\r\n|\n|\r/).slice(0, 30)) { if (/^probe\s*name\t/i.test(l)) break; const b = cghBuild(l); if (b) return b; }
  return null;
}

/** a patient made from a probe file alone: no line, no call until the probe calls are computed */
export function probeOnlyFile(fileName: string, sample: string, build: GenomeBuild | null, spec: ProbeSpec | null = null): CghFile {
  const generic = !!spec, seq = !!spec && (spec.layout === 'bedGraph' || spec.layout.startsWith('CNVkit')), id = nextFileId('probes'), name = sample || leafOf(fileName).replace(/\.(txt|tsv|csv|cnr|bedgraph|bdg|bg)(\.gz)?$/i, '');
  return {
    id, name: leafOf(fileName), saveAs: `${name.replace(/[\\/:*?"<>|]+/g, '_')}.probe-calls.txt`, format: 'probes', build, buildText: build ? (build === 'GRCh37' ? 'hg19' : 'hg38') : null,
    meta: [['Source probe file', leafOf(fileName)]], lines: [], eol: '\n', classCol: null, classSuffix: '', headerLine: null, commentCol: null,
    samples: [{ key: `${id}:${name}`, name, fileId: id, declaredCalls: null, cnvs: [], sex: null }],
    warnings: build || seq ? [] : [`the probe file names no build (${generic ? 'no hg19 / hg38 line' : 'AMADID line'}): read as GRCh37`], delim: '\t', spec: null, skipped: 0, firstSkip: null,
    ...(seq ? { seq: true as const } : {}),
  };
}

/** the probe calls as the patient's calls (copies, band and ISCN come from the log ratio and the UCSC bands, as for any call without them) */
export const probeOnlyCnvs = (events: ProbeEvent[], key: string, sample: string, /** a read-depth scan's: bins */ scan = false): CghCnv[] => events.map((e, i) => ({
  id: `pc|${key}|${e.chrom}:${e.start}-${e.end}`, sample, sampleKey: key, chrom: e.chrom, start: e.start, end: e.end, cytoband: '', genes: [],
  sizeKb: (e.end - e.start + 1) / 1000, kind: e.kind, typeText: `${e.kind === 'loss' ? 'Loss' : 'Gain'} (${scan ? 'bins' : 'probes'})`, probes: e.n, logRatio: e.mean,
  iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: i, ...(e.noEst ? { noEst: true } : {}) }));

const SENS: Record<number, string> = { 6: 'high', 8: 'normal', 10: 'low' };
export const optsText = (o: SegOpts, scan = false) => `CBS, sensitivity ${SENS[o.t] ?? `t ${o.t}`} (t = ${o.t}), ${scan ? 'bins' : 'probes'} >= ${o.minProbes}, |mean ${scan ? 'log2' : 'log ratio'}| >= ${o.minLr}${o.includeY ? ', chrY included regardless of declared sex' : ''}`;

/** the export: header lines (#), then one row per call; `o`: the settings the patient's calls were detected with (a scan's own) */
export function exportProbeCalls(file: CghFile, o: SegOpts, at: Date, cell: { band: (c: CghCnv) => string; copies: (c: CghCnv) => string; iscn: (c: CghCnv) => string; cls: (c: CghCnv) => string; note: (c: CghCnv) => string; group?: (c: CghCnv) => string },
  /** how the segmentation ended and what it covered (an empty table is a result only for a completed one) */ seg?: string): string {
  const flat = (t: string) => t.replace(/[\t\r\n]+/g, ' ').trim();
  const scan = isScan(file);
  const out = [
    // a scan: what it was (its own header lines: source, region, bins, normalisation, GC correction, sex, noise)
    ...(scan ? [`# Source: read-depth scan (${leafOf(file.name)})`, ...file.meta.filter(([k]) => k !== 'Bins table' && k !== 'Calls').map(([k, v]) => `# ${flat(k)}: ${flat(v)}`)] : [`# Source ${file.seq ? 'sequencing log-ratio (log2) file' : 'probe file'}: ${leafOf(file.name)}`, ...(file.seq ? ['# Columns #Probes and Mean Log Ratio: bins and their mean log2 (named as in an array table, read back the same way)'] : [])]),
    `# Sample: ${file.samples.map(x => x.name).join(', ')}`,
    `# Build: ${file.build ?? 'GRCh37 (none stated)'}`,
    `# Detection: ${optsText(o, scan || !!file.seq)}`,
    ...(seg ? [`# Segmentation: ${flat(seg)}`] : []),
    `# Date: ${at.toISOString().slice(0, 19).replace('T', ' ')}`,
    `# ${scan ? SCAN_WARNING : onlyWarning(file)}`,
  ];
  const cs = file.samples.flatMap(x => x.cnvs), grp = cell.group && cs.some(c => cell.group!(c)) ? cell.group : undefined;
  out.push(['Chromosome', 'Start', 'Stop', 'Cytoband', 'Size(kb)', 'Type', '#Probes', 'Mean Log Ratio', 'Copies', 'ISCN', 'Classification', 'Comment', ...(grp ? ['CNV group'] : [])].join('\t'));
  const noBand = cs.filter(c => !cell.band(c)).length;
  // bands read from UCSC when the page exported: a row left without one is counted
  if (noBand) out.splice(out.length - 1, 0, `# Rows without a cytoband (UCSC cytobands not read): ${noBand}`);
  for (const c of cs) out.push([c.chrom, c.start, c.end, cell.band(c), c.sizeKb.toFixed(2), c.kind === 'loss' ? 'Loss' : 'Gain', c.probes ?? '', c.logRatio?.toFixed(3) ?? '',
    cell.copies(c), cell.iscn(c), flat(cell.cls(c)), flat(cell.note(c)), ...(grp ? [flat(grp(c))] : [])].join('\t'));
  return out.join('\n') + '\n';
}
