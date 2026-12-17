/**
 * Exported viewer: one HTML file carrying the data of every registered view, for a reader who does
 * not have the alignment files.
 *
 * "Export HTML" writes a copy of this very page with a JSON payload in a `<script type="application/json">`
 * tag: per view, the gene models (reference transcript, every transcript, neighbouring genes) and, per
 * sample, the coverage, junctions and boundary-spanning counts of the window already fetched around the
 * view (view plus margins), with the view's filters; the reads of views shown with their reads track, the CpG
 * methylation of views shown with it, and the page's phasing of views grouped by it. When the page starts with such
 * a payload, an EmbeddedDataSource serves those regions from memory: the reader switches views, zooms and pans inside
 * the exported windows; anything else (another gene, a window or a filter not exported, exon-usage statistics) needs
 * the original files, which the reader can still add. Gene lookups, common SNPs and GTEx go to the network as usual
 * when it is available.
 */
import { unpackSignal, windowOf, type SignalInfo, type SignalWindow } from './signal';
import type { TrackData } from './annotation';
import { parseVcfHeader, parseVcfRecord, type GnomadFreq, type VcfHeader, type VcfRecord } from '../components/sashimi/vcfModel';
import { readVcfBlock, readVcfStream, type VcfBlock, type VcfStream } from './vcfColumnar';
import { seedGnomad } from './gnomadFreq';
import { addSiteHaplotypesFromReads } from './haplotypes';
import type { AlignedRead, PhaseResult, Breakpoint, AllTranscripts, BoundaryHint, ProteinDomain, ProteinModelRef, BoundarySpanning, ExonUsageResponse, GeneModel, KnownVariant, LibraryEvidence, ReadsResponse, RegionHint, SampleCoverage, StructuralEvidence, TranscriptData } from '../components/sashimi/types';
import type { TranscriptLookupOptions, CoverageOptions, ReadsOptions, SampleRef, VariantScan, VariantScanOptions } from '../components/sashimi/datasource';
import { LocalDataSource, type LocalSample, type ReferenceChoice } from './localSource';
import { READS_PHASE_CAP, answerReads, supportAndCap, thinFragments } from './readsWindow';
import { minLengthOf } from './readFilter';
import { keepFlags, keepFlagsWith, rawOfRead, structuralEvidence } from './alignments';
import { mapqThreshold } from './coverage';
import { encodeCoverage as encodeCoverageColumns, decodeCoverage as decodeCoverageColumns, encodeReads as encodeReadsColumns, decodeReads as decodeReadsColumns, toBase64, fromBase64, type ReadsPayload } from './columnar';
import type { SessionFile } from './session';
import type { MethylWindow } from './methylation';
import type { SampleKind } from './fileKinds';
import type { Assembly, GenomeBuild } from './ensembl';

export const EMBEDDED_APP = 'sashimi-viewer-export';
export const EMBEDDED_VERSION = 5;
export const EMBEDDED_TAG_ID = 'sashimi-embedded';

/** Coverage of one sample over one window, compact: run lengths and depths instead of one object per run. */
export interface EncodedCoverage {
  /** 0-based start of the first run */
  start: number;
  len: number[];
  depth: number[];
  /** [start, end, count] per junction, 0-based half-open */
  junctions: [number, number, number][];
  spanning?: BoundarySpanning;
  window: { start: number; end: number };
  sampled?: { rate: number; total: number; decoded: number };
  spliced?: { reads: number; fraction: number };
  structural?: StructuralEvidence;
  unavailable?: SampleCoverage['unavailable'];
  error?: string;
}
/**
 * Coverage of one sample in the columnar form (version 2 exports): the runs and junctions as one compressed stream in
 * base64 (see docs/embedded-format.md); the small facts stay JSON.
 */
export interface EncodedCoverageV2 {
  bin: string;
  /**
   * the window split by transcript strand under the reverse rule (SampleCoverage.strands), for a stranded sample of a view
   * exported with its strands shown: each strand's runs and junctions as a coverage stream of their own, like `bin`
   */
  strands?: { plus: string; minus: string; spanning?: { plus?: BoundarySpanning; minus?: BoundarySpanning } };
  window: { start: number; end: number };
  spanning?: BoundarySpanning;
  sampled?: { rate: number; total: number; decoded: number };
  spliced?: { reads: number; fraction: number };
  structural?: StructuralEvidence;
  unavailable?: SampleCoverage['unavailable'];
  error?: string;
}
/** Reads of one sample in the columnar form: the stream carries the window, the reads with their pairs and the reference bases. */
export interface EncodedReadsV2 { bin: string; window: { start: number; end: number } }
const isBin = (x: unknown): x is { bin: string } => !!x && typeof (x as any).bin === 'string';

export async function encodeCoverageV2(c: SampleCoverage, window: { start: number; end: number }): Promise<EncodedCoverageV2> {
  const strands = c.strands ? {
    plus: toBase64(await encodeCoverageColumns({ runs: c.strands.plus.coverage, junctions: c.strands.plus.junctions })),
    minus: toBase64(await encodeCoverageColumns({ runs: c.strands.minus.coverage, junctions: c.strands.minus.junctions })),
    spanning: { plus: c.strands.plus.spanning, minus: c.strands.minus.spanning },
  } : undefined;
  return { bin: toBase64(await encodeCoverageColumns({ runs: c.coverage, junctions: c.junctions })), strands, window: c.window ?? window, spanning: c.spanning, sampled: c.sampled, spliced: c.spliced, structural: c.structural, unavailable: c.unavailable, error: c.error };
}
export async function encodeReadsV2(p: ReadsPayload): Promise<EncodedReadsV2> {
  return { bin: toBase64(await encodeReadsColumns(p)), window: p.window };
}

/** Reads of one sample over one window (names replaced by numbers; mismatches and reference bases kept). */
export interface EncodedReads {
  window: { start: number; end: number };
  /** reads passing the filters in the window, before the cap */
  total: number;
  reads: AlignedRead[];
  reference: { start: number; seq: string } | null;
  reference_source: ReadsResponse['reference_source'];
}
export interface EmbeddedView {
  label: string;
  gene: { name: string; id?: string; chrom: string; start: number; end: number };
  /** the gene model shown; absent for a view of a region without a gene (version 5) */
  transcript?: TranscriptData;
  allTranscripts?: AllTranscripts;
  /** neighbouring genes of the window (the queried gene left out) */
  regionGenes?: GeneModel[];
  /** the window fetched (0-based half-open), the view plus margins */
  window: { chrom: string; start: number; end: number };
  /** the reference bases of the window (a custom genome: its FASTA stays with the sender, and no API serves it); version 5 */
  referenceSeq?: { chrom: string; start: number; seq: string };
  /** each annotation file's entities over the window, for its track (version 5) */
  annotationTracks?: TrackData[];
  /** each signal file's values over the window (signal.ts packSignal, base64), with what it is */
  signals?: { info: SignalInfo; start: number; end: number; binned: boolean; bin: string }[];
  /** with variants: the reference bases around the exons of the model (its consequences computed offline) and its protein's domains */
  vcfModel?: { chrom: string; parts: { start: number; seq: string }[]; transcriptId: string; domains?: ProteinDomain[] };
  /** minimum MAPQ of the alignments counted (0 = all) */
  minMapq?: number;
  /** secondary alignments counted (the view's Secondary filter on) */
  secondary?: boolean;
  /** only the reads at least this long counted (the view's Minimum read length filter), bp */
  minReadLength?: number;
  /** pages exported before the MAPQ threshold: NH:1, or MAPQ ≥ 30 without NH */
  uniqueOnly?: boolean;
  /** by sample id; the JSON form of version 1 exports or the columnar form of version 2 */
  coverage: Record<string, EncodedCoverage | EncodedCoverageV2>;
  /** why a view carries no reads: '*' for every sample (reads track off, view wider than its reads window), else by sample id (an error) */
  readsNotExported?: Record<string, string>;
  /** reads by sample id, for views exported with their reads track on */
  reads?: Record<string, EncodedReads | EncodedReadsV2>;
  /** CpG methylation by sample id (long-read DNA samples), for views exported with their Methylation layer on */
  methylation?: Record<string, EncodedMethyl>;
  /** the page's phasing of the reads by sample id, for views exported with their reads grouped by it (phased here) */
  phase?: Record<string, EmbeddedPhase>;
}
/**
 * A window of CpG methylation counts (MethylWindow) as JSON: CpG positions as differences from the previous one, the
 * counts per haplotag lane, each CpG's phase set (null for none).
 */
export interface EncodedMethyl {
  start: number; end: number;
  pos: number[]; mod: [number[], number[], number[]]; total: [number[], number[], number[]]; ps: (number | null)[];
  thresholds: MethylWindow['thresholds']; threshold: number; filtered: number; calls: number;
  islands: [number, number][]; cpgs: number; note?: string;
}
export function encodeMethyl(w: MethylWindow): EncodedMethyl {
  const pos: number[] = [];
  let prev = 0;
  for (const p of w.pos) { pos.push(p - prev); prev = p; }
  return {
    start: w.start, end: w.end, pos, mod: w.mod.map(a => Array.from(a)) as EncodedMethyl['mod'], total: w.total.map(a => Array.from(a)) as EncodedMethyl['total'],
    ps: Array.from(w.ps, p => (Number.isNaN(p) ? null : p)), thresholds: w.thresholds, threshold: w.threshold, filtered: w.filtered, calls: w.calls,
    islands: w.islands, cpgs: w.cpgs, ...(w.note ? { note: w.note } : {}),
  };
}
function decodeMethyl(e: EncodedMethyl): MethylWindow {
  const pos = new Int32Array(e.pos.length);
  for (let i = 0, p = 0; i < e.pos.length; i++) { p += e.pos[i]; pos[i] = p; }
  return {
    start: e.start, end: e.end, pos, mod: e.mod.map(a => Uint16Array.from(a)) as MethylWindow['mod'], total: e.total.map(a => Uint16Array.from(a)) as MethylWindow['total'],
    ps: Float64Array.from(e.ps, p => (p == null ? NaN : p)), thresholds: e.thresholds ?? [], threshold: e.threshold, filtered: e.filtered, calls: e.calls,
    islands: e.islands, cpgs: e.cpgs, ...(e.note ? { note: e.note } : {}),
  };
}
/**
 * The page's phasing of a view's reads when it was exported: computed over every read of the window (up to
 * READS_PHASE_CAP, as on the page), where the embedded reads, fewer, would phase into other blocks. Used while the
 * reader keeps the thresholds it was computed with; otherwise phased again from the embedded reads.
 */
export interface EmbeddedPhase {
  /** the window phased: the one the view asked for when it was exported */
  window?: { start: number; end: number };
  minVaf: number; longReadMinIndel?: number; longReadMinVaf?: number; result: PhaseResult;
  /** reads of the window passing the filters, before the page sampled them for the phasing (the reads exported are that sample) */
  total?: number;
}
export interface EmbeddedExport {
  app: typeof EMBEDDED_APP;
  version: number;
  saved: string;
  build: Assembly;
  samples: { id: number; name: string; kind: SampleKind; file: string; index: string; library?: LibraryEvidence }[];
  /** the session (views, options, groups) to restore; its sample names match `samples` */
  session: SessionFile;
  views: EmbeddedView[];
  /**
   * The VCF files' records over the views (their windows and transcripts), one stream per file (vcfColumnar.ts,
   * base64) with the file's header lines; `capped`: the windows where the file had more records than were taken.
   */
  variants?: { file: string; header: string[]; data: string; capped?: { chrom: string; start: number; end: number }[] }[];
  /** the gnomAD frequencies the page had read from the gnomAD API for those records: the stretches read, the alleles found */
  gnomad?: { chrom: string; regions: [number, number][]; freqs: Record<string, GnomadFreq> }[];
  knownVariants: KnownVariant[];
  /**
   * The apps' data: the SV browser's last search; the CNVs page's patients and all done on them (classes, notes, sexes,
   * groups, annotations, probes and bins as columns: cnvSnapshot.ts, gzip, base64), the CNV screen's scans among them.
   */
  apps?: { sv?: { text: string; build: GenomeBuild }; cnvs?: string; /** the Splicing signature app's scorings (SplicingSignaturePage.tsx SplicingRun: counts per sample and event) */ splicing?: unknown[] };
}

export function encodeCoverage(c: SampleCoverage, window: { start: number; end: number }): EncodedCoverage {
  const runs = c.coverage;
  return {
    start: runs.length ? runs[0].start : window.start,
    len: runs.map(r => r.end - r.start), depth: runs.map(r => r.depth),
    junctions: c.junctions.map(j => [j.start, j.end, j.count]),
    spanning: c.spanning, window: c.window ?? window, sampled: c.sampled, spliced: c.spliced, structural: c.structural, unavailable: c.unavailable, error: c.error,
  };
}
export function decodeCoverage(e: EncodedCoverage, sampleId: number, sampleName: string): SampleCoverage {
  const coverage: SampleCoverage['coverage'] = [];
  let pos = e.start;
  for (let i = 0; i < e.len.length; i++) { coverage.push({ start: pos, end: pos + e.len[i], depth: e.depth[i] }); pos += e.len[i]; }
  return {
    sample_id: sampleId, sample_name: sampleName, coverage,
    junctions: e.junctions.map(([start, end, count]) => ({ start, end, count })),
    spanning: e.spanning, window: e.window, sampled: e.sampled, spliced: e.spliced, structural: e.structural, unavailable: e.unavailable, error: e.error,
  };
}

/** The payload embedded in this page, if it is an exported viewer. */
export function readEmbedded(): EmbeddedExport | null {
  const tag = document.getElementById(EMBEDDED_TAG_ID);
  if (!tag?.textContent) return null;
  try {
    const p = JSON.parse(tag.textContent);
    if (!p || p.app !== EMBEDDED_APP || !Array.isArray(p.views) || !Array.isArray(p.samples)) return null;
    if (typeof p.version === 'number' && p.version > EMBEDDED_VERSION) console.warn(`[sashimi] exported page version ${p.version} is newer than this viewer (${EMBEDDED_VERSION}): reading what it can`);
    return p as EmbeddedExport;
  } catch { return null; }
}

/** True when this page is the unbuilt development entry, whose scripts live in other files: it cannot be exported as one file. */
export const pageIsUnbuilt = (): boolean => !!document.querySelector('script[type="module"][src]');

/**
 * The HTML of this page with the payload embedded. Served over http(s) the pristine source is fetched;
 * opened from disk it is rebuilt from the live document (the rendered application removed, the inline
 * scripts and styles kept, which is everything the single-file build needs).
 */
export async function buildExportHtml(payload: EmbeddedExport): Promise<Blob> {
  let html: string | null = null;
  if (/^https?:$/.test(location.protocol)) {
    try {
      const r = await fetch(location.href, { cache: 'no-store' });
      if (r.ok) html = await r.text();
    } catch { /* rebuilt from the DOM below */ }
  }
  if (html == null || /<script[^>]*\ssrc=/.test(html)) {
    const doc = document.documentElement.cloneNode(true) as HTMLElement;
    doc.querySelector('#root')?.replaceChildren();
    doc.querySelector(`#${EMBEDDED_TAG_ID}`)?.remove();
    const fb = doc.querySelector('#sashimi-fallback') as HTMLElement | null;
    if (fb) { fb.style.display = 'none'; while (fb.children.length > 1) fb.lastElementChild!.remove(); }
    html = '<!doctype html>\n' + doc.outerHTML;
  } else {
    html = html.replace(new RegExp(`<script id="${EMBEDDED_TAG_ID}"[^>]*>[\\s\\S]*?</script>\\s*`), '');
  }
  // in parts, not one string: the data is the bulk of the file, and its copies the peak of the export
  const json = JSON.stringify(payload).replace(/</g, '\\u003c');
  const i = html.lastIndexOf('</body>'), at = i >= 0 ? i : html.length;
  return new Blob([html.slice(0, at), `<script id="${EMBEDDED_TAG_ID}" type="application/json">`, json, '</script>\n', html.slice(at)], { type: 'text/html' });
}

/** Placeholder sample records of an export: the page shows them as chips, the data source serves them from the payload. */
export function embeddedSamples(p: EmbeddedExport): LocalSample[] {
  return p.samples.map(s => ({ id: s.id, name: s.name, kind: s.kind, file: new File([], s.file), index: new File([], s.index), embedded: true, lib: s.library }));
}

/**
 * Data source of an exported page: embedded regions from memory, everything else through the local source
 * (files the reader adds, network annotations).
 */
export class EmbeddedDataSource extends LocalDataSource {
  private payload: EmbeddedExport;
  private names = new Map<number, string>();
  constructor(payload: EmbeddedExport, reference: ReferenceChoice) {
    super(reference);
    this.payload = payload;
    for (const s of payload.samples) this.names.set(s.id, s.name);
    this.knownVariants = payload.knownVariants ?? [];
    for (const g of payload.gnomad ?? []) seedGnomad(payload.build, g);
  }
  isEmbedded(id: number) { return this.names.has(id); }

  // ---- lazy decoding: a compressed block is decoded the first time its view and sample are asked for, then kept ----
  private covCache = new Map<string, Promise<{ coverage: SampleCoverage['coverage']; junctions: SampleCoverage['junctions'] }>>();
  private readsCache = new Map<string, Promise<ReadsPayload>>();
  private decodedCoverage(vi: number, sid: number): Promise<{ coverage: SampleCoverage['coverage']; junctions: SampleCoverage['junctions'] }> {
    const key = `${vi}|${sid}`;
    let p = this.covCache.get(key);
    if (!p) {
      const c = this.payload.views[vi].coverage[String(sid)];
      p = isBin(c) ? decodeCoverageColumns(fromBase64(c.bin)).then(d => ({ coverage: d.runs, junctions: d.junctions }))
        : Promise.resolve((() => { const d = decodeCoverage(c as EncodedCoverage, sid, ''); return { coverage: d.coverage, junctions: d.junctions }; })());
      p.catch(() => this.covCache.delete(key));
      this.covCache.set(key, p);
    }
    return p;
  }
  /** The two strands of a block exported with them, decoded the first time they are asked for; undefined otherwise. */
  private strandCache = new Map<string, Promise<SampleCoverage['strands']>>();
  private decodedStrands(vi: number, sid: number): Promise<SampleCoverage['strands']> {
    const key = `${vi}|${sid}`;
    let p = this.strandCache.get(key);
    if (!p) {
      const c = this.payload.views[vi].coverage[String(sid)];
      const st = isBin(c) ? (c as EncodedCoverageV2).strands : undefined;
      p = !st ? Promise.resolve(undefined) : Promise.all([decodeCoverageColumns(fromBase64(st.plus)), decodeCoverageColumns(fromBase64(st.minus))])
        .then(([a, b]) => ({ plus: { coverage: a.runs, junctions: a.junctions, spanning: st.spanning?.plus }, minus: { coverage: b.runs, junctions: b.junctions, spanning: st.spanning?.minus } }));
      p.catch(() => this.strandCache.delete(key));
      this.strandCache.set(key, p);
    }
    return p;
  }
  private decodedReads(vi: number, sid: number): Promise<ReadsPayload> {
    const key = `${vi}|${sid}`;
    let p = this.readsCache.get(key);
    if (!p) {
      const r = this.payload.views[vi].reads![String(sid)];
      p = (isBin(r) ? decodeReadsColumns(fromBase64(r.bin)) : Promise.resolve(r as EncodedReads)).then(rp => { nameEmbeddedReads(rp.reads, vi, isBin(r)); return rp; });
      p.catch(() => this.readsCache.delete(key));
      this.readsCache.set(key, p);
    }
    return p;
  }
  /** Decodes every block of one view (its samples' coverage and reads), so that showing it costs nothing. */
  prefetch(vi: number): Promise<void> {
    const v = this.payload.views[vi];
    if (!v) return Promise.resolve();
    const jobs: Promise<unknown>[] = [];
    for (const sid of Object.keys(v.coverage)) jobs.push(this.decodedCoverage(vi, Number(sid)).catch(() => undefined));
    for (const sid of Object.keys(v.reads ?? {})) jobs.push(this.decodedReads(vi, Number(sid)).catch(() => undefined));
    return Promise.all(jobs).then(() => undefined);
  }
  /** The active view first, then the others one by one in idle moments, so the page stays fluid. */
  prefetchAll(active: number) {
    const rest = this.payload.views.map((_, i) => i).filter(i => i !== active);
    const idle = (f: () => void) => (typeof (globalThis as any).requestIdleCallback === 'function' ? (globalThis as any).requestIdleCallback(f, { timeout: 2000 }) : setTimeout(f, 200));
    const next = () => { const i = rest.shift(); if (i == null) return; void this.prefetch(i).then(() => idle(next)); };
    void this.prefetch(active).then(() => idle(next));
  }
  /** An exported sample has no file to scan: its variant sites come from the exported reads of the window, when they were exported. */
  override async getVariantSites(sampleId: number, chrom: string, start: number, end: number, minMapq: number, minVaf: number, opts?: VariantScanOptions): Promise<VariantScan> {
    if (!this.names.has(sampleId)) return super.getVariantSites(sampleId, chrom, start, end, minMapq, minVaf, opts);
    const r = await this.getReads(sampleId, chrom, start, end, minMapq, Number.MAX_SAFE_INTEGER, 'reads', 1, minVaf, opts);
    opts?.onProgress?.(1);
    // a phased file's reads keep their haplotags: the sites get their counts by haplotype as from the file
    const haplotagged = addSiteHaplotypesFromReads(r.reads, r.sites);
    return { sites: r.sites, total: r.total, long_reads: !!r.long_reads, ...(haplotagged ? { haplotagged } : {}) };
  }
  override async rescueClips(sampleId: number, chrom: string, breakpoints: Breakpoint[], minMapq: number) {
    if (this.names.has(sampleId)) return [];   // an embedded sample has no reads to go back to
    return super.rescueClips(sampleId, chrom, breakpoints, minMapq);
  }
  override async getPrimaryRecord(sampleId: number, chrom: string, start: number, name: string) {
    if (this.names.has(sampleId)) return null;   // embedded reads carry no names and no file to go back to
    return super.getPrimaryRecord(sampleId, chrom, start, name);
  }
  override async getLibraryType(id: number): Promise<LibraryEvidence> {
    if (!this.names.has(id)) return super.getLibraryType(id);
    return this.payload.samples.find(s => s.id === id)?.library ?? { type: 'unknown', source: 'none', note: 'not recorded in the exported file' };
  }
  override renameSample(id: number, name: string) { if (this.names.has(id)) this.names.set(id, name); else super.renameSample(id, name); }
  override removeSample(id: number) { this.names.delete(id); super.removeSample(id); }
  override list(): SampleRef[] {
    return [...[...this.names].map(([id, name]) => ({ id, name })), ...super.list()];
  }
  private viewsOfGene(geneName: string, geneId?: string) {
    const n = geneName.toUpperCase();
    return this.payload.views.filter(v => v.gene.name.toUpperCase() === n || (geneId && v.gene.id === geneId) || v.transcript?.gene_name.toUpperCase() === n);
  }
  /** the annotation files of the views, then the reader's own */
  override annotationTrackFiles(): string[] {
    const out: string[] = [];
    for (const v of this.payload.views) for (const t of v.annotationTracks ?? []) if (!out.includes(t.file)) out.push(t.file);
    for (const f of super.annotationTrackFiles()) if (!out.includes(f)) out.push(f);
    return out;
  }
  /** the entities the views carry (the view holding the window, else every view's overlapping it), then the reader's files */
  override async getAnnotationTracks(chrom: string, start: number, end: number): Promise<TrackData[]> {
    const views = this.payload.views.filter(v => v.annotationTracks && sameChrom(v.window.chrom, chrom) && v.window.end > start && v.window.start < end);
    const holding = views.find(v => v.window.start <= start && v.window.end >= end);
    const byFile = new Map<string, TrackData>();
    for (const v of holding ? [holding] : views) for (const t of v.annotationTracks!) {
      const have = byFile.get(t.file) ?? { file: t.file, format: t.format, items: [] };
      for (const it of t.items) if (it.end > start && it.start < end && !have.items.some(x => x.key === it.key && x.start === it.start)) have.items.push(it);
      byFile.set(t.file, have);
    }
    for (const t of await super.getAnnotationTracks(chrom, start, end)) if (!byFile.has(t.file)) byFile.set(t.file, t);
    return [...byFile.values()].map(t => ({ ...t, items: [...t.items].sort((a, b) => a.start - b.start) }));
  }
  /** the signal files of the views, then the reader's own */
  override signalTrackFiles(): SignalInfo[] {
    const out: SignalInfo[] = [];
    for (const v of this.payload.views) for (const x of v.signals ?? []) if (!out.some(o => o.file === x.info.file)) out.push(x.info);
    for (const f of super.signalTrackFiles()) if (!out.some(o => o.file === f.file)) out.push(f);
    return out;
  }
  private signalCache = new Map<string, ReturnType<typeof unpackSignal>>();
  /** a signal file's values from the view holding the window (else the reader's file) */
  override async getSignal(file: string, chrom: string, start: number, end: number, resolution: number, opts?: { signal?: AbortSignal }): Promise<SignalWindow | null> {
    for (const [vi, v] of this.payload.views.entries()) {
      if (!sameChrom(v.window.chrom, chrom)) continue;
      const e = v.signals?.find(x => x.info.file === file);
      if (!e || e.start > start || e.end < end) continue;
      const k = `${vi}|${file}`;
      let d = this.signalCache.get(k);
      if (!d) this.signalCache.set(k, d = unpackSignal(fromBase64(e.bin)));
      return windowOf(chrom, start, end, resolution, d.starts, d.ends, d.mean, d.min, d.max, e.binned);
    }
    // a window past what was exported: the part the closest view holds, else the reader's own file
    const v = this.payload.views.find(x => sameChrom(x.window.chrom, chrom) && x.signals?.some(s => s.info.file === file) && x.window.end > start && x.window.start < end);
    const e = v?.signals?.find(x => x.info.file === file);
    if (v && e) {
      const k = `${this.payload.views.indexOf(v)}|${file}`;
      let d = this.signalCache.get(k);
      if (!d) this.signalCache.set(k, d = unpackSignal(fromBase64(e.bin)));
      return windowOf(chrom, start, end, resolution, d.starts, d.ends, d.mean, d.min, d.max, e.binned);
    }
    return super.signalTrackFiles().some(f => f.file === file) ? super.getSignal(file, chrom, start, end, resolution, opts) : null;
  }
  /** the exported VCF files: their header parsed, their stream's directory, the blocks inflated (as records) */
  private vcfStreams = new Map<string, { header: VcfHeader; stream: VcfStream; blocks: Map<VcfBlock, Promise<VcfRecord[]>> }>();
  private vcfOf(file: string) {
    let v = this.vcfStreams.get(file);
    if (!v) {
      const e = this.payload.variants?.find(x => x.file === file);
      if (!e) return null;
      this.vcfStreams.set(file, v = { header: parseVcfHeader(e.header), stream: readVcfStream(fromBase64(e.data)), blocks: new Map() });
    }
    return v;
  }
  /** the VCF files exported, then the reader's own */
  override vcfTrackFiles() {
    const out: { file: string; samples: string[]; annotation: string | null }[] = [];
    for (const x of this.payload.variants ?? []) {
      const h = this.vcfOf(x.file)!.header;
      out.push({ file: x.file, samples: h.samples, annotation: h.csq ? `${h.csq.key} (${h.csq.tool})` : h.info.has('SpliceAI') ? 'SpliceAI' : null });
    }
    for (const f of super.vcfTrackFiles()) if (!out.some(o => o.file === f.file)) out.push(f);
    return out;
  }
  /** an exported file's records over the window: only its blocks overlapping it are inflated; else the reader's file */
  override async getVcfRecords(file: string, chrom: string, start: number, end: number) {
    const v = this.vcfOf(file);
    if (!v) return super.getVcfRecords(file, chrom, start, end);
    const records: VcfRecord[] = [];
    for (const b of v.stream.blocks) {
      if (!sameChrom(b.chrom, chrom) || b.end <= start || b.start >= end) continue;
      let p = v.blocks.get(b);
      if (!p) v.blocks.set(b, p = readVcfBlock(v.stream, b).then(ls => ls.map(l => parseVcfRecord(l)!)));
      for (const r of await p) if (r.pos - 1 < end && r.pos - 1 + Math.max(1, r.ref.length) > start) records.push(r);
    }
    const capped = !!this.payload.variants!.find(x => x.file === file)!.capped?.some(c => sameChrom(c.chrom, chrom) && c.end > start && c.start < end);
    return { header: v.header, records, capped };
  }
  /** the contigs of the samples' headers, else those the views stand on (their windows: the page has no header) */
  override async getContigs(): Promise<{ name: string; length: number }[]> {
    const own = await super.getContigs();
    if (own.length || this.reference.build !== 'custom') return own;
    const ends = new Map<string, number>();
    for (const v of this.payload.views) ends.set(v.window.chrom, Math.max(ends.get(v.window.chrom) ?? 0, v.window.end, v.referenceSeq ? v.referenceSeq.start + v.referenceSeq.seq.length : 0));
    const list = [...ends].map(([name, length]) => ({ name, length }));
    this.setContigList(list);
    return list;
  }
  /** the bases of a view's window that holds the request; else the reader's FASTA or the APIs (a human build) */
  override async getReferenceSeq(chrom: string, start: number, end: number): Promise<string | null> {
    for (const v of this.payload.views) {
      const r = v.referenceSeq;
      if (r && sameChrom(r.chrom, chrom) && r.start <= start && r.start + r.seq.length >= end) { this.lastReferenceSource = 'fasta'; return r.seq.slice(start - r.start, end - r.start); }
    }
    for (const v of this.payload.views) {
      if (!v.vcfModel || !sameChrom(v.vcfModel.chrom, chrom)) continue;
      const r = v.vcfModel.parts.find(x => x.start <= start && x.start + x.seq.length >= end);
      if (r) return r.seq.slice(start - r.start, end - r.start);
    }
    const s = await super.getReferenceSeq(chrom, start, end);
    if (s != null) return s;
    // a request wider than the windows exported (the viewer asks for margins): their bases where they reach, N elsewhere
    const out = new Array<string>(end - start).fill('N');
    let any = false;
    for (const v of this.payload.views) {
      const r = v.referenceSeq;
      if (!r || !sameChrom(r.chrom, chrom)) continue;
      const lo = Math.max(start, r.start), hi = Math.min(end, r.start + r.seq.length);
      for (let i = lo; i < hi; i++) out[i - start] = r.seq[i - r.start];
      if (hi > lo) any = true;
    }
    if (!any) return null;
    this.lastReferenceSource = 'fasta';
    return out.join('');
  }
  /** the domains of a model exported with variants; else the APIs */
  override async getProteinDomains(model: ProteinModelRef): Promise<ProteinDomain[]> {
    const v = this.payload.views.find(x => x.vcfModel?.domains && x.vcfModel.transcriptId === model.transcriptId);
    return v ? structuredClone(v.vcfModel!.domains!) : super.getProteinDomains(model);
  }
  override async getTranscript(geneName: string, geneId?: string, hint?: RegionHint, opts?: TranscriptLookupOptions): Promise<TranscriptData> {
    const v = this.viewsOfGene(geneName, geneId).find(x => x.transcript);
    if (v?.transcript) return structuredClone(v.transcript);
    return super.getTranscript(geneName, geneId, hint, opts);
  }
  override async getAllTranscripts(geneName: string, geneId?: string, hint?: RegionHint): Promise<AllTranscripts> {
    const v = this.viewsOfGene(geneName, geneId).find(x => x.allTranscripts);
    if (v?.allTranscripts) return structuredClone(v.allTranscripts);
    return super.getAllTranscripts(geneName, geneId, hint);
  }
  override async getRegionGenes(chrom: string, start: number, end: number, exclude?: string): Promise<GeneModel[]> {
    // a window that holds the whole request answers from memory (1-based inclusive request, 0-based window)
    const v = this.payload.views.find(x => x.regionGenes && sameChrom(x.window.chrom, chrom) && x.window.start <= start - 1 && x.window.end >= end);
    if (v?.regionGenes) return structuredClone(v.regionGenes.filter(g => !exclude || (g.gene_name !== exclude && g.gene_id !== exclude)));
    try { return await super.getRegionGenes(chrom, start, end, exclude); } catch { return []; }
  }
  /**
   * The view to answer a request from (several views may hold the same sample): among those exported with the request's
   * filters (minimum MAPQ, secondary alignments), the one whose window overlaps [start, end) the most, then the one
   * holding what `wants` asks for (the strands, the phasing). With `looser`, a view exported with looser filters answers
   * too when none matches (its reads are filtered here). `mismatch` tells what the views overlapping were exported with,
   * when none of them can answer.
   */
  private pickView(chrom: string, start: number, end: number, windowOf: (v: EmbeddedView) => { start: number; end: number } | undefined,
    minMapq: number, secondary: boolean, minLength: number, looser = false, wants?: (v: EmbeddedView) => boolean): { vi: number; exact: boolean; mismatch?: string } {
    const want = mapqThreshold(minMapq);
    let best = { vi: -1, exact: false, ov: 0, has: false };
    const other: string[] = [];
    this.payload.views.forEach((v, vi) => {
      const w = windowOf(v);
      if (!w || !sameChrom(v.window.chrom, chrom)) return;
      const ov = Math.min(w.end, end) - Math.max(w.start, start);
      if (ov <= 0) return;
      const q = viewMapq(v), sec = !!v.secondary, len = v.minReadLength ?? 0;
      const exact = q === want && sec === secondary && len === minLength;
      if (!exact && !(looser && q <= want && (sec || !secondary) && len <= minLength)) { other.push(filterText(q, sec, len)); return; }
      const has = !!wants?.(v);
      if (best.vi < 0 || (exact && !best.exact) || (exact === best.exact && (ov > best.ov || (ov === best.ov && has && !best.has)))) best = { vi, exact, ov, has };
    });
    return { vi: best.vi, exact: best.exact, ...(best.vi < 0 && other.length ? { mismatch: [...new Set(other)].join(' and ') } : {}) };
  }
  override async getCoverage(sampleId: number, chrom: string, start: number, end: number, minMapq: number, boundaries?: BoundaryHint, opts?: CoverageOptions): Promise<SampleCoverage> {
    if (!this.names.has(sampleId)) return super.getCoverage(sampleId, chrom, start, end, minMapq, boundaries, opts);
    const name = this.names.get(sampleId)!;
    const core = opts?.core ?? { start, end };
    // the counts were made with the view's filters: only a view exported with the request's answers
    const { vi: bestVi, mismatch } = this.pickView(chrom, core.start, core.end, v => v.coverage[String(sampleId)]?.window, minMapq, !!opts?.secondary, opts?.minReadLength && opts.minReadLength > 0 ? opts.minReadLength : 0, false, v => !!opts?.strands && !!(v.coverage[String(sampleId)] as EncodedCoverageV2).strands);
    if (bestVi < 0 && mismatch) return { sample_id: sampleId, sample_name: name, coverage: [], junctions: [], window: { start, end }, error: `this window was exported with ${mismatch}: set the filters back to it to see it, or add the alignment file` };
    if (bestVi < 0) return { sample_id: sampleId, sample_name: name, coverage: [], junctions: [], window: { start, end }, error: `not in this exported file (${chrom}:${(start + 1).toLocaleString('en-US')}-${end.toLocaleString('en-US')}); add the alignment files to see it` };
    const b = this.payload.views[bestVi].coverage[String(sampleId)];
    const { coverage, junctions } = await this.decodedCoverage(bestVi, sampleId);
    const strands = opts?.strands ? await this.decodedStrands(bestVi, sampleId) : undefined;
    const structural = b.structural ?? (opts?.structural === 'rna' ? await this.fusionEvidence(bestVi, sampleId, chrom, minMapq, b.spliced?.reads) : undefined);
    return { sample_id: sampleId, sample_name: name, coverage, junctions, spanning: b.spanning, window: b.window, sampled: b.sampled, spliced: b.spliced, structural, strands, unavailable: b.unavailable, error: b.error };
  }
  /**
   * The fusion junctions of an RNA sample exported without them (a page exported before they existed, or without the
   * hints): from its exported reads, which keep their clipped bases and the reference of the window, as the live page
   * reads them from the file (split reads and clipped reads placed by realignment). Over the reads window only.
   */
  private fusionCache = new Map<string, Promise<StructuralEvidence | undefined>>();
  private fusionEvidence(vi: number, sid: number, chrom: string, minMapq: number, spliced?: number): Promise<StructuralEvidence | undefined> {
    const key = `${vi}|${sid}|${mapqThreshold(minMapq)}`;
    let p = this.fusionCache.get(key);
    if (!p) {
      p = (async () => {
        if (!this.payload.views[vi].reads?.[String(sid)]) return undefined;
        const rp = await this.decodedReads(vi, sid);
        const kept = rp.reads.filter(r => keepFlags(r.f) && r.q >= mapqThreshold(minMapq));
        // an export capped below the window's reads holds one in `rate` of them: the counts are scaled back
        const rate = kept.length && rp.total > kept.length ? rp.total / kept.length : 1;
        const raw = kept.map(r => rawOfRead(r, chrom, rp.reference));
        return { ...structuralEvidence(raw, chrom, rp.window.start, rp.window.end, rate, rp.reference, null, true), reads: spliced ?? rp.total };
      })().catch(() => undefined);
      this.fusionCache.set(key, p);
    }
    return p;
  }
  override async getReads(sampleId: number, chrom: string, start: number, end: number, minMapq: number, maxReads: number,
    mode: 'reads' | 'collapsed', minSupport: number, minVaf: number, opts?: ReadsOptions): Promise<ReadsResponse> {
    if (!this.names.has(sampleId)) return super.getReads(sampleId, chrom, start, end, minMapq, maxReads, mode, minSupport, minVaf, opts);
    const name = this.names.get(sampleId)!;
    // the exported reads window overlapping the request the most, exported with the request's filters or looser ones (the
    // reads keep their MAPQ and flags: they are filtered here)
    const phasedAsk = mode === 'reads' && !opts?.support && !!opts?.phase;
    const { vi: bestVi, exact, mismatch } = this.pickView(chrom, start, end, v => v.reads?.[String(sampleId)]?.window, minMapq, !!opts?.secondary, minLengthOf(opts) ?? 0, true, v => phasedAsk && !!v.phase?.[String(sampleId)]);
    if (bestVi < 0 && mismatch) throw new Error(`The reads of this window were exported with ${mismatch}: set the filters back to it to see them, or add the alignment files`);
    if (bestVi < 0) {
      // a view over this window that says why its reads are missing
      const why = this.payload.views.find(v => sameChrom(v.window.chrom, chrom) && v.window.end > start && v.window.start < end && (v.readsNotExported?.[String(sampleId)] || v.readsNotExported?.['*']));
      const reason = why ? why.readsNotExported![String(sampleId)] ?? why.readsNotExported!['*'] : null;
      throw new Error(reason ? `The reads of this window were not exported: ${reason}. Add the alignment files to see them` : `The reads of this window are not part of this exported file (${chrom}:${(start + 1).toLocaleString('en-US')}-${end.toLocaleString('en-US')}); add the alignment files to see them`);
    }
    const best = await this.decodedReads(bestVi, sampleId);
    const collapsed = mode === 'collapsed';
    const support = !collapsed ? opts?.support : undefined;
    // the supporting reads (every k-th past maxReads), then their mates in the window; or every k-th read past the cap
    // reads phased in reads mode: phased over more of them, `maxReads` returned (answerReads)
    const phased = !collapsed && !support && !!opts?.phase;
    const q = mapqThreshold(minMapq), sec = !!opts?.secondary;
    const inWindow = best.reads.filter(r => r.e > start && r.s < end && (exact || (r.q >= q && keepFlagsWith(r.f, sec))));
    const minLength = minLengthOf(opts);
    const { reads, total, mates } = supportAndCap(inWindow, chrom, phased ? Math.max(READS_PHASE_CAP, maxReads) : maxReads, collapsed, support, minLength);
    const base = { sample_id: sampleId, sample_name: name, total, shown: reads.length - mates, ...(support ? { supporting: { mates } } : {}), reference: best.reference, reference_source: best.reference_source };
    // the phasing exported with the view, for a window within the one it phased and while its thresholds are the
    // reader's (the reads carry their `ph` / `pb`); elsewhere the embedded reads are phased again
    const stored = phased && exact && !minLength ? this.payload.views[bestVi].phase?.[String(sampleId)] : undefined;
    if (stored && (!stored.window || (stored.window.start <= start && stored.window.end >= end)) && stored.minVaf === minVaf && (stored.longReadMinIndel ?? 1) === (opts?.longReadMinIndel ?? 1) && (stored.longReadMinVaf ?? 0.2) === (opts?.longReadMinVaf ?? 0.2))
    {
      // the sites of every read phased, `maxReads` of them drawn, as the live page draws them
      const a = answerReads(base, reads, start, end, mode, minSupport, minVaf, { ...opts, phase: false });
      const shown = thinFragments(a.reads, Math.max(100, maxReads));
      const whole = stored.total != null && stored.window && stored.window.start === start && stored.window.end === end ? stored.total : a.total;
      return { ...a, total: whole, shown: shown.length, reads: shown, phase: stored.result };
    }
    return answerReads(base, reads, start, end, mode, minSupport, minVaf, opts, phased ? maxReads : undefined);
  }
  /** The CpG methylation exported with the views: the window of the view on `chrom` overlapping [start, end) the most. */
  override async getMethylation(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; onProgress?: (fraction: number) => void }): Promise<MethylWindow> {
    if (!this.names.has(sampleId)) return super.getMethylation(sampleId, chrom, start, end, opts);
    let bestOv = 0, best: EncodedMethyl | null = null;
    for (const v of this.payload.views) {
      const m = v.methylation?.[String(sampleId)];
      if (!m || !sameChrom(v.window.chrom, chrom)) continue;
      const ov = Math.min(m.end, end) - Math.max(m.start, start);
      if (ov > bestOv) { bestOv = ov; best = m; }
    }
    if (!best) throw new Error('the methylation of this window is not part of this exported file (it is embedded for the views exported with their Methylation layer on): add the alignment file');
    let w = this.methylCache.get(best);
    if (!w) this.methylCache.set(best, w = decodeMethyl(best));
    return w;
  }
  private methylCache = new WeakMap<EncodedMethyl, MethylWindow>();
  override async getExonUsage(runId: number, chrom: string, strand: number, exons: [number, number][], minMapq: number): Promise<ExonUsageResponse> {
    const local = super.list().length ? await super.getExonUsage(runId, chrom, strand, exons, minMapq) : { run_id: runId, chrom, exons, samples: [] };
    const embedded = [...this.names].map(([id, name]) => ({ sample_id: id, sample_name: name, strandness: 'unknown' as const, strand_fraction: null, exons: [], error: 'exon depths are not part of this exported file' }));
    return { ...local, samples: [...embedded, ...local.samples] };
  }
}

/** The MAPQ threshold a view was exported with (pages before the threshold: "unique only" as MAPQ ≥ 30, as sessions read it). */
const viewMapq = (v: EmbeddedView) => mapqThreshold(v.minMapq ?? (v.uniqueOnly ? 30 : 0));
const filterText = (q: number, secondary: boolean, minLength = 0) => `${q ? `MAPQ ≥ ${q}` : 'every MAPQ'}${secondary ? ' and the secondary alignments' : ''}${minLength ? `, reads ≥ ${minLength.toLocaleString('en-US')} bp` : ''}`;
/**
 * Names for the reads of one exported stream: the stream numbers them, and the two mates of a pair (linked by `mk`, the
 * window start and the lower stream index) take one name, as in the file, so that pair phasing joins them; the view's
 * number keeps two streams apart. The JSON reads of version 1 pages keep their numbers (one per name), the view's before.
 */
function nameEmbeddedReads(reads: AlignedRead[], vi: number, columnar: boolean): void {
  if (!columnar) { for (const r of reads) r.n = `read ${vi + 1}.${r.n}`; return; }
  reads.forEach((r, k) => {
    const own = /^read (\d+)$/.exec(r.n);
    const i = r.mk ? Number(r.mk.slice(r.mk.indexOf(':') + 1)) : own ? Number(own[1]) - 1 : k;
    r.n = `read ${vi + 1}.${i + 1}`;
  });
}

const sameChrom = (a: string, b: string) => a.replace(/^chr/i, '').toUpperCase() === b.replace(/^chr/i, '').toUpperCase();
