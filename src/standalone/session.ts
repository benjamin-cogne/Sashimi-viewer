/**
 * Session files: everything needed to come back to a view later, as JSON.
 *
 * A browser cannot read or store file paths, so the alignments are recorded by file name (with
 * their index name and size) and the user adds the files again when loading; the session then
 * matches them by name, restores the sample names, the order (first = primary), the gene and
 * window, and every viewer option (groups and reads track refer to samples by name). A file read from a URL
 * (remote.ts) is recorded by its URL too, and is opened again from it without being asked for.
 */
import type { SampleLink } from '../components/sashimi/sampleLinks';
import type { DnaTrackSettings } from '../components/sashimi/trackSettings';
import type { ViewerSettings, ViewerState } from '../components/SashimiViewer';
import type { Assembly } from './ensembl';
import type { LibraryEvidence, StrandEvidence } from '../components/sashimi/types';
import type { SampleKind } from './fileKinds';

export const SESSION_APP = 'sashimi-viewer';
export const SESSION_VERSION = 1;

export interface SessionSample { name: string; file: string; index: string; size: number; kind: SampleKind; /** paths relative to the run folder, when known */ path?: string; indexPath?: string; /** the file and its index at URLs (remote.ts): such a sample reopens by itself */ url?: string; indexUrl?: string; /** RNA-seq or DNA, as decided or chosen in the saving page */ library?: LibraryEvidence }
export interface SessionGene {
  name: string; id?: string; chrom: string;
  /** gene bounds, 1-based inclusive */
  start: number; end: number;
  /** window shown, 1-based inclusive */
  view: { start: number; end: number };
  mark: { start: number; end: number } | null;
}
/** Viewer options with samples referred to by name (ids are per page load). */
export type SessionViewer = Omit<ViewerSettings, 'groups' | 'readsSample' | 'shownSamples' | 'links' | 'dna'> & { dna?: Omit<DnaTrackSettings, 'readsSample'> & { readsSample: string | null }; groups: { name: string; samples: string[]; color?: string }[]; readsSample: string | null; /** the samples shown as tracks, by name, in order */ samples?: string[] };
export interface SessionFile {
  app: typeof SESSION_APP;
  version: number;
  saved: string;
  /** a human build, or 'custom' (any genome: the FASTA and the annotation files below) */
  build: Assembly;
  /** the run folder the sample paths are relative to (its name only; Chromium remembers the folder itself) */
  folder: string | null;
  /** in display order: the first sample is the primary one */
  samples: SessionSample[];
  fasta: { file: string; index: string; gzi?: string; /** relative to the run folder, when known */ path?: string; indexPath?: string; gziPath?: string; size?: number } | null;
  /** annotation files giving the gene models (GFF3, GTF, BED), in order: the first wins on a name */
  annotations?: SessionAnnotation[];
  /** VCF files (variant tracks), in order: by name and path, or by URL (opened again from it) */
  vcfs?: SessionVcf[];
  /** signal files (bedGraph, bigWig), in order, by name (and their index's) */
  signals?: { file: string; index?: string }[];
  gene: SessionGene | null;
  viewer: SessionViewer | null;
  /** every registered view (tab), in order; `gene` / `viewer` above describe the active one (older readers use them) */
  views?: SessionView[];
  activeView?: number;
  /** variants of interest entered in the header (notation as typed, label shown), drawn on every view; `cdna` / `gene`: a
   *  variant typed on a transcript, its c. name as HGVS writes it (3′ rule, dup) when it differs from the typed one */
  knownVariants?: { text: string; label: string; hgvsg?: string; cdna?: string; gene?: string; vcf?: { pos: number; ref: string; alt: string } }[];
  /** RNA-seq samples linked as the conditions of one analysis, by name (the reference first), and their condition labels by name */
  links?: { samples: string[]; labels?: Record<string, string> }[];
}
/** An annotation file, by name (and path in the run folder) and size. */
export interface SessionAnnotation { file: string; size: number; path?: string; /** its tabix index (.tbi / .csi) */ index?: string; indexPath?: string }
/** A VCF file, by name (path in the run folder) and size, with its index; or by URL. */
export interface SessionVcf { file: string; size: number; path?: string; index?: string; indexPath?: string; url?: string; indexUrl?: string }
/** One registered view: the region and the full set of options it was left with. */
export interface SessionView { label: string; gene: SessionGene; viewer: SessionViewer | null }

/** The minimum a loaded sample must expose (LocalSample without the File objects' behaviour). */
export interface SampleLike { id: number; name: string; kind: SampleKind; file: { name: string; size: number; url?: string }; index: { name: string; url?: string }; path?: string; indexPath?: string; lib?: LibraryEvidence }

export function defaultSessionName(geneName?: string | null): string {
  const day = new Date().toISOString().slice(0, 10);
  return `sashimi-session${geneName ? `-${geneName.replace(/[^\w.-]+/g, '_')}` : ''}-${day}.json`;
}

type Named = { name: string; size?: number };
export function buildSession(args: {
  build: Assembly;
  folder?: string | null;
  samples: SampleLike[];
  fasta?: { fa: Named; fai: Named; gzi?: Named; path?: string; indexPath?: string; gziPath?: string };
  annotations?: { file: Named; path?: string; index?: Named; indexPath?: string }[];
  vcfs?: { file: Named & { url?: string }; path?: string; index?: Named & { url?: string }; indexPath?: string }[];
  signals?: { file: string; index?: string }[];
  /** the viewer's latest state (gene, window, options); null when no gene is open */
  state: ViewerState | null;
  /** every registered view with its own state (the active one included) */
  views?: { label: string; state: ViewerState }[];
  activeView?: number;
  knownVariants?: { text: string; label: string; hgvsg?: string; cdna?: string; gene?: string; vcf?: { pos: number; ref: string; alt: string } }[];
  links?: SampleLink[];
}): SessionFile {
  const { build, samples, fasta, state } = args;
  const folder = args.folder ?? null;
  const nameOf = (id: number | null | undefined) => samples.find(s => s.id === id)?.name ?? null;
  const viewerOf = (state: ViewerState): SessionViewer => ({
    equalIntrons: state.equalIntrons, intronWidth: state.intronWidth ?? null, allTranscripts: state.allTranscripts, commonSnps: state.commonSnps, clinvar: state.clinvar || undefined, clinvarVus: state.clinvarVus || undefined, conservation: state.conservation || undefined, consScore: state.consScore, multiz: state.multiz || undefined, multizRows: state.multizRows || undefined, caddTrack: state.caddTrack || undefined, regulatory: state.regulatory || undefined, snpMinAf: state.snpMinAf,
    depthAxis: state.depthAxis, minMapq: state.minMapq,
    reads: state.reads, readsAll: state.readsAll, readsSample: nameOf(state.readsSample), collapseReads: state.collapseReads, minVafPct: state.minVafPct,
    dna: state.dna ? { ...state.dna, readsSample: nameOf(state.dna.readsSample) } : undefined,
    minJunctionReads: state.minJunctionReads, minJunctionReadsSet: state.minJunctionReadsSet, minUsagePct: state.minUsagePct, arcLabels: state.arcLabels, intronRetention: state.intronRetention,
    viewMode: state.viewMode,
    groups: state.groups.map(g => ({ name: g.name, samples: g.sampleIds.map(nameOf).filter((n): n is string => !!n), color: g.color })),
    samples: state.shownSamples ? state.shownSamples.map(nameOf).filter((n): n is string => !!n) : undefined,
    knownVariants: state.knownVariants, hiddenJunctions: state.hiddenJunctions ?? [], labelScales: state.labelScales && Object.keys(state.labelScales).length ? state.labelScales : undefined, hiddenTranscripts: state.hiddenTranscripts?.length ? state.hiddenTranscripts : undefined, transcriptId: state.transcriptId,
    hiddenAnnTracks: state.hiddenAnnTracks?.length ? state.hiddenAnnTracks : undefined, hiddenSignals: state.hiddenSignals?.length ? state.hiddenSignals : undefined, signalOpts: state.signalOpts && Object.keys(state.signalOpts).length ? state.signalOpts : undefined, expandedAnnTracks: state.expandedAnnTracks?.length ? state.expandedAnnTracks : undefined,
    vcfProtein: state.vcfProtein || undefined, noIntrons: state.noIntrons || undefined, proteinOff: state.proteinOff?.length ? state.proteinOff : undefined, spliceStudies: state.spliceStudies?.length ? state.spliceStudies : undefined, vcfOff: state.vcfOff?.length ? state.vcfOff : undefined, vcfMinVaf: state.vcfMinVaf || undefined, vcfMaxAf: state.vcfMaxAf ?? undefined, vcfMinCadd: state.vcfMinCadd ?? undefined, vcfGnomadApi: state.vcfGnomadApi === false ? false : undefined, vcfShown: state.vcfShown, vcfFiles: state.vcfFiles,
    consensusMode: state.consensusMode, longReadMinVafPct: state.longReadMinVafPct, coverageVariants: state.coverageVariants, rnaVariants: state.rnaVariants, methylation: state.methylation, methylIslands: state.methylIslands, pairs: state.pairs, haplotypes: state.haplotypes, phaseSource: state.phaseSource, readsGroup: state.readsGroup, clippedBases: state.clippedBases, insertedBases: state.insertedBases, readsWindow: state.readsWindow, secondary: state.secondary, strands: state.strands, readsColor: state.readsColor, minReadLength: state.minReadLength,
    // the panel order names its samples by name (ids are the page's own, renumbered at each load)
    panelOrder: state.panelOrder?.length ? state.panelOrder.map(k => (k.startsWith('s:') ? `s:${nameOf(Number(k.slice(2))) ?? k.slice(2)}` : k)) : undefined,
  });
  const geneOf = (state: ViewerState): SessionGene => ({ name: state.gene.name, id: state.gene.id, chrom: state.gene.chrom, start: state.gene.start, end: state.gene.end, view: { ...state.view }, mark: state.mark });
  const views = args.views?.map(v => ({ label: v.label, gene: geneOf(v.state), viewer: viewerOf(v.state) }));
  return {
    app: SESSION_APP, version: SESSION_VERSION, saved: new Date().toISOString(), build, folder,
    samples: samples.map(s => ({ name: s.name, file: s.file.name, index: s.index.name, size: s.file.size, kind: s.kind, path: s.path, indexPath: s.indexPath, url: s.file.url, indexUrl: s.index.url, library: s.lib && (s.lib.type !== 'unknown' || s.lib.strand) ? s.lib : undefined })),
    fasta: fasta ? { file: fasta.fa.name, index: fasta.fai.name, gzi: fasta.gzi?.name, path: fasta.path, indexPath: fasta.indexPath, gziPath: fasta.gziPath, size: fasta.fa.size } : null,
    annotations: args.annotations?.length ? args.annotations.map(a => ({ file: a.file.name, size: a.file.size ?? 0, path: a.path, index: a.index?.name, indexPath: a.indexPath })) : undefined,
    signals: args.signals?.length ? args.signals : undefined,
    vcfs: args.vcfs?.length ? args.vcfs.map(v => ({ file: v.file.name, size: Number.isFinite(v.file.size) ? v.file.size ?? 0 : 0, path: v.path, index: v.index?.name, indexPath: v.indexPath, url: v.file.url, indexUrl: v.index?.url })) : undefined,
    gene: state ? geneOf(state) : null,
    viewer: state ? viewerOf(state) : null,
    views: views && views.length ? views : undefined,
    activeView: views && views.length ? Math.min(Math.max(0, args.activeView ?? 0), views.length - 1) : undefined,
    ...(args.links?.length ? { links: args.links.map(l => ({
      samples: l.sampleIds.map(nameOf).filter((n): n is string => !!n),
      ...(l.labels ? { labels: Object.fromEntries(Object.entries(l.labels).map(([id, t]) => [nameOf(Number(id)), t]).filter((e): e is [string, string] => !!e[0])) } : {}),
    })).filter(l => l.samples.length > 1) } : {}),
    knownVariants: args.knownVariants?.length ? args.knownVariants.map(k => ({ text: k.text, label: k.label, ...(k.hgvsg && k.hgvsg !== k.text ? { hgvsg: k.hgvsg } : {}), ...(k.cdna && k.cdna !== k.text.trim() ? { cdna: k.cdna, ...(k.gene ? { gene: k.gene } : {}) } : {}), ...(k.vcf ? { vcf: { pos: k.vcf.pos, ref: k.vcf.ref, alt: k.vcf.alt } } : {}) })) : undefined,
  };
}

/** A string that is an http(s) URL, else undefined. */
const httpUrl = (u: unknown): string | undefined => (typeof u === 'string' && /^https?:\/\//i.test(u) ? u : undefined);

/** Parses and checks a session file; throws a readable error for anything else. */
export function parseSession(text: string): SessionFile {
  let raw: any;
  try { raw = JSON.parse(text); } catch { throw new Error('not a JSON file'); }
  if (!raw || raw.app !== SESSION_APP) throw new Error('not a Sashimi viewer session file (missing "app": "sashimi-viewer")');
  if (typeof raw.version !== 'number' || raw.version > SESSION_VERSION) throw new Error(`session version ${raw.version} is newer than this viewer (${SESSION_VERSION})`);
  if (!Array.isArray(raw.samples)) throw new Error('session has no "samples" list');
  const build: Assembly = raw.build === 'GRCh37' ? 'GRCh37' : raw.build === 'custom' ? 'custom' : 'GRCh38';
  const samples: SessionSample[] = raw.samples
    .filter((s: any) => s && typeof s.file === 'string')
    .map((s: any) => ({ name: String(s.name || s.file), file: String(s.file), index: String(s.index || ''), size: Number(s.size) || 0, kind: typeof s.kind === 'string' && /^[a-z0-9_-]+$/.test(s.kind) ? s.kind : 'bam',
      path: typeof s.path === 'string' ? s.path : undefined, indexPath: typeof s.indexPath === 'string' ? s.indexPath : undefined,
      url: httpUrl(s.url), indexUrl: httpUrl(s.indexUrl),
      library: s.library && (s.library.type === 'rna' || s.library.type === 'dna' || s.library.strand) ? {
        type: s.library.type === 'rna' || s.library.type === 'dna' ? s.library.type : 'unknown',
        source: ['header', 'reads', 'user', 'none'].includes(s.library.source) ? s.library.source : 'user', note: String(s.library.note ?? ''),
        strand: strandOf(s.library.strand),
      } : undefined }));
  const parseGene = (g: any): SessionGene | null => g && typeof g.name === 'string' && typeof g.chrom === 'string' && Number.isFinite(g.start) && Number.isFinite(g.end)
    ? { name: g.name, id: typeof g.id === 'string' ? g.id : undefined, chrom: g.chrom, start: g.start, end: g.end,
        view: g.view && Number.isFinite(g.view.start) && Number.isFinite(g.view.end) ? { start: g.view.start, end: g.view.end } : { start: g.start, end: g.end },
        mark: g.mark && Number.isFinite(g.mark.start) && Number.isFinite(g.mark.end) ? { start: g.mark.start, end: g.mark.end } : null }
    : null;
  const parseViewer = (v: any): SessionViewer | null => v && typeof v === 'object' ? {
    ...v,
    groups: Array.isArray(v.groups) ? v.groups.filter((x: any) => x && typeof x.name === 'string').map((x: any) => ({ name: x.name, samples: Array.isArray(x.samples) ? x.samples.map(String) : [], color: typeof x.color === 'string' && /^#[0-9a-f]{6}$/i.test(x.color) ? x.color : undefined })) : [],
    // sessions saved before the MAPQ threshold had "uniqueOnly" (NH:1, or MAPQ ≥ 30 without NH): MAPQ ≥ 30 keeps the same reads with the usual aligners (STAR 255, HISAT2 60 for NH:1)
    minMapq: typeof v.minMapq === 'number' && Number.isFinite(v.minMapq) ? Math.max(0, v.minMapq) : v.uniqueOnly === true ? 30 : 0,
    readsSample: typeof v.readsSample === 'string' ? v.readsSample : null,
    dna: v.dna && typeof v.dna === 'object' ? {
      reads: v.dna.reads === true, readsAll: v.dna.readsAll === true, readsSample: typeof v.dna.readsSample === 'string' ? v.dna.readsSample : null,
      minVafPct: Number.isFinite(v.dna.minVafPct) ? v.dna.minVafPct : 10, minReads: Number.isFinite(v.dna.minReads) ? v.dna.minReads : 3, minReadsSet: v.dna.minReadsSet === true,
    } : undefined,
    samples: Array.isArray(v.samples) ? v.samples.filter((x: any) => typeof x === 'string') : undefined,
    hiddenJunctions: Array.isArray(v.hiddenJunctions) ? v.hiddenJunctions.filter((x: any) => typeof x === 'string') : [],
    labelScales: v.labelScales && typeof v.labelScales === 'object' ? Object.fromEntries(Object.entries(v.labelScales).filter(([, n]) => typeof n === 'number' && Number.isFinite(n) && n > 0)) as Record<string, number> : undefined,
    hiddenTranscripts: Array.isArray(v.hiddenTranscripts) ? v.hiddenTranscripts.filter((x: any) => typeof x === 'string') : undefined,
    hiddenAnnTracks: Array.isArray(v.hiddenAnnTracks) ? v.hiddenAnnTracks.filter((x: any) => typeof x === 'string') : undefined,
    hiddenSignals: Array.isArray(v.hiddenSignals) ? v.hiddenSignals.filter((x: any) => typeof x === 'string') : undefined,
    signalOpts: v.signalOpts && typeof v.signalOpts === 'object' ? Object.fromEntries(Object.entries(v.signalOpts as Record<string, any>).filter(([, o]) => o && typeof o === 'object').map(([k, o]) => [k, {
      ...(['auto', 'fixed', 'shared'].includes(o.scale) ? { scale: o.scale } : {}), ...(['bar', 'line', 'heat'].includes(o.graph) ? { graph: o.graph } : {}), ...(Number.isFinite(o.height) && o.height >= 20 && o.height <= 400 ? { height: o.height } : {}) }]))
      : undefined,
    expandedAnnTracks: Array.isArray(v.expandedAnnTracks) ? v.expandedAnnTracks.filter((x: any) => typeof x === 'string') : undefined,
    clinvar: v.clinvar === true ? true : undefined,
    conservation: v.conservation === true ? true : undefined,
    consScore: v.consScore === 'phastcons' ? 'phastcons' : undefined,
    multiz: v.multiz === true ? true : undefined,
    multizRows: v.multizRows === true ? true : undefined,
    caddTrack: v.caddTrack === true ? true : undefined,
    regulatory: v.regulatory === true ? true : undefined,
    clinvarVus: v.clinvarVus === true ? true : undefined,
    vcfProtein: v.vcfProtein === true ? true : undefined,
    // its former name counted with the protein view only
    noIntrons: v.noIntrons === true || (v.proteinNoIntrons === true && v.vcfProtein === true) ? true : undefined,
    proteinOff: Array.isArray(v.proteinOff) ? v.proteinOff.filter((x: unknown): x is string => typeof x === 'string') : undefined,
    spliceStudies: Array.isArray(v.spliceStudies) ? v.spliceStudies.filter((x: any) => x && typeof x.chrom === 'string' && Number.isFinite(x.pos) && typeof x.ref === 'string' && typeof x.alt === 'string' && x.status === 'done' && x.result) : undefined,
    vcfOff: Array.isArray(v.vcfOff) ? v.vcfOff.filter((x: any) => typeof x === 'string') : undefined,
    vcfMinVaf: typeof v.vcfMinVaf === 'number' && v.vcfMinVaf > 0 && v.vcfMinVaf <= 100 ? v.vcfMinVaf : undefined,
    vcfMaxAf: typeof v.vcfMaxAf === 'number' && v.vcfMaxAf >= 0 && v.vcfMaxAf <= 1 ? v.vcfMaxAf : undefined,
    vcfMinCadd: typeof v.vcfMinCadd === 'number' && v.vcfMinCadd >= 0 && v.vcfMinCadd <= 100 ? v.vcfMinCadd : undefined,
    vcfGnomadApi: v.vcfGnomadApi === false ? false : undefined,
    vcfShown: Array.isArray(v.vcfShown) ? v.vcfShown.filter((x: any) => typeof x === 'string' && x.startsWith('vcf:')) : undefined,
    vcfFiles: Array.isArray(v.vcfFiles) ? v.vcfFiles.filter((x: any) => typeof x === 'string') : undefined,
  } : null;
  const gene = parseGene(raw.gene);
  const viewer = parseViewer(raw.viewer);
  const views: SessionView[] | undefined = Array.isArray(raw.views)
    ? raw.views.map((x: any) => { const g = parseGene(x?.gene); return g ? { label: typeof x.label === 'string' && x.label ? x.label : g.name, gene: g, viewer: parseViewer(x.viewer) } : null; }).filter((x: any): x is SessionView => !!x)
    : undefined;
  const activeView = views?.length ? Math.min(Math.max(0, Number(raw.activeView) || 0), views.length - 1) : undefined;
  const knownVariants = Array.isArray(raw.knownVariants)
    ? raw.knownVariants.filter((k: any) => k && typeof k.text === 'string' && k.text.trim()).map((k: any) => ({ text: String(k.text), label: typeof k.label === 'string' ? k.label : '', ...(typeof k.hgvsg === 'string' && k.hgvsg ? { hgvsg: k.hgvsg } : {}), ...(typeof k.cdna === 'string' && /^[A-Z]{2}_?\d+(?:\.\d+)?:[cn]\.\S+$/i.test(k.cdna) ? { cdna: k.cdna, ...(typeof k.gene === 'string' && k.gene ? { gene: k.gene } : {}) } : {}), ...(k.vcf && Number.isFinite(Number(k.vcf.pos)) && /^[ACGTN]+$/i.test(String(k.vcf.ref)) && /^[ACGTN]+$/i.test(String(k.vcf.alt)) ? { vcf: { pos: Number(k.vcf.pos), ref: String(k.vcf.ref).toUpperCase(), alt: String(k.vcf.alt).toUpperCase() } } : {}) }))
    : undefined;
  return { app: SESSION_APP, version: raw.version, saved: String(raw.saved || ''), build, folder: typeof raw.folder === 'string' ? raw.folder : null, samples, fasta: raw.fasta && typeof raw.fasta.file === 'string' ? raw.fasta : null,
    annotations: Array.isArray(raw.annotations) ? raw.annotations.filter((a: any) => a && typeof a.file === 'string').map((a: any) => ({ file: String(a.file), size: Number(a.size) || 0, path: typeof a.path === 'string' ? a.path : undefined, index: typeof a.index === 'string' ? a.index : undefined, indexPath: typeof a.indexPath === 'string' ? a.indexPath : undefined })) : undefined,
    vcfs: Array.isArray(raw.vcfs) ? raw.vcfs.filter((a: any) => a && typeof a.file === 'string').map((a: any) => ({ file: String(a.file), size: Number(a.size) || 0, path: typeof a.path === 'string' ? a.path : undefined,
      index: typeof a.index === 'string' ? a.index : undefined, indexPath: typeof a.indexPath === 'string' ? a.indexPath : undefined, url: httpUrl(a.url), indexUrl: httpUrl(a.indexUrl) })) : undefined,
    signals: Array.isArray(raw.signals) ? raw.signals.filter((a: any) => a && typeof a.file === 'string').map((a: any) => ({ file: String(a.file), ...(typeof a.index === 'string' ? { index: a.index } : {}) })) : undefined,
    gene, viewer, views: views?.length ? views : undefined, activeView, knownVariants: knownVariants?.length ? knownVariants : undefined,
    ...(Array.isArray(raw.links) ? { links: raw.links.filter((l: any) => l && Array.isArray(l.samples)).map((l: any) => ({ samples: l.samples.map(String),
      ...(l.labels && typeof l.labels === 'object' ? { labels: Object.fromEntries(Object.entries(l.labels).filter(([, t]) => typeof t === 'string')) as Record<string, string> } : {}) })) } : {}) };
}

/** Which session samples are present among the loaded files (by relative path, else by file name, else by index name), and which are still missing. */
export function matchSession(session: SessionFile, samples: SampleLike[]): { matched: { entry: SessionSample; sample: SampleLike }[]; missing: SessionSample[] } {
  const used = new Set<number>();
  const matched: { entry: SessionSample; sample: SampleLike }[] = [];
  const missing: SessionSample[] = [];
  for (const entry of session.samples) {
    const hit = (entry.url ? samples.find(s => !used.has(s.id) && s.file.url === entry.url) : undefined)
      ?? (entry.path ? samples.find(s => !used.has(s.id) && s.path === entry.path) : undefined)
      ?? samples.find(s => !used.has(s.id) && (s.file.name === entry.file || (!!entry.index && s.index.name === entry.index)));
    if (hit) { used.add(hit.id); matched.push({ entry, sample: hit }); } else missing.push(entry);
  }
  return { matched, missing };
}

/** The viewer options of a session with sample names turned into the ids of the loaded samples. */
export function viewerSettingsOf(session: SessionFile | { viewer: SessionViewer | null }, samples: SampleLike[]): Partial<ViewerSettings> | undefined {
  const v = session.viewer;
  if (!v) return undefined;
  const idOf = (name: string) => samples.find(s => s.name === name)?.id;
  // links are the session's (linksOf), not a view's: a view saved with some (briefly, in 1.4) leaves them
  const { groups, readsSample, dna, samples: shown, links: _links, ...rest } = v as SessionViewer & { links?: unknown };
  // none of the view's samples loaded: the view starts as a new one does rather than empty
  const shownIds = shown?.map(idOf).filter((id): id is number => id != null);
  return {
    ...rest,
    readsSample: readsSample ? idOf(readsSample) ?? null : null,
    ...(dna ? { dna: { ...dna, readsSample: dna.readsSample ? idOf(dna.readsSample) ?? null : null } } : {}),
    ...(shown && shownIds && (shownIds.length || !shown.length) ? { shownSamples: shownIds } : {}),
    groups: groups.map(g => ({ name: g.name, sampleIds: g.samples.map(idOf).filter((id): id is number => id != null), color: g.color })),
    ...(v.panelOrder ? { panelOrder: v.panelOrder.map(k => (k.startsWith('s:') ? (idOf(k.slice(2)) != null ? `s:${idOf(k.slice(2))}` : null) : k)).filter((k): k is string => !!k) } : {}),
  };
}

/** A sample's library orientation as a session file holds it, checked. */
function strandOf(x: any): StrandEvidence | undefined {
  if (!x || !['reverse', 'forward', 'unstranded'].includes(x.call)) return undefined;
  return { call: x.call, source: x.source === 'reads' ? 'reads' : 'user', fraction: typeof x.fraction === 'number' ? x.fraction : undefined, reads: typeof x.reads === 'number' ? x.reads : undefined };
}

/** The session's linked conditions, with the samples loaded now (by name); a link with fewer than two of them is left out. */
export function linksOf(session: SessionFile, samples: SampleLike[]): SampleLink[] {
  const idOf = (name: string) => samples.find(s => s.name === name)?.id;
  return (Array.isArray(session.links) ? session.links : []).filter(l => l && Array.isArray(l.samples)).map(l => {
    const ids = l.samples.map(n => idOf(String(n))).filter((id): id is number => id != null);
    const labels = Object.fromEntries(Object.entries(l.labels && typeof l.labels === 'object' ? l.labels : {}).filter(([, t]) => typeof t === 'string').map(([n, t]) => [String(idOf(n)), t as string]).filter(([id]) => id !== 'undefined'));
    return { sampleIds: ids, ...(Object.keys(labels).length ? { labels } : {}) };
  }).filter(l => l.sampleIds.length > 1);
}
