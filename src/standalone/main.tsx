/**
 * Standalone Sashimi viewer: a single HTML page. The user adds BAM/CRAM files (with
 * their .bai/.crai), optionally a reference FASTA, and types a gene. Everything is
 * decoded in the browser; only gene lookups (RefSeq models from the UCSC API, Ensembl REST as
 * fallback) and reference sequence (when no FASTA is given) are fetched from the network.
 */
import '../plugins';   // registered file kinds (fileKinds.ts), before anything asks which files it reads
import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { flushSync } from 'react-dom';
import ReactDOM from 'react-dom/client';
import SvBrowserDialog from '../components/sashimi/SvBrowserDialog';
import SplicingSignaturePage, { ClassifierIcon, runScores, type SplicingRun } from './SplicingSignaturePage';
import { SignaturePool } from './signatureWorkers';
import type { A5ssEvent } from './spliceSignature';
import { svLoadersFor } from './svLoaders';
import RecorderHost, { type RecorderHandle } from '../components/recorder/RecorderHost';
import SashimiViewer, { DEFAULT_VIEWER_SETTINGS, defaultGeneView, splitsStrands, type IsoformFocus, type ViewControl, type ViewerSettings, type ViewerState } from '../components/SashimiViewer';
import { readsWindowOf } from '../components/sashimi/datasource';
import { buildSession, defaultSessionName, matchSession, parseSession, viewerSettingsOf, linksOf, type SessionFile } from './session';
import { unreadableNote, FOLDER_MAX_FILES, fileInFolder, filesFromDrop, filesFromFolderInput, filesInFolder, hasFileSystemAccess, permitted, pickFiles, pickFolder, recallFolder, rememberFolder, type FSDirHandle, type PathedFile } from './handles';
import { LocalDataSource, METHYL_MAX_BP, type LocalSample } from './localSource';
import { DepthScanButton, type CnvScan } from './DepthScan';
import { AppsMenu, APP_LOOK, type AppEntry } from './AppsMenu';
import { HomePage } from './HomePage';
import { FileGroups } from './FileGroups';
import { Logo } from './Logo';
import { PhoneApp, wantsPhone } from './PhoneApp';
import { linkSamples, unlinkSample, type SampleLink } from '../components/sashimi/sampleLinks';
import { formatVcfRecord } from '../components/sashimi/vcfModel';
import { txWindows } from '../components/sashimi/vcfConsequence';
import { encodeVcf } from './vcfColumnar';
import { gnomadExport } from './gnomadFreq';
import { fromBase64, toBase64 } from './columnar';
import type { ProteinDomain } from '../components/sashimi/types';
import FileDetailsDialog from './FileDetailsDialog';
import { VCF_EXT, VCF_MAX_RECORDS, VcfFile, pairVcfFiles, type VcfFileInfo } from './vcf';
import { BIGWIG_EXT, SIGNAL_EXT, isBedGraph, openSignal, packSignal, signalBuildMismatch, type SignalFile, type SignalInfo } from './signal';
import { CnvScanShortcut, registerScan } from './CnvScanStrip';
import { registerScanReads } from './cnvReads';
import { READS_PHASE_CAP } from './readsWindow';
import { exportedCall, thresholdAt, type MethylWindow } from './methylation';
import { fileKindOf, kindExtensions, type SampleKind } from './fileKinds';
import { EMBEDDED_APP, EMBEDDED_VERSION, EmbeddedDataSource, buildExportHtml, embeddedSamples, encodeCoverageV2, encodeMethyl, encodeReadsV2, pageIsUnbuilt, readEmbedded, type EmbeddedExport, type EmbeddedView, type EncodedCoverage, type EncodedCoverageV2, type EncodedReadsV2, type EmbeddedPhase, type EncodedMethyl } from './embedded';
import { isHumanBuild, humanBuild, type GenomeBuild, type Assembly } from './ensembl';
import { isVariantDb } from './variantDb';
import { DEV_BUILD, unreleased } from './devBuild';
import { openVariantDb } from './variantDbClient';
import { ANNOTATION_EXT, ANNOTATION_INDEX_EXT, loadAnnotation, type AnnotationFileInfo } from './annotation';
import { scanNamesInWorker } from './annotationWorkerClient';
import { assemblyOfHeader } from './assembly';
import { liftRange, liftSegments } from './liftover';
import { parseCdna, parseExonQuery, parseLocus, toTxModel } from '../components/sashimi/geometry';
import { attachVariantWorker } from './variantClient';
import { findIndexUrl, isRemote, probeUrl, sameSource, sizeLabel, unreachable, urlFileName, type RemoteSource, type SampleFile } from './remote';
import { isConfig, parseConfig, type ConfigTrack, type ViewerConfig } from './config';
import type { KnownVariant, LibraryEvidence, LibraryStrand, LibraryType, SampleCoverage, StrandEvidence } from '../components/sashimi/types';
import { breakpointsOf } from './alignments';
import { safeFileName, serializePlotSvg, stackSvgs } from '../components/sashimi/svgExport';
import { alignKnown as alignKnownIn, knownOfSaved, knownOfText as knownOfTextIn } from './knownText';
import { isTranscriptHgvs } from './variantResolve';
import { kindOfVcfAllele } from '../components/sashimi/knownVariants';
import { describeLink, parseConfigLink, parseLink, parseLinkFiles, parseSvLink, parsePageLink, svLinkHref, type LinkFile } from './link';
import { cgh, useCgh } from '../components/sashimi/cnvStore';
import { CghPageSlot } from '../components/sashimi/CnvPage';
import { ClearButton, Icon, MenuItem, Popover, Segmented } from '../components/sashimi/controls';
import { connectHost, HOSTED, HOST_TRUSTED, tellClick, tellHost, type HostCalls, type HostTrack } from './host';
import ContactLink from '../components/ContactLink';
import { GeneSuggest } from '../components/sashimi/GeneSuggest';
import { rememberGene } from './geneSuggest';
import '../index.css';

/** Unreleased build (branch dev published under /dev/): banner, tab title and a red favicon, so it is never mistaken for the stable page. */
const VERSION = __APP_VERSION__;
const REPORT_WARN = 'Check the HGVS nomenclature, the predicted transcript, amino-acid changes and the NMD verdict before anything from it goes into a clinical report.';
/** the version as the badge and the footer show it: v1.4.1 */
const VERSION_TAG = `v${VERSION}`;
const DEV = DEV_BUILD
  ? { branch: import.meta.env.VITE_DEV_BRANCH || 'dev', sha: (import.meta.env.VITE_DEV_SHA || '').slice(0, 7), date: import.meta.env.VITE_DEV_DATE || '', stable: import.meta.env.VITE_STABLE_URL || '../' }
  : null;
if (DEV) {
  document.title = `[DEV] ${document.title}`;
  const icon = document.querySelector<HTMLLinkElement>('link[rel="icon"]');
  if (icon) icon.href = 'data:image/svg+xml,' + encodeURIComponent('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64"><rect width="64" height="64" rx="14" fill="#dc2626"/><path d="M11 44 Q32 -22 53 44" fill="none" stroke="#fff" stroke-width="6" stroke-linecap="round"/><rect x="2" y="44" width="16" height="14" rx="2" fill="#fff"/><rect x="24" y="44" width="16" height="14" rx="2" fill="#fff"/><rect x="46" y="44" width="16" height="14" rx="2" fill="#fff"/></svg>');
}

/** Request carried by the URL (deep link from another tool), read once at start-up. */
const LINK = parseLink(window.location.hash, window.location.search);
/** a link to the SV browser (#sv=DEL 20:399240-599326): the page opens on it */
const SV_LINK = parseSvLink(window.location.hash, window.location.search);
/** a link straight to the SV browser (#sv) or the CNVs page (#cgh) */
const PAGE_LINK = parsePageLink(window.location.hash, window.location.search);
/** alignment files named by the link (bam=, cram=, file=), opened from their URLs */
const LINK_FILES = parseLinkFiles(window.location.hash, window.location.search);
/** a configuration named by the link (config=): genome, tracks and options (config.ts) */
const CONFIG_LINK = parseConfigLink(window.location.hash, window.location.search);
/** the page's own server; none for a page opened from this computer */
const pageOrigin = /^https?:$/.test(window.location.protocol) ? window.location.origin : null;
/** a file's whole URL, as its source keeps it (remote.ts) */
const originalUrl = (u: string) => { try { return new URL(u, window.location.href).toString(); } catch { return u; } };
/** a URL's origin, or itself when it is none */
const originOf = (u: string) => { try { return new URL(u, window.location.href).origin; } catch { return u; } };
/** the files on servers other than those trusted, and these servers */
const strangers = (files: LinkFile[], trusted: (string | null)[]) => {
  const of = (f: LinkFile) => [f.url, f.index].filter((u): u is string => !!u).map(originOf).filter(o => !trusted.includes(o));
  return { hosts: [...new Set(files.flatMap(of))], foreign: files.filter(f => of(f).length) };
};
/** a link file as the user knows it: its name, else the last part of its path */
const linkFileName = (f: LinkFile) => f.name || f.url.replace(/[?#].*$/, '').split('/').pop() || f.url;
const LINK_TEXT = LINK ? `${LINK.mark.chrom}:${LINK.mark.start.toLocaleString('en-US')}${LINK.mark.end > LINK.mark.start ? `-${LINK.mark.end.toLocaleString('en-US')}` : ''}` : '';

const sleep = (ms: number) => new Promise(r => setTimeout(r, ms));
/** Waits for a plot other than `prev` that has finished loading, coverage and reads alike, in two consecutive polls (or gives up after 30 s). */
async function settledPlot(prev: SVGSVGElement | null): Promise<SVGSVGElement | null> {
  const quiet = (el: SVGSVGElement) => el.dataset.loading === '0' && !/loading…|updating…|loading reads/.test(el.textContent || '');
  const t0 = Date.now();
  for (let calm = 0; ;) {
    const el = document.querySelector<SVGSVGElement>('svg[data-sashimi-plot]');
    if (el && el !== prev && quiet(el)) { if (++calm >= 2) return el; } else calm = 0;
    if (Date.now() - t0 > 30000) return el;
    await sleep(200);
  }
}

/** The data an exported page carries (null for the normal viewer). */
const EMBEDDED = readEmbedded();

/** A region open in the viewer: the gene (1-based inclusive bounds) and, optionally, the window, the pinned locus and the reads track. */
/** what the CNVs page reads and the viewer does not: a file dropped on the viewer goes there */
const CNV_TABLE_EXT = /\.(txt|tsv|csv|cnr|xlsx?|zip)$/i;
type Opened = { geneName: string; geneId?: string; chrom: string; start: number; end: number; view?: { start: number; end: number }; /** undefined: the window itself is pinned when there is one; null: nothing pinned */ mark?: { start: number; end: number } | null; reads?: boolean; /** a splicing signature's event drawn out (its two forms) */ isoforms?: IsoformFocus };
/** A registered view (tab): its region, the last state the viewer reported for it, and the options it must start with when reopened. */
interface ViewTab {
  id: number; label: string; opened: Opened; state: ViewerState | null; settings?: Partial<ViewerSettings>;
  /** what the search box asked for when the tab was opened (searchKey), kept while the view moves: a second search for it switches to this tab */
  asked?: string;
}
/** A search's target: the gene (whole), or the locus searched (its gene opened, the locus pinned). */
const searchKey = (o: Opened) => (o.mark ? `l:${o.chrom.replace(/^chr/i, '').toUpperCase()}:${o.mark.start}-${o.mark.end}` : `g:${o.geneName.toUpperCase()}`);
const fmtLocus = (chrom: string, start: number, end: number) => `${chrom}:${start.toLocaleString('en-US')}${end > start ? `-${end.toLocaleString('en-US')}` : ''}`;
const chromKeyOf = (c: string) => c.replace(/^chr/i, '').toUpperCase();
/** the known variant a searched locus was opened for (its window from the list, the variant and a few bases each side) */
const knownOfMark = (o: Opened, known: KnownVariant[]) => {
  const m = o.mark;
  if (!m) return undefined;
  return known.find(v => !!v.chrom && chromKeyOf(v.chrom) === chromKeyOf(o.chrom) && m.start <= v.start + 1 && m.end >= v.end && (m.end - m.start) - (v.end - v.start) <= 200);
};
/** a locus written as coordinates (a region opened without a gene is named so) */
const isCoords = (t: string) => /^(chr)?[\dXYMT]+:[\d,]+(-[\d,]+)?$/i.test(t.trim());
/**
 * Tab label: the gene, with the searched locus when there is one (the window itself is in the tooltip); a view opened
 * on a known variant is named by its gene and its c. name (else its own label), never by coordinates.
 */
const labelOf = (o: Opened, known: KnownVariant[] = []) => {
  const k = knownOfMark(o, known);
  if (k) {
    const gene = k.gene || (isCoords(o.geneName) ? '' : o.geneName);
    const name = k.cdna ? k.cdna.replace(/^[^:]*:/, '') : k.label && !isCoords(k.label) && !/:g\./.test(k.label) ? k.label : '';
    const out = [gene, name].filter(Boolean).join(' · ');
    if (out) return out;
  }
  const at = o.mark ? fmtLocus(o.chrom, o.mark.start, o.mark.end) : '';
  return at && at !== o.geneName ? `${o.geneName} · ${at}` : o.geneName;
};
/** A tab's state: what its viewer last reported, else (a tab loaded from a session or an export and never opened yet) its region with the options it will start with. */
const stateOfTab = (t: ViewTab): ViewerState => t.state ?? {
  ...DEFAULT_VIEWER_SETTINGS, ...(t.settings ?? {}),
  gene: { name: t.opened.geneName, id: t.opened.geneId, chrom: t.opened.chrom, start: t.opened.start, end: t.opened.end },
  view: { chrom: t.opened.chrom, start: t.opened.view?.start ?? t.opened.start, end: t.opened.view?.end ?? t.opened.end },
  mark: t.opened.mark ?? null,
};
const openedOfState = (st: ViewerState, prev?: Opened): Opened => ({ geneName: st.gene.name, geneId: st.gene.id ?? prev?.geneId, chrom: st.gene.chrom, start: st.gene.start, end: st.gene.end, view: { ...st.view }, mark: st.mark ?? null });
/** Largest window fetched around a view (the viewer's own rule), for the export. */
const MAX_FETCH_BP = 2_000_000;
/** The reads track of a view exists below its reads window (the viewer's rule, 100 kb unless set otherwise); the export follows it. */
const readsWindowOfView = (st: ViewerState) => readsWindowOf(st.readsWindow);
/** Choices of the export dialog: the window exported around each view (coverage, junctions, retention and reads alike) and the reads per sample. */
interface ExportOptions { window: 'view' | 'margin' | 'max'; readsCap: 'shown' | 'dense' | 'all' }
const READS_CAPS: Record<ExportOptions['readsCap'], number> = { shown: 20000, dense: 100000, all: 500_000 };

/** Spliced reads of a gene's own introns needed before a library's orientation is called from them. */
const STRAND_MIN_READS = 50;
const STRAND_NAMES: Record<LibraryStrand, string> = {
  reverse: 'reverse-stranded (dUTP, fr-firststrand: read 1 antisense, read 2 sense; Illumina Stranded / TruSeq Stranded, NEB Directional, SMARTer Stranded v2-v3)',
  forward: 'forward-stranded (read 1 or the single read sense; QuantSeq FWD, SMARTer Stranded v1, direct RNA, oriented long reads)',
  unstranded: 'unstranded (reads on both strands alike)',
};
const strandBadge = (e: StrandEvidence | undefined) => (!e ? '±?' : e.call === 'reverse' ? 'REV' : e.call === 'forward' ? 'FWD' : 'UNS');
const strandTitle = (e: StrandEvidence | undefined) => `${!e ? 'Library orientation not known yet: it is read from the spliced reads of the first multi-exon gene opened'
  : `${e.source === 'user' ? 'Chosen by the user' : `Detected: ${Math.round((e.fraction ?? 0) * 100)} % of ${(e.reads ?? 0).toLocaleString('en-US')} spliced reads of the gene's introns on its strand under the reverse rule`} · ${STRAND_NAMES[e.call]}`}`
  + ' · click to set it (reverse → forward → unstranded); the Strands option of the plot splits the coverage of the stranded samples';

const ALIGN_EXT = /\.(bam|cram)$/i;
const FASTA_EXT = /\.(fa|fasta|fna)(\.gz)?$/i;
/** a region opened without a gene (a whole contig typed by name): at most this much of it is shown at first */
const GENELESS_MAX_BP = 1_000_000;
/** a custom genome's reference bases are embedded in an export for view windows up to this size */
const EXPORT_REFERENCE_MAX_BP = 5_000_000;
/** at most this many entities of the annotation tracks are embedded per view */
const EXPORT_ANN_MAX_ITEMS = 20_000;

/** Pair alignment files with their indexes by name (case-insensitive, Windows tools often shout): x.bam + x.bam.bai or x.bai. */
type PairedSample = { name: string; kind: SampleKind; file: SampleFile; index: SampleFile; path?: string; indexPath?: string };
/**
 * Names for samples being added, none taken by another sample (sessions, groups and exports refer to samples by
 * name): a file's name without its extension, and where two files share it (STAR writes Aligned.sortedByCoord.out.bam
 * in one folder per sample) the folders it is in, from the nearest, as many as tell it apart; a number after it when
 * nothing else does.
 */
function uniqueSampleNames(adding: { name: string; path?: string }[], taken: Iterable<string>): string[] {
  const used = new Set(taken);
  const dirsOf = (a: { path?: string }) => (a.path ?? '').split('/').slice(0, -1).filter(Boolean);
  const label = (a: { name: string; path?: string }, k: number) => `${dirsOf(a).slice(-k).join('/')}/${a.name}`;
  const byName = new Map<string, number[]>();
  adding.forEach((a, i) => { const l = byName.get(a.name); if (l) l.push(i); else byName.set(a.name, [i]); });
  const out: string[] = [];
  for (const [name, idx] of byName) {
    if (idx.length === 1 && !used.has(name)) { out[idx[0]] = name; used.add(name); continue; }
    // the fewest folders that tell these files apart, giving names no other sample has
    const most = Math.min(...idx.map(i => dirsOf(adding[i]).length));
    let k = 1;
    for (; k <= most; k++) { const ls = idx.map(i => label(adding[i], k)); if (new Set(ls).size === ls.length && ls.every(l => !used.has(l))) break; }
    for (const i of idx) {
      let n = k <= most ? label(adding[i], k) : used.has(name) ? '' : name;
      for (let c = 2; !n || used.has(n); c++) n = `${name} (${c})`;
      out[i] = n; used.add(n);
    }
  }
  return out;
}
/** A sample already loaded: the same relative path, or without paths the same file name, size and index. */
const sameSample = (a: { file: SampleFile; index: SampleFile; path?: string }, b: { file: SampleFile; index: SampleFile; path?: string }) =>
  isRemote(a.file) || isRemote(b.file) ? sameSource(a.file, b.file)
    : a.path && b.path ? a.path === b.path : a.file.name === b.file.name && a.file.size === b.file.size && a.index.name === b.index.name;

/** Pairs alignments with their index (same directory when the files carry relative paths) and finds the reference FASTA. */
/** A reference FASTA with its index (and the .gzi of a bgzipped one), and their paths in the run folder when known. */
type FastaFiles = { fa: File; fai: File; gzi?: File; path?: string; indexPath?: string; gziPath?: string };
/** An annotation file (gene models) and its tabix index when given with it, with their run-folder paths. */
type AnnotFiles = { file: File; path?: string; index?: File; indexPath?: string };
/** a bgzipped annotation file larger than this, given without its index, gets a note on indexing it */
const ANNOT_INDEX_HINT_BYTES = 30 * 1024 * 1024;
function pairFiles(input: (File | PathedFile)[]): { samples: PairedSample[]; unmatched: string[]; fasta?: FastaFiles; fastaMissing?: string; annotations: AnnotFiles[]; annotationIndexes: PathedFile[] } {
  const items: PathedFile[] = input.map(x => (x instanceof File ? { file: x } : x));
  const dirOf = (x: PathedFile) => (x.path ? x.path.slice(0, x.path.lastIndexOf('/') + 1) : '');
  const byKey = new Map(items.map(x => [`${dirOf(x)}|${x.file.name.toLowerCase()}`, x]));
  const lookupIn = (dir: string, n: string) => byKey.get(`${dir}|${n.toLowerCase()}`);
  const samples: PairedSample[] = [];
  const unmatched: string[] = [];
  const taken = new Set<string>();
  for (const x of items) {
    const f = x.file;
    // a registered file kind (fileKinds.ts): paired with its index, or alone when it indexes itself
    const k = fileKindOf(f.name);
    if (k) {
      const dir = dirOf(x), key = `${dir}|${f.name.toLowerCase()}`;
      if (taken.has(key)) continue;   // a self-indexed file comes back twice from a session's reopening
      taken.add(key);
      const ext = k.extensions.find(e => f.name.toLowerCase().endsWith(e))!;
      const stem = f.name.slice(0, f.name.length - ext.length);
      const idx = k.index ? k.index.map(i => lookupIn(dir, `${f.name}${i}`) || lookupIn(dir, `${stem}${i}`)).find(Boolean) : x;
      if (idx) samples.push({ name: stem, kind: k.id, file: f, index: idx.file, path: x.path, indexPath: idx.path });
      else unmatched.push(f.name);
      continue;
    }
    if (!ALIGN_EXT.test(f.name)) continue;
    const kind = f.name.toLowerCase().endsWith('.cram') ? 'cram' : 'bam';
    const stem = f.name.replace(ALIGN_EXT, '');
    const dir = dirOf(x);
    const idx = lookupIn(dir, `${f.name}.${kind === 'bam' ? 'bai' : 'crai'}`) || lookupIn(dir, `${stem}.${kind === 'bam' ? 'bai' : 'crai'}`);
    if (idx) samples.push({ name: stem, kind, file: f, index: idx.file, path: x.path, indexPath: idx.path });
    else unmatched.push(f.name);
  }
  // the FASTA with its index next to it (in its own folder), the first one indexed when there are several
  let fasta: FastaFiles | undefined, fastaMissing: string | undefined;
  const fas = items.filter(x => FASTA_EXT.test(x.file.name)).map(x => {
    const near = (n: string) => lookupIn(dirOf(x), n) ?? lookupIn('', n);
    return { x, fai: near(`${x.file.name}.fai`), gzi: near(`${x.file.name}.gzi`) };
  });
  const ok = fas.find(c => c.fai && (!c.x.file.name.toLowerCase().endsWith('.gz') || c.gzi));
  if (ok) fasta = { fa: ok.x.file, fai: ok.fai!.file, gzi: ok.gzi?.file, path: ok.x.path, indexPath: ok.fai!.path, gziPath: ok.gzi?.path };
  else if (fas.length) fastaMissing = fas[0].x.file.name;
  // annotation files (gene models): GFF3, GTF, BED, plain or gzipped; a registered file kind keeps its own extensions
  // with its tabix index (x.gtf.gz.tbi or .csi) in its folder: read by region
  const annotations = items.filter(x => ANNOTATION_EXT.test(x.file.name) && !fileKindOf(x.file.name)).map((x): AnnotFiles => {
    const idx = /\.gz$/i.test(x.file.name) ? lookupIn(dirOf(x), `${x.file.name}.tbi`) ?? lookupIn(dirOf(x), `${x.file.name}.csi`) : undefined;
    return { file: x.file, path: x.path, index: idx?.file, indexPath: idx?.path };
  });
  const annotationIndexes = items.filter(x => ANNOTATION_INDEX_EXT.test(x.file.name));
  return { samples, unmatched, fasta, fastaMissing, annotations, annotationIndexes };
}

function App() {
  const [build, setBuild] = useState<Assembly>(EMBEDDED?.build ?? LINK?.build ?? 'GRCh38');
  /** the other build whose coordinates the views show too (a second line over the ruler), or none */
  const [liftTo, setLiftTo] = useState<GenomeBuild | null>(null);
  /** the build switch clicked while views are open: what to do is asked first */
  const [buildAsk, setBuildAsk] = useState<GenomeBuild | null>(null);
  /** the build was chosen by hand (or by a session or a link): the files' headers no longer set it */
  const buildChosen = useRef(!!(EMBEDDED || LINK));
  const [samples, setSamples] = useState<LocalSample[]>(() => (EMBEDDED ? embeddedSamples(EMBEDDED) : []));
  /** the samples as they are now, those just added included (their state lands at the next render) */
  const samplesRef = useRef(samples);
  samplesRef.current = samples;
  const [renaming, setRenaming] = useState<{ id: number; value: string } | null>(null);
  const [fasta, setFasta] = useState<FastaFiles | undefined>();
  const fastaRef = useRef(fasta);
  fastaRef.current = fasta;
  /** annotation files giving the gene models (GFF3, GTF, BED), in order, what each held, and whether they are being read */
  const [annotations, setAnnotations] = useState<AnnotFiles[]>([]);
  const annotationsRef = useRef(annotations);
  const [annotInfo, setAnnotInfo] = useState<AnnotationFileInfo[]>([]);
  const [annotLoading, setAnnotLoading] = useState(false);
  /** the VCF files added (vcf.ts): one variant track per sample under the transcript */
  const [vcfInfo, setVcfInfo] = useState<VcfFileInfo[]>([]);
  /** signal files (bedGraph, bigWig) opened: a track each under the gene model */
  const signalRef = useRef<SignalFile[]>([]);
  const [signalInfo, setSignalInfo] = useState<SignalInfo[]>([]);
  const [signalLoading, setSignalLoading] = useState(false);
  const vcfRef = useRef<VcfFile[]>([]);
  const [vcfLoading, setVcfLoading] = useState(false);
  /** the "From URL…" form of the Add menu is open, and what is typed in it */
  const [urlForm, setUrlForm] = useState(false);
  const [urlText, setUrlText] = useState('');
  const [urlErrors, setUrlErrors] = useState<string[]>([]);
  const [notes, setNotes] = useState<string[]>([]);
  /** What the page is doing with a folder or files that were just given, before their chips exist (listing a folder, reading a drop, reopening a session's folder). */
  const [intake, setIntake] = useState<string | null>(null);
  const [gene, setGene] = useState(LINK_TEXT);
  // ---- Views: every region opened from the header is a tab; the active one drives the viewer ----
  const [views, setViews] = useState<ViewTab[]>([]);
  const viewsRef = useRef(views); viewsRef.current = views;
  const [activeId, setActiveId] = useState<number | null>(null);
  const activeIdRef = useRef<number | null>(null);
  activeIdRef.current = activeId;
  const tabSeq = useRef(1);
  const active = views.find(v => v.id === activeId) ?? null;
  const opened: Opened | null = active?.opened ?? null;
  /** Options the next mounted viewer starts with (a reopened tab's snapshot, a session); cleared once that viewer reports. */
  const pendingSettingsRef = useRef<Partial<ViewerSettings> | undefined>();
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  // ---- Variants of interest (header): drawn on every view through the viewer's known-variant layer ----
  const [knownVars, setKnownVars] = useState<KnownVariant[]>(() => EMBEDDED?.knownVariants ?? LINK?.variants ?? []);
  /** the variants of interest now, for the tabs' names (callbacks that are not remade when they change) */
  const knownVarsRef = useRef(knownVars);
  knownVarsRef.current = knownVars;
  const knownSeq = useRef(0);
  const nextKnownId = useRef(1);
  const [knownLocus, setKnownLocus] = useState('');
  const [knownLabel, setKnownLabel] = useState('');
  const [knownError, setKnownError] = useState<string | null>(null);
  const [exportDialog, setExportDialog] = useState<ExportOptions | null>(null);
  // Esc closes the export and build dialogs, as it closes every other dialog
  useEffect(() => {
    if (!exportDialog && !buildAsk) return;
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape' && !e.defaultPrevented) { setExportDialog(null); setBuildAsk(null); } };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [exportDialog, buildAsk]);
  /** A running export (HTML or SVG): what it is doing and how far it is, shown in a blocking overlay. */
  const [exportProgress, setExportProgress] = useState<{ title: string; step: string; done: number; total: number } | null>(null);
  // ---- Sessions: the viewer's latest state (options + navigation), a loaded session waiting for its files ----
  const viewerStateRef = useRef<ViewerState | null>(null);
  const [sessionName, setSessionName] = useState(() => defaultSessionName());
  const [sessionNameEdited, setSessionNameEdited] = useState(false);
  const [pendingSession, setPendingSession] = useState<{ file: SessionFile; name: string } | null>(null);
  const [sessionSeq, setSessionSeq] = useState(0);   // bumps the viewer key so a loaded session always remounts the viewer
  // The upper panel (title, search, files, session, known variants) folds away to leave the views the whole window; remembered per browser
  const [panelHidden, setPanelHidden] = useState(() => { try { return localStorage.getItem('sashimi.panel') === 'hidden'; } catch { return false; } });
  const togglePanel = () => setPanelHidden(h => { try { localStorage.setItem('sashimi.panel', h ? 'shown' : 'hidden'); } catch { /* private mode */ } return !h; });
  /** The run folder the sample paths are relative to; the handle (Chromium) lets a session reopen it later. */
  const [runFolder, setRunFolder] = useState<{ name: string; handle: FSDirHandle | null } | null>(null);
  const [reopenState, setReopenState] = useState<{ folder: string; ready: boolean; note?: string } | null>(null);
  const nextId = useRef(EMBEDDED ? Math.max(0, ...EMBEDDED.samples.map(s => s.id)) + 1 : 1);
  const dsRef = useRef<LocalDataSource>();
  if (!dsRef.current) {
    dsRef.current = EMBEDDED ? new EmbeddedDataSource(EMBEDDED, { build }) : new LocalDataSource({ build });
    if (LINK && !EMBEDDED) dsRef.current.knownVariants = LINK.variants;
    // full variant scans in a Web Worker, so that no scan, however deep the window, holds the page's thread
    attachVariantWorker(dsRef.current);
  }
  const ds = dsRef.current;
  /** VCF files (and their indexes) opened and added; one of the same name replaces the one there */
  const addVcfs = useCallback(async (pairs: { vcf: SampleFile; index?: SampleFile; path?: string; indexPath?: string }[]): Promise<string[]> => {
    if (!pairs.length) return [];
    setVcfLoading(true);
    const msgs: string[] = [];
    const opened = await Promise.all(pairs.map(async p => {
      try {
        return await new VcfFile(p.vcf, p.index, p.path, p.indexPath).open((n, f) => setIntake(`Reading ${p.vcf.name}: ${n.toLocaleString('en-US')} records${f != null ? ` (${Math.round(f * 100)} %)` : ''}…`));
      } catch (e: any) { msgs.push(`VCF not added: ${e?.message || e}`); return null; }
    }));
    const ok = opened.filter((v): v is VcfFile => !!v);
    for (const v of ok) msgs.push(`Variants: ${v.info.name}${v.info.url ? ' (from its URL)' : ''} (${v.info.mode === 'whole' ? `read whole, ${(v.info.records ?? 0).toLocaleString('en-US')} records` : `bgzipped, read by region through its ${v.info.mode === 'csi' ? '.csi' : '.tbi'} index`}; ${v.info.samples.length ? `${v.info.samples.length} sample${v.info.samples.length === 1 ? '' : 's'}: ${v.info.samples.slice(0, 6).join(', ')}${v.info.samples.length > 6 ? '…' : ''}` : 'no sample columns: one track of its sites'}; consequences ${v.info.annotation ? `from its ${v.info.annotation} annotation` : 'computed on the transcripts'})`);
    const next = [...vcfRef.current.filter(v => !ok.some(o => o.info.name === v.info.name)), ...ok];
    vcfRef.current = next; ds.setVcfFiles(next); setVcfInfo(next.map(v => v.info));
    setVcfLoading(false); setIntake(null);
    // a file refused is said where it is seen (the notes are easy to miss), once
    const refused = msgs.filter(m => m.startsWith('VCF not added'));
    if (msgs.length > refused.length) setNotes(n => [...n, ...msgs.filter(m => !refused.includes(m))]);
    if (refused.length) setError(refused.join('\n'));
    return msgs;
  }, [ds]);
  const removeVcf = useCallback((name: string) => {
    const next = vcfRef.current.filter(v => v.info.name !== name);
    vcfRef.current = next; ds.setVcfFiles(next); setVcfInfo(next.map(v => v.info));
  }, [ds]);
  /** Signal files opened (signal.ts) and added; one of the same name replaces the one there. What fails is said, file by file. */
  const addSignals = useCallback(async (items: { file: File; index?: File }[]) => {
    if (!items.length) return;
    setSignalLoading(true);
    const msgs: string[] = [], refused: string[] = [];
    const opened = await Promise.all(items.map(async it => {
      try { return await openSignal(it.file, it.index ?? null); } catch (e: any) { refused.push(`${it.file.name} not added: ${e?.message || e}`); return null; }
    }));
    const ok = opened.filter((x): x is SignalFile => !!x);
    for (const x of ok) msgs.push(`Signal: ${x.info.file} (${x.info.format === 'bigwig' ? 'bigWig' : 'bedGraph'}, ${x.info.mode === 'whole' ? `read whole, ${(x.info.intervals ?? 0).toLocaleString('en-US')} intervals` : x.info.mode === 'tabix' ? 'read by region through its index' : 'read through its index and zoom levels'}): ${x.info.profile.label}`);
    const next = [...signalRef.current.filter(x => !ok.some(o => o.info.file === x.info.file)), ...ok];
    signalRef.current = next; ds.setSignalFiles(next); setSignalInfo(next.map(x => x.info));
    setSignalLoading(false);
    if (msgs.length) setNotes(n => [...n, ...msgs]);
    if (refused.length) setError(refused.join('\n'));
  }, [ds]);
  // an exported page: its signal files are the ones its views carry (listed in the header as on the page that made it)
  useEffect(() => { if (EMBEDDED) setSignalInfo(ds.signalTrackFiles()); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  const removeSignal = useCallback((file: string) => {
    const next = signalRef.current.filter(x => x.info.file !== file);
    signalRef.current = next; ds.setSignalFiles(next); setSignalInfo(next.map(x => x.info));
  }, [ds]);
  /** the screen recorder (Export menu) */
  const recorder = useRef<RecorderHandle>(null);
  const [recording, setRecording] = useState(false);
  /** the SV browser (a rearrangement typed as HGVS or ISCN) and the gene loaders it uses */
  const [svBrowser, setSvBrowser] = useState(!!SV_LINK || PAGE_LINK === 'sv');
  /** the CNV screen's last scan: its patient is on the CNVs page (opened on it when the scan is done); a shortcut in the views bar opens the page on it again (DepthScan.tsx, CnvScanStrip.tsx) */
  const [cnvScan, setCnvScan] = useState<(CnvScan & { fromTab: number | null }) | null>(null);
  /** the viewer's way to a locus (onNavigator), and a locus waiting for the viewer of another tab to mount */
  const navRef = useRef<((l: { chrom: string; start: number; end: number }, pad?: number) => void) | null>(null);
  const pendingNav = useRef<{ l: { chrom: string; start: number; end: number }; pad?: number } | null>(null);
  const onNavigator = useCallback((go: (l: { chrom: string; start: number; end: number }, pad?: number) => void) => {
    navRef.current = go;
    const p = pendingNav.current; if (p) { pendingNav.current = null; go(p.l, p.pad); }
  }, []);
  /** the search the SV browser opens with (a link), and a key to open it afresh when another link comes */
  const [svInit, setSvInit] = useState<{ text: string; build?: GenomeBuild; key: number } | null>(() => (SV_LINK ? { ...SV_LINK, key: 0 } : null));
  // a link pasted in the address bar while the page is open
  useEffect(() => {
    const onHash = () => {
      // #sv or #cgh typed in the address bar: that page opens (the CNVs page on its own, over the viewer)
      const pg = parsePageLink(window.location.hash, window.location.search);
      if (pg === 'sv') { cgh.setOpen(false); setSvBrowser(true); }
      if (pg === 'cgh') { setSvBrowser(false); setSvInit(null); cnvOpenRefPage.current(); }
      const l = parseSvLink(window.location.hash, window.location.search); if (l && (!svInit || l.text !== svInit.text || (l.build ?? '') !== (svInit.build ?? ''))) { setSvInit({ ...l, key: Date.now() }); setSvBrowser(true); } };
    window.addEventListener('hashchange', onHash);
    return () => window.removeEventListener('hashchange', onHash);
  }, [svInit]);
  const svLoaders = useMemo(() => ({
    getTranscripts: ds.getRegionTranscripts ? (c: string, a: number, b: number) => ds.getRegionTranscripts!(c, a, b) : undefined,
    getAnnotations: ds.getGeneAnnotations ? (c: string, a: number, b: number, sy: string[]) => ds.getGeneAnnotations!(c, a, b, sy) : undefined,
    getCytobands: ds.getCytobands ? (c: string) => ds.getCytobands!(c) : undefined,
    getPopulationSvs: ds.getPopulationSvs ? (c: string, a: number, b: number) => ds.getPopulationSvs!(c, a, b) : undefined,
  }), [ds]);

  /** The tabs with the active one's state refreshed from the viewer (label and region follow where the user went). */
  const snapshot = useCallback((tabs: ViewTab[]): ViewTab[] => {
    const st = viewerStateRef.current, id = activeIdRef.current;
    if (!st || id == null) return tabs;
    return tabs.map(v => (v.id === id && st.gene.chrom ? { ...v, state: st, opened: openedOfState(st, v.opened), label: labelOf(openedOfState(st, v.opened), knownVarsRef.current) } : v));
  }, []);
  /** Opens a region in a new tab; the current view folds into its tab. The new viewer keeps the current options (a chosen transcript only for the same gene). */
  /** the options a configuration asked for: what a view starts with when no other view hands it its own */
  const startSettings = useRef<Partial<ViewerSettings> | undefined>(undefined);
  const openNew = useCallback((o: Opened) => {
    const id = tabSeq.current++;
    const prev = viewerStateRef.current, start = prev ? undefined : startSettings.current;
    // the options carried over; the splicing predictions only those of variants in the new view's gene (made for that view's region)
    const studies = prev?.spliceStudies?.filter(x => chromKeyOf(x.chrom) === chromKeyOf(o.chrom) && x.pos >= Math.min(o.start, o.view?.start ?? o.start) && x.pos <= Math.max(o.end, o.view?.end ?? o.end));
    pendingSettingsRef.current = prev ? { ...prev, transcriptId: prev.gene.name === o.geneName ? prev.transcriptId : undefined, spliceStudies: studies?.length ? studies : undefined } : start;
    setViews(tabs => [...snapshot(tabs), { id, label: labelOf(o, knownVarsRef.current), opened: o, state: null, asked: searchKey(o), ...(start ? { settings: start } : {}) }]);
    setActiveId(id);
    setGene(o.mark ? fmtLocus(o.chrom, o.mark.start, o.mark.end) : o.geneName);
  }, [snapshot]);
  /** Reopens a tab with everything as it was left (full snapshot of the options). */
  const activateTab = useCallback((id: number) => {
    if (id === activeIdRef.current) return;
    setViews(tabs => {
      const snap = snapshot(tabs);
      const tab = snap.find(v => v.id === id);
      if (tab) { pendingSettingsRef.current = tab.state ?? tab.settings; setGene(tab.opened.mark ? fmtLocus(tab.opened.chrom, tab.opened.mark.start, tab.opened.mark.end) : tab.opened.geneName); }
      return snap;
    });
    viewerStateRef.current = null;
    setActiveId(id);
  }, [snapshot]);
  const closeTab = useCallback((id: number) => {
    setViews(tabs => {
      const idx = tabs.findIndex(v => v.id === id);
      const rest = tabs.filter(v => v.id !== id);
      if (id === activeIdRef.current) {
        const next = rest[Math.max(0, idx - 1)] ?? null;
        if (next) { pendingSettingsRef.current = next.state ?? next.settings; setGene(next.opened.geneName); }
        viewerStateRef.current = null;
        setActiveId(next?.id ?? null);
      }
      return rest;
    });
  }, []);
  (window as any).__sashimiDs = ds; // for debugging from the console

  /** Reads the annotation files (the page's gene models from then on) and says what each held. */
  const applyAnnotations = useCallback(async (list: AnnotFiles[]) => {
    setAnnotations(list); annotationsRef.current = list;
    if (!list.length) { ds.setAnnotation(null); setAnnotInfo([]); return; }
    setAnnotLoading(true);
    try {
      const { annotation, errors } = await loadAnnotation(list.map(a => ({ file: a.file, index: a.index })), { scan: scanNamesInWorker });
      if (annotationsRef.current !== list) return;   // other files given meanwhile
      // an indexed file's names are read in the background: its chip follows
      annotation.onChange = () => { if (annotationsRef.current === kept) setAnnotInfo(annotation.infos.map(i => ({ ...i, indexed: i.indexed && { ...i.indexed } }))); };
      const kept = list.filter(a => annotation.infos.some(i => i.file === a.file.name));
      setAnnotations(kept); annotationsRef.current = kept;
      ds.setAnnotation(annotation.files.length ? annotation : null);
      await ds.getContigs();
      setAnnotInfo(annotation.infos.map(i => ({ ...i })));
      setNotes(n => [...n,
        ...annotation.infos.map(i => (i.indexed
          ? `Gene models from ${i.file} (${i.format.toUpperCase()}), read through its index ${i.indexed.index}: the genes of a window are read when it is drawn; names to search by are being read in the background.`
          : `Gene models from ${i.file} (${i.format.toUpperCase()}): ${i.genes.toLocaleString('en-US')} gene${i.genes === 1 ? '' : 's'}, ${i.transcripts.toLocaleString('en-US')} transcript${i.transcripts === 1 ? '' : 's'}${i.skipped ? `, ${i.skipped.toLocaleString('en-US')} line${i.skipped === 1 ? '' : 's'} not read` : ''}.${i.notes?.length ? ` ${i.notes.join('; ')}.` : ''}${i.embedded?.length ? ` It carries the bases of ${i.embedded.length === 1 ? i.embedded[0].name : `${i.embedded.length} sequences`} (##FASTA): the reference${fastaRef.current ? ' when no FASTA is given' : ''}.` : ''}`)),
        ...kept.filter(a => !a.index && /\.gz$/i.test(a.file.name) && a.file.size > ANNOT_INDEX_HINT_BYTES).map(a => `${a.file.name} is large and was read whole into memory: bgzipped with its tabix index (sort -k1,1 -k4,4n | bgzip, then tabix -p ${/\.bed/i.test(a.file.name) ? 'bed' : 'gff'}), given together, it is read by region instead.`),
        ...errors.map(e => `Annotation file not read: ${e}`)]);
    } catch (e: any) {
      setError(`Could not read the annotation files: ${e?.message || e}`);
    } finally { setAnnotLoading(false); }
  }, [ds]);
  const removeAnnotation = useCallback((name: string) => { void applyAnnotations(annotationsRef.current.filter(a => a.file.name !== name)); }, [applyAnnotations]);

  /** Samples paired with their index (files of this computer or URLs) join the list and start opening. */
  const admit = useCallback((paired: PairedSample[]) => {
    // a file already loaded is not added again (a session reopening its files while they arrive by another way)
    const have = samplesRef.current;
    const found = paired.filter(s => !have.some(x => !x.embedded && sameSample(x, s)));
    const names = uniqueSampleNames(found, have.map(x => x.name));
    const added: LocalSample[] = found.map((s, i) => ({ id: nextId.current++, ...s, name: names[i], pending: true }));
    for (const s of added) ds.addSample(s);
    if (added.length) { samplesRef.current = [...have, ...added]; setSamples(prev => [...prev, ...added]); }
    // library type from the header (the aligner); the reads of the first gene opened confirm or correct it. The chip pulses until the file is open.
    for (const s of added) {
      const settle = (ev: LibraryEvidence | null) => setSamples(prev => prev.map(x => (x.id === s.id ? { ...x, pending: false, lib: ev && x.lib?.source !== 'user' && (!x.lib || x.lib.source === 'none') ? { ...ev, strand: x.lib?.strand } : x.lib } : x)));
      if (ds.getLibraryType) ds.getLibraryType(s.id).then(settle).catch(() => settle(null));
      else settle(null);
      // the build it was aligned on, from the chromosome lengths in its header
      ds.getAssembly?.(s.id).then(asm => setSamples(prev => prev.map(x => (x.id === s.id ? { ...x, asm } : x)))).catch(() => {});
    }
    return added;
  }, [ds]);

  /** the variant database given (variantDb.ts): read, handed to the data source; the views ask for its variants again */
  const [variantDbSeq, setVariantDbSeq] = useState(0);
  const addVariantDb = useCallback(async (file: File) => {
    // the read's progress, a line of the notes while it runs (put back if the notes were reset meanwhile)
    const reading = `Reading ${file.name}…`;
    let shown = -1;
    const progress = (f: number) => {
      const pc = Math.floor(f * 100);
      if (pc === shown) return;
      shown = pc;
      setNotes(n => [...n.filter(x => !x.startsWith(reading)), `${reading} ${pc}%`]);
    };
    progress(0);
    try {
      const db = await openVariantDb(file, progress);
      const c = db.counts;
      const note = `${file.name}: ${db.variants.length.toLocaleString('en-US')} variants (${Object.entries(c).map(([b, k]) => `${b} ${k!.toLocaleString('en-US')}`).join(', ')}), drawn as a variant track; those of the other build lifted over.`;
      // the variants whose stored bases the genome contradicts, counted in the same note as the windows read meet them
      const bad = (k: number) => ` ${k.toLocaleString('en-US')} of those shown so far store bases the genome does not hold there (wrong build or entry?): drawn on the genome's bases, ringed in red dashes.`;
      ds.setVariantDb(db, k => setNotes(n => n.map(x => (x.startsWith(note) ? note + bad(k) : x))));
      setVariantDbSeq(n => n + 1);
      setNotes(n => [...n.filter(x => !x.startsWith(reading)), note]);
    } catch (e: any) {
      setNotes(n => n.filter(x => !x.startsWith(reading)));
      setError(`${file.name} not read: ${e?.message || e}`);
    }
  }, [ds]);
  /** tables of CNV calls and array files among the files given: read by the CNVs page, which opens on them; the others returned */
  const takeCnvTables = <T extends File | PathedFile>(list: T[]): T[] => {
    const fileOf = (x: File | PathedFile) => (x instanceof File ? x : x.file), cnv = list.filter(x => CNV_TABLE_EXT.test(fileOf(x).name));
    if (cnv.length) { cnvOpenRefPage.current(); void cgh.add(cnv.map(fileOf)); }
    return cnv.length ? list.filter(x => !cnv.includes(x)) : list;
  };
  const addFiles = useCallback((list: FileList | File[] | PathedFile[], opts: { bedFromFolder?: boolean } = {}) => { void (async () => {
    const given = takeCnvTables(Array.from(list as ArrayLike<File | PathedFile>));
    // signal files: bedGraph / bigWig by their names, a .bed (.gz) that is a bedGraph by its content; each with its index
    const fileOf = (x: File | PathedFile) => (x instanceof File ? x : x.file);
    const bedCandidates = given.filter(x => /\.bed(\.gz)?$/i.test(fileOf(x).name));
    const bedGraphs = new Set((await Promise.all(bedCandidates.map(async x => ((await isBedGraph(fileOf(x), fileOf(x).name).catch(() => false)) ? x : null)))).filter(Boolean));
    const signalFiles = given.filter(x => SIGNAL_EXT.test(fileOf(x).name) || BIGWIG_EXT.test(fileOf(x).name) || bedGraphs.has(x));
    const signalNames = new Set(signalFiles.map(x => fileOf(x).name));
    const signalIndexes = given.filter(x => /\.(tbi|csi)$/i.test(fileOf(x).name) && signalNames.has(fileOf(x).name.replace(/\.(tbi|csi)$/i, '')));
    void addSignals(signalFiles.map(x => ({ file: fileOf(x), index: signalIndexes.map(fileOf).find(i => i.name.replace(/\.(tbi|csi)$/i, '') === fileOf(x).name) })));
    // a variant database (SQLite): read whole into memory, its variants drawn as a track of their own
    const dbFiles = given.filter(x => isVariantDb(fileOf(x).name));
    if (dbFiles.length) void addVariantDb(fileOf(dbFiles[dbFiles.length - 1]));
    const files = given.filter(x => !signalFiles.includes(x) && !signalIndexes.includes(x) && !dbFiles.includes(x));
    const { samples: paired, unmatched, fasta: fa, fastaMissing, annotations: annots, annotationIndexes } = pairFiles(files);
    // an index given on its own after its file: the file is read again through it
    for (const x of annotationIndexes) {
      const stem = x.file.name.replace(/\.(tbi|csi)$/i, '');
      const have = annotationsRef.current.find(a => a.file.name === stem && !a.index);
      if (have && !annots.some(a => a.file.name === stem)) annots.push({ ...have, index: x.file, indexPath: x.path });
    }
    const msgs: string[] = [];
    // BED files of a run folder are mostly capture targets: they become gene models only when given on their own
    const folderBeds = opts.bedFromFolder ? [] : annots.filter(a => a.path && /\.bed(\.gz)?$/i.test(a.file.name));
    const newAnnots = annots.filter(a => !folderBeds.includes(a));
    if (folderBeds.length) msgs.push(`${folderBeds.length} BED file${folderBeds.length === 1 ? '' : 's'} of the folder (${folderBeds.slice(0, 3).map(a => a.file.name).join(', ')}${folderBeds.length > 3 ? '…' : ''}) not read as gene models: add ${folderBeds.length === 1 ? 'it' : 'them'} with Files… to use ${folderBeds.length === 1 ? 'it' : 'them'} so.`);
    if (newAnnots.length) {
      const now = annotationsRef.current.filter(a => !newAnnots.some(b => b.file.name === a.file.name));
      void applyAnnotations([...now, ...newAnnots]);
    }
    admit(paired);
    // VCF files (variants): with their .tbi / .csi when given, else read whole when small
    void addVcfs(pairVcfFiles(files.map(x => (x instanceof File ? { file: x } : x))));
    if (unmatched.length) msgs.push(`No index found for ${unmatched.join(', ')} (add the .bai / .crai file together with it)`);
    if (fa) { setFasta(fa); ds.setReference({ build, fasta: fa }); msgs.push(`Reference FASTA: ${fa.fa.name}`); }
    if (fastaMissing) msgs.push(`${fastaMissing} needs its .fai index${fastaMissing.toLowerCase().endsWith('.gz') ? ' and .gzi' : ''}`);
    setNotes(n => [...n.filter(x => x.startsWith('Signal: ')), ...msgs]);
  })(); }, [ds, build, admit, applyAnnotations, addVcfs, addSignals, addVariantDb]);

  /**
   * Alignment files at URLs (remote.ts), each with its index URL and sample name when given; without an index URL the
   * index is looked for beside the file (x.bam.bai, x.bai; x.cram.crai, x.crai). Each URL is checked (Range support,
   * CORS, size) before the sample is added; what fails is said, file by file.
   */
  const addUrlItems = useCallback(async (all: LinkFile[]): Promise<{ added: number; msgs: string[]; failed: LinkFile[]; /** the samples added, in the order given */ samples: LocalSample[] }> => {
    if (!all.length) return { added: 0, msgs: [], failed: [], samples: [] };
    setIntake(`Checking ${all.length === 1 ? 'the URL' : `${all.length} URLs`}…`);
    // VCF files (variants): with their index beside them (x.vcf.gz.tbi, .csi) or after their URL; a plain or small one without
    const isVcf = (it: LinkFile) => (it.format ? it.format === 'vcf' : VCF_EXT.test(it.url.replace(/[?#].*$/, '')));
    /** a file whose URL has no extension (`/files/1234`), named after what it was said to be */
    const named = (f: RemoteSource, it: LinkFile): RemoteSource => (it.format && !(it.format === 'vcf' ? VCF_EXT : ALIGN_EXT).test(f.name) ? { ...f, name: `${it.name || f.name}.${it.format}` } : f);
    const vcfItems = all.filter(isVcf), items = all.filter(it => !isVcf(it));
    const vcfFailed: LinkFile[] = [], vcfMsgs: string[] = [];
    let vcfAdded = 0;
    if (vcfItems.length) {
      const pairs = await Promise.all(vcfItems.map(async it => {
        try {
          let file = named(await probeUrl(it.url), it);
          // two files of one name (a caller writes variants.vcf.gz in each sample's folder) are told apart by their folder
          if (vcfItems.some(o => o !== it && urlFileName(o.url) === urlFileName(it.url) && o.url !== it.url)) file = { ...file, name: `${new URL(file.url).pathname.split('/').slice(-2, -1)[0] || 'root'}/${file.name}` };
          const gz = /\.(gz|bgz)$/i.test(file.name);
          const index = it.index ? await probeUrl(it.index) : gz ? await findIndexUrl(file, ['.tbi', '.csi'], /\.vcf\.(gz|bgz)$/i) : null;
          return { vcf: file as SampleFile, index: (index ?? undefined) as SampleFile | undefined };
        } catch (e: any) { vcfFailed.push(it); vcfMsgs.push(e?.message || String(e)); return null; }
      }));
      const ok = pairs.filter((x): x is { vcf: SampleFile; index: SampleFile | undefined } => !!x);
      const res = await addVcfs(ok);
      const notAdded = res.filter(m => m.startsWith('VCF not added'));
      vcfAdded = ok.length - notAdded.length; vcfMsgs.push(...notAdded);
      vcfItems.forEach((it, i) => { if (pairs[i] && notAdded.some(m => m.includes(pairs[i]!.vcf.name)) && !vcfFailed.includes(it)) vcfFailed.push(it); });
    }
    if (!items.length) { setIntake(null); if (vcfMsgs.length) setNotes(n => [...n, ...vcfMsgs]); return { added: vcfAdded, msgs: vcfMsgs, failed: vcfFailed, samples: [] }; }
    try {
      // checked side by side, added in the order given (the first is the primary sample)
      const results = await Promise.all(items.map(async (it): Promise<PairedSample | Error> => {
        try {
          const file = named(await probeUrl(it.url), it);
          const k = fileKindOf(file.name);
          const align = ALIGN_EXT.exec(file.name);
          if (!k && !align) throw new Error(`${file.name}: not a BAM or CRAM file${kindExtensions().length ? ` (nor ${kindExtensions().join(', ')})` : ''}`);
          const ext = k ? k.extensions.find(e => file.name.toLowerCase().endsWith(e))! : align![0];
          const stem = file.name.slice(0, file.name.length - ext.length);
          const kind: SampleKind = k ? k.id : ext.toLowerCase() === '.cram' ? 'cram' : 'bam';
          const suffixes = k ? k.index : [kind === 'cram' ? '.crai' : '.bai'];
          const index = it.index ? await probeUrl(it.index)
            : !suffixes ? file   // a registered kind that indexes itself
            : await findIndexUrl(file, suffixes, new RegExp(`${ext.replace('.', '\\.')}$`, 'i'));
          if (!index) throw new Error(`${file.name}: no index found beside it (${suffixes!.map(x => `${file.name}${x}`).join(', ')} or ${suffixes!.map(x => `${stem}${x}`).join(', ')}): give its URL after the file's`);
          return { name: it.name || stem, kind, file, index };
        } catch (e: any) { return e instanceof Error ? e : new Error(String(e)); }
      }));
      const paired = results.filter((r): r is PairedSample => !(r instanceof Error));
      const msgs = results.filter((r): r is Error => r instanceof Error).map(e => e.message);
      const failed = items.filter((_, i) => results[i] instanceof Error);
      const added = admit(paired);
      const again = paired.length - added.length;
      if (again) msgs.push(`${again === 1 ? 'One URL is' : `${again} URLs are`} already in the list`);
      msgs.push(...vcfMsgs);
      setNotes(n => [...msgs, ...n.filter(x => x.startsWith('Variants: '))]);
      return { added: added.length + vcfAdded, msgs, failed: [...failed, ...vcfFailed], samples: added };
    } finally { setIntake(null); }
  }, [admit, addVcfs]);
  /** The lines of the "From URL…" box: a file URL, then its index URL when it is not beside the file. */
  const addUrls = useCallback(async (text: string): Promise<{ added: number; msgs: string[]; failed: string[] }> => {
    const items = text.split(/\n/).map(l => l.trim()).filter(l => l && !l.startsWith('#')).map(l => { const [url, index] = l.split(/\s+/); return { url, index }; });
    const r = await addUrlItems(items);
    return { ...r, failed: r.failed.map(f => (f.index ? `${f.url} ${f.index}` : f.url)) };
  }, [addUrlItems]);

  /** A folder given through the Chromium picker or the folder input, or dropped: its files carry relative paths. */
  const addFolder = useCallback((name: string | null, handle: FSDirHandle | null, files: PathedFile[]) => {
    if (name) { setRunFolder({ name, handle }); if (handle) rememberFolder(name, handle); }
    addFiles(files);
  }, [addFiles]);
  /** The browser's folder dialog speaks of "uploading": say what really happens, at the moment the dialog opens. */
  const UPLOAD_NOTE = 'If the browser asks to "upload" the folder, that is the browser\'s own wording: nothing is sent anywhere. The page only lists the files and reads them on this computer.';
  const openFolderInput = useCallback(() => { setNotes([UPLOAD_NOTE]); folderInputRef.current?.click(); }, []);
  const chooseFolder = useCallback(async () => {
    if (!hasFileSystemAccess()) { openFolderInput(); return; }
    let h: FSDirHandle;
    try { h = await pickFolder(); } catch (e: any) {
      if (e?.name === 'AbortError') return;
      // the picker is refused in some contexts (a page opened from disk, an iframe): the plain folder input still works
      openFolderInput();
      return;
    }
    setIntake(`Listing the folder ${h.name}…`);
    setNotes([`Reading ${h.name}…`]);
    try {
      const failed: string[] = [];
      const files = await filesInFolder(h, failed);
      addFolder(h.name, h, files);
      if (failed.length) { const note = unreadableNote(h.name, failed); if (files.length) setNotes(n => [...n, note]); else setError(note); }
      if (files.length >= FOLDER_MAX_FILES) setNotes(n => [...n, `Only the first ${FOLDER_MAX_FILES.toLocaleString('en-US')} alignment files of ${h!.name} were listed: choose the folder holding the BAMs themselves (or a run folder) to see them all.`]);
    }
    catch (e: any) { setError(`Could not list the folder ${h.name}: ${e.message}`); }
    finally { setIntake(null); }
  }, [addFolder, openFolderInput]);
  const chooseFiles = useCallback(async () => {
    if (typeof (window as any).showOpenFilePicker !== 'function') { fileInputRef.current?.click(); return; }
    try {
      const picked = await pickFiles();
      addFiles(picked.map(p => p.file));
    } catch (e: any) { if (e?.name !== 'AbortError') setError(`Could not open the files: ${e.message}`); }
  }, [addFiles]);
  const folderInputRef = useRef<HTMLInputElement>(null);
  const fileInputRef = useRef<HTMLInputElement>(null);
  const onFolderInput = useCallback((list: FileList) => {
    setIntake(`Listing ${list.length.toLocaleString('en-US')} file${list.length === 1 ? '' : 's'}…`);
    try { const { folder, files } = filesFromFolderInput(list); addFolder(folder, null, files); } finally { setIntake(null); }
  }, [addFolder]);
  const onDropFiles = useCallback(async (dt: DataTransfer) => {
    setIntake('Reading what was dropped…');
    try {
      const { folder, folderHandle, files, others: rest, unreadable } = await filesFromDrop(dt);
      const others = takeCnvTables(rest), cnvTaken = others.length < rest.length;
      if (folder) addFolder(folder, folderHandle, files); else if (files.length) addFiles(files);
      if (unreadable.length) {
        const note = unreadableNote(folder ?? 'the drop', unreadable);
        if (files.length) setNotes(n => [...n, note]); else setError(note);
      }
      if (files.length >= FOLDER_MAX_FILES) setNotes(n => [...n, `Only the first ${FOLDER_MAX_FILES.toLocaleString('en-US')} alignment files of the drop were listed: drop the folder holding the BAMs themselves (or a run folder) to see them all.`]);
      const session = others.find(f => /\.json$/i.test(f.name));
      if (session) void loadSessionRef.current?.(session);
      else if (!files.length && !folder && others.length && !cnvTaken) setNotes([`Nothing usable in the drop (${others.map(f => f.name).join(', ')}): expected BAM/CRAM files with their index, a FASTA, gene models (GFF3/GTF/BED), a VCF, a signal track (bedGraph, bigWig), a folder, or a session .json.`]);
    } catch (e: any) { setError(`Could not read the drop: ${e.message}`); }
    finally { setIntake(null); }
  }, [addFolder, addFiles]);
  /** loadSession is defined below (it depends on the samples); the drop handler reaches it through a ref. */
  const loadSessionRef = useRef<((file: File) => Promise<void>) | null>(null);

  const renameSample = useCallback((id: number, raw: string) => {
    const typed = raw.trim();
    setRenaming(null);
    if (!typed) return;
    // a name another sample has would merge the two in sessions and exports: numbered
    const name = uniqueSampleNames([{ name: typed }], samplesRef.current.filter(s => s.id !== id).map(s => s.name))[0];
    ds.renameSample(id, name);
    setSamples(prev => prev.map(s => (s.id === id ? { ...s, name } : s)));
  }, [ds]);
  const sampleNames = useMemo(() => Object.fromEntries(samples.map(s => [s.id, s.name])) as Record<number, string>, [samples]);
  const sampleTypes = useMemo(() => Object.fromEntries(samples.map(s => [s.id, s.lib?.type ?? 'unknown'])) as Record<number, LibraryType>, [samples]);
  /** Evidence from the reads of a window: decisive fractions settle the type unless the user chose it; the header only breaks ties. */
  const onLibraryEvidence = useCallback((sid: number, ev: { reads: number; fraction: number; multiExon: boolean }) => {
    if (ev.reads < 200 || !ev.multiExon) return;
    const type: LibraryType | null = ev.fraction >= 0.02 ? 'rna' : ev.fraction < 0.002 ? 'dna' : null;
    if (!type) return;
    const note = `${(ev.fraction * 100).toFixed(ev.fraction < 0.01 ? 2 : 1)} % of ${ev.reads.toLocaleString('en-US')} reads spliced`;
    // unchanged samples keep the same array: a new one re-derives the sample types, which the viewer reacts to
    setSamples(prev => {
      const next: LocalSample[] = prev.map(s => (s.id === sid && s.lib?.source !== 'user' && (s.lib?.type !== type || s.lib.source !== 'reads') ? { ...s, lib: { type, source: 'reads', note, strand: s.lib?.strand } } : s));
      return next.some((s, i) => s !== prev[i]) ? next : prev;
    });
  }, []);
  /** The user decides the type of a sample (a click on its badge): RNA ↔ DNA, an undetermined sample becomes RNA. */
  const cycleLibrary = useCallback((sid: number) => setSamples(prev => prev.map(s => {
    if (s.id !== sid) return s;
    const type: LibraryType = s.lib?.type === 'rna' ? 'dna' : 'rna';
    return { ...s, lib: { type, source: 'user', note: 'chosen by the user', strand: s.lib?.strand } };
  })), []);
  /** Library orientation of each sample, for the viewer's Strands option. */
  const sampleStrands = useMemo(() => Object.fromEntries(samples.map(s => [s.id, s.lib?.strand?.call])) as Record<number, LibraryStrand | undefined>, [samples]);
  /**
   * Evidence from the spliced reads of a gene's own introns: the share on the gene's strand under the reverse (dUTP)
   * rule. ≥ 90 % is a reverse library, ≤ 10 % a forward one, anything between unstranded (as RSeQC's infer_experiment
   * reads it). The call made on the most reads stands, unless the user chose one.
   */
  const onStrandEvidence = useCallback((sid: number, ev: { fraction: number; reads: number }) => {
    if (ev.reads < STRAND_MIN_READS) return;
    const call: LibraryStrand = ev.fraction >= 0.9 ? 'reverse' : ev.fraction <= 0.1 ? 'forward' : 'unstranded';
    setSamples(prev => {
      const next: LocalSample[] = prev.map(s => {
        const old = s.lib?.strand;
        if (s.id !== sid || old?.source === 'user' || (old && (old.reads ?? 0) >= ev.reads)) return s;
        const lib: LibraryEvidence = s.lib ?? { type: 'unknown', source: 'none', note: '' };
        return { ...s, lib: { ...lib, strand: { call, source: 'reads', fraction: ev.fraction, reads: ev.reads } } };
      });
      return next.some((s, i) => s !== prev[i]) ? next : prev;
    });
  }, []);
  /** The user sets the orientation (a click on the strand badge): reverse → forward → unstranded → reverse. */
  const cycleStrand = useCallback((sid: number) => setSamples(prev => prev.map(s => {
    if (s.id !== sid) return s;
    const call: LibraryStrand = s.lib?.strand?.call === 'reverse' ? 'forward' : s.lib?.strand?.call === 'forward' ? 'unstranded' : 'reverse';
    const lib: LibraryEvidence = s.lib ?? { type: 'unknown', source: 'none', note: '' };
    return { ...s, lib: { ...lib, strand: { call, source: 'user' } } };
  })), []);
  const libBadge = (lib: LibraryEvidence | undefined) => (lib?.type === 'rna' ? 'RNA' : lib?.type === 'dna' ? 'DNA' : '?');

  /** RNA-seq samples linked as the conditions of one analysis (dragged onto each other in the header's sample list) */
  const [links, setLinks] = useState<SampleLink[]>([]);
  const removeSample = useCallback((id: number) => { ds.removeSample(id); setSamples(prev => prev.filter(s => s.id !== id)); setLinks(prev => unlinkSample(prev, id)); }, [ds]);
  const renameCondition = useCallback((sid: number, text: string) => setLinks(prev => prev.map(l => {
    if (!l.sampleIds.includes(sid)) return l;
    const name = samplesRef.current.find(x => x.id === sid)?.name, { [String(sid)]: _, ...rest } = l.labels ?? {};
    const labels = text.trim() && text.trim() !== name ? { ...rest, [String(sid)]: text.trim() } : rest;
    return { sampleIds: l.sampleIds, ...(Object.keys(labels).length ? { labels } : {}) };
  })), []);

  /** Sets the variants of interest: the data source serves them for every sample and the viewer fetches them again. */
  const setKnown = useCallback((list: KnownVariant[]) => { ds.knownVariants = list; knownSeq.current++; setKnownVars(list); }, [ds]);
  const [knownBusy, setKnownBusy] = useState(false);
  /** the filter of the known variants' list (shown past 8 of them) */
  const [knownFilter, setKnownFilter] = useState('');
  /** the reference bases for the resolver (variantResolve.ts) */
  /** the context of the variant resolver (knownText.ts): the data source, the build, new ids */
  const knownCtx = useMemo(() => ({ ds, build, nextId: () => `user${nextKnownId.current++}` }), [ds, build]);
  const alignKnown = useCallback((v: KnownVariant, text?: string) => alignKnownIn(knownCtx, v, text), [knownCtx]);
  const knownOfText = useCallback((text: string, label: string) => knownOfTextIn(knownCtx, text, label), [knownCtx]);
  /**
   * Known variants a session or a link brought (placed from their text, without the reference): drawn where a normalised
   * VCF and ClinVar put them once the reference answers (alignKnown), unless the list changed meanwhile.
   */
  const realignKnown = useCallback((list: KnownVariant[]) => {
    if (!list.some(v => v.vcf || /g\./i.test(v.hgvsg ?? v.text))) return;
    // one whose bases or build the reference contradicts stays where its text puts it, with the reason shown
    void Promise.all(list.map(v => alignKnown(v).then(r => ('error' in r ? { ...v, warning: r.error } : r)).catch(() => v))).then(out => {
      if (ds.knownVariants === list && out.some((v, i) => v !== list[i])) setKnown(out);
    });
  }, [alignKnown, ds, setKnown]);
  // beside a configuration, once its build is set (applyConfig)
  const realignRef = useRef(realignKnown); realignRef.current = realignKnown;
  useEffect(() => { if (LINK && !CONFIG_LINK && !EMBEDDED) realignKnown(ds.knownVariants); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  const addKnown = useCallback(async () => {
    const text = knownLocus.trim();
    if (!text) return;
    setKnownBusy(true); setKnownError(null);
    const v = await knownOfText(text, knownLabel);
    setKnownBusy(false);
    if ('error' in v) { setKnownError(v.error); return; }
    setKnown([...ds.knownVariants, v]);
    setKnownLocus(''); setKnownLabel('');
  }, [knownLocus, knownLabel, ds, knownOfText, setKnown]);
  /**
   * A variant created in the viewer on the reference bases (a VCF allele): added to the known variants as one typed as
   * a VCF-like line; on a contig no human build names, as it is.
   */
  const addKnownAllele = useCallback(async (a: { chrom: string; pos: number; ref: string; alt: string; label: string }): Promise<string | null> => {
    const text = `${a.chrom}-${a.pos}-${a.ref}-${a.alt}`;
    let v = await knownOfText(text, a.label);
    if ('error' in v) {
      const isSnv = a.ref.length === 1 && a.alt.length === 1, start = isSnv ? a.pos - 1 : a.pos;
      v = { id: `user${nextKnownId.current++}`, kind: kindOfVcfAllele(a.ref, a.alt), chrom: a.chrom, start, end: Math.max(start + 1, a.pos - 1 + a.ref.length),
        label: a.label, text, source: 'indication', build: null, vcf: { pos: a.pos, ref: a.ref, alt: a.alt } };
    }
    const same = (x: KnownVariant['vcf'], y: KnownVariant['vcf']) => !!x && !!y && x.pos === y.pos && x.ref === y.ref && x.alt === y.alt;
    // the same allele drawn elsewhere in a repeat is the same variant: compared left-aligned
    if (ds.knownVariants.some(k => k.chrom === v.chrom && same(k.vcf, v.vcf))) return 'already among the known variants';
    setKnown([...ds.knownVariants, v]);
    return null;
  }, [ds, knownOfText, setKnown]);
  /**
   * Variants of interest removed: a view pinned on one of them keeps its gene, the variant's locus unpinned (its label,
   * the viewer shown and the other pages' back controls follow).
   */
  const forgetKnown = useCallback((keep: KnownVariant[]) => {
    const gone = knownVars.filter(v => !keep.includes(v)), key = (c: string) => c.replace(/^chr/i, '').toUpperCase();
    const pinned = (o: Opened) => !!o.mark && gone.some(v => key(v.chrom) === key(o.chrom) && v.start < o.mark!.end && v.end >= o.mark!.start);
    setKnown(keep);
    setViews(tabs => tabs.map(t0 => {
      // the view shown as it is now; the others as left (an unpinned view is not remounted)
      const t = t0.id === activeIdRef.current ? snapshot([t0])[0] : t0;
      if (!pinned(t.opened)) return t0;
      const opened = { ...t.opened, mark: null };
      // the viewer shown mounts again on its window and options, without the mark
      if (t.id === activeIdRef.current) { pendingSettingsRef.current = t.state ?? undefined; setGene(opened.geneName); }
      return { ...t, opened, label: labelOf(opened, knownVarsRef.current), state: t.state && { ...t.state, mark: null } };
    }));
  }, [knownVars, setKnown, snapshot]);
  const removeKnown = useCallback((id: string) => forgetKnown(knownVars.filter(v => v.id !== id)), [knownVars, forgetKnown]);
  /** the viewer's Clear: every view and variant of interest forgotten, the search box emptied; the files stay (the other apps read them) */
  const clearViewer = () => { setKnown([]); setViews([]); setActiveId(null); viewerStateRef.current = null; pendingSettingsRef.current = undefined; setGene(''); setError(null); };
  /** what the other pages' back controls name: the view shown now (its gene, and the locus pinned), else the viewer */
  const backLabel = (tab: number | null = activeIdRef.current) => {
    const st = tab === activeIdRef.current ? viewerStateRef.current : null;
    return st?.gene.chrom ? labelOf(openedOfState(st), knownVarsRef.current) : viewsRef.current.find(v => v.id === tab)?.label ?? 'Sashimi viewer';
  };

  const changeBuild = (b: Assembly) => { setBuild(b); ds.setReference({ build: b, fasta: fastaRef.current }); if (liftTo === b || !isHumanBuild(b)) setLiftTo(null); };
  /** The files whose header says another build than the page's, and the build they share when they agree (a custom genome: none asked). */
  const asmOther = build === 'custom' ? [] : samples.filter(s => s.asm && (s.asm.build ? s.asm.build !== build : !!s.asm.other));
  /** the signal files on another build than the page's (a bigWig's lengths, a track line's db=): drawn at the wrong places */
  const sigOther = EMBEDDED ? [] : signalInfo.filter(f => signalBuildMismatch(f, build));
  const filesBuild = (() => { const b = new Set(samples.map(s => s.asm?.build).filter(Boolean)); return b.size === 1 ? [...b][0] as GenomeBuild : null; })();
  // The first file that tells its build sets the page's, while nothing is open and the build was not chosen by hand
  useEffect(() => {
    if (buildChosen.current || views.length || !filesBuild || filesBuild === build) return;
    buildChosen.current = true;
    changeBuild(filesBuild);
    const s = samples.find(x => x.asm?.build === filesBuild);
    setNotes(n => [...n, `Genome build set to ${filesBuild} from the files' headers${s ? ` (${s.name}: ${s.asm!.note})` : ''}.`]);
  }, [filesBuild]); // eslint-disable-line react-hooks/exhaustive-deps
  // The reference's contigs (FASTA index, else the samples' headers) are read again when the files or the build change:
  // a custom genome's locus box reads their names, the annotation's contigs are matched to them. A genome no human
  // build matches sets Custom, while the build was not chosen by hand and nothing is open.
  const sampleKey = samples.map(s => `${s.id}:${s.asm === undefined ? '?' : s.asm?.build ?? s.asm?.other ?? '-'}`).join(',');
  useEffect(() => {
    let off = false;
    void ds.getContigs().then(contigs => {
      if (off) return;
      if (ds.annotation) setAnnotInfo(ds.annotation.infos.map(i => ({ ...i })));
      if (buildChosen.current || views.length || build === 'custom' || !contigs.length) return;
      // the samples' headers first (a FASTA may hold a few human sequences, cut short): decided once each has been read,
      // and a human build named by any of them keeps the page human
      if (samples.some(s => s.asm === undefined || s.asm?.build || s.asm?.other)) return;
      const call = assemblyOfHeader('', contigs);
      if (call?.build || call?.other) return;
      // a stretch cut from a human build (chr1 of 40 kb keeps its coordinates) stays human, Custom one click away: every
      // sequence named as a human one, none a whole chromosome. Another genome has other names (chr2L, chrI, contig_1)
      // or whole chromosomes of other lengths (a mouse's chr1 of 195 Mb).
      const HUMAN_NAME = /^(chr)?(([1-9]|1\d|2[0-2]|X|Y|M|MT)(_\w+)?|Un_\w+|EBV)$/i;
      const PRIMARY = /^(chr)?([1-9]|1\d|2[0-2]|X|Y)$/i;
      if (contigs.every(c => HUMAN_NAME.test(c.name)) && !contigs.some(c => PRIMARY.test(c.name) && c.length > 10_000_000)) return;
      // not chosen by hand: a file whose header names a human build added later still sets it
      changeBuild('custom');
      const own = !fasta ? ds.annotation?.infos.find(i => i.embedded?.length) : undefined;
      const where = fasta ? `the FASTA ${fasta.fa.name}` : own ? `the ##FASTA section of ${own.file}` : "the files' headers";
      setNotes(n => [...n, `Genome set to Custom: the sequences of ${where} (${contigs.slice(0, 3).map(c => c.name).join(', ')}${contigs.length > 3 ? `… ${contigs.length.toLocaleString('en-US')} in all` : ''}) are of no human build the page knows. Gene models come from your GFF3 / GTF / BED files; the annotations of the human genome are off.`]);
    }).catch(() => { /* unreadable index or header: nothing decided */ });
    return () => { off = true; };
  }, [ds, fasta, build, sampleKey, annotInfo.map(i => i.file).join('|')]); // eslint-disable-line react-hooks/exhaustive-deps
  /** The build switch: straight away while no view is open, else the choice is asked (keep the views and add the other coordinates, or switch everything). */
  const requestBuild = (b: Assembly) => {
    if (b === build) return;
    // to or from a custom genome there is no liftover: the views keep their coordinates
    if (!views.length || !isHumanBuild(b) || !isHumanBuild(build)) { buildChosen.current = true; changeBuild(b); return; }
    setBuildAsk(b);
  };
  /** The views keep their build; `b`'s coordinates are drawn over the ruler. */
  const liftFrom = humanBuild(build);
  const liftover = useMemo(() => (liftTo && liftFrom && liftTo !== liftFrom ? {
    from: liftFrom, to: liftTo,
    segments: (chrom: string, start: number, end: number, signal: AbortSignal) => liftSegments(liftFrom, liftTo, chrom, start, end, signal),
    onRemove: () => setLiftTo(null),
  } : null), [build, liftTo]);
  /**
   * Everything moves to build `b`: each open view is lifted to its coordinates there (its gene, window and searched
   * locus, Ensembl's assembly map) and reopened with its options; a view that cannot be lifted reopens on its gene by
   * name. For files aligned on `b` (a page whose build was wrong).
   */
  const switchAnnotation = useCallback(async (b: GenomeBuild) => {
    const from = humanBuild(build);
    if (!from) { changeBuild(b); return; }
    setBuildAsk(null); setBusy(true); setError(null);
    const tabs = snapshot(views);
    const failed: string[] = [];
    const moved = await Promise.all(tabs.map(async (t): Promise<ViewTab> => {
      const st = stateOfTab(t);
      const { name, chrom } = st.gene;
      const lo = Math.min(st.gene.start, st.view.start, st.mark?.start ?? Infinity), hi = Math.max(st.gene.end, st.view.end, st.mark?.end ?? -Infinity);
      const keep = { ...st, gene: { ...st.gene, id: undefined } };
      try {
        const segs = await liftSegments(from, b, chrom, lo, hi);
        const g = liftRange(segs, st.gene.start, st.gene.end), v = liftRange(segs, st.view.start, st.view.end), m = st.mark ? liftRange(segs, st.mark.start, st.mark.end) : null;
        if (!g || !v) throw new Error('no counterpart');
        const o: Opened = { geneName: name, chrom: g.chrom, start: g.start, end: g.end, view: { start: v.start, end: v.end }, mark: m ? { start: m.start, end: m.end } : null, reads: t.opened.reads };
        return { id: t.id, label: labelOf(o, knownVarsRef.current), opened: o, state: null, settings: keep };
      } catch {
        failed.push(name);
        const o: Opened = { geneName: name, chrom, start: st.gene.start, end: st.gene.end, mark: null };
        return { id: t.id, label: labelOf(o, knownVarsRef.current), opened: o, state: null, settings: keep };
      }
    }));
    viewerStateRef.current = null;
    pendingSettingsRef.current = moved.find(t => t.id === activeIdRef.current)?.settings;
    setViews(moved);
    buildChosen.current = true;
    setLiftTo(null);
    changeBuild(b);
    setBusy(false);
    setNotes([`Views moved to ${b}: their windows lifted from ${from} by Ensembl's assembly map.${failed.length ? ` ${failed.join(', ')} could not be lifted (offline, or no counterpart): reopened on the gene.` : ''}`]);
  }, [build, views, snapshot]); // eslint-disable-line react-hooks/exhaustive-deps

  /** Open the window a deep link asked for: the gene at the locus (coding first), else the `gene` parameter, with the variant pinned. */
  const openLink = useCallback(async () => {
    if (!LINK) return;
    setBusy(true); setError(null);
    try {
      const { view, mark } = LINK;
      const genes = await ds.getRegionGenes(view.chrom, view.start, view.end);
      const ov = (g: { start: number; end: number }) => Math.min(g.end, view.end) - Math.max(g.start, view.start);
      let best = [...genes].sort((a, b) => Number(b.biotype === 'protein_coding') - Number(a.biotype === 'protein_coding') || ov(b) - ov(a))[0];
      if (!best && LINK.gene) {
        const t = await ds.getTranscript(LINK.gene, LINK.gene.toUpperCase().startsWith('ENSG') ? LINK.gene : undefined);
        best = { gene_name: t.gene_name, start: t.start, end: t.end } as any;
      }
      if (!best) throw new Error(`no RefSeq gene at ${view.chrom}:${view.start.toLocaleString('en-US')}-${view.end.toLocaleString('en-US')} (add gene=SYMBOL to the link)`);
      openNew({ geneName: best.gene_name, chrom: view.chrom, start: best.start, end: best.end, view: { start: view.start, end: view.end }, mark: { start: mark.start, end: mark.end }, reads: LINK.reads });
    } catch (e: any) {
      setError(`Could not open the linked locus: ${e.message}. Check the genome build (${LINK.build}) and that api.genome.ucsc.edu (or rest.ensembl.org) is reachable.`);
    }
    setBusy(false);
  }, [ds, openNew]);

  // A link opens the browser right away; files added afterwards become tracks
  const autoOpened = useRef(false);
  useEffect(() => {
    if (LINK && !CONFIG_LINK && !autoOpened.current) { autoOpened.current = true; openLink(); }
  }, [openLink]);

  /**
   * The files a link names: opened at once from the page's own server; from another server only once the user agrees,
   * since a link could otherwise show that server's data as theirs. The question names the servers.
   */
  const [linkAsk, setLinkAsk] = useState<{ files: LinkFile[]; hosts: string[]; /** the files from those servers */ foreign: LinkFile[]; /** what asks, when not a link */ by?: 'session' | 'configuration'; /** told the answer; without it, the files are opened on a yes */ answer?: (open: boolean) => void } | null>(null);
  const linkFilesTaken = useRef(false);
  useEffect(() => {
    if (EMBEDDED || CONFIG_LINK || !LINK_FILES.length || linkFilesTaken.current) return;
    linkFilesTaken.current = true;
    const { hosts, foreign } = strangers(LINK_FILES, [pageOrigin]);
    if (hosts.length) setLinkAsk({ files: LINK_FILES, hosts, foreign });
    else void addUrlItems(LINK_FILES);
  }, [addUrlItems]);

  /**
   * A search's result: its tab when one was opened for the same gene (or the same locus) already, switched to rather than
   * opened twice (Enter pressed again, a suggestion clicked after Enter, the gene searched again later); a new tab
   * otherwise, or always with Shift (Shift+Enter, Shift+click on Open): a second view of the gene on purpose.
   */
  const openSearched = useCallback((o: Opened, force: boolean) => {
    const k = searchKey(o);
    // the gene each tab shows now (the active one as its viewer last reported): a tab moved to another gene is not this search's
    const geneNow = (v: ViewTab) => (v.id === activeIdRef.current && viewerStateRef.current?.gene.chrom ? viewerStateRef.current.gene.name : v.opened.geneName);
    const have = force ? undefined : views.find(v => (v.asked ?? searchKey(v.opened)) === k && geneNow(v).toUpperCase() === o.geneName.toUpperCase());
    if (!have) { openNew(o); return; }
    const what = o.mark ? fmtLocus(o.chrom, o.mark.start, o.mark.end) : o.geneName;
    if (have.id === activeIdRef.current) setNotes([`${what} is the view shown already. Shift + Enter opens a second view of it.`]);
    else { activateTab(have.id); setNotes([`${what} has a view already: switched to it (${have.label}). Shift + Enter opens a second one.`]); }
  }, [views, openNew, activateTab]);
  /** The search running: its text (the same asked again while it runs is not run twice) and its number (a later search supersedes it). */
  const searching = useRef<{ q: string; seq: number } | null>(null);
  const searchSeq = useRef(0);
  /** Shift held on the Enter or the click that submitted the search: a new view even when one shows that gene */
  const forceNewView = useRef(false);

  /**
   * A gene typed in the box: as soon as UCSC's search places it, the alignments of the samples its view will show (those
   * the active view shows, else the first sample) are read over its default view (warmCoverage), while its transcript
   * models are still on their way; the viewer mounted for it then finds them counted. With the counts that view will ask
   * for: structural evidence by library type, the strand split, secondary alignments, the read length.
   */
  const readAhead = useCallback((l: { chrom: string; start: number; end: number }) => {
    if (!ds.warmCoverage) return;
    const st = viewerStateRef.current;
    const ids = st?.shownSamples?.length ? st.shownSamples : samples[0] ? [samples[0].id] : [];
    const [a, b] = defaultGeneView(l.start, l.end);
    for (const sid of ids) {
      if (!samples.some(x => x.id === sid)) continue;
      void ds.warmCoverage(sid, l.chrom, a, b, { structural: sampleTypes[sid] === 'rna' ? 'rna' : true, secondary: !!st?.secondary,
        strands: splitsStrands(!!st?.strands, sampleTypes[sid], sampleStrands[sid]), minReadLength: st?.minReadLength || undefined });
    }
  }, [ds, samples, sampleTypes, sampleStrands]);
  /** Opens the gene or locus typed in the search box, or `asked` (a known variant's locus from its list); `plain`: an interval is the window, not a stretch to point at */
  const open = useCallback(async (asked?: string, plain = false) => {
    const q = (asked ?? gene).trim();
    const force = forceNewView.current;
    forceNewView.current = false;
    if (!q) return;
    if (searching.current && searching.current.q.toUpperCase() === q.toUpperCase()) return;
    if (LINK && q === LINK_TEXT) return openLink();
    // c. positions and exon numbers are read on the transcript of a view: this box opens genes, so
    // it says where they work rather than sending them to a gene lookup that cannot resolve them
    if (parseCdna(q) || parseExonQuery(q)) {
      setError(`"${q}" moves the view on its transcript: type it in the search box inside the view (next to the gene name), not here.`);
      return;
    }
    setBusy(true); setError(null);
    const seq = ++searchSeq.current;
    searching.current = { q, seq };
    const latest = () => searchSeq.current === seq;
    try {
      const locus = parseLocus(q, ds.contigs?.());
      if (locus) {
        // coordinates: open the gene at the locus (coding first, largest overlap) and show the locus itself
        const genes = await ds.getRegionGenes(locus.chrom, locus.start, locus.end).catch(e => { if (isHumanBuild(build) && !/failed to fetch|networkerror|load failed/i.test(String(e?.message))) throw e; return []; }); // offline: the region opens without genes
        const ov = (g: { start: number; end: number }) => Math.min(g.end, locus.end) - Math.max(g.start, locus.start);
        const best = [...genes].sort((a, b) => Number(b.biotype === 'protein_coding') - Number(a.biotype === 'protein_coding') || ov(b) - ov(a))[0];
        if (!latest()) return;
        const point = locus.start === locus.end;
        // a whole contig typed by its name: its first megabase-or-two shown, nothing marked
        const whole = !point && !/:/.test(q) ? Math.min(locus.end, locus.start + GENELESS_MAX_BP - 1) : null;
        const view = whole ? { start: locus.start, end: whole } : { start: point ? Math.max(1, locus.start - 500) : locus.start, end: point ? locus.start + 500 : locus.end };
        const mark = whole || (plain && !point) ? null : { start: locus.start, end: locus.end };
        if (best) openSearched({ geneName: best.gene_name, chrom: locus.chrom, start: best.start, end: best.end, view, mark }, force);
        // no gene there: the region itself, drawn without a gene model
        else openSearched({ geneName: fmtLocus(locus.chrom, view.start, view.end), chrom: locus.chrom, start: view.start, end: view.end, view, mark }, force);
      } else {
        const t = await ds.getTranscript(q, q.toUpperCase().startsWith('ENSG') ? q : undefined, undefined, { onLocus: l => { if (latest()) readAhead(l); } });
        if (!latest()) return;
        openSearched({ geneName: t.gene_name, chrom: t.chrom, start: t.start, end: t.end }, force);
      }
    } catch (e: any) {
      if (latest()) setError(/failed to fetch|networkerror|load failed/i.test(String(e?.message)) ? `"${q}": the gene lookup could not be reached (network). A position works without it: chr17:43044295-43125483`
        : build === 'custom'
        ? `Gene lookup failed: ${e.message}. On a custom genome genes come from your annotation files (GFF3, GTF, BED); coordinates are read on the FASTA's sequence names (contig:start-end).`
        : `Gene lookup failed: ${e.message}. Check the symbol, the genome build and that api.genome.ucsc.edu (or rest.ensembl.org) is reachable.`);
    } finally {
      // a superseded search leaves the box to the one that replaced it
      if (latest()) { searching.current = null; setBusy(false); }
    }
  }, [gene, ds, openLink, openSearched, build, readAhead]);

  const openRef = useRef(open); openRef.current = open;
  const openLinkRef = useRef(openLink); openLinkRef.current = openLink;

  /** the name a configuration gives each file of variants, whose track is named after its samples: the page that asked knows it by this one */
  const vcfNames = useRef(new Map<string, string>());
  /** Opens the files of a configuration, each sample with the library said for it. `samples`: theirs, in order, those already loaded included. */
  const loadTracks = useCallback(async (files: ConfigTrack[]): Promise<{ samples: LocalSample[]; problems: string[] }> => {
    for (const f of files) if (f.name) vcfNames.current.set(originalUrl(f.url), f.name);
    const got = await addUrlItems(files);
    const sampleOf = (f: ConfigTrack) => samplesRef.current.find(x => isRemote(x.file) && x.file.url === originalUrl(f.url));
    // the library the configuration says, as if chosen on the sample's badge
    for (const t of files) {
      const s = t.library || t.strand ? sampleOf(t) : undefined;
      if (s) setSamples(prev => prev.map(x => (x.id !== s.id ? x : { ...x, lib: {
        ...(t.library ? { type: t.library, source: 'user' as const, note: 'from the configuration' } : x.lib ?? { type: 'unknown' as const, source: 'none' as const, note: '' }),
        strand: t.strand ? { call: t.strand, source: 'user' as const } : x.lib?.strand } })));
    }
    return { samples: files.map(sampleOf).filter((x): x is LocalSample => !!x), problems: got.failed.length ? got.msgs.filter(m => !m.startsWith('Variants: ')) : [] };
  }, [addUrlItems]);

  /**
   * Opens what a configuration describes: its build, then its files (those of servers other than `trusted` once the user
   * agrees), then a view per locus with its options, and the known variants. What could not be opened is said at the end,
   * the rest being shown. `more`: the files and the locus the link names beside the configuration.
   */
  const applyConfig = useCallback(async (cfg: ViewerConfig, name: string, trusted: (string | null)[], more: { files?: LinkFile[]; locus?: string; link?: boolean; variants?: { text: string; label: string }[]; pad?: number } = {}) => {
    const problems: string[] = [];
    buildChosen.current = true;
    changeBuild(cfg.build);
    const files = [...cfg.tracks, ...(more.files ?? [])];
    const { hosts, foreign } = strangers(files, trusted);
    const agreed = !hosts.length || await new Promise<boolean>(answer => setLinkAsk({ files, hosts, foreign, by: 'configuration', answer }));
    const got = agreed ? await loadTracks(files) : null;
    if (got) problems.push(...got.problems);
    const added = got?.samples ?? [];
    startSettings.current = { ...cfg.settings, ...(added.length ? { shownSamples: added.map(s => s.id) } : {}) };
    setError(null);
    // the variants are placed while the view opens (a transcript name asks a server)
    const typed = more.variants ?? [];
    const placing = Promise.all([...typed, ...cfg.knownVariants].map(k => knownOfTextIn({ ds, build: cfg.build, nextId: () => `user${nextKnownId.current++}` }, k.text, k.label)));
    const takeKnown = async () => {
      const got = await placing, ok = got.filter((v): v is KnownVariant => !('error' in v));
      problems.push(...got.flatMap((v, i) => ('error' in v ? [`${i < typed.length ? "the link's" : 'known'} variant ${v.error}`] : [])));
      if (ok.length) setKnown([...ds.knownVariants, ...ok]);
      // those of the link too are placed on the reference, now that the build is known and the list complete
      if (more.link && LINK) realignRef.current(ds.knownVariants);
      return ok;
    };
    // a variant of the link by its transcript name: the view opens on it once placed
    const named = typed.length && !more.locus && !LINK ? (await placing).slice(0, typed.length).find((v): v is KnownVariant => !('error' in v)) : undefined;
    const pad = more.pad ?? 0;
    const loci = more.locus ? [more.locus] : named ? [`${named.chrom}:${Math.max(1, named.start + 1 - pad)}-${named.end + pad}`] : cfg.loci;
    if (more.link && LINK) {
      if (LINK.buildSaid && LINK.build !== cfg.build) problems.push(`the link's variant is on ${LINK.build} and the configuration on ${cfg.build}: not opened`);
      else await openLinkRef.current();
      await takeKnown();
    } else if (loci.length) {
      const first = tabSeq.current;
      for (const l of loci) await openRef.current(l, true);
      // several places: the first one is shown, once the last one's tab is in place
      if (tabSeq.current > first + 1) { await new Promise(done => setTimeout(done)); activateTab(first); }
      await takeKnown();
    } else {
      const v = (await takeKnown())[0];
      if (v) await openRef.current(`${v.chrom}:${v.start + 1}-${v.end}`);
    }
    if (cfg.ignored.length) setNotes(n => [...n, `${name}: not used here: ${cfg.ignored.join(', ')}.`]);
    // said once, as an error
    if (problems.length) { setNotes(n => n.filter(x => !problems.includes(x))); setError(e => [e, ...problems].filter(Boolean).join('\n')); }
  }, [ds, loadTracks, activateTab, setKnown]); // eslint-disable-line react-hooks/exhaustive-deps

  // ---- the page around the viewer, when it drives it (host.ts, sashimi.js) ----
  /** nothing is shown before that page has said what to open */
  const [hostWait, setHostWait] = useState(HOST_TRUSTED);
  const viewControl = useRef<ViewControl | null>(null);
  const errorRef = useRef(error); errorRef.current = error;
  /** what was set is drawn */
  const drawn = () => new Promise<void>(r => setTimeout(r, 30));
  /** the view shows these samples (a viewer mounted again says it has none until it has asked for them) */
  const showing = async (ids: number[]) => {
    for (let i = 0; i < 100 && viewsRef.current.length && !ids.every(id => viewerStateRef.current?.shownSamples?.includes(id) || !samplesRef.current.some(x => x.id === id)); i++) await sleep(20);
  };
  /** The view shown started again with other options, where it is; without a view, what the first one starts with. */
  const restart = async (s: Partial<ViewerSettings>) => {
    // rendered at once, after what the viewer had left to report: a late report would put its own options back
    flushSync(() => {});
    const st = viewerStateRef.current;
    if (!st) { startSettings.current = { ...startSettings.current, ...s }; return; }
    pendingSettingsRef.current = { ...st, ...s };
    flushSync(() => { setViews(t => snapshot(t)); setSessionSeq(n => n + 1); });
    await drawn();
    await showing(s.shownSamples ?? st.shownSamples ?? []);
  };
  /** options or tracks written as a configuration writes them, read on the build shown */
  const hostConfig = (part: { tracks?: unknown[]; sashimi?: unknown }, base: string | null) => {
    if (build === 'custom') throw new Error('the viewer is on a custom genome');
    try { return parseConfig(JSON.stringify({ genome: build, ...part }), base); } catch (e: any) { throw new Error(String(e?.message ?? e).replace(/^sashimi\./gm, '')); }
  };
  const hostTracks = (): HostTrack[] => [
    ...samples.map((s): HostTrack => ({ id: `s${s.id}`, name: s.name, type: 'alignment', format: s.kind, url: isRemote(s.file) ? s.file.url : undefined, library: s.lib?.type === 'rna' || s.lib?.type === 'dna' ? s.lib.type : undefined })),
    ...vcfInfo.map((v): HostTrack => ({ id: `v${v.name}`, name: (v.url && vcfNames.current.get(v.url)) || v.name, type: 'variant', format: 'vcf', url: v.url })),
  ];
  const hostCalls: HostCalls = {
    open: async (text, base) => {
      setHostWait(false);
      let cfg: ViewerConfig;
      try { cfg = parseConfig(text, base); } catch (e: any) { setError(`Could not open the configuration:\n${e?.message ?? e}`); throw e; }
      // a page of this server chose these files: their servers need no question
      await applyConfig(cfg, 'The configuration', [pageOrigin, ...strangers(cfg.tracks, []).hosts]);
      await drawn();
      await showing(startSettings.current?.shownSamples ?? []);
      return { problems: errorRef.current ? errorRef.current.split('\n') : [], ignored: cfg.ignored };
    },
    search: async text => {
      let q = text;
      // a variant by its name: where it is
      if (/:[cgmn]\./.test(q)) {
        const v = await knownOfText(q, '');
        if ('error' in v) { setError(v.error); return false; }
        q = `${v.chrom}:${v.start + 1}-${v.end}`;
      }
      if (viewsRef.current.length && viewControl.current) { const err = await viewControl.current.goTo(q); await drawn(); return !err; }
      await openRef.current(q, true);
      await drawn();
      await showing(startSettings.current?.shownSamples ?? []);
      return viewsRef.current.length > 0;
    },
    zoom: async factor => { if (viewsRef.current.length) viewControl.current?.zoom(factor); await drawn(); },
    load: async (list, base) => {
      const cfg = hostConfig({ tracks: list }, base);
      const shown = viewerStateRef.current?.shownSamples ?? startSettings.current?.shownSamples ?? [];
      const got = await loadTracks(cfg.tracks);
      const idOf = (url: string) => { const s = samplesRef.current.find(x => isRemote(x.file) && x.file.url === url), v = vcfRef.current.find(x => x.info.url === url); return s ? `s${s.id}` : v ? `v${v.info.name}` : null; };
      await drawn();
      await showing(shown);
      const fresh = got.samples.map(s => s.id).filter(id => !shown.includes(id));
      if (fresh.length) await restart({ shownSamples: [...shown, ...fresh] });
      // each track asked for, by its address: one of a kind the viewer does not open has none here
      const ids = list.map(t => { const u = (t as { url?: string })?.url; return u && cfg.tracks.some(c => c.url === new URL(u, base).toString()) ? idOf(new URL(u, base).toString()) : null; });
      return { ids, problems: [...got.problems, ...cfg.ignored.filter(x => /^tracks\[\d+\]( |$)/.test(x))] };
    },
    remove: async id => { if (id[0] === 's') removeSample(Number(id.slice(1))); else removeVcf(id.slice(1)); await drawn(); },
    options: async own => {
      const cfg = hostConfig({ sashimi: own }, null);
      if (cfg.ignored.length) throw new Error(`not an option of the viewer: ${cfg.ignored.map(x => x.replace(/^sashimi\./, '')).join(', ')}`);
      if ((own as { knownVariants?: unknown }).knownVariants) {
        const got = await Promise.all(cfg.knownVariants.map(k => knownOfText(k.text, k.label)));
        const wrong = got.flatMap(v => ('error' in v ? [v.error] : []));
        if (wrong.length) throw new Error(wrong.join('\n'));
        setKnown(got as KnownVariant[]);
      }
      if (Object.keys(cfg.settings).length) await restart(cfg.settings);
      await drawn();
    },
    svg: async () => {
      if (!viewsRef.current.length) throw new Error('no view is open');
      const el = await settledPlot(null);
      if (!el) throw new Error('nothing is drawn yet');
      return serializePlotSvg(el);
    },
  };
  const hostCallsRef = useRef(hostCalls); hostCallsRef.current = hostCalls;
  useEffect(() => connectHost(() => hostCallsRef.current), []);
  useEffect(() => { if (HOST_TRUSTED) tellHost('tracks', hostTracks()); }, [samples, vcfInfo]); // eslint-disable-line react-hooks/exhaustive-deps

  // the address changed to another configuration without the page being loaded again (a tab or a frame a LIMS uses for one
  // patient after the other changes only what follows the #): loaded again, or the patient before would stay on screen
  useEffect(() => {
    if (EMBEDDED) return;
    const onHash = () => {
      const next = parseConfigLink(window.location.hash, window.location.search);
      if (next || (CONFIG_LINK && parseLink(window.location.hash, window.location.search))) window.location.reload();
    };
    window.addEventListener('hashchange', onHash);
    return () => window.removeEventListener('hashchange', onHash);
  }, []);
  // a link to a configuration: read, then opened
  const configTaken = useRef(false);
  useEffect(() => {
    if (EMBEDDED || !CONFIG_LINK || configTaken.current) return;
    configTaken.current = true;
    void (async () => {
      let url: string, name = CONFIG_LINK.url;
      try {
        try { url = new URL(CONFIG_LINK.url, pageOrigin ? location.href : undefined).toString(); } catch { throw new Error('this page is opened from a file on this computer, which cannot read a file beside it: put the viewer and the configuration on a web server, or give the configuration to Load session'); }
        const file: LinkFile = { url };
        name = linkFileName(file);
        const { hosts, foreign } = strangers([file], [pageOrigin]);
        if (hosts.length && !await new Promise<boolean>(answer => setLinkAsk({ files: [file], hosts, foreign, answer }))) return;
        setIntake(`Reading ${name}…`);
        const res = await fetch(url, { cache: 'no-cache' }).catch(() => { throw new Error(unreachable(url)); });
        if (!res.ok) throw new Error(res.status === 404 ? 'not found (HTTP 404)' : res.status === 401 || res.status === 403 ? `access denied (HTTP ${res.status})` : `HTTP ${res.status}`);
        const text = await res.text();
        if (/^\s*</.test(text)) throw new Error('not found on the server (it answered with a web page, not the file)');
        setIntake(null);
        // a session saved by the viewer is opened as one
        if (!isConfig(text) && /"app"\s*:\s*"sashimi-viewer"/.test(text)) { await loadSessionRef.current?.(new File([text], name)); return; }
        // the server of the configuration was agreed to: its files need no second question
        await applyConfig(parseConfig(text, res.url || url), name, [pageOrigin, ...hosts], { files: LINK_FILES, locus: LINK ? undefined : CONFIG_LINK.locus, link: true, variants: CONFIG_LINK.variants, pad: CONFIG_LINK.pad });
      } catch (e: any) {
        setIntake(null);
        setError(`Could not open the configuration ${name}: ${String(e?.message ?? e).split('\n').length > 1 ? '\n' : ''}${e?.message ?? e}`);
      }
    })();
  }, [applyConfig]);

  // Options the viewer starts with: a reopened tab's snapshot or a loaded session, else the live options of the
  // viewer being remounted (a sample added, the build changed)
  const viewerInit: Partial<ViewerSettings> | undefined = pendingSettingsRef.current ?? (viewerStateRef.current ? { ...viewerStateRef.current } : undefined);
  // order-independent: promoting another sample to primary keeps the viewer (and its view) mounted
  const viewerKey = useMemo(() => `${activeId}|${opened?.geneName}|${opened?.view ? `${opened.view.start}-${opened.view.end}` : ''}|${opened?.mark ? `${opened.mark.start}-${opened.mark.end}` : ''}|${[...samples.map(s => s.id)].sort((a, b) => a - b).join(',')}|${build}|${fasta?.fa.name || ''}|${annotInfo.map(i => i.file).join(',')}|${vcfInfo.map(v => v.name).join(',')}|${signalInfo.map(x => x.file).join(',')}|${sessionSeq}|${variantDbSeq}`, [activeId, opened, samples, build, fasta, annotInfo, vcfInfo, signalInfo, sessionSeq, variantDbSeq]);
  /**
   * Where the viewer starts when it is mounted. A tab opened or reopened (or a loaded session) starts at its region. The
   * same tab's viewer remounted (a sample added or removed, the build or the FASTA changed) starts where it was: its gene,
   * window and pinned locus as it last reported them, as a tab switched back to does. Taken once per mount, so that the
   * viewer's own moves never feed back into its props.
   */
  const mountRef = useRef<{ key: string; opened: Opened | null; tab: number | null; shown: Opened | null }>({ key: '', opened: null, tab: null, shown: null });
  if (mountRef.current.key !== viewerKey) {
    const m = mountRef.current, live = viewerStateRef.current;
    const same = !!opened && m.tab === activeId && m.opened === opened && !pendingSettingsRef.current && !!live?.gene.chrom;
    mountRef.current = { key: viewerKey, opened, tab: activeId, shown: same ? { ...opened!, ...openedOfState(live!, opened!) } : opened };
  }
  const shown = mountRef.current.shown ?? opened;
  /** Every tab with a full state (the active one refreshed from the viewer, never-opened ones from their region and options), and the index of the active one. */
  const currentViews = useCallback(() => {
    const tabs = snapshot(views).map(v => ({ ...v, state: stateOfTab(v) }));
    return { tabs, activeIndex: Math.max(0, tabs.findIndex(v => v.id === activeIdRef.current)) };
  }, [views, snapshot]);
  /** the file whose details are open (a click on its name in the file lists) */
  const [details, setDetails] = useState<{ kind: 'sample'; id: number } | { kind: 'vcf'; name: string } | null>(null);
  const makePrimary = useCallback((id: number) => setSamples(prev => [...prev.filter(s => s.id === id), ...prev.filter(s => s.id !== id)]), []);

  // ---- Save / load a session (JSON) ----
  const saveSession = useCallback(() => {
    const { tabs, activeIndex } = currentViews();
    const session = buildSession({ links, build, folder: runFolder?.name ?? null, samples, fasta, annotations, vcfs: vcfRef.current.map(v => ({ file: { name: v.file.name, size: v.file.size, url: isRemote(v.file) ? v.file.url : undefined }, path: v.path, index: v.index ? { name: v.index.name, url: isRemote(v.index) ? v.index.url : undefined } : undefined, indexPath: v.indexPath })), state: opened ? viewerStateRef.current : null, views: tabs.map(t => ({ label: t.label, state: t.state! })), activeView: activeIndex, knownVariants: knownVars, signals: signalRef.current.map(x => ({ file: x.info.file })) });
    const name = (sessionName.trim() || defaultSessionName(session.gene?.name)).replace(/\.json$/i, '') + '.json';
    const url = URL.createObjectURL(new Blob([JSON.stringify(session, null, 2)], { type: 'application/json' }));
    const a = document.createElement('a'); a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
    setNotes([`Session saved as ${name} (${session.samples.length} sample${session.samples.length === 1 ? '' : 's'}, ${tabs.length} view${tabs.length === 1 ? '' : 's'}). Files are recorded by name: add them again when loading.`]);
  }, [build, samples, fasta, annotations, opened, sessionName, runFolder, currentViews, links, knownVars]);

  // ---- Export: this page with the data of every view embedded, for a reader without the alignment files ----
  const exportHtml = useCallback(async (opts: ExportOptions) => {
    setBusy(true); setError(null);
    let nReads = 0, nReadSets = 0;
    const skipped: string[] = [];
    /** views whose annotation tracks were cut */
    const annCut: string[] = [], vcfCut: string[] = [];
    const gnomadOut: NonNullable<EmbeddedExport['gnomad']> = [];
    const vcfOut = new Map<string, { header: string[]; lines: string[]; capped: { chrom: string; start: number; end: number }[] }>();
    let done = 0, total = 1;
    const progress = (step: string) => setExportProgress({ title: 'Exporting HTML…', step, done, total });
    try {
      const { tabs, activeIndex } = currentViews();
      if (!tabs.length) throw new Error('open a gene first');
      // one step per view (annotation), per sample coverage, per sample reads when exported, plus the file itself
      const dnaSamples = samples.filter(s => s.lib?.type === 'dna');
      total = 1 + tabs.reduce((n, t) => n + 1 + samples.length + (t.state!.reads && t.state!.view.end - t.state!.view.start + 1 <= readsWindowOfView(t.state!) ? samples.length : 0) + (t.state!.methylation ? dnaSamples.length : 0), 0);
      progress('Preparing…');
      const session = buildSession({ links, build, folder: null, samples, fasta, annotations, vcfs: vcfRef.current.map(v => ({ file: { name: v.file.name, size: v.file.size, url: isRemote(v.file) ? v.file.url : undefined }, path: v.path, index: v.index ? { name: v.index.name, url: isRemote(v.index) ? v.index.url : undefined } : undefined, indexPath: v.indexPath })), state: tabs[activeIndex].state, views: tabs.map(t => ({ label: t.label, state: t.state! })), activeView: activeIndex, knownVariants: knownVars, signals: signalRef.current.map(x => ({ file: x.info.file })) });
      const evs: EmbeddedView[] = [];
      for (const t of tabs) {
        const st = t.state!;
        setNotes([`Exporting ${t.label}…`]);
        progress(`${t.label}: gene models`);
        const vs = st.view.start - 1, ve = st.view.end, span = ve - vs;
        // the window exported around the view: as shown, with a half-width margin, or what the viewer itself fetched
        const margin = opts.window === 'view' ? 0 : opts.window === 'margin' ? Math.floor(span / 2) : Math.min(span, Math.max(0, Math.floor((MAX_FETCH_BP - span) / 2)));
        const ws = Math.max(0, vs - margin), we = ve + margin;
        const hint = { chrom: st.gene.chrom, start: st.gene.start, end: st.gene.end };
        // a view opened on a region without a gene has no model to embed
        const transcript = parseLocus(st.gene.name, ds.contigs?.()) ? null : await ds.getTranscript(st.gene.name, st.gene.id, hint);
        let allTranscripts: EmbeddedView['allTranscripts']; if (transcript) try { allTranscripts = await ds.getAllTranscripts(st.gene.name, st.gene.id, hint); } catch { /* optional */ }
        // the annotation tracks over the window (every entity of each file), at most EXPORT_ANN_MAX_ITEMS
        let annotationTracks: EmbeddedView['annotationTracks'];
        if (ds.getAnnotationTracks && annotations.length) {
          const all = await ds.getAnnotationTracks(st.gene.chrom, ws, we).catch(() => [] as NonNullable<EmbeddedView['annotationTracks']>);
          let room = EXPORT_ANN_MAX_ITEMS;
          annotationTracks = all.map(tr => { const items = tr.items.slice(0, Math.max(0, room)); room -= items.length; if (items.length < tr.items.length) annCut.push(`${t.label}: ${tr.file} (${(tr.items.length - items.length).toLocaleString('en-US')} entities past the first ${EXPORT_ANN_MAX_ITEMS.toLocaleString('en-US')})`); return { ...tr, items }; });
        }
        // the signal files' values over the window (each at most a value a 4th of the window's pixels apart: the view and
        // a zoom in it keep their shape; past 200,000 intervals merged into bins keeping their extremes)
        let signals: EmbeddedView['signals'];
        if (signalRef.current.length) {
          const res = Math.max(1, Math.floor((we - ws) / 16000));
          signals = [];
          for (const x of signalRef.current) {
            try {
              const w = await x.window(st.gene.chrom, ws, we, res);
              if (w && w.starts.length) signals.push({ info: x.info, start: ws, end: we, binned: w.binned, bin: toBase64(packSignal(w)) });
            } catch (e: any) { vcfCut.push(`${t.label}: ${x.info.file} not exported (${e?.message || e})`); }
          }
        }
        // the VCF records over the window and the gene model (the protein view draws the whole protein): gathered by
        // file over the views, written as one columnar stream per file below
        let hasVcf = false;
        const vcfAlleles: { pos: number; ref: string; alt: string }[] = [];
        if (vcfRef.current.length) {
          const lo = Math.min(ws, transcript ? transcript.start - 1 : ws), hi = Math.max(we, transcript?.end ?? we);
          for (const v of vcfRef.current) {
            try {
              const { records, capped } = await v.records(st.gene.chrom, lo, hi);
              let o = vcfOut.get(v.info.name); if (!o) vcfOut.set(v.info.name, o = { header: v.header.raw, lines: [], capped: [] });
              for (const r of records) { o.lines.push(formatVcfRecord(r)); for (const alt of r.alts) if (/^[ACGTN]+$/.test(alt)) vcfAlleles.push({ pos: r.pos, ref: r.ref, alt }); }
              hasVcf = true;
              if (capped) { o.capped.push({ chrom: st.gene.chrom, start: lo, end: hi }); vcfCut.push(`${t.label}: ${v.info.name} (only its first ${VCF_MAX_RECORDS.toLocaleString('en-US')} records)`); }
            } catch (e: any) { vcfCut.push(`${t.label}: ${v.info.name} not exported (${e?.message || e})`); }
          }
        }
        // the gnomAD frequencies read from its API for these alleles (the page then needs no network for them)
        if (vcfAlleles.length && build !== 'custom') {
          const lo = Math.min(ws, transcript ? transcript.start - 1 : ws), hi = Math.max(we, transcript?.end ?? we);
          const g = gnomadExport(build, st.gene.chrom, lo, hi, vcfAlleles);
          if (g) gnomadOut.push(g);
        }
        // the bases around the model's exons and its protein's domains: consequences and the protein view work offline
        let vcfModel: EmbeddedView['vcfModel'];
        if (hasVcf && transcript && transcript.cds_start != null && transcript.cds_end != null) {
          const m = toTxModel(transcript), chrom = transcript.chrom || st.gene.chrom;
          const parts = await Promise.all(txWindows(m).map(async ([x, y]) => ({ start: x, seq: await ds.getReference(chrom, x, y).catch(() => null) })));
          if (parts.every(x => x.seq)) {
            let domains: ProteinDomain[] | undefined;
            if (build !== 'custom') try { domains = await ds.getProteinDomains({ transcriptId: m.transcriptId, translationId: m.translationId, chrom, strand: m.strand, exons: m.exons, cdsStart: m.cdsStart!, cdsEnd: m.cdsEnd! }); } catch { /* the protein drawn without them */ }
            vcfModel = { chrom, parts: parts.map(x => ({ start: x.start, seq: x.seq! })), transcriptId: m.transcriptId, ...(domains ? { domains } : {}) };
          }
        }
        // a custom genome's bases go with the page: the reader has no FASTA and no API serves them
        let referenceSeq: EmbeddedView['referenceSeq'];
        if (build === 'custom' && (fasta || ds.annotation?.embeddedSequences) && we - ws <= EXPORT_REFERENCE_MAX_BP) {
          const seq = await ds.getReferenceSeq(st.gene.chrom, ws, we).catch(() => null);
          if (seq) referenceSeq = { chrom: st.gene.chrom, start: ws, seq };
        }
        let regionGenes: EmbeddedView['regionGenes']; try { regionGenes = await ds.getRegionGenes(st.gene.chrom, ws + 1, we, transcript?.gene_name); } catch { /* optional */ }
        // boundary-spanning reads are counted at every exon boundary of every model, so the reader may pick any reference transcript
        const intronStarts = new Set<number>(), intronEnds = new Set<number>();
        const exonSets = [...(transcript ? [toTxModel(transcript).exons.map(e => ({ start: e.start, end: e.end }))] : []), ...(allTranscripts?.transcripts ?? []).map(m => m.exons.map(e => ({ start: e.start - 1, end: e.end })))];
        for (const ex of exonSets) { const sorted = [...ex].sort((a, b) => a.start - b.start); for (let i = 0; i + 1 < sorted.length; i++) { intronStarts.add(sorted[i].end); intronEnds.add(sorted[i + 1].start); } }
        const coverage: Record<string, EncodedCoverage | EncodedCoverageV2> = {};
        done++;
        const raw = new Map<number, SampleCoverage>();
        for (const smp of samples) {
          progress(`${t.label}: coverage and junctions of ${smp.name}`);
          try {
            // DNA samples also carry their structural hints (deletions, split reads, placed clips, discordant pairs), as the live track does;
            // RNA samples their fusion junctions (split reads and placed clips) when the page shows the hints
            const structural = smp.lib?.type === 'dna' ? true : smp.lib?.type === 'rna' ? 'rna' as const : false;
            raw.set(smp.id, await ds.getCoverage(smp.id, st.gene.chrom, ws, we, st.minMapq, { intronStarts: [...intronStarts], intronEnds: [...intronEnds] }, { core: { start: vs, end: ve }, maxReads: 250_000, structural, secondary: !!st.secondary, minReadLength: st.minReadLength,
              // a stranded sample keeps its strands split in the page, whether or not the view shows them now: the reader
              // can turn Strands on (exported without them, its coverage stayed one, only its reads split)
              strands: smp.lib?.type !== 'dna' && (smp.lib?.strand?.call === 'reverse' || smp.lib?.strand?.call === 'forward') }));
          } catch (e: any) {
            coverage[String(smp.id)] = { start: ws, len: [], depth: [], junctions: [], window: { start: ws, end: we }, error: e?.message || String(e) };
          }
          done++;
        }
        // clipped reads of each DNA sample rescued at the breakpoints of the others, as the live page does
        if (ds.rescueClips) for (const [sid, c] of raw) {
          if (!c.structural || samples.find(x => x.id === sid)?.lib?.type !== 'dna') continue;
          const others = [...raw].filter(([o, oc]) => o !== sid && oc.structural).flatMap(([, oc]) => breakpointsOf(oc.structural!));
          const mine = new Set(breakpointsOf(c.structural).map(b => `${b.kind}:${b.start}-${b.end}`));
          const cand = others.filter(b => !mine.has(`${b.kind}:${b.start}-${b.end}`));
          if (!cand.length) continue;
          try { const r = await ds.rescueClips(sid, st.gene.chrom, cand, st.minMapq); if (r.length) c.structural = { ...c.structural, rescued: [...(c.structural.rescued ?? []), ...r] }; } catch { /* optional */ }
        }
        for (const [sid, c] of raw) coverage[String(sid)] = await encodeCoverageV2(c, { start: ws, end: we });
        // CpG methylation of each long-read DNA sample when the view shows it: the counts over the window (2 Mb at most,
        // around the view), read back by the exported page as the live one reads its own
        let methylation: Record<string, EncodedMethyl> | undefined;
        const methylWindows = new Map<number, MethylWindow>();
        if (st.methylation && ds.getMethylation && span <= METHYL_MAX_BP) {
          const extra = Math.max(0, Math.floor((METHYL_MAX_BP - span) / 2));
          const ms = Math.max(ws, vs - extra), me = Math.min(we, ve + extra);
          for (const smp of dnaSamples) {
            setNotes([`Exporting ${t.label}: methylation of ${smp.name}…`]);
            progress(`${t.label}: methylation of ${smp.name}`);
            try {
              const w = await ds.getMethylation(smp.id, st.gene.chrom, ms, me);
              if (w.calls || w.filtered) { (methylation ??= {})[String(smp.id)] = encodeMethyl(w); methylWindows.set(smp.id, w); }
            } catch (e: any) { skipped.push(`${t.label} / methylation of ${smp.name}: ${e?.message || e}`); }
            done++;
          }
        }
        // reads of every loaded sample when the view shows its reads track (window and cap from the dialog)
        let reads: Record<string, EncodedReadsV2> | undefined;
        let phase: Record<string, EmbeddedPhase> | undefined;
        // why reads are missing, for the exported page to say it: '*' the whole view, else by sample id
        const readsNotExported: Record<string, string> = {};
        if (!st.reads) readsNotExported['*'] = 'the reads track was off in this view when it was exported';
        if (st.reads) {
          const readsMax = readsWindowOfView(st);
          if (span > readsMax) {
            skipped.push(`${t.label} (window of ${(span / 1000).toFixed(0)} kb, above its ${readsMax / 1000} kb reads window)`);
            readsNotExported['*'] = `the view was ${(span / 1000).toFixed(0)} kb wide when it was exported, above its ${readsMax / 1000} kb reads window`;
          } else {
            const half = opts.window === 'view' ? 0 : opts.window === 'margin' ? Math.floor(span / 2) : Math.floor((readsMax - span) / 2);
            // as the view asks for them: grouped by the page's phasing, the reads the page phases (the view and a quarter
            // of it on each side, up to READS_PHASE_CAP of them) exported as they are, each with its haplotype, and the
            // phasing kept with them; the export's own window and cap past them; long reads with their CpG calls while
            // Methylation is on
            const phased = st.readsGroup === 'phase' && !st.collapseReads;
            const m = Math.floor(span * 0.25), pw = { start: Math.max(0, vs - m), end: ve + m };
            const rs = Math.max(0, Math.min(vs - half, phased ? pw.start : Infinity)), re = Math.max(ve + half, phased ? pw.end : 0);
            reads = {};
            const minVaf = Math.min(1, Math.max(0, st.minVafPct / 100)), longReadMinVaf = (st.longReadMinVafPct ?? 20) / 100;
            for (const smp of samples) {
              setNotes([`Exporting ${t.label}: reads of ${smp.name}…`]);
              progress(`${t.label}: reads of ${smp.name}`);
              try {
                const r = await ds.getReads(smp.id, st.gene.chrom, rs, re, st.minMapq, READS_CAPS[opts.readsCap], 'reads', 1, minVaf, {
                  secondary: !!st.secondary, minReadLength: st.minReadLength, methylation: !!st.methylation && smp.lib?.type === 'dna',
                });
                if (phased) {
                  // the reads over the phased window are those the page phases (the same sample of them): the exported page
                  // draws them as the live one, and the export's own reads only past that window
                  const ph = await ds.getReads(smp.id, st.gene.chrom, pw.start, pw.end, st.minMapq, READS_PHASE_CAP, 'reads', 1, minVaf,
                    { secondary: !!st.secondary, minReadLength: st.minReadLength, phase: true, haplotypes: st.haplotypes, phaseSource: st.phaseSource, longReadMinIndel: 1, longReadMinVaf, methylation: !!st.methylation && smp.lib?.type === 'dna' });
                  if (ph.phase) {
                    r.reads = [...r.reads.filter(x => x.e <= pw.start || x.s >= pw.end), ...ph.reads].sort((a, b) => a.s - b.s);
                    (phase ??= {})[String(smp.id)] = { window: pw, minVaf, longReadMinIndel: 1, longReadMinVaf, result: ph.phase, total: ph.total };
                  }
                }
                // each CpG call kept as a byte on the side of its block's threshold it is on here (exportedCall)
                const mw = methylWindows.get(smp.id);
                if (mw) r.reads = r.reads.map(x => (x.me ? { ...x, me: x.me.map((v, i, a) => (i & 1 ? exportedCall(v, thresholdAt(mw, a[i - 1])) : v)) } : x));
                reads[String(smp.id)] = await encodeReadsV2({ window: { start: rs, end: re }, total: r.total, reads: r.reads, reference: r.reference, reference_source: r.reference_source });
                nReads += r.reads.length; nReadSets++;
              } catch (e: any) { skipped.push(`${t.label} / ${smp.name}: ${e?.message || e}`); readsNotExported[String(smp.id)] = `they could not be read when the page was exported (${e?.message || e})`; }
              done++;
            }
          }
        }
        evs.push({ label: t.label, gene: { name: st.gene.name, id: st.gene.id, chrom: st.gene.chrom, start: st.gene.start, end: st.gene.end }, ...(transcript ? { transcript } : {}), allTranscripts, regionGenes, window: { chrom: st.gene.chrom, start: ws, end: we }, ...(referenceSeq ? { referenceSeq } : {}), ...(annotationTracks?.length ? { annotationTracks } : {}), ...(signals?.length ? { signals } : {}), ...(vcfModel ? { vcfModel } : {}), minMapq: st.minMapq, ...(st.secondary ? { secondary: true } : {}), ...(st.minReadLength ? { minReadLength: st.minReadLength } : {}), coverage, reads, ...(Object.keys(readsNotExported).length ? { readsNotExported } : {}), ...(phase ? { phase } : {}), ...(methylation ? { methylation } : {}) });
      }
      // each VCF file's records over every view, deduplicated, as a columnar stream (vcfColumnar.ts)
      const variants: NonNullable<EmbeddedExport['variants']> = [];
      for (const [file, o] of vcfOut) {
        if (!o.lines.length && !o.capped.length) continue;
        progress(`Writing the variants of ${file}…`);
        variants.push({ file, header: o.header, data: toBase64(await encodeVcf(o.lines)), ...(o.capped.length ? { capped: o.capped } : {}) });
      }
      const payload: EmbeddedExport = {
        app: EMBEDDED_APP, version: EMBEDDED_VERSION, saved: new Date().toISOString(), build,
        samples: samples.map(s => ({ id: s.id, name: s.name, kind: s.kind, file: s.file.name, index: s.index.name, library: s.lib })),
        session, views: evs, knownVariants: knownVars, ...(variants.length ? { variants } : {}), ...(gnomadOut.length ? { gnomad: gnomadOut } : {}),
      };
      // the apps' data: the SV browser's last search, the CNVs page's patients (with the CNV screen's scans) packed in columns
      progress('Writing the apps\' data…');
      const cnvPacked = await cgh.snapshot();
      const sv = svLastRef.current;
      // the splicing runs as they are now (declared further down: read through their ref)
      const sigRuns = sigRunsRef.current;
      if (sv || cnvPacked || sigRuns.length) payload.apps = { ...(sv ? { sv } : {}), ...(cnvPacked ? { cnvs: toBase64(cnvPacked) } : {}), ...(sigRuns.length ? { splicing: sigRuns } : {}) };
      progress('Writing the file…');
      const html = await buildExportHtml(payload);
      done = total; progress('Starting the download…');
      const name = (sessionName.trim() || defaultSessionName(tabs[activeIndex].state!.gene.name)).replace(/\.json$/i, '').replace(/\.html$/i, '') + '.html';
      const url = URL.createObjectURL(html);
      const a = document.createElement('a'); a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
      setNotes([
        `Exported ${name} (${(html.size / 1048576).toFixed(1)} MB): ${evs.length} view${evs.length === 1 ? '' : 's'}, ${samples.length} sample${samples.length === 1 ? '' : 's'}${nReadSets ? `, ${nReads.toLocaleString('en-US')} reads in ${nReadSets} reads track${nReadSets === 1 ? '' : 's'} (with reference bases and mismatches; read names replaced by numbers)` : ''}. The file opens in any browser without the alignment files.`,
        ...(skipped.length ? [`Reads not exported for ${skipped.join('; ')}`] : []),
        ...(annCut.length ? [`Annotation tracks cut in ${annCut.join('; ')}: zoom the view in to embed all its entities`] : []),
        ...(vcfCut.length ? [`Variants cut in ${vcfCut.join('; ')}`] : []),
      ]);
    } catch (e: any) {
      setError(`Export failed: ${e?.message || String(e)}`);
    }
    setExportProgress(null);
    setBusy(false);
  }, [build, samples, fasta, annotations, sessionName, ds, currentViews, links, knownVars]);
  const viewsWithReads = views.filter(v => (v.id === activeId ? viewerStateRef.current?.reads : stateOfTab(v).reads)).length;

  // ---- Every view on one SVG page: each tab is shown in turn, its plot serialised once loaded, then the current view comes back ----
  const exportAllSvg = useCallback(async () => {
    if (!views.length) return;
    setBusy(true); setError(null);
    const original = activeIdRef.current;
    const plots: { title: string; svg: string }[] = [];
    try {
      let prev: SVGSVGElement | null = null;
      for (let i = 0; i < views.length; i++) {
        const v = views[i];
        setNotes([`SVG of ${v.label} (${i + 1}/${views.length})…`]);
        setExportProgress({ title: 'Exporting SVG…', step: `${v.label}: showing the view and capturing its plot`, done: i, total: views.length + 1 });
        if (v.id !== activeIdRef.current) { activateTab(v.id); await sleep(50); }
        const el = await settledPlot(v.id === original && i === 0 ? null : prev);
        if (!el) { setError(`No plot for ${v.label}`); continue; }
        prev = el;
        const st = v.id === activeIdRef.current ? viewerStateRef.current : v.state;
        const where = st ? fmtLocus(st.view.chrom, st.view.start, st.view.end) : '';
        plots.push({ title: where && !v.label.includes(where) ? `${v.label} · ${where}` : v.label, svg: serializePlotSvg(el) });
      }
      if (original != null && original !== activeIdRef.current) activateTab(original);
      const stem = (sessionName.trim() || defaultSessionName(opened?.geneName)).replace(/\.(json|html)$/i, '');
      if (!plots.length) throw new Error('no plot captured');
      setExportProgress({ title: 'Exporting SVG…', step: 'Writing the file…', done: views.length, total: views.length + 1 });
      const blob = new Blob([stackSvgs(plots)], { type: 'image/svg+xml;charset=utf-8' });
      const name = `${safeFileName(stem)}-views.svg`;
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a'); a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
      setNotes([`${name} saved: ${plots.length} view${plots.length === 1 ? '' : 's'} on one SVG page, each as drawn with its own options, under its title.`]);
    } catch (e: any) {
      setError(`SVG export failed: ${e?.message || String(e)}`);
    }
    setExportProgress(null);
    setBusy(false);
  }, [views, activateTab, sessionName, opened]);

  /** Applies a loaded session with the files present: names, order, options, then the gene and window. */
  const applySession = useCallback((session: SessionFile) => {
    // a variant typed on a transcript comes back from its genomic name, kept with it
    if (session.knownVariants) {
      const kv = session.knownVariants.map(k => knownOfSaved(k, `user${nextKnownId.current++}`)).filter((v): v is KnownVariant => !!v).map((v, i) => ({ ...v, id: `session${i + 1}` }));
      setKnown(kv);
      realignKnown(kv);
    }
    const now = samplesRef.current;
    const { matched } = matchSession(session, now);
    // the session's names (a session saved before names were kept apart may give two samples one: numbered)
    const given = uniqueSampleNames(matched.map(m => ({ name: m.entry.name })), now.filter(s => !matched.some(m => m.sample.id === s.id)).map(s => s.name));
    matched.forEach((m, i) => { if (m.sample.name !== given[i]) ds.renameSample(m.sample.id, given[i]); });
    const renamed = now.map(s => { const i = matched.findIndex(x => x.sample.id === s.id); return i >= 0 ? { ...s, name: given[i], lib: matched[i].entry.library ?? s.lib } : s; });
    const ordered = [...matched.map(m => renamed.find(s => s.id === m.sample.id)!), ...renamed.filter(s => !matched.some(m => m.sample.id === s.id))];
    setSamples(ordered);
    setLinks(linksOf(session, ordered));
    setSessionSeq(n => n + 1);
    setPendingSession(null);
    setReopenState(null);
    const list = session.views ?? (session.gene ? [{ label: session.gene.name, gene: session.gene, viewer: session.viewer }] : []);
    const tabs: ViewTab[] = list.map(v => ({
      id: tabSeq.current++, label: v.label, state: null,
      opened: { geneName: v.gene.name, geneId: v.gene.id, chrom: v.gene.chrom, start: v.gene.start, end: v.gene.end, view: v.gene.view, mark: v.gene.mark ?? null },
      settings: viewerSettingsOf({ viewer: v.viewer }, ordered),
    }));
    const act = tabs[Math.min(session.activeView ?? 0, Math.max(0, tabs.length - 1))] ?? null;
    viewerStateRef.current = null;
    pendingSettingsRef.current = act?.settings;
    setViews(tabs);
    setActiveId(act?.id ?? null);
    if (act) setGene(act.opened.geneName);
    // the session's FASTA, when it had one and another (or none) is loaded: the bases then come from the web APIs
    const faNote = session.fasta && !EMBEDDED && fastaRef.current?.fa.name !== session.fasta.file
      ? ` The session used the reference ${session.fasta.file}, not loaded here: add it (with ${session.fasta.index}) for the same bases${session.build === 'custom' ? '' : ', else they come from the UCSC / Ensembl APIs'}.` : '';
    const annMissing = EMBEDDED ? [] : (session.annotations ?? []).filter(a => !annotationsRef.current.some(x => x.file.name === a.file)).map(a => a.file);
    const annNote = annMissing.length ? ` Its gene models ${annMissing.join(', ')} ${annMissing.length === 1 ? 'is' : 'are'} not loaded here: add ${annMissing.length === 1 ? 'it' : 'them'} for the same genes.` : '';
    const vcfMissing = EMBEDDED ? [] : (session.vcfs ?? []).filter(v => !vcfRef.current.some(x => x.file.name === v.file)).map(v => v.file);
    const vcfNote = vcfMissing.length ? ` Its variant file${vcfMissing.length === 1 ? '' : 's'} ${vcfMissing.join(', ')} ${vcfMissing.length === 1 ? 'is' : 'are'} not loaded (yet): add ${vcfMissing.length === 1 ? 'it' : 'them'}${session.vcfs?.some(v => v.index && vcfMissing.includes(v.file)) ? ' with ' + (vcfMissing.length === 1 ? 'its index' : 'their indexes') : ''} for the same variant tracks.` : '';
    const sigMissing = EMBEDDED ? [] : (session.signals ?? []).filter(v => !signalRef.current.some(x => x.info.file === v.file)).map(v => v.file);
    const sigNote = sigMissing.length ? ` Its signal file${sigMissing.length === 1 ? '' : 's'} ${sigMissing.join(', ')} ${sigMissing.length === 1 ? 'is' : 'are'} not loaded (yet): add ${sigMissing.length === 1 ? 'it' : 'them'} (a bgzipped bedGraph with its index) for the same signal tracks.` : '';
    setNotes(n => [`Session loaded: ${matched.length}/${session.samples.length} sample${session.samples.length === 1 ? '' : 's'}, ${tabs.length} view${tabs.length === 1 ? '' : 's'}.${faNote}${annNote}${vcfNote}${sigNote}`, ...n.filter(x => x.startsWith('Variants: ') || x.startsWith('Signal: '))]);
  }, [samples, ds, realignKnown]);

  /**
   * Gets a session's files back by itself (Chromium): from the remembered run folder by relative path, else from
   * remembered file bookmarks. `ask` lets the browser show its permission prompt (needs a user gesture).
   */
  const reopenSession = useCallback(async (session: SessionFile, ask: boolean) => {
    if (!hasFileSystemAccess()) { setReopenState(session.folder ? { folder: session.folder, ready: false } : null); return; }
    const { missing } = matchSession(session, samplesRef.current);
    // the reference and the gene models of the session, when not loaded: found like the samples (folder, else bookmarks)
    const extra: { file: string; path?: string; size?: number }[] = [];
    const sf = session.fasta;
    if (sf && fastaRef.current?.fa.name !== sf.file) {
      extra.push({ file: sf.file, path: sf.path, size: sf.size }, { file: sf.index, path: sf.indexPath });
      if (sf.gzi) extra.push({ file: sf.gzi, path: sf.gziPath });
    }
    for (const a of session.annotations ?? []) if (!annotationsRef.current.some(x => x.file.name === a.file)) {
      extra.push({ file: a.file, path: a.path, size: a.size });
      if (a.index) extra.push({ file: a.index, path: a.indexPath });
    }
    for (const v of session.vcfs ?? []) if (!v.url && !vcfRef.current.some(x => x.file.name === v.file)) {
      extra.push({ file: v.file, path: v.path, size: v.size });
      if (v.index) extra.push({ file: v.index, path: v.indexPath });
    }
    if (!missing.length && !extra.length) return;
    const out: PathedFile[] = [];
    let dir: FSDirHandle | null = null, needPermission = false;
    /** files found under the session's name but of another size (another file of that name), or whose bookmark no longer opens */
    const changed: string[] = [], gone: string[] = [];
    const sameSize = (f: File, size: number) => !size || f.size === size;
    if (session.folder) setIntake(`Looking for the session's files in ${session.folder}…`);
    try {
    if (session.folder) {
      dir = await recallFolder(session.folder);
      if (dir) {
        if (await permitted(dir, ask)) {
          setRunFolder({ name: session.folder, handle: dir });
          for (const m of missing) {
            if (!m.path || !m.indexPath) continue;
            const [f, i] = await Promise.all([fileInFolder(dir, m.path), fileInFolder(dir, m.indexPath)]);
            if (f && i && sameSize(f, m.size)) out.push({ file: f, path: m.path }, { file: i, path: m.indexPath });
            else if (f && i) changed.push(m.file);
          }
        } else needPermission = true;
      }
    }
    for (const e of extra) {
      let f: File | null = null;
      if (dir && e.path && !needPermission) f = await fileInFolder(dir, e.path).catch(() => null);
      if (f && sameSize(f, e.size ?? 0)) out.push(e.path && dir ? { file: f, path: e.path } : { file: f });
    }
    if (out.length) addFiles(out, { bedFromFolder: true });
    const stillMissing = missing.filter(m => !out.some(x => x.file.name === m.file));
    setReopenState(stillMissing.length ? {
      folder: session.folder ?? '', ready: needPermission,
      note: [
        needPermission ? 'this browser remembers the files: click Reopen to allow access' : session.folder ? (dir ? 'some files were not found in the remembered folder' : 'the folder is not remembered by this browser yet') : '',
        changed.length ? `${changed.join(', ')}: a file of that name was found but its size differs from the session's (another file), so it was not used` : '',
        gone.length ? `${gone.join(', ')}: moved or deleted since this browser last opened ${gone.length === 1 ? 'it' : 'them'}` : '',
      ].filter(Boolean).join(' · ') || undefined,
    } : null);
    } finally { setIntake(null); }
  }, [samples, addFiles]);

  const loadSession = useCallback(async (file: File) => {
    setNotes([`Loading session ${file.name}…`]);
    setError(null);
    try {
      const text = await file.text();
      // a configuration (config.ts) given in place of a session: its files are asked for whatever their server, as a session's
      if (isConfig(text)) {
        const cfg = parseConfig(text, null);
        if (views.length && !window.confirm(`Open the configuration ${file.name}? It replaces the ${views.length} open view${views.length > 1 ? 's' : ''} (Save session first to keep what is open).`)) { setNotes([]); return; }
        clearViewer(); setNotes([]);
        await applyConfig(cfg, file.name, []);
        return;
      }
      const session = parseSession(text);
      // what is open is replaced: asked first when there is something to lose
      const lose = [views.length ? `the ${views.length} open view${views.length > 1 ? 's' : ''}` : '', session.knownVariants && knownVars.length ? `the ${knownVars.length} variant${knownVars.length > 1 ? 's' : ''} of interest` : ''].filter(Boolean);
      if (lose.length && !window.confirm(`Load the session ${file.name}? It replaces ${lose.join(' and ')} (Save session first to keep what is open).`)) { setNotes([]); return; }
      setSessionName(file.name); setSessionNameEdited(true);
      buildChosen.current = true;
      if (session.build !== build) { setBuild(session.build); ds.setReference({ build: session.build, fasta: fastaRef.current }); setLiftTo(null); }
      // the samples and variants read from URLs are opened again from them, then the files of this computer are looked for
      const remote = [...matchSession(session, samplesRef.current).missing.filter(m => m.url),
        ...(session.vcfs ?? []).filter(v => v.url && !vcfRef.current.some(x => x.file.name === v.file))];
      // a session file's servers are asked first, whatever they are (a file of unknown origin must not reach a server unasked)
      if (remote.length) {
        const files: LinkFile[] = remote.map(m => ({ url: m.url!, ...(m.indexUrl ? { index: m.indexUrl } : {}) }));
        setLinkAsk({ files, ...strangers(files, []), by: 'session' });
      }
      setPendingSession({ file: session, name: file.name });
      void reopenSession(session, true);
    } catch (e: any) {
      setError(`Could not open ${file.name}: ${e.message}`);
    }
  }, [build, ds, fasta, reopenSession, addUrls, views.length, knownVars.length, applyConfig]);

  // An exported page opens its views at once (its samples are embedded)
  const embeddedOpened = useRef(false);
  useEffect(() => {
    if (EMBEDDED && !embeddedOpened.current) {
      embeddedOpened.current = true;
      // read as a session file is, so that the options of older pages are carried over ("unique only" as MAPQ ≥ 30)
      let session = EMBEDDED.session;
      try { session = parseSession(JSON.stringify(EMBEDDED.session)); } catch { /* kept as stored */ }
      applySession(session);
      // the active view's blocks first, the others in idle moments: the page never waits for a decode
      if (ds instanceof EmbeddedDataSource) ds.prefetchAll(EMBEDDED.session.activeView ?? 0);
    }
  }, [applySession]);

  loadSessionRef.current = loadSession;

  // A pending session applies itself as soon as every one of its files is present (or right away when it needs none)
  useEffect(() => {
    if (!pendingSession || annotLoading) return;
    const { missing } = matchSession(pendingSession.file, samples);
    if (!missing.length) applySession(pendingSession.file);
  }, [pendingSession, samples, applySession, annotLoading]);

  // genes opened are suggested first in the next searches
  useEffect(() => { if (opened?.geneName) rememberGene(opened.geneName); }, [opened?.geneName]);

  // Default file name follows the gene until the user types one
  useEffect(() => { if (!sessionNameEdited) setSessionName(defaultSessionName(opened?.geneName)); }, [opened?.geneName, sessionNameEdited]);

  /** Drops are accepted anywhere on the page: files, a folder, or a session .json. */
  // a sample dragged in the header's list (to link it) and let go elsewhere is not a drop of files
  const internalDrag = (e: React.DragEvent) => e.dataTransfer.types.includes('application/x-sashimi-sample');
  const onDrop = (e: React.DragEvent) => { e.preventDefault(); e.stopPropagation(); if (internalDrag(e)) return; void onDropFiles(e.dataTransfer); };

  const suggestFromFiles = useCallback((q: string) => ds.suggestGenes(q), [ds]);
  /** The gene / locus search, with the genome build in it: in the app bar, folded or not. */
  const searchForm = (
    <form onSubmit={e => { e.preventDefault(); open(); }} onKeyDown={e => { if (e.key === 'Enter') forceNewView.current = e.shiftKey; }}
      className="flex items-center gap-2 h-[38px] flex-1 min-w-[300px] max-w-[560px] rounded-xl bg-bar-ctrl border border-bar-line pl-1.5 pr-1 focus-within:border-accent-300 focus-within:ring-2 focus-within:ring-accent-300/30">
      <Segmented size="sm" onBar label="Genome build" value={build} onChange={requestBuild}
        title={`Genome of the alignments: gene models, coordinates and the reference bases fetched from the network follow it${filesBuild ? ` (the files' headers say ${filesBuild})` : ''}. With views open, the other human build asks first: its coordinates over the views', or everything moved to it. Custom: any genome, its reference from your FASTA and its genes from your GFF3 / GTF / BED files.`}
        options={(['GRCh38', 'GRCh37', 'custom'] as Assembly[]).map(b => (b === 'custom' ? {
          value: b, label: 'Custom', hint: 'Any genome (another organism or assembly): the reference from your FASTA, gene models from your GFF3 / GTF / BED files, coordinates on the FASTA\'s sequence names; the annotations of the human genome (dbSNP, ClinVar, GTEx, gnomAD…) are off',
        } : {
          value: b, label: b, hint: `${b} / ${b === 'GRCh38' ? 'hg38' : 'hg19'}${liftTo === b && b !== build ? ` · its coordinates shown over the ruler (click for the options)` : ''}${filesBuild === b ? ' · the build of the files' : ''}`,
          dot: liftTo === b && b !== build ? '#0f766e' : undefined,
        }))} />
      <Icon name="search" size={15} className="text-bar-muted" />
      <GeneSuggest value={gene} onChange={setGene} local={views.map(v => v.opened.geneName)} files={annotInfo.length ? suggestFromFiles : undefined} remote={build !== 'custom'}
        placeholder={build === 'custom' ? 'Gene, ID or contig:pos…' : 'Gene, ENSG or chr:pos…'} ariaLabel="Gene or locus"
        title={build === 'custom'
          ? 'A gene name or ID of your annotation files, or coordinates on the FASTA\'s sequence names (contig_1:1,000-5,000, or a sequence name alone): the gene at the locus is opened, else the region itself. Names are suggested from your files from the third letter.'
          : 'A gene symbol, an ENSG id, or coordinates (chr17:43,094,464 or chr17:43,000,000-43,100,000: the gene at the locus is opened). Gene names are suggested from the third letter (your annotation files first, then HGNC).'}
        className="flex-1 min-w-0 bg-transparent outline-none text-sm text-bar-text placeholder:text-bar-muted" />
      <button type="submit" disabled={busy || !gene.trim()} onClick={e => { forceNewView.current = e.shiftKey; }} title="Open the gene or the locus: its view when it has one already, a new one with Shift" className="h-7 px-3 rounded-lg text-xs font-semibold bg-accent-600 text-white disabled:opacity-40 hover:bg-accent-700">{busy ? '…' : 'Open'}</button>
    </form>
  );
  /** The registered views as tabs: click one to reopen it, × to forget it. */
  /** "Open in the viewer" of a scan's call (the CNVs page is closed first): the view the scan was made from, moved to the call */
  const cnvGoTo = (l: { chrom: string; start: number; end: number }, pad?: number, fromTab: number | null | undefined = cnvScan?.fromTab) => {
    const from = fromTab;
    if (from != null && from !== activeIdRef.current && views.some(v => v.id === from)) { pendingNav.current = { l, pad }; navRef.current = null; activateTab(from); }
    else navRef.current?.(l, pad);
  };
  const cnvOpenRef = useRef(cnvGoTo); cnvOpenRef.current = cnvGoTo;
  /** the address is the viewer's again (#cgh while the CNVs page was open) */
  const viewerAddress = () => setTimeout(() => { try { history.replaceState(history.state, '', svLinkHref(null, build === 'custom' ? 'GRCh38' : build, null)); } catch { /* a sandboxed frame */ } }, 0);
  /** the CNVs page opened on a scan's patient, straight from the viewer; its back control returns to the view the scan was made from, as it was left */
  const cnvOpenPage = (scan: { cghKey: string; fromTab: number | null }) => cnvOpenFromViewer(scan.cghKey, scan.fromTab);
  /** the CNVs page opened from the viewer (the Apps menu, a scan, #cgh): on a patient when given; its back control returns to the
   *  viewer (the view it was opened from) */
  const cnvOpenFromViewer = (cghKey: string | null, fromTab: number | null = activeIdRef.current) => {
    const label = backLabel(fromTab);
    try { history.replaceState(history.state, '', svLinkHref(null, 'GRCh38', 'cgh')); } catch { /* a sandboxed frame */ }
    cgh.openFrom(cghKey, { label, go: () => {
      viewerAddress();
      if (fromTab != null && fromTab !== activeIdRef.current && viewsRef.current.some(v => v.id === fromTab)) activateTab(fromTab);
    } });
  };
  /** the scan's shortcut, after the views: opens the CNVs page on its patient; × removes the shortcut (the patient stays on the page) */
  /** the Apps menu: the CNV screen's panel opened from it */
  const [scanAsk, setScanAsk] = useState<{ key: number; sampleId?: number; all?: boolean } | null>(null);
  /** the SV browser's last search (an exported page's, at first): its tile says so, Open reopens it, the export keeps it */
  const [svLast, setSvLast] = useState<{ text: string; build: GenomeBuild } | null>(() => EMBEDDED?.apps?.sv ?? null);
  /** the Splicing signature app: open, and its scorings (counts kept, scores computed from them) */
  const [sigOpen, setSigOpen] = useState(false);
  /** bumped by the page's Clear: the page mounted afresh */
  const [sigKey, setSigKey] = useState(0);
  const [sigRuns, setSigRuns] = useState<SplicingRun[]>(() => (EMBEDDED?.apps?.splicing as SplicingRun[] | undefined) ?? []);
  const sigRunsRef = useRef(sigRuns);
  sigRunsRef.current = sigRuns;
  /** the same, for the export (a callback made once) */
  const svLastRef = useRef(svLast); svLastRef.current = svLast;
  /** the CNVs page's state, followed for the tiles' marks */
  const cghNow = useCgh();
  // the viewer's files the CNVs page can use, listed in its bar: the DNA alignments (their CNV screen) and the bedGraphs of log2 ratios
  const cnvViewerFiles = useMemo(() => EMBEDDED || build === 'custom' ? undefined : {
    alignments: samples.filter(x => (x.kind === 'bam' || x.kind === 'cram') && !x.embedded && !x.pending && x.lib?.type !== 'rna').map(x => ({ id: x.id, name: x.name, kind: x.kind })),
    bedgraphs: signalRef.current.filter(x => x.info.format === 'bedgraph' && x.info.profile.kind === 'log2' && x.source)
      .map(x => ({ file: x.info.file, name: x.info.track.name || x.info.file, source: x.source! })),
    scan: (id: number) => setScanAsk({ key: Date.now(), sampleId: id }),
    scanOff: isHumanBuild(build) ? undefined : 'The CNV screen reads human builds only (GRCh38 / GRCh37)',
  }, [samples, signalInfo, build]); // eslint-disable-line react-hooks/exhaustive-deps
  // an exported page: its CNVs page's patients put back (closed; the Apps menu shows them)
  useEffect(() => {
    const packed = EMBEDDED?.apps?.cnvs;
    if (!packed || cgh.get().files.length) return;
    try { cgh.restore(fromBase64(packed)); } catch (e) { console.warn('[sashimi] the CNVs of this page could not be read', e); }
  }, []);
  // a #cgh link: the CNVs page at once (after the restore above, which closes it)
  const cnvOpenRefPage = useRef(() => cnvOpenFromViewer(null)); cnvOpenRefPage.current = () => cnvOpenFromViewer(null);
  useEffect(() => { if (PAGE_LINK === 'cgh') cnvOpenFromViewer(null); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  // the CNV screen's panel lives on the CNVs page: a request to open it is not replayed when the page opens again
  useEffect(() => { if (!cghNow.open) setScanAsk(null); }, [cghNow.open]);
  // the CNVs page emptied (its Clear, or every patient closed): the scan's shortcut goes with its patient
  useEffect(() => { if (!cghNow.files.length) setCnvScan(null); }, [cghNow.files.length]);
  /** the apps and their actions, on what is open now (read when the menu opens) */
  const scannable = samples.filter(x => (x.kind === 'bam' || x.kind === 'cram') && !x.embedded && !x.pending);
  const appsNow = (): AppEntry[] => {
    const human = isHumanBuild(build), v = viewerStateRef.current?.view ?? null;
    const svAt = (op: 'del' | 'dup') => () => { if (!v) return; setSvInit({ text: `${v.chrom}:g.${v.start}_${v.end}${op}`, build: build as GenomeBuild, key: Date.now() }); setSvBrowser(true); };
    const patients = cghNow.files.flatMap(f => f.samples).length;
    const pl = (n: number, w: string) => `${n} ${w}${n === 1 ? '' : 's'}`;
    const apps: AppEntry[] = [
      { id: 'sv', section: 'dna', name: 'SV browser', ...APP_LOOK.sv, description: 'A rearrangement as HGVS or ISCN, drawn on its chromosome with its genes',
        badge: human ? undefined : { text: 'human only', tone: 'need' },
        data: svLast ? `Last search: ${svLast.text} (${svLast.build})` : undefined,
        actions: [
          { label: svLast ? 'Reopen' : 'Open', primary: true, disabled: !human, title: svLast ? `The SV browser on its last search: ${svLast.text}` : 'Type a structural variant as HGVS (NC_000020.11:g.[…del;…inv;…del]) or ISCN',
            run: () => { if (svLast) setSvInit({ text: svLast.text, build: svLast.build, key: Date.now() }); setSvBrowser(true); } },
          { label: 'View as deletion', disabled: !human || !v, title: v ? `The genes of the view deleted: ${v.chrom}:g.${v.start}_${v.end}del` : 'Open a gene or locus first', run: svAt('del') },
          { label: 'as duplication', disabled: !human || !v, title: v ? `The view duplicated in tandem: ${v.chrom}:g.${v.start}_${v.end}dup` : 'Open a gene or locus first', run: svAt('dup') },
        ] },
      { id: 'cnvs', section: 'dna', name: 'CNVs', ...APP_LOOK.cnvs, description: 'Array-CGH and sequencing calls, each classified and drawn',
        badge: human ? undefined : { text: 'human only', tone: 'need' },
        data: patients ? `${pl(patients, 'patient')} loaded: ${cghNow.files.flatMap(f => f.samples.map(x => x.name)).slice(0, 4).join(', ')}${patients > 4 ? '…' : ''}` : undefined,
        status: patients ? `${pl(patients, 'patient')} loaded` : undefined,
        actions: [
          { label: 'Open', primary: true, disabled: !human, title: 'The CNVs page: load array-CGH tables, WisecondorX files, bedGraph, CNVkit .cnr, BED or VCF', run: () => cnvOpenFromViewer(null) },
          ...(cnvScan ? [{ label: 'Last scan', title: 'The patient of the last CNV screen', run: () => cnvOpenPage(cnvScan) }] : []),
        ] },
      (() => {
        const rna = scannable.filter(x => x.lib?.type !== 'dna');
        const last = sigRuns[sigRuns.length - 1], all = last ? runScores(last) : [];
        const sc = all.length ? { sig: { name: all.map(r => r.sig.name.replace(/^RNU4-2 /, '')).join(' / ') }, samples: all[0].samples.map(x => ({ ...x, probability: Math.max(...all.map(r => r.samples.find(y => y.sample === x.sample)?.probability ?? -1)) })) } : null;
        const tested = sc?.samples.filter(x => x.role === 'case') ?? [];
        const entry: AppEntry = { id: 'splicing', section: 'rna', name: 'Splicing signature', glyph: <ClassifierIcon size={28} />, colors: ['#7c3aed', '#db2777'],
          description: 'A validated splicing signature (RNU4-2 / ReNU) scored in RNA-seq',
          badge: build !== 'GRCh38' ? { text: 'GRCh38 only', tone: 'need' } : !rna.length ? { text: 'needs RNA BAM', tone: 'need' } : { text: 'beta', tone: 'new' },
          data: sc ? `${sc.sig.name}: ${tested.map(x => `${x.sample} P(case) ${x.probability < 0 ? '—' : x.probability.toFixed(2)}`).join(', ') || `${sc.samples.length} samples`}` : undefined,
          status: sigRuns.length ? `${sigRuns.length} scoring${sigRuns.length === 1 ? '' : 's'}` : undefined,
          actions: [{ label: sigRuns.length ? 'Reopen' : 'Open', primary: true, title: "Count a signature's splicing events in the RNA-seq samples and score them against the controls", run: () => setSigOpen(true) }] };
        return entry;
      })(),
    ];
    // the Splicing signature is not part of the release: listed where unreleased features show, elsewhere only where it already holds scorings (a session, an exported page)
    return apps.filter(x => unreleased() || x.id !== 'splicing' || sigRuns.length > 0);
  };
  /** the CNV screen: its panel only, opened from its tile in the Apps menu (under the Apps button) */
  const cnvScreen = build !== 'custom' ? (<DepthScanButton bare ask={scanAsk} ds={ds} samples={samples} build={build} chromOfView={() => viewerStateRef.current?.view.chrom ?? shown?.chrom ?? null} onResult={(r, last) => {
              const fromTab = activeIdRef.current;
              registerScanReads(r, ds, {
                viewer: (l, pad) => { cgh.setOpen(false); setSvBrowser(false); setSvInit(null); viewerAddress(); cnvOpenRef.current(l, pad, fromTab); },
                // the SV browser's own entry (a description given to its search box, as a #sv= link does), on the scan's build
                svBrowser: text => { cgh.setOpen(false); setSvInit({ text, build: r.build, key: Date.now() }); setSvBrowser(true); },
              });
              registerScan(r, ds);
              // several scans asked (all DNA samples): the CNVs page opens on the last
              setCnvScan({ ...r, fromTab }); if (last) cnvOpenPage({ cghKey: r.cghKey, fromTab });
            }} />) : null;
  const cnvTab = cnvScan && build !== 'custom' ? <CnvScanShortcut key="cnv" scan={cnvScan} from={views.find(v => v.id === cnvScan.fromTab)?.label ?? null} onOpen={() => cnvOpenPage(cnvScan)} onClose={() => setCnvScan(null)} /> : null;
  /** the Splicing signature page, as a tab after the views once something has been scored: a click reopens it */
  const sigTab = sigRuns.length ? (
    <span key="sig" onClick={() => setSigOpen(true)} data-sig-tab
      className="inline-flex items-center gap-1.5 h-7 pl-2.5 pr-1.5 rounded-lg text-xs font-medium border cursor-pointer whitespace-nowrap bg-bar-ctrl border-violet-400/60 text-bar-text hover:border-violet-300"
      title="The Splicing signature page: its scorings (a click reopens it)">
      <ClassifierIcon size={14} color="#c4b5fd" />Signature
      {(() => { const r = runScores(sigRuns[sigRuns.length - 1]); const top = Math.max(-1, ...r.flatMap(x => x.samples.filter(y => y.role === 'case').map(y => y.probability ?? -1))); return top >= 0 ? <span className={`rounded px-1 text-[11px] font-bold ${top >= 0.5 ? 'bg-rose-500 text-white' : 'bg-bar-line text-bar-muted'}`}>{top >= 0.5 ? 'case-like' : 'control-like'}</span> : null; })()}
      <button onClick={e => { e.stopPropagation(); if (window.confirm('Forget the splicing signature scorings?')) setSigRuns([]); }} className="w-4 h-4 grid place-items-center rounded text-bar-muted hover:text-red-400" title="Forget the scorings" aria-label="Forget the scorings"><Icon name="x" size={12} /></button>
    </span>
  ) : null;
  /**
   * A signature's event opened from its page: a new view of the event (its gene, the event's window), with the sample and
   * a control as its two tracks, the two forms drawn out
   */
  const openSignatureEvent = async (smp: { id?: number; name: string }, ctl: { id?: number; name: string } | null, e: A5ssEvent, note: string) => {
    setSigOpen(false);
    const lo = Math.min(e.ls, e.fs), hi = Math.max(e.le, e.fe), pad = Math.max(60, Math.round((hi - lo) * 0.15));
    const genes = await ds.getRegionGenes(e.chrom, lo + 1, hi).catch(() => []);
    const g = genes.find(x => x.gene_name === e.gene) ?? genes[0];
    const plus = e.strand === '+';
    const isoforms: IsoformFocus = {
      gene: e.gene, chrom: e.chrom, strand: e.strand, note,
      long: plus ? { start: e.le, end: e.fs } : { start: e.fe, end: e.ls },
      short: plus ? { start: e.se, end: e.fs } : { start: e.fe, end: e.ss },
      alt: plus ? { start: e.se, end: e.le } : { start: e.ls, end: e.ss },
    };
    const view = { start: Math.max(1, lo + 1 - pad), end: hi + pad };
    openNew({ geneName: g?.gene_name ?? e.gene, chrom: e.chrom, start: g?.start ?? view.start, end: g?.end ?? view.end, view, mark: null, isoforms });
    // the two tracks: the sample, then the control (by the page's sample ids; a scoring read from an rMATS file has none)
    const ids = [smp.id, ctl?.id].filter((x): x is number => x != null && samples.some(s => s.id === x));
    if (ids.length) pendingSettingsRef.current = { ...(pendingSettingsRef.current ?? {}), shownSamples: ids };
  };
  const viewTabs = [...views.map(v => (
    <span key={v.id} onClick={() => activateTab(v.id)}
      className={`inline-flex items-center gap-1.5 h-7 pl-2.5 pr-1.5 rounded-lg text-xs font-medium border cursor-pointer whitespace-nowrap ${v.id === activeId ? 'bg-accent-600 border-accent-600 text-white' : 'bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300'}`}
      title={`${v.opened.geneName} · ${fmtLocus(v.opened.chrom, v.opened.view?.start ?? v.opened.start, v.opened.view?.end ?? v.opened.end)}${v.id === activeId ? ' · shown' : ' · click to reopen with its options'}`}>
      {v.label}
      <button onClick={e => { e.stopPropagation(); closeTab(v.id); }} className={`w-4 h-4 grid place-items-center rounded ${v.id === activeId ? 'text-accent-100 hover:text-white' : 'text-bar-muted hover:text-red-400'}`} title="Forget this view" aria-label="Forget this view"><Icon name="x" size={12} /></button>
    </span>
  )), cnvTab, sigTab];
  // the DEV banner can be dismissed; remembered in this browser for this build (a new dev build shows it again), and the
  // version pill and the footer still say "dev"
  const devKey = DEV ? `sashimi.devBanner.hidden.${DEV.sha || DEV.date || DEV.branch}` : '';
  const [devHidden, setDevHidden] = useState(() => { try { return !!DEV && localStorage.getItem(devKey) === '1'; } catch { return false; } });
  const hideDevBanner = () => { setDevHidden(true); try { localStorage.setItem(devKey, '1'); } catch { /* private mode: hidden for this visit only */ } };
  // the report warning in full once per tab session, then a small 'i' holding it
  const [warnFull] = useState(() => { try { const seen = sessionStorage.getItem('sashimi.reportWarnSeen'); sessionStorage.setItem('sashimi.reportWarnSeen', '1'); return !seen; } catch { return true; } });
  const versionPill = (
    <span className="px-1.5 py-0.5 rounded-full text-[11px] font-semibold leading-none bg-bar-ctrl text-accent-300" title={`Sashimi viewer ${VERSION}${DEV ? ' · development build' : ''}`}>{VERSION_TAG}{DEV ? ' · dev' : ''}</span>
  );
  const brandNote = 'Files are read in your browser and never uploaded. Gene models (RefSeq, UCSC API) and reference bases come from the network unless you add a FASTA.';

  if (HOSTED && !HOST_TRUSTED) return <p className="p-6 text-sm text-red-700" role="alert">This viewer is driven only by a page of its own server ({window.location.origin}): put both on the same one, or frame it with #config=… instead.</p>;
  if (hostWait) return <p className="p-6 text-sm text-gray-500">Opening the viewer…</p>;
  return (
    <div className="min-h-screen bg-page text-gray-900" onDragOver={e => e.preventDefault()} onDrop={onDrop}>
      {DEV && !devHidden && (
        <div className="px-5 py-1.5 text-xs font-semibold text-white flex flex-wrap items-center gap-x-3 gap-y-1"
          style={{ background: 'repeating-linear-gradient(135deg, #b91c1c 0 14px, #dc2626 14px 28px)' }}>
          <span className="px-1.5 py-0.5 rounded bg-white text-red-700 tracking-wider">DEV MODE</span>
          <span>Unreleased build from branch <code>{DEV.branch}</code>{DEV.sha ? <> · commit <code>{DEV.sha}</code></> : null}{DEV.date ? ` · built ${DEV.date}` : ''} · not for clinical use.</span>
          <a href={DEV.stable} className="underline ml-auto">Go to the stable version →</a>
          <button onClick={hideDevBanner} className="w-5 h-5 grid place-items-center rounded hover:bg-white/20" title="Hide this banner (for this build, in this browser; the version pill still says dev)" aria-label="Hide the DEV banner"><Icon name="x" size={12} /></button>
        </div>
      )}
      <header className="bg-bar border-b border-bar-line">
        {/* Row 1: brand, samples (or the views when the panel is folded), search, session and export. Row 2: views, known variants, the clinical note. */}
        <div className="flex flex-wrap items-center gap-x-4 gap-y-2 px-5 py-2.5">
          <div className="flex items-center gap-2.5 shrink-0" title={brandNote}>
            <Logo size={30} />
            <h1 className="text-base font-bold tracking-tight leading-tight text-bar-text">Sashimi viewer</h1>
            {versionPill}
            {/* the CNV screen's panel opens here, under the Apps button (its own button hidden) */}
            <AppsMenu apps={appsNow()} />
          </div>
          {!panelHidden ? (
            <div className="flex flex-wrap items-center gap-1.5 min-w-0" aria-label="Samples">
              {/* the files, one pill per kind (FileGroups): each opens the list of its files */}
              <FileGroups samples={samples} renaming={renaming} setRenaming={setRenaming} renameSample={renameSample} removeSample={removeSample}
                makePrimary={makePrimary} cycleLibrary={cycleLibrary} cycleStrand={cycleStrand} sampleDetails={id => setDetails({ kind: 'sample', id })}
                libBadge={libBadge} strandBadge={strandBadge} strandTitle={strandTitle} sizeLabel={sizeLabel}
                vcfs={vcfInfo} vcfLoading={vcfLoading} vcfDetails={name => setDetails({ kind: 'vcf', name })} removeVcf={removeVcf}
                annots={annotInfo} annotLoading={annotLoading} removeAnnotation={removeAnnotation}
                signals={signalInfo} signalLoading={signalLoading} removeSignal={removeSignal}
                links={links} link={(sid, onto) => setLinks(prev => linkSamples(prev, sid, onto))} unlink={sid => setLinks(prev => unlinkSample(prev, sid))} renameCondition={renameCondition}
                reference={fasta ? { label: fasta.fa.name, title: `Reference FASTA: ${fasta.fa.name}${fasta.fai ? ` with ${fasta.fai.name}` : ''}` }
                  : (() => { const e = annotInfo.find(i => i.embedded?.length); return e ? { label: `##FASTA of ${e.file}`, title: `Reference bases from the ##FASTA section of ${e.file}: ${e.embedded!.map(x => `${x.name} (${x.length.toLocaleString('en-US')} bp)`).join(', ')}` } : null; })()} />
              <Popover width={300} title="Add alignment files, a run folder or a reference FASTA (or drop them anywhere on the page)"
                buttonClass="inline-flex items-center gap-1 h-7 px-2.5 rounded-full text-[12.5px] border border-dashed border-bar-line text-bar-muted hover:text-bar-text hover:border-accent-300 whitespace-nowrap"
                button={<><Icon name="plus" size={13} />{samples.length ? 'Add' : 'Add files'}</>}>
                {close => (
                  <>
                    <MenuItem icon="folder" label={runFolder ? `Run folder · ${runFolder.name}` : 'Run folder…'} onClick={() => { close(); void chooseFolder(); }}
                      hint="Every BAM/CRAM (with its index) and FASTA inside it is listed; sessions record the files by their path in it"
                      title="Choose the run folder: every BAM/CRAM (with its index) and FASTA inside it is listed, without being read, and sessions record the files by their path inside this folder. Chrome and Edge remember the folder so a session reopens it after one click. Nothing is uploaded: if the browser's dialog says so, that is its own wording for letting this page read the files." />
                    <MenuItem icon="file" label="Files…" hint="BAM/CRAM with their .bai/.crai, a FASTA with its .fai (and .gzi), gene models (GFF3, GTF, BED; a large one bgzipped with its .tbi), variants (VCF; a large one bgzipped with its .tbi / .csi)" onClick={() => { close(); void chooseFiles(); }}
                      title="Add individual files: BAM/CRAM with their .bai/.crai, a FASTA with its .fai (and .gzi)" />
                    {!urlForm ? (
                      <MenuItem icon="globe" label="From URL…" hint="BAM/CRAM or VCF on a web server, read in parts: nothing is downloaded whole" onClick={() => setUrlForm(true)}
                        title="Add alignment or variant files from a web server (http/https): only the header, the index and the regions shown are fetched, with HTTP Range requests. The server must allow this page (CORS) unless the page is served from the same server." />
                    ) : (
                      <form className="mx-1 my-1 p-1.5 rounded-lg bg-slate-50 border border-slate-200 space-y-1.5"
                        onSubmit={e => { e.preventDefault(); const text = urlText; setUrlErrors([]); void addUrls(text).then(r => { if (!r.msgs.length) { setUrlText(''); setUrlForm(false); close(); } else { setUrlText(r.failed.join('\n')); setUrlErrors(r.msgs); } }); }}>
                        <label className="block text-[11.5px] text-slate-500">One BAM, CRAM or VCF URL per line (its index URL after it, on the same line, if it is not beside it)
                          <textarea value={urlText} onChange={e => setUrlText(e.target.value)} rows={3} spellCheck={false} autoFocus aria-label="File URLs"
                            placeholder="https://server/run42/patient1.bam"
                            onKeyDown={e => { if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) { e.preventDefault(); (e.currentTarget.form as HTMLFormElement).requestSubmit(); } }}
                            className="mt-1 w-full border border-slate-200 rounded-md px-2 py-1.5 text-[11.5px] bg-white font-mono text-slate-800 outline-none focus:border-accent-300 resize-y" />
                        </label>
                        {urlErrors.length > 0 && <ul className="text-[11px] text-red-700 space-y-0.5 max-h-40 overflow-auto" role="alert">{urlErrors.map((m, i) => <li key={i}>{m}</li>)}</ul>}
                        <div className="flex gap-1.5">
                          <button type="submit" disabled={!urlText.trim() || !!intake} className="flex-1 inline-flex justify-center items-center gap-1.5 h-7 rounded-md text-xs font-medium bg-accent-600 text-white hover:bg-accent-700 disabled:opacity-40"><Icon name="plus" size={13} />Add</button>
                          <button type="button" onClick={() => { setUrlForm(false); setUrlErrors([]); }} className="px-2.5 h-7 rounded-md text-xs border border-slate-200 bg-white text-slate-600 hover:bg-slate-100">Cancel</button>
                        </div>
                      </form>
                    )}
                    <div className="mx-2.5 mt-1 pt-2 pb-1 border-t border-slate-100 text-[11.5px] text-slate-500">Or drop files, a folder or a session anywhere on the page. Files of this computer stay on it.</div>
                  </>
                )}
              </Popover>
              {intake && (
                <span className="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-full text-xs border border-accent-200 bg-accent-50 text-accent-800" role="status" data-intake>
                  <span className="inline-block w-3 h-3 rounded-full border-2 border-accent-500 border-t-transparent animate-spin" />
                  {intake}
                </span>
              )}
              {samples.some(s => s.pending) && (
                <span className="flex items-center gap-1 text-xs text-bar-muted" role="status">
                  <span className="inline-block w-3 h-3 rounded-full border-2 border-accent-500 border-t-transparent animate-spin" />
                  Processing {samples.filter(s => s.pending).length === 1 ? 'the file' : `${samples.filter(s => s.pending).length} files`}…
                </span>
              )}
            </div>
          ) : (
            <div className="flex flex-wrap items-center gap-1.5 min-w-0" title="Registered views: click one to reopen it, × to forget it; the search box opens a new one">
              {views.length === 0 ? <span className="text-xs text-bar-muted">no view yet: open a gene or a locus</span> : viewTabs}
            </div>
          )}
          {searchForm}
          <div className="flex items-center gap-2 ml-auto shrink-0">
            {!panelHidden && <>
              {/* a session file (JSON) records the files by name, the samples, the FASTA, the views and every option: saved and loaded with one button each */}
              <Popover width={340} label="Save session"
                title="Download the session as a JSON file: the alignment files by name (and path in the run folder), the sample names and order, the FASTA, every view with its gene, window and options, the groups and the known variants. Load it later and add the same files again."
                buttonClass={`inline-flex items-center gap-1.5 h-8 px-3 rounded-[6px] border text-[12.5px] font-medium whitespace-nowrap bg-bar-ctrl border-bar-line text-bar-text hover:bg-bar-line disabled:opacity-40 disabled:pointer-events-none`} disabled={!samples.length && !opened}
                button={<><Icon name="download" size={15} />Save session</>}>
                {close => (
                  <form className="p-1 space-y-2" onSubmit={e => { e.preventDefault(); close(); saveSession(); }}>
                    <label className="block text-[11.5px] text-slate-500">File name
                      <input value={sessionName} onChange={e => { setSessionName(e.target.value); setSessionNameEdited(true); }} spellCheck={false} autoFocus
                        className="mt-1 w-full border border-slate-200 rounded-lg px-2 py-1.5 text-xs bg-white font-mono text-slate-800 outline-none focus:border-accent-300" title="File name of the session to save (.json)" />
                    </label>
                    <button type="submit" className="w-full inline-flex justify-center items-center gap-1.5 h-8 rounded-lg text-xs font-medium bg-accent-600 text-white hover:bg-accent-700"><Icon name="download" size={14} />Download</button>
                  </form>
                )}
              </Popover>
              <button type="button" onClick={e => (e.currentTarget.nextElementSibling as HTMLInputElement | null)?.click()}
                className="inline-flex items-center gap-1.5 h-8 px-3 rounded-[6px] border border-bar-line bg-bar-ctrl text-bar-text text-[12.5px] font-medium whitespace-nowrap hover:bg-bar-line"
                title="Load a session JSON file, then add the alignment files it names (or let the page reopen them from the remembered run folder)">
                <Icon name="upload" size={15} />Load session</button>
              <input type="file" accept=".json,application/json" className="hidden" onChange={e => { const f = e.target.files?.[0]; if (f) loadSession(f); e.target.value = ''; }} />
              <Popover width={320} title="Export the views: a self-contained HTML page with the data embedded, or every view on one SVG page"
                buttonClass="inline-flex items-center gap-1.5 h-8 px-3 rounded-[6px] border border-bar-line bg-bar-ctrl text-bar-text text-[12.5px] font-medium whitespace-nowrap hover:bg-bar-line"
                button={<><Icon name="download" size={15} />Export<Icon name="chev" size={13} className="text-bar-muted" /></>}>
                {close => (
                  <>
                    <MenuItem icon="file" label={busy ? 'Export HTML…' : 'Export HTML'} disabled={busy || !opened || pageIsUnbuilt()} onClick={() => { close(); setExportDialog({ window: 'margin', readsCap: 'shown' }); }}
                      hint="This viewer with the data of every view embedded: opens anywhere, without the alignment files"
                      title={pageIsUnbuilt() ? 'The export needs the built viewer (sashimi-viewer.html), not the development page.' : 'Download a copy of this viewer with the data of every registered view embedded (coverage, junctions, retention counts of each window, gene models, options and groups, and the reads of the views whose reads track is on). Anyone can open it in a browser without the alignment files and switch between the views, zoom and pan inside them.'} />
                    <MenuItem icon="video" label={recording ? 'Stop the recording' : 'Record the screen'} onClick={() => { close(); if (recording) recorder.current?.stop(); else recorder.current?.start(); }}
                      hint={recording ? 'Then edit and save it' : 'After a 3-2-1 countdown: the drawings and dialogs as vectors, for a presentation (HTML page, SVG or video)'} />
                    <MenuItem icon="edit" label="Edit a recording…" disabled={recording} onClick={() => { close(); recorder.current?.openFile(); }}
                      hint="Open an HTML page saved editable, to change it" />
                    <MenuItem icon="image" label={views.length > 1 ? `SVG · ${views.length} views` : 'SVG'} disabled={busy || !views.length} onClick={() => { close(); void exportAllSvg(); }}
                      hint="Every view on one page, stacked under their titles (vector)"
                      title="Save every registered view on one SVG page, stacked under their titles (vector, publication-ready). Each tab is shown in turn while its plot is captured; the current view comes back at the end. The ⋯ menu of the plot saves the current view alone." />
                  </>
                )}
              </Popover>
            </>}
            <button onClick={togglePanel} aria-label={panelHidden ? 'Show the upper panel' : 'Hide the upper panel'}
              className="w-8 h-8 grid place-items-center rounded-[6px] border border-bar-line bg-bar-ctrl text-bar-muted hover:bg-bar-line hover:text-bar-text"
              title={panelHidden ? 'Show the upper panel again (files, session, known variants)' : 'Fold the panel away (files, session, known variants): the logo, the views and the search box stay on one line, so the plot takes the rest of the window'}>
              <Icon name={panelHidden ? 'panelDown' : 'panelUp'} size={16} />
            </button>
            <ClearButton onClear={clearViewer} disabled={!views.length && !knownVars.length && !gene.trim()}
              lose={(() => { const l = [views.length > 1 ? `the ${views.length} open views` : '', knownVars.length ? `the ${knownVars.length} variant${knownVars.length > 1 ? 's' : ''} of interest` : ''].filter(Boolean); return l.length ? `${l.join(' and ')} will be forgotten (Save session first to keep them).` : undefined; })()} />
          </div>
        </div>
        <input ref={folderInputRef} type="file" className="hidden" {...({ webkitdirectory: '', directory: '' } as any)} onChange={e => { if (e.target.files) onFolderInput(e.target.files); e.target.value = ''; }} />
        <input ref={fileInputRef} type="file" multiple className="hidden" accept={['.bam', '.bai', '.cram', '.crai', ...kindExtensions(), '.fa', '.fasta', '.fna', '.gz', '.fai', '.gzi', '.gff', '.gff3', '.gtf', '.bed', '.vcf', '.bgz', '.tbi', '.csi', '.bedgraph', '.bdg', '.bg', '.bw', '.bigwig', '.txt', '.tsv', '.csv', '.cnr', '.xls', '.xlsx', '.zip'].join(',')} onChange={e => { if (e.target.files) addFiles(e.target.files); e.target.value = ''; }} />
        {!panelHidden && (
          <div className="flex flex-wrap items-center gap-x-3 gap-y-1.5 px-5 pb-2.5">
            {(views.length > 1 || !!cnvTab || !!sigTab) && (
              <div className="flex flex-wrap items-center gap-1.5" title="Registered views: each gene or locus opened from the search box is kept as a tab with its own options. Click one to reopen it, × to forget it. Views are saved with the session and in the HTML export.">
                <span className="text-[11px] font-bold tracking-[.08em] uppercase text-bar-muted mr-0.5">Views</span>
                {viewTabs}
              </div>
            )}
            <div className="flex flex-wrap items-center gap-1.5" title="Variants of interest: each is drawn on every view (a panel under the transcript with its label, guide lines through the tracks) and can be jumped to from the viewer's Known variants menu. Saved with the session and the exported page.">
              <Popover width={460} flush title="Variants of interest: the list (click one to open its locus), and a box to add one"
                buttonClass="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border border-bar-line bg-bar-ctrl text-bar-text hover:bg-bar-line whitespace-nowrap"
                button={<><Icon name="marker" size={14} />Known variants
                  {knownVars.length > 0
                    ? <span data-known-count className="ml-0.5 min-w-[20px] px-1.5 rounded-full bg-rose-500 text-white text-[11px] font-bold leading-[18px] text-center">{knownVars.length}</span>
                    : <Icon name="plus" size={12} className="text-bar-muted" />}
                  <Icon name="chev" size={12} className="text-bar-muted" /></>}>
                {close => {
                  const q = knownFilter.trim().toLowerCase();
                  const shown = q ? knownVars.filter(v => `${v.label} ${v.text} ${v.chrom}:${v.start + 1} ${v.cdna ?? ''} ${v.hgvsg ?? ''}`.toLowerCase().includes(q)) : knownVars;
                  return (
                    <div className="text-xs text-slate-800" data-known-list>
                      {knownVars.length > 0 && (
                        <>
                          <div className="flex items-center gap-2 px-3 pt-2.5 pb-1.5 border-b border-slate-100">
                            <span className="font-semibold text-slate-900">{knownVars.length} variant{knownVars.length === 1 ? '' : 's'} of interest</span>
                            {knownVars.length > 8 && (
                              <input value={knownFilter} onChange={e => setKnownFilter(e.target.value)} placeholder="filter…" aria-label="Filter the known variants"
                                className="ml-auto w-[150px] border border-slate-200 rounded-md px-2 py-0.5 outline-none focus:border-accent-300" />
                            )}
                            <button onClick={() => { if (window.confirm(`Remove the ${knownVars.length} variants of interest?`)) forgetKnown([]); }}
                              className={`${knownVars.length > 8 ? '' : 'ml-auto '}text-[11px] text-slate-400 hover:text-red-600`} title="Remove every variant of interest">clear all</button>
                          </div>
                          <ul className="max-h-[300px] overflow-y-auto py-1">
                            {shown.map(v => {
                              // a label the user gave (not the gene and c. name, nor the text typed)
                              const customLabel = (k: KnownVariant) => !!k.label && k.label !== k.text && k.label !== k.cdna && k.label !== k.hgvsg && !(k.cdna && k.label.endsWith(k.cdna.replace(/^[^:]*:/, '')));
                              const locus = `${v.chrom || '?'}:${(v.start + 1).toLocaleString('en-US')}${v.end > v.start + 1 ? `-${v.end.toLocaleString('en-US')}` : ''}`;
                              return (
                                <li key={v.id} className="group flex items-center gap-2 px-3 py-1 hover:bg-rose-50">
                                  <span className="h-2.5 w-2.5 shrink-0 rounded-full bg-rose-600" />
                                  <button className="min-w-0 flex-1 text-left" disabled={!v.chrom}
                                    title={`${v.text}${v.label !== v.text ? ` · ${v.label}` : ''}${v.warning ? `\n⚠ ${v.warning}` : ''}\nClick to open its locus`}
                                    onClick={() => { close(); void open(`${v.chrom}:${Math.max(1, v.start + 1 - 40)}-${v.end + 40}`); }}>
                                    {/* the same layout whatever was typed: the transcript name (else the genomic one), the genomic name under it */}
                                    <div className="truncate font-mono text-[12px] font-medium text-slate-900 group-hover:text-rose-800" data-known-c>
                                      {v.cdna ?? v.hgvsg ?? (v.vcf ? v.text : locus)}
                                      {customLabel(v) && <span className="ml-1.5 font-sans text-[11px] font-normal text-slate-500">{v.label}</span>}
                                    </div>
                                    <div className="truncate font-mono text-[11px] text-slate-500" data-known-g>{v.cdna ? (v.hgvsg ?? locus) : v.hgvsg || v.vcf ? locus : 'a position, no allele given'}</div>
                                    {(() => {
                                      // a transcript name typed otherwise than HGVS writes it (ins for a dup, not at the 3′ end): what was typed
                                      const typed = isTranscriptHgvs(v.text) ? v.text.trim().replace(/^.*?:\s*/, '') : '', named = v.cdna?.replace(/^[^:]*:/, '') ?? '';
                                      return typed && named && typed.replace(/(del|dup)[ACGTN]+$/i, '$1').toLowerCase() !== named.toLowerCase()
                                        ? <div className="truncate text-[11px] text-slate-500" data-known-typed>typed as <span className="font-mono">{typed}</span></div> : null;
                                    })()}
                                    {v.warning && <div className="text-[11px] text-red-700 whitespace-normal" data-known-warning>⚠ {v.warning}</div>}
                                  </button>
                                  {v.gene && <span className="shrink-0 max-w-[140px] truncate text-[11.5px] font-semibold italic text-slate-700" title={`Gene${v.gene.includes(',') ? 's' : ''} at the variant: ${v.gene}`} data-known-gene>{v.gene}</span>}
                                  <button onClick={() => removeKnown(v.id)} className="shrink-0 text-slate-300 hover:text-red-600" title="Remove" aria-label={`Remove ${v.label}`}><Icon name="x" size={12} /></button>
                                </li>
                              );
                            })}
                            {!shown.length && <li className="px-3 py-2 text-slate-400">no variant matches “{knownFilter}”</li>}
                          </ul>
                        </>
                      )}
                      <div className={`px-3 pb-2.5 pt-2 ${knownVars.length ? 'border-t border-slate-100 bg-slate-50/60' : ''}`}>
                        <div className="mb-1.5 font-semibold text-slate-700">Add a variant of interest <span className="font-normal text-slate-400">(drawn on every view)</span></div>
                        <form onSubmit={e => { e.preventDefault(); addKnown(); }} className="p-1 space-y-2">
                          <input value={knownLocus} onChange={e => { setKnownLocus(e.target.value); setKnownError(null); }} placeholder="chr17:43,094,464 · chr19:g.54189435G>A · NM_024298.5:c.-101C>T" spellCheck={false} autoFocus aria-label="Variant locus"
                            className={`w-full border rounded-lg px-2 py-1.5 text-xs bg-white font-mono outline-none ${knownError ? 'border-red-400' : 'border-slate-200 focus:border-accent-300'}`}
                            title="Where the variant is: chr:position, chr:start-end, an HGVS genomic name (chr19:g.54189435G>A, NC_000019.10:g.54189435G>A), an HGVS name on a RefSeq transcript (NM_024298.5:c.-101C>T, NM_007294.4(BRCA1):c.68_69del: mapped to the genome by its RefSeq model, else by Ensembl) or a VCF-like line (19-54189435-G-A). Those naming their bases can be sent to SpliceAI and Pangolin from the viewer." />
                          <div className="flex gap-2">
                            <input value={knownLabel} onChange={e => setKnownLabel(e.target.value)} placeholder="label, e.g. BRCA1 p.Glu23Asp" aria-label="Variant label"
                              className="flex-1 border border-slate-200 rounded-lg px-2 py-1.5 text-xs bg-white outline-none focus:border-accent-300"
                              title="Text drawn next to the variant (gene and change, sample, anything); the locus itself when empty" />
                            <button type="submit" disabled={!knownLocus.trim() || knownBusy} className="px-3 rounded-lg text-xs font-medium bg-accent-600 text-white hover:bg-accent-700 disabled:opacity-40">{knownBusy ? 'Mapping…' : 'Add'}</button>
                          </div>
                          {knownError && <div className="text-[11.5px] text-red-600">{knownError}</div>}
                          {knownBusy && <div className="text-[11.5px] text-slate-500" role="status">Mapping the transcript name to the genome (RefSeq model from UCSC, else Ensembl Variant Recoder)…</div>}
                        </form>
                      </div>
                    </div>
                  );
                }}
              </Popover>
            </div>
            {warnFull
              ? <p className="ml-auto text-[11px] font-medium text-amber-300" role="note">⚠ {REPORT_WARN}</p>
              : <span className="ml-auto w-5 h-5 grid place-items-center rounded-full border border-amber-300/60 text-amber-300 text-[11px] font-bold cursor-help" role="note" tabIndex={0} title={REPORT_WARN} aria-label={REPORT_WARN}>i</span>}
          </div>
        )}
      </header>
      {pendingSession && (() => {
        const { matched, missing } = matchSession(pendingSession.file, samples);
        return (
          <div className="mx-5 mt-2 px-3 py-2 text-xs rounded-lg border border-accent-200 bg-accent-50 text-accent-900 flex flex-wrap items-center gap-x-3 gap-y-1">
            <span className="font-semibold">Session {pendingSession.name}</span>
            <span>{matched.length}/{pendingSession.file.samples.length} files present{missing.length ? ` · missing: ${missing.map(m => m.file).join(', ')}` : ''}</span>
            {missing.length > 0 && reopenState?.ready && (
              <button onClick={() => reopenSession(pendingSession.file, true)} className="px-2 py-0.5 rounded bg-accent-600 text-white hover:bg-accent-700 font-medium">Reopen the files</button>
            )}
            {missing.length > 0 && !reopenState?.ready && (
              <span className="flex items-center gap-1.5">
                {pendingSession.file.folder ? <>drop the folder <b>{pendingSession.file.folder}</b> on the page, or</> : 'drop the files on the page, or'}
                <button onClick={chooseFolder} className="px-2 py-0.5 rounded border border-accent-300 bg-white hover:bg-accent-100 font-medium">{pendingSession.file.folder ? 'Choose the folder' : 'Choose a folder'}</button>
                <button onClick={chooseFiles} className="px-2 py-0.5 rounded border border-accent-300 bg-white hover:bg-accent-100 font-medium">Choose files</button>
                <span className="text-accent-500">(the files stay on this computer; a browser dialog mentioning an upload only grants this page read access)</span>
              </span>
            )}
            {reopenState?.note && <span className="text-accent-600">{reopenState.note}</span>}
            {matched.length > 0 && missing.length > 0 && <button onClick={() => applySession(pendingSession.file)} className="px-2 py-0.5 rounded border border-accent-300 bg-white hover:bg-accent-100 font-medium">Open with the files present</button>}
            <button onClick={() => setPendingSession(null)} className="text-accent-500 hover:text-accent-800" title="Forget this session">×</button>
          </div>
        );
      })()}
      {EMBEDDED && (
        <div className="mx-5 mt-2 px-3 py-2 text-xs rounded-lg border border-emerald-200 bg-emerald-50 text-emerald-900">
          <b>Exported viewer</b> ({VERSION_TAG}) · {EMBEDDED.views.length} view{EMBEDDED.views.length === 1 ? '' : 's'} and {EMBEDDED.samples.length} sample{EMBEDDED.samples.length === 1 ? '' : 's'} embedded{EMBEDDED.saved ? ` on ${EMBEDDED.saved.slice(0, 10)}` : ''}: coverage, junctions and retention counts of each view's window are in this file, the alignment files are not needed for them.
          Other genes, the reads track and exon depths need the original BAM/CRAM files (add them with the buttons above){EMBEDDED.build === 'custom' ? '; other genes of this custom genome need its annotation files' : '; gene lookups, common SNPs and GTEx use the network when it is available'}.
        </div>
      )}
      {linkAsk && (
        <div className="mx-5 mt-2 px-3 py-2 text-xs rounded-lg border border-amber-200 bg-amber-50 text-amber-900 flex flex-wrap items-center gap-2" role="alert">
          <span className="flex-1 min-w-[240px]">
            This {linkAsk.by ?? 'link'} asks to open {linkAsk.foreign.length === 1 ? 'a file' : `${linkAsk.foreign.length} files`} from {linkAsk.hosts.map((h, i) => <span key={h}>{i ? ', ' : ''}<b className="font-mono">{h}</b></span>)}: {linkAsk.foreign.map(linkFileName).join(', ')}{linkAsk.files.length > linkAsk.foreign.length ? `, with ${linkAsk.files.length - linkAsk.foreign.length === 1 ? 'one' : linkAsk.files.length - linkAsk.foreign.length} from this page's server` : ''}. Open {linkAsk.files.length === 1 ? 'it' : 'them'} only if you trust {linkAsk.hosts.length === 1 ? 'that server' : 'those servers'}.
          </span>
          <button onClick={() => { const { files, answer } = linkAsk; setLinkAsk(null); if (answer) answer(true); else void addUrlItems(files); }} className="px-2.5 h-7 rounded-md font-medium bg-accent-600 text-white hover:bg-accent-700">Open the files</button>
          <button onClick={() => { linkAsk.answer?.(false); setLinkAsk(null); }} className="px-2.5 h-7 rounded-md border border-amber-300 bg-white hover:bg-amber-100">Ignore</button>
        </div>
      )}
      {(notes.length > 0 || error || (opened && !samples.length)) && (
        <div className="px-5 py-2 text-xs space-y-0.5">
          {opened && !samples.length && (
            <div className="text-accent-800">
              {LINK ? `${describeLink(LINK)} · ` : ''}No alignment yet: add the BAM or CRAM files (with their index) with the button above, or drop them on the page. They stay on this computer.
            </div>
          )}
          {notes.map((n, i) => <div key={i} className="text-gray-600">{n}</div>)}
          {error && <div className="text-red-600 whitespace-pre-line">{error}</div>}
        </div>
      )}
      {asmOther.length > 0 && (
        <div className="mx-5 my-1 flex flex-wrap items-center gap-x-3 gap-y-1 rounded-lg border border-amber-300 bg-amber-50 px-3 py-1.5 text-xs text-amber-900" role="alert">
          <span>
            <b>Genome build:</b> {asmOther.map(s => `${s.name} (${s.asm!.note})`).join(', ')} {asmOther.length > 1 ? 'are' : 'is'} not on {build}, the build the page uses:
            {asmOther.some(s => s.asm!.other && !s.asm!.build) ? ' the viewer has no annotation for that reference, so genes, coordinates and known variants will not match the reads.' : ' genes, coordinates and known variants will not match the reads.'}
          </span>
          {filesBuild && filesBuild !== build && (
            <button onClick={() => requestBuild(filesBuild)} className="h-6 px-2.5 rounded-md bg-amber-600 text-white font-semibold hover:bg-amber-700">Use {filesBuild}</button>
          )}
        </div>
      )}
      {sigOther.length > 0 && (
        <div className="mx-5 my-1 rounded-lg border border-amber-300 bg-amber-50 px-3 py-1.5 text-xs text-amber-900" role="alert" data-signal-build-warning>
          <b>Genome build:</b> {sigOther.map(f => `signal ${f.file} is ${signalBuildMismatch(f, build)}`).join('; ')}. Lift it over to {build}, or switch the page's build.
        </div>
      )}
      {!opened ? (
        <HomePage ready={samples.length ? `${samples.length} sample${samples.length > 1 ? 's' : ''}` : null} onAddFiles={() => void chooseFiles()}
          openApp={isHumanBuild(build) ? app => (app === 'sv' ? setSvBrowser(true) : cnvOpenFromViewer(null)) : null} />
      ) : (
        <div className="p-4">
          <div className="bg-white border border-slate-200 rounded-[11px] overflow-hidden shadow-[0_1px_2px_rgba(15,23,42,.06)]">
          <SashimiViewer key={viewerKey} geneName={shown!.geneName} geneId={shown!.geneId} chrom={shown!.chrom} geneStart={shown!.start} geneEnd={shown!.end}
            sampleId={samples[0]?.id ?? 0} sampleName={samples[0]?.name ?? ''} runId={0} darkMode={false} onClose={() => { if (activeId != null) closeTab(activeId); }} embedded closable={!EMBEDDED && views.length === 1} dataSource={ds}
            onNavigator={onNavigator} allowPrimarySwitch onPrimaryChange={makePrimary} initialView={shown!.view} initialMark={shown!.mark} isoformFocus={shown!.isoforms} initialReads={shown!.reads} sampleNames={sampleNames} knownVariantsVersion={knownSeq.current} onAddKnown={addKnownAllele} sampleTypes={sampleTypes} onLibraryEvidence={onLibraryEvidence} sampleStrands={sampleStrands} onStrandEvidence={onStrandEvidence} liftover={liftover} build={build}
            links={links} initialSettings={viewerInit} onViewControl={c => { viewControl.current = c; }} onPick={HOST_TRUSTED ? tellClick : undefined}
            onStateChange={s => { viewerStateRef.current = s; pendingSettingsRef.current = undefined; if (HOST_TRUSTED && s.gene.chrom) tellHost('locus', { chr: s.view.chrom, start: s.view.start - 1, end: s.view.end, gene: s.gene.name }); }} />
          </div>
        </div>
      )}
      <RecorderHost ref={recorder} names={samples.map(x => x.name)} onRecording={setRecording} />
      {details && (() => {
        if (details.kind === 'sample') {
          const s = samples.find(x => x.id === details.id);
          if (!s) return null;
          return <FileDetailsDialog onClose={() => setDetails(null)} target={{ kind: 'sample', sample: s, primary: samples[0]?.id === s.id, header: () => ds.sampleHeader(s.id),
            onPrimary: () => makePrimary(s.id), onRename: () => setRenaming({ id: s.id, value: s.name }), onRemove: () => removeSample(s.id) }} />;
        }
        const v = vcfRef.current.find(x => x.info.name === details.name);
        return v ? <FileDetailsDialog onClose={() => setDetails(null)} target={{ kind: 'vcf', vcf: v, onRemove: () => removeVcf(v.info.name) }} /> : null;
      })()}
      {sigOpen && <SplicingSignaturePage key={sigKey} onClear={() => { setSigRuns([]); setSigKey(k => k + 1); }} ds={ds} makeCounter={() => new SignaturePool(ds)} build={build} links={links} runs={sigRuns} onRuns={setSigRuns} onClose={() => setSigOpen(false)} onAddFiles={() => void chooseFiles()}
        back={backLabel()}
        samples={samples.filter(x => !x.embedded && !x.pending && x.kind !== 'vcf').map(x => ({ id: x.id, name: x.name, kind: x.kind, rna: x.lib?.type !== 'dna', strand: x.lib?.strand?.call }))}
        onOpenEvent={(smp, ctl, e, note) => void openSignatureEvent(smp, ctl, e, note)} />}
      {/* the CNVs page, its own page over the viewer; the CNV screen (its panel) is launched from its bar */}
      <CghPageSlot loadersFor={svLoadersFor} viewerFiles={cnvViewerFiles} screen={{
        need: !scannable.length ? 'needs BAM' : !isHumanBuild(build) ? 'human only' : undefined, panel: cnvScreen, run: () => setScanAsk({ key: Date.now() }),
        title: !scannable.length ? 'The CNV screen needs a BAM or CRAM: add one in the viewer first (Add files)' : !isHumanBuild(build) ? 'The CNV screen reads human builds only (GRCh38 / GRCh37)'
          : `The CNV screen's panel: choose the sample (${scannable.length > 1 ? `one of ${scannable.length}, or all the DNA ones` : 'the alignment loaded'}), the region and the depth's source` }} />
      {svBrowser && <SvBrowserDialog key={svInit?.key ?? 'sv'} build={build} loaders={svLoaders} loadersFor={svLoadersFor} initial={svInit ?? undefined} onSearch={(text, b) => setSvLast(text ? { text, build: b } : null)} onClose={() => { setSvBrowser(false); setSvInit(null); }} />}
      {exportProgress && (
        <div className="fixed inset-0 z-[60] bg-black/40 flex items-start justify-center p-6" role="status" aria-live="polite" data-export-progress>
          <div className="bg-white rounded-xl shadow-2xl border border-gray-200 w-full max-w-md text-gray-900 text-xs mt-16" onMouseDown={e => e.stopPropagation()}>
            <div className="flex items-center gap-3 px-4 py-3 border-b border-gray-200">
              <span className="inline-block w-5 h-5 rounded-full border-[3px] border-accent-500 border-t-transparent animate-spin shrink-0" />
              <div>
                <div className="font-bold text-sm">{exportProgress.title}</div>
                <div className="text-[11px] text-gray-500 mt-0.5">The data of every registered view is read from the files and written into one page. The download starts when it is finished: keep this tab open.</div>
              </div>
            </div>
            <div className="px-4 py-3 space-y-2">
              <div className="text-gray-700 truncate" title={exportProgress.step}>{exportProgress.step}</div>
              <div className="h-2 rounded-full bg-gray-200 overflow-hidden">
                <div className="h-full bg-accent-600 transition-[width] duration-300" style={{ width: `${Math.round(100 * Math.min(1, exportProgress.done / Math.max(1, exportProgress.total)))}%` }} />
              </div>
              <div className="text-[11px] text-gray-500">{Math.min(exportProgress.done, exportProgress.total)} of {exportProgress.total} step{exportProgress.total === 1 ? '' : 's'}</div>
            </div>
          </div>
        </div>
      )}
      {buildAsk && (() => {
        const b = buildAsk, lifted = liftTo === b, filesOnB = filesBuild === b;
        const filesSay = filesBuild ? `the files' headers say ${filesBuild}` : 'the files do not say their build';
        return (
          <div className="fixed inset-0 z-50 bg-black/40 flex items-start justify-center p-6 overflow-y-auto" onMouseDown={() => setBuildAsk(null)}>
            <div role="dialog" aria-label={`Switch to ${b}?`} className="bg-white rounded-xl shadow-2xl border border-gray-200 w-full max-w-xl text-gray-900 text-xs mt-16" onMouseDown={e => e.stopPropagation()}>
              <div className="flex items-start justify-between gap-4 px-4 py-3 border-b border-gray-200">
                <div>
                  <div className="font-bold text-sm">{b} with {views.length} view{views.length === 1 ? '' : 's'} open on {build}</div>
                  <div className="text-[11px] text-gray-500 mt-0.5">The views are drawn on {build} ({filesSay}). Choose what {b} should change.</div>
                </div>
                <button onClick={() => setBuildAsk(null)} className="text-gray-400 hover:text-gray-700 text-lg leading-none px-1" title="Close (Esc)">×</button>
              </div>
              <div className="px-4 py-3 space-y-2.5">
                <button onClick={() => { setLiftTo(lifted ? null : b); setBuildAsk(null); }} autoFocus
                  className={`w-full text-left rounded-lg px-3 py-2 ${filesOnB ? 'border border-gray-300 hover:bg-gray-50' : 'border-2 border-teal-500 bg-teal-50/60 hover:bg-teal-50'}`}>
                  <div className="font-semibold text-[12.5px] text-teal-900">{lifted ? `Remove the ${b} coordinates` : `Keep the views on ${build}, add the ${b} coordinates`}{!lifted && !filesOnB && <span className="ml-2 text-[11px] font-medium text-teal-700">recommended</span>}</div>
                  <div className="text-[11px] text-gray-600 mt-0.5">{lifted
                    ? `The line of ${b} positions over the ruler goes away; nothing else changes.`
                    : `Genes, reads and positions do not move. A second line over the ruler gives the ${b} position of each tick, the pointer gives both builds for any base, and the view's header shows its ${b} window (click to copy it). Lifted by Ensembl's assembly map (rest.ensembl.org): only the chromosome and the window's coordinates are sent.`}</div>
                </button>
                <button onClick={() => void switchAnnotation(b)}
                  className={`w-full text-left rounded-lg px-3 py-2 ${filesOnB ? 'border-2 border-accent-500 bg-accent-50/60 hover:bg-accent-50' : 'border border-gray-300 hover:bg-gray-50'}`}>
                  <div className="font-semibold text-[12.5px]">Move everything to {b}{filesOnB && <span className="ml-2 text-[11px] font-medium text-accent-700">recommended: the files are on {b}</span>}</div>
                  <div className="text-[11px] text-gray-600 mt-0.5">For files aligned on {b}. Gene models, known SNPs, GTEx and the searches use {b}; each open view is lifted to its {b} window and reopened with its options.</div>
                  {filesBuild && filesBuild !== b && <div className="text-[11px] text-red-700 mt-1">Your files are on {filesBuild}: on {b} the genes would no longer match the reads.</div>}
                </button>
              </div>
              <div className="flex justify-end px-4 py-3 border-t border-gray-200">
                <button onClick={() => setBuildAsk(null)} className="px-3 py-1 text-xs rounded border border-gray-300 bg-white hover:bg-gray-50">Cancel</button>
              </div>
            </div>
          </div>
        );
      })()}
      {exportDialog && (
        <div className="fixed inset-0 z-50 bg-black/40 flex items-start justify-center p-6 overflow-y-auto" onMouseDown={() => setExportDialog(null)}>
          <div className="bg-white rounded-xl shadow-2xl border border-gray-200 w-full max-w-xl text-gray-900 text-xs" onMouseDown={e => e.stopPropagation()}>
            <div className="flex items-start justify-between gap-4 px-4 py-3 border-b border-gray-200">
              <div>
                <div className="font-bold text-sm">Export HTML</div>
                <div className="text-[11px] text-gray-500 mt-0.5">One file, this viewer with the data of the {views.length || 1} registered view{views.length === 1 ? '' : 's'} embedded: gene models, and for every sample the coverage, junctions and retention counts of each view's window with its margins. The recipient opens it in a browser without the alignment files.</div>
              </div>
              <button onClick={() => setExportDialog(null)} className="text-gray-400 hover:text-gray-700 text-lg leading-none px-1" title="Close (Esc)">×</button>
            </div>
            <div className="px-4 py-3 space-y-3">
              <fieldset className="space-y-1">
                <legend className="font-medium mb-1">Window exported around each view · coverage, junctions, retention counts and reads</legend>
                {([['view', 'the view as shown: the recipient cannot pan outside it'], ['margin', 'the view with a margin of half its width on each side'], ['max', `the widest window: what the viewer itself loads around the view (up to ${MAX_FETCH_BP / 1e6} Mb for coverage and junctions, the view's reads window for reads, 100 kb unless set otherwise)`]] as const).map(([v, label]) => (
                  <label key={v} className="flex items-center gap-2"><input type="radio" name="exportWindow" checked={exportDialog.window === v} onChange={() => setExportDialog({ ...exportDialog, window: v })} />{label}</label>
                ))}
              </fieldset>
              <div className="font-semibold">Reads track · {viewsWithReads ? `${viewsWithReads} view${viewsWithReads === 1 ? '' : 's'} with the reads track on` : 'no view has the reads track on'}</div>
              <div className="text-[11px] text-gray-500">For those views the reads of every loaded sample are embedded over the same window, with the reference bases and the mismatches (the recipient can switch reads / collapsed and change Min VAF); read names are replaced by numbers. Views wider than their reads window (100 kb unless set otherwise, next to the Reads switch) have no reads track and are skipped.</div>
              <fieldset className="space-y-1">
                <legend className="font-medium mb-1">Reads per sample in that window</legend>
                {([['shown', 'standard: up to 20,000 reads (sampled evenly when the window holds more) · about 150 kB per sample and view'], ['dense', 'dense: up to 100,000 reads, for deep windows · under 1 MB per sample and view'], ['all', 'up to 500,000 reads (beyond, sampled evenly: the memory of the export) · exact at any zoom below that, a few MB per sample and view on a deep window']] as const).map(([v, label]) => (
                  <label key={v} className="flex items-center gap-2"><input type="radio" name="readsCap" checked={exportDialog.readsCap === v} onChange={() => setExportDialog({ ...exportDialog, readsCap: v })} disabled={!viewsWithReads} />{label}</label>
                ))}
              </fieldset>
            </div>
            <div className="flex items-center gap-2 px-4 py-3 border-t border-gray-200">
              <span className="text-[11px] text-gray-500">File name: <code>{(sessionName.trim() || defaultSessionName(opened?.geneName)).replace(/\.json$/i, '').replace(/\.html$/i, '')}.html</code></span>
              <span className="ml-auto flex gap-2">
                <button onClick={() => setExportDialog(null)} className="px-3 py-1 text-xs rounded border border-gray-300 bg-white hover:bg-gray-50">Cancel</button>
                <button onClick={() => { const o = exportDialog; setExportDialog(null); void exportHtml(o); }} className="px-3 py-1 text-xs rounded bg-emerald-600 text-white hover:bg-emerald-700 font-medium">Export</button>
              </span>
            </div>
          </div>
        </div>
      )}
      <footer className="px-5 py-3 text-[11px] text-slate-600 flex flex-wrap gap-x-3 gap-y-1">
        <span>Sashimi viewer {VERSION_TAG}</span>
        <span>·</span>
        <span>Benjamin Cogné (CHU Nantes, 2026)</span>
        <span>·</span>
        <ContactLink email="benjamin.cogne@chu-nantes.fr" subject="Sashimi viewer" up className="hover:text-accent-700" />
        <span>·</span>
        <a href="https://github.com/benjamin-cogne/Sashimi-viewer" target="_blank" rel="noopener noreferrer" className="hover:text-accent-700 underline decoration-dotted">github.com/benjamin-cogne/Sashimi-viewer</a>
        <span>·</span>
        <span>CC BY-NC 4.0</span>
        {DEV && <span className="text-red-700 font-semibold">DEV build {DEV.branch}{DEV.sha ? ` @ ${DEV.sha}` : ''}</span>}
      </footer>
    </div>
  );
}

// a phone gets the phone app (a variant, its view); an exported page and a deep link keep the page they were made for
ReactDOM.createRoot(document.getElementById('root')!).render(!EMBEDDED && !LINK && !CONFIG_LINK && !HOSTED && wantsPhone() ? <PhoneApp /> : <App />);
