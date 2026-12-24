import React, { useCallback, useEffect, useMemo, useReducer, useRef, useState } from 'react';
import { dnaSettingsOf, MIN_READS_DEFAULT, type DnaTrackSettings, type TrackKind } from './sashimi/trackSettings';
import { serializePlotSvg } from './sashimi/svgExport';
import { groupLinkedKeys, primaryAnalysis, type SampleLink } from './sashimi/sampleLinks';
import { logoColumns, similarity, splitCodonNeeds, cladeCells, keptDepth, regionScores, regionOwn, type LogoColumn, type MultizLike } from './sashimi/multizLogo';
import { latestClass, VDB_CLASS } from '../standalone/variantDb';
import { MULTIZ_MAX_BP, MULTIZ_SPECIES, MULTIZ_CLADES, CLADE_SHORT, cladeOf } from '../standalone/multiz';
import type { ElsewhereLink, LibraryStrand, LibraryType, StructuralEvidence } from './sashimi/types';
import { READS_WINDOW_CHOICES_BP, readsWindowOf, type SashimiDataSource } from './sashimi/datasource';
import type { TrackData as AnnTrackData, TrackItem } from '../standalone/annotation';
import type { TranscriptData, SampleCoverage, CoverageRun, JunctionArc, BoundarySpanning, BoundaryHint, ReadsResponse, AlignedRead, ReadGroup, VariantSite, AllTranscripts, TranscriptModel, GeneModel, ExonUsageResponse, CommonSnp, GtexTissue, KnownVariant, RegionHint, UnphasedSite, SvArc, DiscordantArc } from './sashimi/types';
import { findPairEvent, findSvEvent, svMergeTolerance } from '../standalone/svmerge';
import { Q_COLORS, binomialHalf, readEvidence, siteChecks, worstLevel, type QCheck, type QLevel, type ReadEvidence, type SiteObs } from './sashimi/siteQuality';
import { PHASE_HI, PHASE_LO, PHASE_MIN_DEPTH, sitePhase } from './sashimi/sitePhase';
import { METHYL_BLOCK_BP, callClass, thresholdAt, type MethylWindow } from '../standalone/methylation';
import {
  LINEAR_AXIS, holdsRuns, joinRuns, sparseRef, type SparseRef, equalIntronAxis, REMOVED_INTRON_V, defaultIntronV, displayedSegments, displayedBp, makeScale, panAnchor, makePanScale, panLayerHolds, toTxModel, intronsOf, canonicalContig,
  buildCoveragePaths, depthAt, maxDepthIn, type CoveragePaths,
  parseCdna, cdnaGenomicRange, parseExonQuery, exonGenomicRange,
  classifyJunction, layerJunctions, junctionKey, arcGeom, arcYAtX, arcPathIn,
  niceTicks, niceMax, formatBp, packReads, cdnaPosition, junctionHgvs, exonPsi, junctionAlternative, junctionFrame, codonsInWindow, parseLocus, exonPhases,
  usageIntervals, referenceExons, exonUsage, usageCohort, usageZ, exonSiteUsage,
  type TxModel, type Scale, type VirtualAxis, type JunctionInfo, type FrameInfo,
} from './sashimi/geometry';
import type { ExonPhase } from './sashimi/geometry';
import { fusionFrame, fusionHgvs, fusionPeptide, type FusionEnd, type FusionPeptide } from './sashimi/fusionFrame';
import SpliceCartoon from './sashimi/SpliceCartoon';
import type { ClinvarVariant } from './sashimi/clinvar';
import { TileCache, type TileClip } from './sashimi/browserTiles';
import { CCRE_CLASSES, CCRE_CLASS, ccreTitle, type Ccre, type CcreClass } from './sashimi/ccre';
import { signalColumns, columnsExtent, signalRange, SIGNAL_COLORS, fmtSignal, type SignalColumns, type SignalGraph, type SignalScale } from './sashimi/signalTrack';
import type { SignalInfo, SignalKind, SignalWindow } from '../standalone/signal';
import { signalBuildMismatch } from '../standalone/signal';
import { deltaClass, mergedTranscripts, type SplicePrediction, type SpliceSite, type SpliceTx } from './sashimi/spliceLookup';
import { classSourceText, clinvarClassOn, onGene, type ClinvarClass } from './sashimi/clinvarClass';
import VcfVariantPanel, { type VcfSelection } from './sashimi/VcfVariantPanel';
import { CONS, CONS_CATS, parseVcfHeader, parseVcfRecord, popFreqOf, scoresOf, vafOf, alleleKey, type GnomadFreq, alleleOf, alleleSpan, svEvent, svWhere, annotatedConsequences, filterPassed, sameTranscript, termText, zygosityOf, type ConsCat, type TxConsequence, type VcfHeader, type VcfRecord, type Allele } from './sashimi/vcfModel';
import { aa3, computeConsequence, gnomadKeyOf, hgvsC, hgvsG, seqFromWindows, txSequence, txWindows, type TxSeq } from './sashimi/vcfConsequence';
import SvCartoon from './sashimi/SvCartoon';
import { plainCopy } from './sashimi/SvNomenclatureBox';
import { jointOf, jointReads, TEMPLATE_SPAN, type SvJoint } from './sashimi/svJoint';
import { junctionsOfEvidence, type SvJunction } from './sashimi/svModel';
import { fusionStory, fusionStoryPossible, fusionWindows, pickDomains, spliceEvent, spliceStory, storyWindows, type SpliceStory } from './sashimi/spliceModel';
import { SNP_CHUNK, SNP_MAX_WINDOW, snpSourceLabel } from '../standalone/snps';
import { SPAN_EXON_ANCHOR, SPAN_INTRON_ANCHOR, SV_MIN_CLIP, SV_MIN_DELETION, breakpointsOf, clipConsensus, parseSa, hardClippedBases } from '../standalone/alignments';
import { HET_MIN, HET_MAX } from '../standalone/phasing';
import { READS_PHASE_CAP } from '../standalone/readsWindow';
import { HAP_MIN_DEPTH } from '../standalone/haplotypes';
import { mapqThreshold, plusStrand } from '../standalone/coverage';
import { callSites } from '../standalone/collapse';
import { JUNCTION_SNAP_BP, JUNCTION_SNAP_RATIO } from '../standalone/junctionSnap';
import { pairMates } from '../standalone/mates';
import type { ArcSupport } from '../standalone/arcSupport';
import { liftPos, liftRange, type LiftSegment } from '../standalone/liftover';
import { KNOWN_VARIANT_COLORS, KNOWN_VARIANT_KIND_NAMES, isPointVariant, knownVariantTitle, ncAccession } from './sashimi/knownVariants';
import VariantEditor, { type EditAllele, type AlleleNames } from './sashimi/VariantEditor';
import { GTEX_DEFAULT_FAVOURITES } from '../standalone/gtex';
import { CardHead, Icon, Segmented, Pill, Stepper, Select, Section, Sep, Bar, Popover, CategoryBar, Category, MenuItem, SwitchRow, PickButton, MinLengthField } from './sashimi/controls';
import { GeneSuggest } from './sashimi/GeneSuggest';
import { RepeatInspector } from './sashimi/RepeatInspector';
import { PairPhasePanel, type PairPhaseOrigin, type PairPicked } from './sashimi/PairPhasePanel';
import { startPanelDrag } from './sashimi/panelDrag';
import { variantCoordinates } from './sashimi/variantText';
import { RETENTION_FLANK, retentionEffect, retentionHgvs } from './sashimi/retention';
import { FLANK as REPEAT_FLANK, detectMotif, makeLocus, type RepeatLocus } from '../standalone/repeatScan';
import { STR_LOCI, type StrLocus } from '../standalone/strCatalog';
import { sumCoverage, poolJunctions, poolSpanning, poolStructural, aggregateJunctions, pctLabel, AGG_CLASS_LABEL, PSEUDO_EXON_MAX_BP, type AggEvent, type AggResult } from './sashimi/aggregate';

// ======================== Types ========================

interface SashimiViewerProps {
  /** tools the page adds to the viewer's toolbar, before the basket (the CNV screen of the standalone page) */
  toolbarExtra?: React.ReactNode;
  /** given, and given again when it changes, the way for the page to move the viewer to a locus (1-based, `pad` bp on each side): "Open in the viewer" of a CNV call */
  onNavigator?: (goTo: (locus: { chrom: string; start: number; end: number }, pad?: number) => void) => void;
  /** Receives a function moving the view to a place of the transcript shown, typed as in the search box (c.234, c.*30, exon 12, exons 3-5): null when it went there, else why not. */
  onInGeneNavigator?: (go: (query: string, opts?: { around?: number }) => Promise<string | null>) => void;
  /** Receives the way for the host to move the view and change No introns without remounting the viewer (ViewControl), so that nothing is read again. */
  onViewControl?: (control: ViewControl) => void;
  geneName: string;
  geneId?: string;
  chrom: string;
  /** 1-based inclusive gene bounds, as shown in the OUTRIDER / FRASER tables. */
  geneStart: number;
  geneEnd: number;
  /** Primary sample; 0 (or negative) means no alignment yet: the annotation, reference, known variants and GTEx still show, coverage waits for samples. */
  sampleId: number;
  sampleName: string;
  runId: number;
  darkMode: boolean;
  onClose: () => void;
  embedded?: boolean;
  /** a red × at the top right that closes the view, embedded too (the page's only view has no tab to close it from) */
  closable?: boolean;
  /** Called with a PNG of the current plot and the viewer context when the user clicks the basket camera. */
  onSnapshot?: (png: Blob, context: SashimiSnapshotContext) => Promise<void>;
  /** Where the data comes from: the application backend (apiDataSource) or local files (standalone). */
  dataSource: SashimiDataSource;
  /** Hide the "Add sample" picker (standalone viewer manages its own files). */
  hideSamplePicker?: boolean;
  /** Let the user promote any loaded sample to primary (first track, reference of the "unique junction" comparison). */
  allowPrimarySwitch?: boolean;
  /** Called when the user promotes a sample from inside the viewer, so the host can mirror it. */
  onPrimaryChange?: (sampleId: number) => void;
  /** Window to show at first instead of the whole gene (1-based inclusive), e.g. the locus the host was asked for. */
  initialView?: { start: number; end: number };
  /** Locus label to pin (1-based inclusive) when it is narrower than the initial window, e.g. the variant a deep link asked for. Undefined pins the initial window itself; null pins nothing (a reopened view). */
  initialMark?: { start: number; end: number } | null;
  /** Open with the reads track on (deep links at base resolution). */
  initialReads?: boolean;
  /**
   * An alternative 5′ splice site event to show (a splicing signature's event): its alternative stretch, the long and
   * the short form's donors, and their junctions to the flanking exon (introns, 0-based half-open) drawn out
   */
  isoformFocus?: IsoformFocus;
  /** Display names chosen by the host (renamed samples), by sample id; tracks follow without remounting. */
  sampleNames?: Record<number, string>;
  /** Bumped by the host when the known variants of the samples changed (variants of interest added or removed): they are fetched again. */
  knownVariantsVersion?: number;
  /** Adds a variant created on the reference bases (right click once they show) to the known variants; resolves to an error message, or null. */
  onAddKnown?: (v: { chrom: string; pos: number; ref: string; alt: string; label: string }) => Promise<string | null>;
  /** Library type of each sample (RNA-seq or genomic DNA), by sample id: DNA tracks show no junction arcs and no usage. */
  sampleTypes?: Record<number, LibraryType>;
  /** structural evidence (DNA tracks: arcs, pills, panel; RNA tracks: fusion junctions): computed and drawn unless false */
  svHints?: boolean;
  /** Orientation of each RNA sample's library (reverse, forward, unstranded), by sample id: the Strands option splits the stranded ones. */
  sampleStrands?: Record<number, LibraryStrand | undefined>;
  /**
   * Called once per sample and gene with the spliced reads of the gene's own introns: their number and the share of them
   * on the gene's strand under the reverse (dUTP) rule, the host's evidence for the library orientation.
   */
  onStrandEvidence?: (sampleId: number, evidence: { fraction: number; reads: number }) => void;
  /** Called after each coverage load with the spliced-read fraction of the reads counted (the window or more), the host's evidence for the library type. */
  onLibraryEvidence?: (sampleId: number, evidence: { reads: number; fraction: number; multiExon: boolean }) => void;
  /** Options to start with (a saved session, or the previous viewer's options when the host remounts it). */
  initialSettings?: Partial<ViewerSettings>;
  /**
   * RNA-seq samples linked as the conditions of one analysis (one patient: untreated and cycloheximide, fibroblasts and
   * blood…), the first the reference condition (linked in the page's header). Linked tracks are drawn together, and a
   * junction is unique to the primary analysis when no sample outside it has it.
   */
  links?: SampleLink[];
  /** Called whenever an option or the navigation changes, with everything a session file needs. */
  onStateChange?: (state: ViewerState) => void;
  /**
   * The window's coordinates in another build too, on a line over the ruler (the host lifts them: liftover.ts):
   * `from` is the build of the view (of the files and the annotation), `to` the other one. The view itself does not
   * move. `onRemove` takes the line away.
   */
  liftover?: { from: string; to: string; segments: (chrom: string, start: number, end: number, signal: AbortSignal) => Promise<LiftSegment[]>; onRemove?: () => void } | null;
  /** the genome build of the view ('GRCh38', 'GRCh37'): places the known repeat loci (strCatalog.ts) */
  build?: string;
  /** the plot alone, without the header (title row, toolbar, reads strip): a viewer shown as a panel of another page (the reads at a CNV call's ends) */
  bare?: boolean;
  /** a phone's screen (PhoneApp): narrow margins (the grips only), no legend, no footer, no label over a searched locus */
  compact?: boolean;
  /** put before the ids of the plot's SVG clip paths, so that several viewers on one page do not share them (default: none) */
  idPrefix?: string;
}

/** Every user option of the viewer, as stored in a session file. Samples are referred to by id (the host maps names ↔ ids). */
/** A variant studied with SpliceAI-lookup: what was asked, its name, and the answer (kept in sessions and exports). */
export interface SpliceStudy {
  chrom: string; pos: number; ref: string; alt: string;
  /** its name on the transcript shown (c.), else genomic */
  label: string;
  distance: number; masked: boolean;
  status: 'loading' | 'error' | 'done';
  error?: string;
  result?: SplicePrediction;
}
/** An A5SS event drawn out in the viewer: the two forms' junctions (introns, 0-based half-open) and the stretch between their donors. */
export interface IsoformFocus {
  gene: string; chrom: string; strand: '+' | '-';
  long: { start: number; end: number }; short: { start: number; end: number };
  alt: { start: number; end: number };
  /** a line under the labels (the signature, the counts) */
  note?: string;
}

/** What a host can change in a viewer it keeps mounted (the phone's card buttons), as a new viewer would open it. */
export interface ViewControl {
  /** Shows a window of the chromosome in view (1-based inclusive) with a mark pinned (null: none), as initialView and initialMark open it. */
  show: (view: { start: number; end: number }, mark: { start: number; end: number } | null) => void;
  /** Turns No introns on or off (initialSettings.noIntrons), the view kept on the same bases. */
  noIntrons: (on: boolean) => void;
}

export interface ViewerSettings {
  equalIntrons: boolean; allTranscripts: boolean; commonSnps: boolean; snpMinAf: number;
  /** the ClinVar track of pathogenic / likely pathogenic short variants (default off; human builds) */
  clinvar?: boolean;
  /** the ClinVar track shows the variants of uncertain significance too (default off) */
  clinvarVus?: boolean;
  /** the Conservation track: phyloP of each base, 100 vertebrates (default off; human builds) */
  conservation?: boolean;
  /** the conservation track's score: phyloP (default) or phastCons */
  consScore?: 'phylop' | 'phastcons';
  /** the Multiz track: a logo of the UCSC 100-vertebrate alignment, a codon a column in the coding sequence (default off; human builds) */
  multiz?: boolean;
  /** under the Multiz logo, every species aligned, a row each (default off) */
  multizRows?: boolean;
  /** the CADD track: PHRED of every substitution of each base (default off; human builds) */
  caddTrack?: boolean;
  /** the Regulatory track: ENCODE's candidate cis-regulatory elements (GRCh38) */
  regulatory?: boolean;
  /** width of every intron in equal-introns mode, bp-equivalents; null = default (median exon length, 80–300) */
  intronWidth: number | null;
  depthAxis: DepthAxis;
  /** minimum MAPQ of the alignments counted, one of MAPQ_THRESHOLDS (0 = all) */
  minMapq: number;
  reads: boolean; readsAll: boolean; readsSample: number | null; collapseReads: boolean; minVafPct: number;
  minJunctionReads: number; minUsagePct: number; arcLabels: 'reads' | 'usage'; intronRetention: boolean;
  /** no longer written: Min reads, then shared by RNA and DNA, was typed by the user (dnaSettingsOf reads it) */
  minJunctionReadsSet?: boolean;
  /** the DNA tracks' own reads, min VAF and least reads; absent = the RNA tracks' values (a state saved before they were separate) */
  dna?: DnaTrackSettings;
  viewMode: 'samples' | 'groups'; groups: { name: string; sampleIds: number[]; /** CSS colour chosen by the user; absent = palette */ color?: string }[];
  knownVariants: boolean;
  /** arcs the user hid by clicking them, as "chrom:start-end" (0-based half-open); they still count in the percentages */
  hiddenJunctions: string[];
  /** label size factor of individual junctions ("chrom:start-end" → 0.7–2.5), set from the junction panel; absent = 1 */
  labelScales?: Record<string, number>;
  /** transcript models removed from the "All transcripts" list by the user, in removal order (undo restores the last) */
  hiddenTranscripts?: string[];
  /** annotation files (by name) whose track is hidden; absent = every track shown */
  hiddenAnnTracks?: string[];
  /** signal files (bedGraph, bigWig) whose track is hidden */
  hiddenSignals?: string[];
  /** each signal track's choices: its scale (auto: the view; fixed: the kind's range; shared: with the tracks of its kind), graph and height */
  signalOpts?: Record<string, { scale?: SignalScale; graph?: SignalGraph; height?: number }>;
  /** annotation files (by name) whose track shows every transcript on its own row; absent = folded (one row per gene) */
  expandedAnnTracks?: string[];
  /** the protein view (Gene view › Protein): the view on the transcript's coding axis, the protein track under the sequence (default off) */
  vcfProtein?: boolean;
  /** the variant tracks taken off the protein ('clinvar', 'known', VCF track keys), each its own track (default: none, all of them drawn on it) */
  proteinOff?: string[];
  /** the introns removed altogether (the exons touch), with the protein view or not (default off); Equal introns gives way to it */
  noIntrons?: boolean;
  /** the variants studied with SpliceAI-lookup and their predictions (the Splicing predictions track) */
  spliceStudies?: SpliceStudy[];
  /** VCF consequence classes not drawn */
  vcfOff?: string[];
  /** VCF sample tracks: alleles below this fraction of the sample's reads (AD, AF / VAF) not drawn, % (default 0) */
  vcfMinVaf?: number;
  /** VCF tracks: alleles whose population frequency (gnomAD, from the file) is above this not drawn (default: all) */
  vcfMaxAf?: number;
  /** VCF tracks: frequencies from the gnomAD API for the alleles whose file gives none (default on; human builds) */
  vcfGnomadApi?: boolean;
  /** VCF tracks: alleles whose CADD PHRED (the file's, else CADD 1.7's from UCSC) is below this not drawn (default: all) */
  vcfMinCadd?: number;
  /** the VCF samples shown as tracks (vcf:<file>\t<sample>), in the order added: chosen in the sample picker as the BAMs are */
  vcfShown?: string[];
  /** the VCF files that choice covers (a file added since shows its default samples) */
  vcfFiles?: string[];
  /** long reads (ONT, PacBio): draw mismatches and indels only at called variant sites (default on) */
  consensusMode?: boolean;
  /** no longer used (the long-read minimum indel size was removed: Consensus mode draws indels only at called sites); ignored in old sessions */
  minIndelBp?: number;
  /** long reads: a variant site needs at least this alternate-allele fraction, in percent (default 20) */
  longReadMinVafPct?: number;
  /** DNA tracks: draw the variant sites called from the reads as allele bars on the coverage (default on); off = plain coverage */
  coverageVariants?: boolean;
  /** RNA tracks: the variant sites of the window scanned from every read and drawn on the coverage (stars and allele bars), reads track open or not (default on) */
  rnaVariants?: boolean;
  /** long-read DNA tracks: CpG methylation from the MM / ML tags, a panel under the coverage and colours on the reads (default off) */
  methylation?: boolean;
  /** no longer used (the sequence strip is always drawn under the gene model); ignored in sessions that have it */
  sequence?: boolean;
  /** DNA tracks: the coverage layer (histogram and structural arcs; default on). Off, a DNA track keeps its label band and the layers under it */
  coverage?: boolean;
  /** the methylation panel restricted to the CpG islands of the reference (default off: every CpG) */
  methylIslands?: boolean;
  /** reads track: mates on one row joined by a line, discordant pairs coloured by orientation (default on); off = every read on its own */
  pairs?: boolean;
  /** collapsed reads: two haplotypes per phase block from read-based phasing (default), or any number of consensus groups (haplotype × splice pattern) */
  haplotypes?: 2 | 'any';
  /** two haplotypes from the file's haplotags (HP/PS) when the window has tagged reads ('auto', default), or always from the reads' own phasing */
  phaseSource?: 'auto' | 'reads';
  /**
   * raw reads grouped by haplotype: by their haplotag (HP 1, HP 2, …, untagged), like IGV's Group by tag, or by the page's
   * own read-based phasing (the collapsed mode's, H1 / H2 per phase block, unphased last); default none
   */
  readsGroup?: 'none' | 'hp' | 'phase';
  /** reads track: soft-clipped bases drawn beyond the read ends, hard clips as stubs, the parts of a split read joined (default off) */
  clippedBases?: boolean;
  /** reads track: inserted bases written inside the insertion marks (default off) */
  insertedBases?: boolean;
  /** height of each track's coverage area, px (absent = COVERAGE_H_DEFAULT): taller when SV arcs take much of the track */
  coverageHeight?: number;
  /** the coverage height follows the window: the sample tracks share its height (default off); coverageHeight is then the height to come back to */
  coverageAuto?: boolean;
  /** coverage track of a DNA sample: the soft-clip clusters, the insertions between two parts of a read and the mates or split alignments on another chromosome, as marks on the baseline (default off: they crowd the track) */
  clipMarks?: boolean;
  /** reads track: widest view whose reads are loaded, bp (one of READS_WINDOW_CHOICES_BP; absent = 100 kb) */
  readsWindow?: number;
  /**
   * reads track: the reads coloured by strand, as IGV's "Color alignments by": `strand` each read's own alignment strand,
   * `first` the strand of read 1 of its pair (both mates alike: the fragment's orientation); absent = none
   */
  readsColor?: 'none' | 'strand' | 'first';
  /** only the reads at least this long, bp, as sequenced (clips included), in coverage, junctions, variant sites and the reads track; absent = every read */
  minReadLength?: number;
  /** secondary alignments (0x100, the other placements of multi-mapped reads) counted in coverage and junctions and drawn among the reads, as IGV does (default off) */
  secondary?: boolean;
  /**
   * stranded RNA samples split by transcript strand: the gene's strand above the baseline (coverage, arcs, usage, variant
   * sites, reads first), the opposite strand mirrored below it and its reads tinted (default off)
   */
  strands?: boolean;
  /** reference transcript chosen in the transcript list; absent = the default model of the gene */
  transcriptId?: string;
  /**
   * the order of the panels under the ruler, as dragged by their grips: 'tx' (gene model), 'seq', 'known', 'snps', 'alt'
   * (all transcripts), 's:<sample id>', 'grp:<group id>', 'gtex:<tissue id>'; what it does not name keeps its default
   * place. Absent: the default order (annotations, then the samples)
   */
  panelOrder?: string[];
  /**
   * the samples shown as tracks, in track order (the primary first): a view opens with exactly these (none when empty);
   * absent = a first view, which shows the primary sample and one comparison sample
   */
  shownSamples?: number[];
}
/** The options a fresh viewer starts with (the same defaults as its state initialisers), for hosts that need a full state before the viewer has reported one. */
/** A gene's default view: its span and a tenth of it on each side (500 bp at least). */
export const defaultGeneView = (gs: number, ge: number): [number, number] => {
  const p = Math.max(Math.round((ge - gs) * 0.1), 500);
  return [Math.max(0, gs - p), ge + p];
};
/** Whether a sample's counts are split by transcript strand: the Strands option, on an RNA sample whose library orientation is known. */
export const splitsStrands = (on: boolean, type: string | undefined, strand: string | undefined) => on && type !== 'dna' && (strand === 'reverse' || strand === 'forward');

export const DEFAULT_VIEWER_SETTINGS: ViewerSettings = {
  equalIntrons: false, intronWidth: null, allTranscripts: false, commonSnps: false, snpMinAf: 0.01,
  depthAxis: 'relative', minMapq: 0,
  reads: false, readsAll: false, readsSample: null, collapseReads: false, minVafPct: 10,
  minJunctionReads: 3, minUsagePct: 1, arcLabels: 'reads', intronRetention: true,
  viewMode: 'samples', groups: [], knownVariants: true, hiddenJunctions: [], coverageVariants: false, methylation: false, methylIslands: false, coverage: true, pairs: true, haplotypes: 2, clippedBases: false, insertedBases: false, clipMarks: false,
};
/** The options plus where the viewer is: gene, window and pinned locus, 1-based inclusive. */
export interface ViewerState extends ViewerSettings {
  gene: { name: string; id?: string; chrom: string; start: number; end: number };
  view: { chrom: string; start: number; end: number };
  mark: { start: number; end: number } | null;
}

/** What a basket screenshot documents: the region, the samples and every option in effect. */
export type DepthAxis = 'shared' | 'own' | 'relative';

export interface SashimiSnapshotContext {
  viewer: 'sashimi';
  gene: string;
  transcript?: string;
  region: { chrom: string; start: number; end: number };
  samples: string[];
  primarySample: string;
  options: {
    equalIntrons: boolean; allTranscripts: boolean;
    /** shared: one depth axis for every sample; own: each sample scaled to its own maximum; relative: each sample as % of its own maximum */
    depthAxis: DepthAxis;
    /** kept for consumers of older snapshots: depthAxis === 'shared' */
    sharedY: boolean;
    /** minimum MAPQ of the alignments counted (0 = all); minMapq, kept for consumers of older snapshots, is minMapq > 0 */
    minMapq: number; uniqueOnly: boolean;
    reads: boolean; readsSample?: string; collapsed: boolean; minJunctionReads: number; minVafPct: number;
    /** the DNA tracks' own */
    dna?: { minReads: number; minVafPct: number };
    /** minimum allele frequency of the common-SNP track, null when the track is off */
    commonSnpsMinAf?: number | null;
    /** aggregate view: one pooled track per sample group instead of one track per sample */
    aggregate?: boolean;
    /** arc labels of the sample tracks: spliced reads or % usage */
    arcLabels?: 'reads' | 'usage';
    /** intron retention counted in the usage percentages */
    intronRetention?: boolean;
  };
  /** sample groups defined for the aggregate view */
  groups?: { name: string; samples: string[] }[];
  variantSites?: { pos: number; ref: string; alt: string; vaf: number; depth: number }[];
  /** variants previously identified in the primary sample that lie in the region (1-based start) */
  knownVariants?: { kind: string; chrom: string; start: number; end: number; label: string; text: string }[];
  timestamp: string;
}

/** Rasterise an SVG element to a PNG blob (white background, `scale`× the CSS size). */
async function svgToPng(svg: SVGSVGElement, scale = 2): Promise<Blob> {
  const clone = svg.cloneNode(true) as SVGSVGElement;
  clone.querySelectorAll('[data-export="skip"]').forEach(n => n.remove());
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  const w = svg.width.baseVal.value || svg.clientWidth, h = svg.height.baseVal.value || svg.clientHeight;
  clone.setAttribute('width', String(w));
  clone.setAttribute('height', String(h));
  const url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(clone)], { type: 'image/svg+xml;charset=utf-8' }));
  try {
    const img = new Image();
    await new Promise<void>((resolve, reject) => { img.onload = () => resolve(); img.onerror = () => reject(new Error('SVG rasterisation failed')); img.src = url; });
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(w * scale); canvas.height = Math.round(h * scale);
    const ctx = canvas.getContext('2d')!;
    ctx.scale(scale, scale);
    ctx.fillStyle = '#ffffff'; ctx.fillRect(0, 0, w, h);
    ctx.drawImage(img, 0, 0, w, h);
    return await new Promise<Blob>((resolve, reject) => canvas.toBlob(b => (b ? resolve(b) : reject(new Error('PNG encoding failed'))), 'image/png'));
  } finally {
    URL.revokeObjectURL(url);
  }
}

/** Depth either side of a breakpoint, for its step (copy-number evidence): the stretch on each side, and the gap next to it left out. */
const DEPTH_STEP_BP = 2000, DEPTH_STEP_GAP_BP = 100;
/** Median depth over [a, b) of a track's coverage runs (each base counted), null when the runs do not reach it. */
function medianDepthOf(cov: { start: number; end: number; depth: number }[], a: number, b: number): number | null {
  const parts: [number, number][] = [];
  let total = 0;
  for (const r of cov) { const s = Math.max(a, r.start), e = Math.min(b, r.end); if (e > s) { parts.push([r.depth, e - s]); total += e - s; } }
  if (total < (b - a) / 2) return null;
  parts.sort((x, y) => x[0] - y[0]);
  let acc = 0;
  for (const [d, n] of parts) { acc += n; if (acc >= total / 2) return d; }
  return null;
}
interface FetchWindow { chrom: string; start: number; end: number; minMapq: number; /** secondary alignments counted / drawn too */ secondary?: boolean; /** only the reads this long counted / drawn (bp, 0 every read) */ minLen?: number; /** split by transcript strand too */ strands?: boolean }

interface TrackData {
  sampleId: number;
  sampleName: string;
  coverage: CoverageRun[];
  junctions: JunctionArc[];
  loading: boolean;
  error?: string;
  /** Window the current coverage/junctions were fetched for (with margin). */
  fetched?: FetchWindow;
  /** the coverage shown is what a running request has counted so far (`fetched` says how far it got) */
  partial?: boolean;
  /** Unspliced reads through the exon–intron boundaries (intron retention), when the source counts them. */
  spanning?: BoundarySpanning;
  /** The source decoded one read in `rate` of this window: depths and counts are scaled estimates. */
  sampled?: { rate: number; total: number; decoded: number };
  /** Stretches the source holds no data for, hatched (SampleCoverage.unavailable). */
  unavailable?: SampleCoverage['unavailable'];
  /** Structural evidence of a DNA sample's window (deletions, split reads, clips, discordant pairs). */
  structural?: StructuralEvidence;
  /** The window split by transcript strand under the reverse rule, when it was asked for (SampleCoverage.strands). */
  strands?: SampleCoverage['strands'];
  /**
   * Strands shown: `coverage`, `junctions` and `spanning` are the gene's strand, this the opposite one, mirrored under
   * the baseline. Set on the tracks derived for display, never on the loaded ones.
   */
  anti?: { coverage: CoverageRun[]; junctions: JunctionArc[] };
  /** GTEx tissue track (median junction reads, exon usage from them); sampleId is negative */
  gtex?: { tissue: GtexTissue; dataset: string; unit: string; warning?: string; tpm: number | null; lowCoverage: boolean;
    /** GTEx's collapsed gene model (0-based half-open exons): the exons the usage is computed on, whatever the transcript shown */
    exons?: { start: number; end: number }[] };
  /** Pooled track of a sample group (aggregate view); sampleId is negative */
  group?: { id: number; n: number; loaded: number; agg: AggResult; samplesWith: Map<string, number>; /** the group's colour (chosen or from the palette) */ color: string; /** every member is a DNA sample */ dna: boolean };
}

/** A named set of samples pooled into one track in the aggregate ("Groups") view. */
interface SampleGroup { id: number; name: string; sampleIds: number[]; color?: string }
const GROUP_ID_BASE = -100000;   // group tracks use sampleId = GROUP_ID_BASE - group id (negative, like GTEx tracks)
const PSEUDO_EXON_COLOR = '#7c3aed';
/** the opposite strand of a stranded sample: its mirrored coverage, its arcs and its reads (lighter) */
const ANTI_COLOR = '#8b5cf6';
/**
 * An opposite-strand junction under this share of the reads of the same intron (both strands) on a sample whose
 * gene-strand junction has 20 reads or more reads as the gene's own reads on the wrong strand: stranded libraries
 * (dUTP) leave about 0.5–3 % there: 0.47–0.63 % of the reads antisense for the best protocols (Levin et al. 2010, Nat
 * Methods 7:709), 0.6–3 % of the sense signal in practice (Mourão et al. 2019, RoSA, F1000Research 8:819).
 */
const ANTI_LEAK_SHARE = 0.05;
const ANTI_READ_FILL = '#ddd6fe';
/** the label band over the opposite strand's rows in the collapsed reads track */
const ANTI_BAND_H = 16;
/** smallest band under the baseline for the opposite strand, and its clearance */
const MIRROR_MIN_H = 14;
const MIRROR_PAD = 6;
/** Junctions leaving the queried gene (read-through or fusion transcripts): drawn from their reads, whatever their usage share. */
const LONG_RANGE_COLOR = '#c026d3';
/** an arc is drawn over the plot and this far past its edges (clipped there), not over its whole length */
const ARC_EDGE_PX = 40;
/** Fusion junctions of an RNA track from split reads and clipped reads placed by realignment (an end within this many bases of an exon boundary is drawn on it). */
const FUSION_SNAP_BP = 5;
/**
 * Shortest fusion junction drawn on an RNA track. RNA libraries carry fold-back and template-switch chimeras: reads
 * clipped where their clipped bases are the reverse complement of the sequence a few to a few hundred bases away,
 * which read as tiny inversions (MED25: dozens of them, 5-460 bp, in every sample). A fusion across an inversion,
 * a deletion or a duplication joins parts far apart.
 */
const FUSION_MIN_BP = 1000;
const RETENTION_COLOR = '#0d9488';
/** Structural evidence on DNA tracks: arcs for deletions, split reads and discordant pairs, pills for clip clusters and other-chromosome links. */
type SvKind = 'deletion' | 'split' | 'duplication' | 'inversion' | 'discordant';
/** the evidence an SV event gathers, as named in its tooltip and panel */
const SV_SOURCE_LABEL: Record<string, string> = { cigar: 'CIGAR D', split: 'split reads (SA)', clip: 'clipped reads placed by realignment', rescued: 'clipped reads rescued at the breakpoint', '+/-': 'split reads, junction + → −', '-/+': 'split reads, junction − → +', pair: 'discordant pairs', insertion: 'reads with an insertion in their CIGAR whose bases are the reference just before (or after) it: a tandem copy, as realigners such as ABRA2 write it' };
/** "CIGAR D 8 · split reads (SA) 4" for an event, and the spread of the breakpoints it merged */
const svEvidenceText = (j: SvArc, approx: string): string => {
  const src = Object.entries(j.sources ?? {}).filter(([, n]) => n > 0).map(([k, n]) => `${SV_SOURCE_LABEL[k] ?? k} ${approx}${Math.round(n).toLocaleString('en-US')}`);
  const spread = j.spread && j.merged && j.merged > 1
    ? `
${j.merged} arcs merged (breakpoints within ${svMergeTolerance(j.end - j.start)} bp): starts ${(j.spread[0] + 1).toLocaleString('en-US')}–${(j.spread[1] + 1).toLocaleString('en-US')}, ends ${j.spread[2].toLocaleString('en-US')}–${j.spread[3].toLocaleString('en-US')}`
    : '';
  return (src.length ? `
evidence: ${src.join(' · ')}` : '') + spread;
};
const SV_COLORS: Record<SvKind | 'clip' | 'elsewhere' | 'insertion', string> = { deletion: '#b91c1c', split: '#7c3aed', duplication: '#15803d', inversion: '#2563eb', discordant: '#d97706', clip: '#0f766e', elsewhere: '#6d28d9', insertion: '#9333ea' };
const SV_LABEL: Record<SvKind, string> = { deletion: 'deletion (CIGAR D ≥ 50 bp, split and clipped reads)', split: 'split reads, deletion-type (the read continues further on)', duplication: 'split reads, duplication-type (the read goes back)', inversion: 'split reads, inversion (the read continues on the other strand)', discordant: 'discordant pairs' };
/** Exon–intron boundaries of a model, for the unspliced-read counts of the coverage request. */
const boundariesOf = (t: TxModel | null): BoundaryHint | undefined =>
  t && t.exons.length > 1 ? { intronStarts: t.exons.slice(0, -1).map(e => e.end), intronEnds: t.exons.slice(1).map(e => e.start) } : undefined;
/** Same rule as the decoder's boundary counts: one aligned block through an annotated boundary with the exon and intron anchors. */
const readSpansBoundary = (r: AlignedRead, b: BoundaryHint | undefined): boolean =>
  !!b && r.b.some(([bs, be]) =>
    b.intronStarts.some(p => bs <= p - SPAN_EXON_ANCHOR && be >= p + SPAN_INTRON_ANCHOR) ||
    b.intronEnds.some(q => bs <= q - SPAN_INTRON_ANCHOR && be >= q + SPAN_EXON_ANCHOR));

const GTEX_FAV_KEY = 'sashimi.gtex.favourites';
function loadGtexFavourites(): string[] {
  try { const v = JSON.parse(localStorage.getItem(GTEX_FAV_KEY) || 'null'); if (Array.isArray(v) && v.length) return v.map(String); } catch { /* ignore */ }
  return GTEX_DEFAULT_FAVOURITES;
}
function saveGtexFavourites(ids: string[]) { try { localStorage.setItem(GTEX_FAV_KEY, JSON.stringify(ids.slice(0, 8))); } catch { /* ignore */ } }

// ======================== Layout constants ========================

const PLOT_LEFT_FULL = 64;       // room for the depth axis
const PLOT_RIGHT_PAD_FULL = 36;  // room for the per-track remove button
const RULER_BASE_H = 42;
/** the other build's line of the ruler (liftover): its height, where it starts, its colour */
const LIFT_ROW_H = 18;
const LIFT_TOP = 18;
const LIFT_COLOR = '#0f766e';
/** tandem repeats: the catalogue's pills, the Shift+drag selection */
const REPEAT_COLOR = '#ea580c';
const chromKeyOf = (c: string) => c.replace(/^chr/i, '').toUpperCase().replace(/^MT$/, 'M');
const revCompSeq = (s: string) => s.split('').reverse().map(c => ({ A: 'T', C: 'G', G: 'C', T: 'A' } as Record<string, string>)[c] ?? 'N').join('');
/** Height of a track's coverage area by default, px; the user changes it (Depth section, or by dragging a coverage's baseline) between COVERAGE_H_MIN and COVERAGE_H_MAX. */
const COVERAGE_H_DEFAULT = 130, COVERAGE_H_MIN = 70, COVERAGE_H_MAX = 600;
/**
 * autoscale: the smallest coverage it sets (the depth axis keeps a few pixels; it never goes past the default height),
 * and the share of the window left free (at least COVERAGE_AUTO_MARGIN px), so the tracks fit without exact scrolling
 */
const COVERAGE_AUTO_MIN = 20, COVERAGE_AUTO_MARGIN = 40, COVERAGE_AUTO_FREE = 0.1;
const TRACK_LABEL_H = 20;   // band at the top of each track reserved for the sample label (arcs and coverage stay below it)
const JUNC_LEVEL_STEP = 17; // extra apex height per arc nesting level
const JUNC_MIN_H = 6;       // smallest junction area; it otherwise grows to what the arcs and pills really occupy
const JUNC_PAD = 5;         // clearance between the highest arc or pill and the sample-label band
const LABEL_H = 15;         // read-count pill height
const TRACK_GAP = 10;       // gap between panels (transcript, variants, reads)
const SASHIMI_GAP = 4;      // gap between consecutive sample tracks, kept small so the samples read as one group
const TRANSCRIPT_H = 78;
const NEIGHBOUR_ROW_H = 22;    // one row per neighbouring gene drawn under the queried gene
/** annotation tracks (one per GFF3 / GTF / BED file): header, rows, rows at most folded / unfolded, widest window read */
const ANN_HEAD_H = 18, ANN_ROW_H = 18, ANN_MAX_ROWS = 10, ANN_MAX_ROWS_EXPANDED = 40, ANN_MAX_WINDOW = 10_000_000;
/** VCF variant tracks: a lane of lollipops per sample (on the genome, or on the protein with its domains under them) */
/** the stops of the VCF tracks' population-frequency cursor: all, then at most 5 %, 1 %, 0.1 %, 0.01 % */
const VCF_AF_STOPS: (number | null)[] = [null, 0.05, 0.01, 0.001, 0.0001];
/** a VCF's samples shown as tracks when it is added: all of them up to this many (a trio, a family), else the first only (a cohort: the others from the sample picker) */
const VCF_TRACK_H = 104, VCF_MAX_WINDOW = 10_000_000, VCF_DEFAULT_SHOWN = 16;
/** a VCF track's key in the panel order: its file and sample ('' for a file without samples) */
const vcfKeyOf = (file: string, sample: string) => `vcf:${file}\t${sample}`;
/**
 * Lollipop discs along a track stacked so that none overlaps: each (in x order) on the lowest level where its neighbour
 * is a disc's width and a pixel away, up to twelve levels (the VCF, ClinVar-like and known-variant tracks).
 */
function stackLevels(xs: number[], r0: number): number[] {
  const levelEnd: number[] = [];
  return xs.map(x => {
    let k = levelEnd.findIndex(e => x - e >= 2 * r0 + 1);
    if (k < 0) k = levelEnd.length < 12 ? levelEnd.length : levelEnd.indexOf(Math.min(...levelEnd));
    levelEnd[k] = x; return k;
  });
}

/**
 * A variant's label on the protein: its p. name without its transcript, a predicted change in parentheses (HGVS), or null
 * when it says nothing of the protein (none, p.?, p.=): the track then gives its c. name.
 */
const proteinLabel = (hgvsp: string | null | undefined): string | null => {
  const p = (hgvsp ?? '').replace(/^[^:]*:/, '').replace(/^p\./, '').replace(/^\((.*)\)$/, '$1').replace(/Ter/g, '*');
  return !p || /^[?=]/.test(p) ? null : `p.(${p})`;
};
/** a name drawn over the stems of other tracks (the protein track): a white edge around its letters */
const NAME_HALO = { stroke: '#ffffff', strokeWidth: 3, strokeLinejoin: 'round', paintOrder: 'stroke' } as const;
/** a mark's name in a tag beside it: right of it, or left where it would leave the plot */
interface MarkTag { text: string; w: number; side: 1 | -1; lx: number }
/**
 * Tags beside marks (the known variants), left to right, each on the first row where the mark and its tag (and `extra` px
 * after it) touch no other; `d`: the mark's half width, `pad`: the room around a tag's text. Returns each one's row and tag, and the number of rows.
 */
function packTags(list: { x: number; text: string; extra?: number }[], d: number, left: number, right: number, pad = 14): { at: (MarkTag & { row: number })[]; rows: number } {
  const ends: number[] = [], at: (MarkTag & { row: number })[] = Array(list.length);
  for (const i of list.map((_, k) => k).sort((a, b) => list[a].x - list[b].x)) {
    const { x, text, extra = 0 } = list[i], w = text ? Math.min(260, text.length * 6.1 + pad) : 0;
    const side: 1 | -1 = x + d + 4 + w + extra > right && x - d - 4 - w - extra > left ? -1 : 1;
    const lx = side > 0 ? x + d + 4 : x - d - 4 - w;
    const a = Math.min(x - d, side > 0 ? x - d : lx - extra), b = Math.max(x + d, side > 0 ? lx + w + extra : x + d);
    let row = ends.findIndex(e => a > e + 4);
    if (row < 0) row = ends.length;
    ends[row] = b; at[i] = { text, w, side, lx, row };
  }
  return { at, rows: ends.length };
}
/** a name placed by packNames: horizontal in `row` from `lx`, or slanted from `x` ('fwd' away from the marks rightwards, 'back' leftwards near the right edge) */
interface PackedName { i: number; x: number; text: string; w: number; row: number; lx: number; slant: 'fwd' | 'back' | null }
/**
 * Names of marks along a track, in a band beside them (the VCF and ClinVar tracks): horizontal, in rows, each centred on
 * its mark where the edges let it, when every name fits without touching in no more height than slanted names take
 * (three rows at least, six at most); else slanted at 35°, 20 px apart (parallel names never cross; of two closer, the
 * higher `prio` named), past 22 characters shortened. `band`: the band's height, so that no name is cut.
 */
function packNames(cands: { x: number; text: string; prio: number; /** px drawn after the name (a link), never cut */ extra?: number }[], left: number, right: number): { labels: PackedName[]; band: number } {
  const CW = 6.1, list = cands.map((c, i) => ({ ...c, i })).filter(c => c.text).sort((a, b) => a.x - b.x);
  if (!list.length) return { labels: [], band: 0 };
  const slantW = Math.max(...list.map(c => Math.min(22, c.text.length) * CW + (c.extra ?? 0))), rows = Math.max(3, Math.min(6, Math.floor((slantW * 0.574 + 10) / 13)));
  const ends = Array<number>(rows).fill(-Infinity), hor: PackedName[] = [];
  for (const c of list) {
    const w = c.text.length * CW + 4 + (c.extra ?? 0), lx = Math.min(right - 2 - w, Math.max(left + 2, c.x - w / 2));
    const row = ends.findIndex(e => lx >= e + 6);
    if (row < 0) break;
    ends[row] = lx + w; hor.push({ i: c.i, x: c.x, text: c.text, w, row, lx, slant: null });
  }
  if (hor.length === list.length) return { labels: hor, band: (Math.max(...hor.map(l => l.row)) + 1) * 13 + 4 };
  const kept: typeof list = [];
  for (const c of list) {
    const prev = kept[kept.length - 1];
    if (!prev || c.x - prev.x >= 20) kept.push(c);
    else if (c.prio > prev.prio) kept[kept.length - 1] = c;
  }
  const prioOf = new Map(kept.map(c => [c.i, c.prio]));
  let labels: PackedName[] = kept.map(c => { const text = c.text.length > 22 ? `${c.text.slice(0, 21)}…` : c.text, w = text.length * CW + (c.extra ?? 0); return { i: c.i, x: c.x, text, w, row: 0, lx: c.x, slant: c.x + w * 0.82 > right ? 'back' as const : 'fwd' as const }; });
  // names slanted up and right (fwd) and those slanted up and left near the right edge (back) cross where a fwd one stands
  // before a back one closer than their two slants' widths (35°: 0.82 of a name's length each). Each crossing is undone:
  // the fwd name turned back when it has room on the left and then crosses no fwd name before it, else the one of the
  // two with the lower priority left unnamed (its mark stays). Names slanted the same way are parallel and never cross.
  const reach = (l: PackedName) => l.w * 0.82 + 6;
  const crosses = (f: PackedName, b: PackedName) => f.slant === 'fwd' && b.slant === 'back' && b.x > f.x && b.x - f.x < reach(f) + reach(b);
  for (let guard = 0; guard < 400; guard++) {
    let pair: [PackedName, PackedName] | null = null;
    for (const f of labels) { const b = labels.find(o => crosses(f, o)); if (b) { pair = [f, b]; break; } }
    if (!pair) break;
    const [f, b] = pair;
    const turned: PackedName = { ...f, slant: 'back' };
    if (f.x - f.w * 0.82 >= left && !labels.some(o => o !== f && crosses(o, turned)) && !labels.some(o => o !== f && crosses(turned, o))) {
      labels = labels.map(l => (l === f ? turned : l));
    } else {
      const drop = (prioOf.get(f.i) ?? 0) > (prioOf.get(b.i) ?? 0) ? b : f;
      labels = labels.filter(l => l !== drop);
    }
  }
  return { labels, band: labels.length ? Math.max(...labels.map(l => l.w * 0.574)) + 14 : 0 };
}

/** the known variants' red: their discs and their guide lines */
const KNOWN_RED = KNOWN_VARIANT_COLORS.snv;
const vcfKeyParts = (k: string) => { const [file, sample = ''] = k.slice(4).split('\t'); return { file, sample }; };
/** colours of entities that are not genes and carry none of their own, by type */
const ANN_PALETTE = ['#0f766e', '#b45309', '#be185d', '#1d4ed8', '#4d7c0f', '#9333ea'];
const GENE_LIKE = /^(gene|mRNA|transcript|[a-zA-Z_]*RNA|pseudogene|[a-zA-Z_]*_gene_segment)$/;
const annTypeColor = (type: string) => { let h = 0; for (let i = 0; i < type.length; i++) h = (h * 31 + type.charCodeAt(i)) >>> 0; return ANN_PALETTE[h % ANN_PALETTE.length]; };
/** blocks of several transcripts as one sorted list of disjoint intervals */
const mergeBlocks = (list: [number, number][]): [number, number][] => {
  const out: [number, number][] = [];
  for (const e of [...list].sort((a, b) => a[0] - b[0])) { const l = out[out.length - 1]; if (l && e[0] <= l[1]) l[1] = Math.max(l[1], e[1]); else out.push([e[0], e[1]]); }
  return out;
};
/** what one row of an annotation track draws: an entity folded (its transcripts merged), or one of its transcripts */
interface AnnUnit { item: TrackItem; tx: number | null; start: number; end: number; blocks: [number, number][]; cdsStart: number | null; cdsEnd: number | null; label: string }
/** DNA samples only: the header line of the gene panel, above the gene rows (the queried gene drawn as one of them) */
const DNA_TX_HEAD_H = 22;
const QUERY_GENE_ID = '__queried_gene__';
const ALT_TX_ROW_H = 18;       // one row per transcript model in the "All transcripts" panel
const ALT_TX_HEADER_H = 22;
const ALT_TX_MAX_ROWS = 40;
const GTEX_MIN_TPM = 1;      // below this median TPM a GTEx tissue track only says "low coverage"
/**
 * ClinVar track (pathogenic / likely pathogenic short variants), drawn as the SV browser draws them: loss of function
 * above the line (those predicted to escape NMD in orange), missense below, the rest on it; a histogram past 1 Mb.
 */
/** protein view: an intron's width in exon-base units; the protein panel's height */
const PROT_PANEL_H = 54;
/** the protein track's title line, over the variant tracks drawn on the protein */
const PROT_HEAD_H = 18;
/** on the protein track: the title line of each variant track drawn on it, under the protein's own */
const PROT_LINE_H = 14;
/** the room of the protein bar (17 px) between the variants above it and those below it */
const PROT_BAR_ROOM = 25;
/** a dense VCF track on the protein: its histogram's height on each side, and with several VCF tracks */
const VCF_BAR_SIDE = 44, VCF_BAR_SIDE_MANY = 26;
/** a known variant's row (its diamond and tag) */
const KNOWN_TAG_ROW = 19;
/** a variant track's place on the protein track: its title's place, its lanes' floors (the marks above rise from `up`, those below hang from `dn`) and the bar's edges */
interface ProtPlace { head: number; headX: number; up: number; dn: number; upH: number; dnH: number; barTop: number; barBot: number }
/** the consequence classes drawn above the protein: loss of function */
const VCF_LOF = new Set<ConsCat>(['stop', 'frameshift', 'splice']);
/** Splicing predictions track: its header, and a row per variant studied */
/** the Splicing predictions track: its header, and per variant a title line then one lane per model (SpliceAI, Pangolin) */
const SPLICE_HEAD_H = 34, SPLICE_TITLE_H = 20, SPLICE_HALF = 32;
/** SpliceAI's acceptor and donor, Pangolin's splice site */
const SPLICE_ACC = '#0d9488', SPLICE_DON = '#2563eb', SPLICE_PAN = '#c2410c';
/** a site's REF probability (the grey bar behind), and the colours of a gain and a loss of probability */
const SPLICE_REF_GREY = '#b8c4d3', SPLICE_GAIN = '#16a34a', SPLICE_LOSS = '#dc2626';
/** the Conservation track: its height, the widest window it reads (the API answers a value a base) */
/**
 * One widest view for the base-wise conservation tracks (phyloP / phastCons, CADD, Multiz): they appear and leave
 * together, and past a pixel a base turn to their histograms together; 50 kb holds most genes' coding exons and domains
 */
const BASE_TRACKS_MAX_BP = 50_000;
const CONS_PANEL_H = 86, CONS_MAX_BP = BASE_TRACKS_MAX_BP;
/** the Multiz track: its title line, the logo's height, the human residues under it, a species row */
const MZ_HEAD = 17, MZ_LOGO = 52, MZ_HUMAN = 15, MZ_ROW = 13;
/** the region row: pale to dark blue as the codon and its neighbours are conserved */
const MZ_REGION = ['#eff6ff', '#dbeafe', '#bfdbfe', '#93c5fd', '#60a5fa', '#3b82f6', '#2563eb', '#1d4ed8', '#1e3a8a'];
const MZ_KEPT = '#0f766e', MZ_CONSERVATIVE = '#d97706', MZ_RADICAL = '#dc2626';
/** a human residue most vertebrates do not carry: its box in the human row */
const MZ_DERIVED = '#c2410c', MZ_DERIVED_BG = '#ffedd5';
/**
 * amino-acid colours of the logo, by physicochemical class: WebLogo 3's "chemistry" scheme (Crooks GE et al., Genome Res
 * 2004): hydrophobic A V L I P W F M black, polar G S T Y C green, neutral (amides) Q N purple, basic K R H blue,
 * acidic D E red; a stop dark red
 */
const AA_CLASSES: { name: string; color: string; aa: string }[] = [
  { name: 'hydrophobic', color: '#1f2937', aa: 'AVLIPWFM' }, { name: 'polar', color: '#16a34a', aa: 'GSTYC' },
  { name: 'amide', color: '#7c3aed', aa: 'QN' }, { name: 'basic', color: '#2563eb', aa: 'KRH' }, { name: 'acidic', color: '#dc2626', aa: 'DE' },
];
const AA_COLORS: Record<string, string> = { ...Object.fromEntries(AA_CLASSES.flatMap(c => [...c.aa].map(a => [a, c.color]))), '*': '#991b1b' };
/** the Regulatory track (ENCODE cCREs): its height, and the widest window it is read for (about 1,300 elements a Mb) */
const REG_PANEL_H = 44, REG_MAX_BP = 3_000_000;
/** a signal track's default height (bars, line), and a heatmap strip's */
const SIG_PANEL_H = 72, SIG_HEAT_H = 34;
/** an A5SS event's two forms (isoformFocus): the long form (inclusion, IJC) and the short form (skipping, SJC) */
const ISOFORM_COLOR = { long: '#e11d48', short: '#2563eb' } as const;
/** the CADD track: its height; the widest view it reads (a 10-kb tile is ~3 MB: four tracks a base) */
// past 10 kb the view alone is read (a CADD tile is ~3 MB of JSON)
const CADD_PANEL_H = 84, CADD_MAX_BP = BASE_TRACKS_MAX_BP;
const BASES = ['A', 'C', 'G', 'T'] as const;
const CLINVAR_PANEL_H = 84, CLINVAR_MAX_WINDOW = 4_000_000, CLINVAR_SUM_SPAN = 1_000_000, CLINVAR_TILE = 100_000;
const CLIN_VUS = '#94a3b8';
/** a failed lookup in words: the browser's own network errors ("Failed to fetch"…) say only that the source could not be reached */
const errText = (e: unknown) => { const m = String((e as Error)?.message || e); return /failed to fetch|networkerror|load failed/i.test(m) ? 'unreachable (network down or blocked)' : m; };
/** the base-wise tiles of the Conservation and CADD tracks: conservation.ts reads UCSC in tiles of this size */
const BASE_TILE = 10_000;
/** the Multiz track's tiles: a few MAF blocks each (multiz.ts keeps the blocks read: a block across two tiles is read once) */
// MZ_KEEP: tiles kept at least (60 kb of alignment, a few MB): going back and forth over a gene reads nothing again
const MZ_TILE = 1_000, MZ_AHEAD = 5_000, MZ_KEEP = 60;
/** the Regulatory track's tiles: ucsc.ts reads the cCRE registry in tiles of this size */
const REG_TILE = 500_000;
/**
 * A track read by tiles (browserTiles' TileCache, as the SV browser reads its own): once the view rests (TILE_REST ms),
 * its tiles asked for, the centre first, three at a time, then `ahead` bp more around it, the way the view moved first
 * (that side longer: the next stretch is read before it is reached); nothing asked while it moves, so that the place
 * landed on is never queued behind the stretches passed over (a request sent cannot be taken back); the tiles kept
 * follow the view, and all are let go with the track or the chromosome. Every track by tiles shares this rhythm. The
 * cache and its version (for memos).
 */
const TILE_REST = 200, TILE_DRAW_MS = 80;
/** a zoom resting this long rebuilds the tracks drawn on the anchored scale (before, their drawings are stretched) */
const ZOOM_REST = 150;
/** the base-wise tracks' chunks: their width in px at their zoom level */
const CHUNK_PX = 1024;
/** a Multiz codon's longer piece (a codon split by an intron is drawn over it) */
const LONGER_PIECE = new WeakMap<LogoColumn, [number, number]>();
/** a chunk's own scale: positions to its px (from its left edge), nothing culled */
// rich: each base may get its own marks (letters, tooltips) where wide enough; off for the chunks built while zooming out
type ChunkScale = { x: (pos: number) => number; plotLeft: number; plotRight: number; rich?: boolean };
/** the chunks of the base-wise tracks built at most a frame: the others stand in from the cache meanwhile, built next frames */
const CHUNK_BUILDS = 4;
/**
 * `clip` and `shown`: a base-wise track on an axis that compresses introns reads only the runs the clip gives of each
 * tile, and is read while the bases displayed (`shown`, not the view's genomic span) are within `max`.
 */
function useViewTiles<T>(on: boolean, chrom: string, start: number, end: number, max: number, size: number, ahead: number, fetch: (a: number, b: number) => Promise<T[]>, cap = 0, clip: TileClip | null = null, shown = end - start): [TileCache<T> | null, number] {
  const [ver, bump] = useReducer((x: number) => x + 1, 0);
  // the tiles that land together redraw the viewer once (each redraw of every track costs tens of ms)
  const due = useRef(0), soon = useCallback(() => { if (!due.current) due.current = window.setTimeout(() => { due.current = 0; bump(); }, TILE_DRAW_MS); }, []);
  useEffect(() => () => window.clearTimeout(due.current), []);
  // shortcut: the chromosome's length is not known here (a ring past its end is asked for and fails unseen), pass it once the viewer has it
  const tiles = useMemo(() => (on ? new TileCache<T>(fetch, Infinity, cap, soon, 3, 'viewer') : null), [on, chrom]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => () => tiles?.dispose(), [tiles]);
  useEffect(() => {
    if (!tiles) return;
    tiles.stop();
    if (shown > max) return;
    const id = window.setTimeout(() => tiles.want(Math.max(0, Math.floor(start)), Math.ceil(end), size, Math.round(ahead), clip), TILE_REST);
    return () => window.clearTimeout(id);
  }, [tiles, start, end, max, size, ahead, clip, shown]);
  return [tiles, ver];
}
/** base-wise tiles (each a start and its arrays) as one run of arrays over them, NaN where none is in yet */
function baseRun(chunks: { start: number; values: Float32Array[] }[]): { start: number; end: number; values: Float32Array[] | null } {
  if (!chunks.length) return { start: 0, end: 0, values: null };
  const start = Math.min(...chunks.map(c => c.start)), end = Math.max(...chunks.map(c => c.start + c.values[0].length));
  const values = chunks[0].values.map(() => new Float32Array(end - start).fill(NaN));
  for (const c of chunks) c.values.forEach((v, j) => values[j].set(v, c.start - start));
  return { start, end, values };
}
/** the header of a record without sample or INFO (a ClinVar or a known variant), for the variant panel */
const CLINVAR_HEADER = parseVcfHeader(['#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']);

const CLIN_COLOR = { lof: '#be123c', lofesc: '#ea580c', missense: '#6d28d9', inframe: '#64748b', other: '#94a3b8' } as const;
const SNP_PANEL_H = 46;        // common-SNP track: header + lollipops
const KNOWN_ROW_H = 15;        // known-variant panel: one row per stacked variant; the first row shares the line with the panel title
const KNOWN_PAD = 3;           // padding above the first and below the last row of the known-variant panel
const SNP_MAX_MARKS = 4000;    // beyond this many variants in view, ticks only
const LEGEND_ROW_H = 22;
const MIN_V_SPAN = 40;            // smallest zoom window, in virtual (bp-equivalent) units
const MAX_VIEW_BP = 4_000_000;    // largest zoom-out window
const MAX_FETCH_BP = 2_000_000;   // largest window fetched at once (view + margins)
/**
 * What the margins of a coverage request may cost, in reads (the source's index estimate). The view itself is read in
 * full and exactly whatever its depth, and drawn as it fills; past this the margins shrink, which only makes panning
 * out of the view cost a new request. ~2 M reads is 5–10 s of background decoding on one thread.
 */
const COVERAGE_MARGIN_READS = 2_000_000;
/**
 * Structural evidence on deep DNA. At a few hundred × a handful of reads with a long soft clip, a split alignment or an
 * odd insert turn up at many places (PCR chimeras, adapter read-through, capture edges, mapping artefacts), so while the
 * user has not typed a number the reads a structural hint needs rise from MIN_READS_DEFAULT to SV_DEEP_MIN_READS on a
 * DNA track whose median depth over the model's coding exons is above SV_DEEP_X.
 */
const SV_DEEP_X = 200;
const SV_DEEP_MIN_READS = 20;

/**
 * Median depth of a coverage track over the covered bases of the model's coding exons (all exons of a non-coding
 * model) inside [from, to), weighted by bases: the depth a capture panel or an exome is described by. Bases at 0× are
 * left out, so a gene targeted in part is measured on the exons the panel holds (a gene outside it, on its off-target
 * reads). Without 100 such bases (no model, a window inside an intron), the median over the covered bases of the window.
 * Null when nothing is covered.
 */
function medianTargetDepth(runs: CoverageRun[], tx: TxModel | null, from: number, to: number): number | null {
  const median = (parts: { start: number; end: number }[], coveredOnly: boolean) => {
    const pairs: [number, number][] = [];
    let n = 0, j = 0;
    for (const p of parts) {
      const a = Math.max(p.start, from), b = Math.min(p.end, to);
      if (b <= a) continue;
      while (j < runs.length && runs[j].end <= a) j++;
      for (let k = j; k < runs.length && runs[k].start < b; k++) {
        const r = runs[k], len = Math.min(b, r.end) - Math.max(a, r.start);
        if (len > 0 && (!coveredOnly || r.depth > 0)) { pairs.push([r.depth, len]); n += len; }
      }
    }
    if (!n) return { n, depth: null };
    pairs.sort((x, y) => x[0] - y[0]);
    let acc = 0;
    for (const [d, len] of pairs) { acc += len; if (acc * 2 >= n) return { n, depth: d }; }
    return { n, depth: pairs[pairs.length - 1][0] };
  };
  if (tx) {
    const cs = tx.cdsStart, ce = tx.cdsEnd;
    const parts = tx.exons.map(e => cs != null && ce != null ? { start: Math.max(e.start, cs), end: Math.min(e.end, ce) } : e).filter(e => e.end > e.start);
    const m = median(parts, true);
    if (m.n >= 100) return m.depth;
  }
  return median([{ start: from, end: to }], true).depth;
}

// Reads track (IGV-like alignment view)
const READS_MAX_ROWS = 120;
/**
 * Rows of the reads track with only the supporting reads of an arc: the reads unspliced through an intron boundary all
 * overlap it and take a row each, so the usual 120 rows hid most of a well-covered retention; thinner rows past 300.
 */
const READS_SUPPORT_MAX_ROWS = 1000;
/** Widest view whose variants are scanned (every DNA track, while Variants is on): a whole gene such as DMD (2.2 Mb) fits. */
const VARIANTS_MAX_VIEW_BP = 3_000_000;
/** the annotation panels under the ruler, in their default order: gene model, sequence, known variants, SNPs, all transcripts */
const ANNOT_KEYS = ['tx', 'seq', 'reg', 'cons', 'mz', 'cadd', 'known', 'snps', 'clinvar', 'prot', 'splice', 'alt'];
const ANNOT_NAMES: Record<string, string> = { tx: 'the gene model', seq: 'the sequence strip', known: 'the known variants', snps: 'the common SNPs (dbSNP)', alt: 'all transcripts', cons: 'the conservation (phyloP)', mz: 'the Multiz alignment', cadd: 'the CADD track', reg: 'the regulatory elements (ENCODE cCREs)', clinvar: 'the ClinVar track', prot: 'the protein', splice: 'the splicing predictions' };
/** a sample, group or GTEx track's key in the panel order */
const panelKeyOf = (t: { sampleId: number; gtex?: { tissue: { id: string } }; group?: { id: number } }) => (t.gtex ? `gtex:${t.gtex.tissue.id}` : t.group ? `grp:${t.group.id}` : `s:${t.sampleId}`);
/** a retained intron's bases are read for its stop codons up to this length */
const IR_SEQ_MAX_BP = 200_000;
/** GTEx tracks: the longest exon taken from a tissue's junctions alone (an acceptor and the next donor) */
const GTEX_ALT_EXON_MAX_BP = 3000;
/** the Layers control: one colour per layer, filled when on (coverage blue, variants amber, methylation red, reads slate) */
const LAYER_COLORS = { C: '#2563eb', V: '#d97706', M: '#b2182b', R: '#475569' };
const READS_HEADER_H = 22;
/** Supporting reads of an arc kept at most (every k-th past it), their mates added: about as many reads as a window holds (READS_MAX). */
const READS_SUPPORT_MAX = 2000;
/** The joint of a split-read junction: the reads this far around each breakend, at most this many (svJoint.ts). */
const JOINT_READS_BP = 250, JOINT_READS_MAX = 3000;
/** Reads placed with a mapping quality under this are drawn hollow, as IGV draws its MAPQ 0 reads (STAR: 3 for 2 loci, 1 for 3–4, 0 for more; 255 unique). */
const LOW_MAPQ = 10;
/** spliced reads of a gene's own introns needed before they are handed to the host as evidence of the library orientation */
const STRAND_EVIDENCE_MIN_READS = 50;
/** Coverage requests at once when "Show all" adds many samples (samples picker). */
const SHOW_ALL_PARALLEL = 3;
const READS_SEQ_ROW_H = 18;
const READS_MAX = 2500;
const SITES_STRIP_H = 18;      // strip above the sashimi holding the variant-site stars
const GROUP_ROW_H = 16;        // consensus row height in collapsed mode
const AA_ROW_H = 16;           // amino-acid row above the reference bases
/** Widest stretch whose reference bases are drawn (the sequence strip, the reads track). */
const SEQ_MAX_BP = 8000;
/** Runs of bases closer than this are read as one (the introns between them come along). */
const SEQ_JOIN_BP = 5000;
/** The sequence strip while zoomed out: one line saying how far to zoom in. */
const SEQ_NOTE_H = 14;

// ======================== Colours ========================
// Categorical slots validated for colour-vision deficiency (adjacent-pair ΔE ≥ 8);
// red is reserved for "junction unique to the primary sample" and never used for a track.

/**
 * The samples' colours, in the order tracks take them. The same seven as before, reordered so that the second and third
 * tracks are never orange, yellow or pink: next to the first track, those read like the red of its junctions found in
 * no other sample (UNIQUE_COLOR; orange was ΔE2000 13 from it, 7 for deuteranopes). Dark green (ΔE 70 from that red,
 * far from the first track's blue) comes second, indigo (the farthest from the red for red-green colour-blind eyes)
 * third; the warm colours only from the fifth track on.
 */
const TRACK_COLORS = ['#2a78d6', '#008300', '#4a3aa7', '#1baf7a', '#eb6834', '#eda100', '#e87ba4'];
const UNIQUE_COLOR = '#e34948';
const INK = {
  bg: '#ffffff', text: '#1f2937', muted: '#5b6b7e', faint: '#8796a8',
  grid: '#e3e8ee', gridStrong: '#d1d5db', exon: '#1e2a3a', utr: '#94a3b8', intron: '#94a3b8',
  select: '#14857a',
};
/** Opacity of a track's coverage fill. */
const COVERAGE_ALPHA = 0.37;
const FONT = '"Inter Viewer", Inter, ui-sans-serif, system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
// Nucleotide colours follow the IGV convention (A green, C blue, G orange, T red)
const BASE_COLORS: Record<string, string> = { A: '#1a9e37', C: '#2452d6', G: '#d9861c', T: '#d6332b', N: '#5b6b7e' };
const COMPLEMENT: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
const READ_FILL = '#c8cdd6';
/** reads coloured by strand: IGV's colours (igv.js alignmentTrack posStrandColor / negStrandColor) */
const READ_FWD_FILL = 'rgba(230,150,150,0.75)';
const READ_REV_FILL = 'rgba(150,150,230,0.75)';
// ======================== Variants track (DNA) ========================
/**
 * Under the coverage of a DNA track, one mark per called site: a bar as high as its alternate-allele fraction (0–100 %,
 * the reference share in grey above it) in the colour of the allele, and under it four quality cells (base quality or
 * homopolymer, mapping quality, strand, read position; siteQuality.ts) in green, amber or red. Where neighbouring
 * sites leave less than VAR_CELLS_PX, the four cells give way to one in the colour of the worst. Zoomed in, a site
 * grows with its bases as the reads do: the bar and the four cells span the changed bases (an insertion stays a thin
 * mark between two bases) and the label grows, naming the change once there is room.
 */
const VAR_GAP = 3, VAR_HEAD_H = 11, VAR_BAR_H = 30, VAR_CELL_H = 7;
const VAR_TRACK_H = VAR_GAP + VAR_HEAD_H + VAR_BAR_H + 3 + VAR_CELL_H + 5;
/** A phased file (HP / PS haplotags): the two haplotype lanes under the variants track, their phase sets above them. */
const VAR_PHASE_H = 46, VAR_PHASE_LANE = [22, 37] as const;
const VAR_CELLS_PX = 17;
const DEL_COLOR = '#111827';
/** the checks of a site, computed once per site object (their binomial tests are not redone at every frame) */
const siteCheckCache = new WeakMap<VariantSite, { long: boolean; checks: QCheck[]; worst: QLevel }>();
function cachedChecks(s: VariantSite, long: boolean): { checks: QCheck[]; worst: QLevel } {
  const c = siteCheckCache.get(s);
  if (c && c.long === long) return c;
  const checks = siteChecks(s, long), out = { long, checks, worst: worstLevel(checks) };
  siteCheckCache.set(s, out);
  return out;
}

/**
 * A small two-series histogram for the variant panel: per bin, the share of the alternate reads (in the allele's
 * colour) next to the share of the reference reads (grey), each series summing to 100 %, so a skew of the
 * alternate reads shows whatever the depth.
 */
function MiniHist({ title, bins, alt, other, color }: { title: string; bins: string[]; alt: number[]; other?: number[]; color: string }) {
  const W = 340, H = 38, n = bins.length, bw = (W - 8) / n;
  const ta = alt.reduce((a, b) => a + b, 0), tr = other ? other.reduce((a, b) => a + b, 0) : 0;
  return (
    <div className="mt-1.5">
      <div className="text-[10px] text-gray-500">{title}</div>
      <svg width={W} height={H + 12} className="block">
        {bins.map((b, i) => {
          const fa = ta ? alt[i] / ta : 0, fr = tr ? other![i] / tr : 0, x = 4 + i * bw;
          const one = other ? (bw - 6) / 2 : bw - 6;
          return (
            <g key={b}>
              <rect x={x + 2} y={H - fa * H} width={one} height={Math.max(fa ? 1 : 0, fa * H)} fill={color}><title>{`${b}: ${Math.round(fa * 100)} % of the alternate reads (${alt[i]})`}</title></rect>
              {other && <rect x={x + 3 + one} y={H - fr * H} width={one} height={Math.max(fr ? 1 : 0, fr * H)} fill="#8796a8"><title>{`${b}: ${Math.round(fr * 100)} % of the reference reads (${other[i]})`}</title></rect>}
              <text x={x + bw / 2} y={H + 10} textAnchor="middle" fontSize={8} fill="#5b6b7e">{b}</text>
            </g>
          );
        })}
        <line x1={2} y1={H + 0.5} x2={W - 2} y2={H + 0.5} stroke="#d1d5db" />
      </svg>
    </div>
  );
}
const binOf = (edges: number[], v: number) => { let i = 0; while (i + 1 < edges.length && v >= edges[i + 1]) i++; return i; };
const histOf = (edges: number[], vals: number[]) => { const h = new Array(edges.length).fill(0); for (const v of vals) h[binOf(edges, v)]++; return h; };

// ======================== CpG methylation panel ========================
/** Widest view whose methylation is counted and drawn (the counted window reaches half a view further on each side). */
const METHYL_MAX_VIEW_BP = 2_000_000;
/** Widest view whose reads are coloured by their CpG calls (wider, a row has less than a pixel per CpG). */
const METHYL_READS_MAX_BP = 30_000;
const METHYL_HEAD_H = 13, METHYL_LANE_H = 12, METHYL_DELTA_H = 16, METHYL_GAP = 3;
/** Fraction of 5mC, 0 → 1, in 11 steps (ColorBrewer RdBu, reversed: blue unmethylated, red methylated). */
const METHYL_COLORS = ['#2166ac', '#4393c3', '#6fa9d1', '#92c5de', '#c2dcec', '#ececec', '#f5ccb4', '#f4a582', '#e0795f', '#d6604d', '#b2182b'];
/** Calls in a pixel column below which its colour is drawn faint. */
const METHYL_MIN_CALLS = 3;
/** Allele-specific methylation: the two haplotypes differ by at least this over METHYL_ASM_CPGS consecutive CpGs covered by both. */
const METHYL_ASM_DELTA = 0.5, METHYL_ASM_CPGS = 5, METHYL_ASM_MIN_CALLS = 10;
const METHYL_ASM_COLOR = '#7c3aed';
interface MethylEntry { chrom: string; start: number; end: number; w?: MethylWindow; prefix?: MethylPrefix; loading: boolean; progress: number; error?: string }
/**
 * Prefix sums of a window's calls per lane (haplotag 0 untagged, 1, 2, and 3 all reads), for any range's sums in two
 * binary searches. `run` numbers the stretches of consecutive CpGs of one phase set (a CpG without tagged calls joins
 * the stretch before it): HP 1 and HP 2 are only ever pooled within one, and `ps` gives each stretch's PS.
 */
interface MethylPrefix { pos: Int32Array; mod: Float64Array[]; total: Float64Array[]; tagged: boolean; run: Int32Array; ps: Float64Array }
/** The phase-set stretches of CpGs: a new one wherever the CpG's set differs from the last set seen. */
function methylRuns(ps: ArrayLike<number>): Int32Array {
  const run = new Int32Array(ps.length);
  let r = 0, last = NaN;
  for (let i = 0; i < ps.length; i++) {
    const p = ps[i];
    if (!Number.isNaN(p)) { if (!Number.isNaN(last) && p !== last) r++; last = p; }
    run[i] = r;
  }
  return run;
}
function methylPrefix(w: MethylWindow): MethylPrefix {
  const n = w.pos.length, mod: Float64Array[] = [], total: Float64Array[] = [];
  for (let lane = 0; lane < 4; lane++) {
    const m = new Float64Array(n + 1), t = new Float64Array(n + 1);
    for (let i = 0; i < n; i++) {
      const dm = lane < 3 ? w.mod[lane][i] : w.mod[0][i] + w.mod[1][i] + w.mod[2][i];
      const dt = lane < 3 ? w.total[lane][i] : w.total[0][i] + w.total[1][i] + w.total[2][i];
      m[i + 1] = m[i] + dm; t[i + 1] = t[i] + dt;
    }
    mod.push(m); total.push(t);
  }
  const ps = w.ps ?? new Float64Array(n).fill(NaN);
  return { pos: w.pos, mod, total, tagged: total[1][n] + total[2][n] > 0, run: methylRuns(ps), ps };
}
/** Index of the first CpG at or after `p`. */
const methylLower = (pos: Int32Array, p: number) => { let lo = 0, hi = pos.length; while (lo < hi) { const mid = (lo + hi) >> 1; if (pos[mid] < p) lo = mid + 1; else hi = mid; } return lo; };
/** Modified and all calls of a lane over [a, b). */
const methylSum = (P: MethylPrefix, lane: number, a: number, b: number): [number, number] => {
  const i = methylLower(P.pos, a), j = methylLower(P.pos, b);
  return [P.mod[lane][j] - P.mod[lane][i], P.total[lane][j] - P.total[lane][i]];
};
/**
 * The density of the view, one column per pixel. Each column pools the calls of the CpGs under it and, when those are
 * fewer than METHYL_SMOOTH_CPGS, of the nearest CpGs on either side up to METHYL_SMOOTH_MAX_BP beyond the pixel: zoomed
 * out a column is exactly its pixel, zoomed in the window stays a few CpGs wide, so the panel reads as a regional
 * density at every zoom (and readjusts with it) instead of isolated sites, while a CpG desert stays a gap.
 * The cost is a few binary searches per pixel, whatever the reads or the CpGs of the window.
 */
const METHYL_SMOOTH_CPGS = 6, METHYL_SMOOTH_MAX_BP = 1000;
/**
 * A column is drawn split into the two haplotypes when each is deep enough to read on its own: at least
 * METHYL_PHASED_DEPTH calls per CpG of the column (about as many reads), the less covered one holding at least
 * METHYL_PHASED_BALANCE of the tagged calls (a copy missing, a deletion or loss of heterozygosity, is not drawn split).
 * The untagged reads beside them do not count against it: a phasing tool tags reads by their alleles, not by their
 * methylation, so the tagged ones are a fair sample of each copy whatever their share (a file tagged over 40 % of its
 * reads splits where both copies are covered). Elsewhere, where the reads are not phased (no heterozygous variant to tag
 * them by, a homozygous or hemizygous stretch, a gap between phase sets), the two lanes join into one of all reads.
 * Phased stretches narrower than METHYL_PHASED_MIN_PX are joined too.
 */
const METHYL_PHASED_DEPTH = 3, METHYL_PHASED_BALANCE = 0.25, METHYL_PHASED_MIN_PX = 4;
interface MethylCol { x: number; a: number; b: number; phased: boolean; f: number[]; t: number[]; /** the phase-set stretch its HP 1 / HP 2 come from, and its PS (NaN: none) */ run: number; ps: number }
/** Modified and all calls of a lane over the CpGs of indices [i, j). */
const methylSumIdx = (P: MethylPrefix, lane: number, i: number, j: number): [number, number] => [P.mod[lane][j] - P.mod[lane][i], P.total[lane][j] - P.total[lane][i]];
/**
 * What the panel counts: every CpG, or (CpG islands only) the CpGs of the islands, each column then kept to the islands
 * it overlaps and its smoothing to their bounds, so nothing outside an island leaks in.
 */
interface MethylSource { P: MethylPrefix; bounds?: (ga: number, gb: number) => [number, number] | null }
const methylIslandCache = new WeakMap<MethylPrefix, MethylPrefix>();
function methylSource(e: MethylEntry, islandsOnly: boolean): MethylSource | null {
  const P = e.prefix, w = e.w;
  if (!P || !w) return null;
  if (!islandsOnly) return { P };
  const isl = w.islands;
  let Q = methylIslandCache.get(P);
  if (!Q) {
    const keep: number[] = [];
    for (let i = 0, k = 0; i < P.pos.length; i++) {
      while (k < isl.length && isl[k][1] <= P.pos[i]) k++;
      if (k < isl.length && isl[k][0] <= P.pos[i]) keep.push(i);
    }
    const n = keep.length, mod: Float64Array[] = [], total: Float64Array[] = [];
    for (let lane = 0; lane < 4; lane++) {
      const m = new Float64Array(n + 1), t = new Float64Array(n + 1);
      keep.forEach((i, j) => { m[j + 1] = m[j] + P.mod[lane][i + 1] - P.mod[lane][i]; t[j + 1] = t[j] + P.total[lane][i + 1] - P.total[lane][i]; });
      mod.push(m); total.push(t);
    }
    const ps = Float64Array.from(keep, i => P.ps[i]);
    Q = { pos: Int32Array.from(keep, i => P.pos[i]), mod, total, tagged: total[1][n] + total[2][n] > 0, run: methylRuns(ps), ps };
    methylIslandCache.set(P, Q);
  }
  const starts = isl.map(r => r[0]);
  return {
    P: Q,
    bounds: (ga, gb) => {
      // the islands overlapping [ga, gb): from the last starting before gb, back while they end after ga
      let j = methylLowerArr(starts, gb) - 1;
      if (j < 0 || isl[j][1] <= ga) return null;
      let lo = isl[j][0];
      const hi = isl[j][1];
      while (j > 0 && isl[j - 1][1] > ga) lo = isl[--j][0];
      return [lo, hi];
    },
  };
}
const methylLowerArr = (a: number[], p: number) => { let lo = 0, hi = a.length; while (lo < hi) { const mid = (lo + hi) >> 1; if (a[mid] < p) lo = mid + 1; else hi = mid; } return lo; };
/** The column at pixel x (x the left edge of the pixel), or null without calls (or outside the islands, when kept to them). */
function methylCol(S: MethylSource, scale: { invert(px: number): number }, x: number): MethylCol | null {
  const P = S.P, n = P.pos.length;
  const g1 = scale.invert(x), g2 = scale.invert(x + 1);
  let ga = Math.ceil(Math.min(g1, g2)), gb = Math.ceil(Math.max(g1, g2));
  if (gb <= ga) { ga = Math.floor((g1 + g2) / 2); gb = ga + 1; }
  let lo = -Infinity, hi = Infinity;
  if (S.bounds) { const r = S.bounds(ga, gb); if (!r) return null; [lo, hi] = r; }
  const i0 = methylLower(P.pos, ga), i1 = methylLower(P.pos, gb);
  let a = i0, b = i1;
  if (b - a < METHYL_SMOOTH_CPGS) {
    // the nearest CpGs, alternately left and right, within reach
    while (b - a < METHYL_SMOOTH_CPGS) {
      const canL = a > 0 && P.pos[a - 1] >= Math.max(lo, ga - METHYL_SMOOTH_MAX_BP), canR = b < n && P.pos[b] < Math.min(hi, gb + METHYL_SMOOTH_MAX_BP);
      if (!canL && !canR) break;
      if (canL && (!canR || ga - P.pos[a - 1] <= P.pos[b] - gb)) a--; else b++;
    }
  }
  if (b <= a) return null;
  const f: number[] = [], t: number[] = [];
  for (let lane = 0; lane < 4; lane++) { const [m, tt] = methylSumIdx(P, lane, a, b); f.push(tt ? m / tt : NaN); t.push(tt); }
  if (!t[3]) return null;
  // HP 1 and HP 2 from one phase set only: the stretch holding most of the column's tagged calls; the other stretches'
  // tagged calls join lane 0 (their haplotypes are not this set's)
  let run = P.run[a], ps = NaN;
  if (P.run[b - 1] !== P.run[a]) {
    const per = new Map<number, number>();
    for (let i = a; i < b; i++) per.set(P.run[i], (per.get(P.run[i]) ?? 0) + P.total[1][i + 1] - P.total[1][i] + P.total[2][i + 1] - P.total[2][i]);
    let best = -1;
    for (const [r, n] of per) if (n > best) { best = n; run = r; }
    let m1 = 0, t1 = 0, m2 = 0, t2 = 0, mo = 0, to = 0;
    for (let i = a; i < b; i++) {
      const dm1 = P.mod[1][i + 1] - P.mod[1][i], dt1 = P.total[1][i + 1] - P.total[1][i], dm2 = P.mod[2][i + 1] - P.mod[2][i], dt2 = P.total[2][i + 1] - P.total[2][i];
      if (P.run[i] === run) { m1 += dm1; t1 += dt1; m2 += dm2; t2 += dt2; } else { mo += dm1 + dm2; to += dt1 + dt2; }
    }
    const [m0, t0] = methylSumIdx(P, 0, a, b);
    f[1] = t1 ? m1 / t1 : NaN; t[1] = t1; f[2] = t2 ? m2 / t2 : NaN; t[2] = t2;
    t[0] = t0 + to; f[0] = t[0] ? (m0 + mo) / t[0] : NaN;
  }
  for (let i = a; i < b; i++) if (P.run[i] === run && !Number.isNaN(P.ps[i])) { ps = P.ps[i]; break; }
  const cpgs = b - a;
  const phased = P.tagged && t[1] >= METHYL_PHASED_DEPTH * cpgs && t[2] >= METHYL_PHASED_DEPTH * cpgs && Math.min(t[1], t[2]) >= METHYL_PHASED_BALANCE * (t[1] + t[2]);
  return { x, a, b, phased, f, t, run, ps };
}
function methylCols(S: MethylSource, scale: Scale): MethylCol[] {
  const out: MethylCol[] = [];
  for (let x = scale.plotLeft; x < scale.plotRight; x++) { const c = methylCol(S, scale, x); if (c) out.push(c); }
  // phased runs too narrow to read as a split are joined
  for (let i = 0; i < out.length;) {
    if (!out[i].phased) { i++; continue; }
    let j = i;
    while (j + 1 < out.length && out[j + 1].phased && out[j + 1].x === out[j].x + 1) j++;
    if (out[j].x - out[i].x + 1 < METHYL_PHASED_MIN_PX) for (let k = i; k <= j; k++) out[k].phased = false;
    i = j + 1;
  }
  return out;
}
type MethylPath = { d: string; color: string; faint: boolean };
/**
 * One band of the ribbon: the columns `pick` keeps, coloured by the 5mC fraction of `lane`, as one path per colour
 * step and strength (faint under METHYL_MIN_CALLS calls). Touching columns of one colour make one rect.
 */
function methylBand(cols: MethylCol[], lane: number, pick: (c: MethylCol) => boolean, y: number, h: number, out: MethylPath[]): void {
  const acc = new Map<string, string[]>();
  let run: { key: string; x0: number; x1: number } | null = null;
  const flush = () => { if (!run) return; const l = acc.get(run.key) ?? []; l.push(`M${run.x0},${y}h${run.x1 - run.x0}v${h}h${run.x0 - run.x1}z`); acc.set(run.key, l); run = null; };
  for (const c of cols) {
    if (!pick(c) || !c.t[lane]) { flush(); continue; }
    const key = `${Math.round(c.f[lane] * 10)}${c.t[lane] < METHYL_MIN_CALLS ? 'f' : ''}`;
    if (run && run.key === key && run.x1 === c.x) run.x1 = c.x + 1;
    else { flush(); run = { key, x0: c.x, x1: c.x + 1 }; }
  }
  flush();
  for (const [key, parts] of acc) out.push({ d: parts.join(''), color: METHYL_COLORS[parseInt(key)], faint: key.endsWith('f') });
}
/** The ribbon: HP 1 over HP 2 where the column is phased, one band of all reads where it is not. */
const METHYL_RIBBON_H = 2 * METHYL_LANE_H + 1;
/** Everything a track's panel draws, in panel-local coordinates (y from the panel's top), for one view. */
interface MethylDraw {
  ribbon: MethylPath[];
  /** pixel runs drawn split into the two haplotypes */
  phasedRuns: [number, number][];
  /** share of the drawn columns that are phased */
  phasedShare: number;
  /** the phased pixel runs by phase set: where HP 1 / HP 2 are one set's, and its PS (NaN: tagged without PS) */
  setRuns: { x0: number; x1: number; ps: number }[];
  /** HP 1 − HP 2 bars per phase set (up: HP 1 more methylated) */
  delta?: { ps: number; up: string; down: string }[];
  asm: { x0: number; x1: number; delta: number; cpgs: number; start: number; end: number }[];
  islands: { x0: number; x1: number; start: number; end: number }[];
  /**
   * CpGs, calls and 5mC fraction of the view per lane (3 = all reads); the phase sets of its CpGs holding tagged calls
   * (`sets`), and the set when there is one (`ps`, NaN: tagged without PS)
   */
  summary: { cpgs: number; frac: number[]; calls: number[]; sets: number; ps: number };
}
function methylDraw(e: MethylEntry, scale: Scale, viewStart: number, viewEnd: number, islandsOnly: boolean): MethylDraw | null {
  const S = methylSource(e, islandsOnly), w = e.w;
  if (!S || !w) return null;
  const P = S.P, cols = methylCols(S, scale);
  const ribbon: MethylPath[] = [], y = METHYL_HEAD_H;
  methylBand(cols, 1, c => c.phased, y, METHYL_LANE_H, ribbon);
  methylBand(cols, 2, c => c.phased, y + METHYL_LANE_H + 1, METHYL_LANE_H, ribbon);
  methylBand(cols, 3, c => !c.phased, y, METHYL_RIBBON_H, ribbon);
  const phasedRuns: [number, number][] = [];
  for (const c of cols) {
    if (!c.phased) continue;
    const last = phasedRuns[phasedRuns.length - 1];
    if (last && last[1] === c.x) last[1] = c.x + 1; else phasedRuns.push([c.x, c.x + 1]);
  }
  const setRuns: MethylDraw['setRuns'] = [];
  for (const c of cols) {
    if (!c.phased) continue;
    const last = setRuns[setRuns.length - 1];
    if (last && last.x1 === c.x && (last.ps === c.ps || (Number.isNaN(last.ps) && Number.isNaN(c.ps)))) last.x1 = c.x + 1;
    else setRuns.push({ x0: c.x, x1: c.x + 1, ps: c.ps });
  }
  let delta: MethylDraw['delta'];
  if (P.tagged) {
    const h = METHYL_DELTA_H, half = h / 2 - 1, by = new Map<string, { ps: number; up: string[]; down: string[] }>();
    for (const c of cols) {
      if (!c.phased) continue;
      const d = c.f[1] - c.f[2], bh = Math.max(0.6, Math.abs(d) * half), k = String(c.ps);
      let g = by.get(k);
      if (!g) by.set(k, g = { ps: c.ps, up: [], down: [] });
      (d > 0 ? g.up : g.down).push(`M${c.x},${(d > 0 ? h / 2 - bh : h / 2).toFixed(1)}h1v${bh.toFixed(1)}h-1z`);
    }
    delta = [...by.values()].map(g => ({ ps: g.ps, up: g.up.join(''), down: g.down.join('') }));
  }
  const span = (a: number, b: number) => { const xa = scale.x(a), xb = scale.x(b); return { x0: Math.min(xa, xb), x1: Math.max(xa, xb) }; };
  const asm = P.tagged ? methylAsm(P, viewStart, viewEnd).map(r => ({ ...span(r.start, r.end), ...r })) : [];
  const islands = w.islands.filter(([a, b]) => b > viewStart && a < viewEnd).map(([a, b]) => ({ ...span(a, b), start: a, end: b }));
  const frac: number[] = [], calls: number[] = [];
  const i0 = methylLower(P.pos, viewStart), i1 = methylLower(P.pos, viewEnd);
  for (let lane = 0; lane < 4; lane++) { const [m, t] = methylSumIdx(P, lane, i0, i1); frac.push(t ? m / t : NaN); calls.push(t); }
  // the sets of the view's CpGs, phased stretch or not: HP 1 and HP 2 summed over two sets are not the same copies
  const sets = new Set<string>();
  let ps = NaN;
  for (let i = i0; i < i1; i++) {
    if (P.total[1][i + 1] - P.total[1][i] + P.total[2][i + 1] - P.total[2][i] <= 0) continue;
    if (!sets.has(String(P.ps[i]))) { sets.add(String(P.ps[i])); ps = P.ps[i]; }
  }
  return { ribbon, phasedRuns, phasedShare: cols.length ? cols.filter(c => c.phased).length / cols.length : 0, setRuns, delta, asm, islands, summary: { cpgs: i1 - i0, frac, calls, sets: sets.size, ps } };
}
/**
 * Stretches where the two haplotypes are methylated differently: runs of METHYL_ASM_CPGS consecutive CpGs covered on
 * both haplotypes whose pooled fractions differ by at least METHYL_ASM_DELTA (each side with METHYL_ASM_MIN_CALLS
 * calls), merged while the sign holds. Imprinted loci, X inactivation in females and allele-specific promoters look so.
 */
function methylAsm(P: MethylPrefix, from: number, to: number): { start: number; end: number; delta: number; cpgs: number }[] {
  const i0 = methylLower(P.pos, from), i1 = methylLower(P.pos, to);
  const both: number[] = [];
  for (let i = i0; i < i1; i++) if (P.total[1][i + 1] - P.total[1][i] > 0 && P.total[2][i + 1] - P.total[2][i] > 0) both.push(i);
  const out: { start: number; end: number; delta: number; cpgs: number; sign: number; sumD: number; run: number }[] = [];
  for (let k = 0; k + METHYL_ASM_CPGS <= both.length; k++) {
    const a = both[k], b = both[k + METHYL_ASM_CPGS - 1] + 1;
    // within one phase set: HP 1 − HP 2 has no meaning across two
    if (P.run[a] !== P.run[b - 1]) continue;
    const m1 = P.mod[1][b] - P.mod[1][a], t1 = P.total[1][b] - P.total[1][a], m2 = P.mod[2][b] - P.mod[2][a], t2 = P.total[2][b] - P.total[2][a];
    if (t1 < METHYL_ASM_MIN_CALLS || t2 < METHYL_ASM_MIN_CALLS) continue;
    const d = m1 / t1 - m2 / t2;
    if (Math.abs(d) < METHYL_ASM_DELTA) continue;
    const s = Math.sign(d), last = out[out.length - 1], st = P.pos[a], en = P.pos[b - 1] + 2;
    if (last && last.sign === s && st <= last.end && last.run === P.run[a]) { last.end = Math.max(last.end, en); last.cpgs = 0; last.sumD += d; }
    else out.push({ start: st, end: en, delta: d, cpgs: 0, sign: s, sumD: d, run: P.run[a] });
  }
  return out.map(x => {
    // the stretch's own CpGs only (an overlap of two sets' reads at its ends)
    let m1 = 0, t1 = 0, m2 = 0, t2 = 0;
    for (let i = methylLower(P.pos, x.start), j = methylLower(P.pos, x.end); i < j; i++) if (P.run[i] === x.run) {
      m1 += P.mod[1][i + 1] - P.mod[1][i]; t1 += P.total[1][i + 1] - P.total[1][i]; m2 += P.mod[2][i + 1] - P.mod[2][i]; t2 += P.total[2][i + 1] - P.total[2][i];
    }
    return { start: x.start, end: x.end, delta: m1 / Math.max(1, t1) - m2 / Math.max(1, t2), cpgs: methylLower(P.pos, x.end) - methylLower(P.pos, x.start) };
  });
}
/**
 * Mean methylation of each CpG island compared between samples: over the CpGs of the island covered by at least
 * METHYL_DIFF_MIN_CALLS calls in both samples (paired, so a CpG covered in one sample only does not tilt the mean), the
 * mean of their 5mC fractions, all reads; an island needs METHYL_DIFF_MIN_CPGS such CpGs. The primary sample's tag is
 * its mean minus the mean of the others', each other sample's tag its own mean minus the primary's.
 */
const METHYL_DIFF_MIN_CALLS = 5, METHYL_DIFF_MIN_CPGS = 3, METHYL_DIFF_H = 13;
/** Differences under this many points are drawn grey, at or above METHYL_DIFF_STRONG bold. */
const METHYL_DIFF_WEAK = 0.1, METHYL_DIFF_STRONG = 0.2;
interface MethylIslandDiff { start: number; end: number; delta: number; cpgs: number; mean: number; vs: { name: string; mean: number; ref: number; cpgs: number }[] }
function methylIslandDiffs(ref: { sid: number; name: string; e: MethylEntry }, others: { sid: number; name: string; e: MethylEntry }[]): Map<number, MethylIslandDiff[]> {
  const out = new Map<number, MethylIslandDiff[]>();
  const R = ref.e.prefix, isl = ref.e.w?.islands ?? [];
  if (!R) return out;
  const beta = (P: MethylPrefix, i: number) => { const t = P.total[3][i + 1] - P.total[3][i]; return t >= METHYL_DIFF_MIN_CALLS ? (P.mod[3][i + 1] - P.mod[3][i]) / t : NaN; };
  const refRows: MethylIslandDiff[] = [];
  const otherRows = new Map<number, MethylIslandDiff[]>(others.map(o => [o.sid, []]));
  for (const [s, e] of isl) {
    const vs: MethylIslandDiff['vs'] = [];
    for (const o of others) {
      const Q = o.e.prefix;
      if (!Q || o.e.chrom !== ref.e.chrom || o.e.start > s || o.e.end < e) continue;
      // merge walk over the island's CpGs of both samples
      let i = methylLower(R.pos, s), j = methylLower(Q.pos, s), n = 0, sr = 0, so = 0;
      while (i < R.pos.length && j < Q.pos.length && R.pos[i] < e && Q.pos[j] < e) {
        if (R.pos[i] < Q.pos[j]) i++;
        else if (R.pos[i] > Q.pos[j]) j++;
        else { const br = beta(R, i), bo = beta(Q, j); if (!Number.isNaN(br) && !Number.isNaN(bo)) { n++; sr += br; so += bo; } i++; j++; }
      }
      if (n < METHYL_DIFF_MIN_CPGS) continue;
      vs.push({ name: o.name, mean: so / n, ref: sr / n, cpgs: n });
      otherRows.get(o.sid)!.push({ start: s, end: e, delta: so / n - sr / n, cpgs: n, mean: so / n, vs: [{ name: ref.name, mean: sr / n, ref: so / n, cpgs: n }] });
    }
    if (!vs.length) continue;
    const d = vs.reduce((a, v) => a + (v.ref - v.mean), 0) / vs.length, m = vs.reduce((a, v) => a + v.ref, 0) / vs.length;
    refRows.push({ start: s, end: e, delta: d, cpgs: Math.max(...vs.map(v => v.cpgs)), mean: m, vs });
  }
  out.set(ref.sid, refRows);
  for (const [sid, rows] of otherRows) out.set(sid, rows);
  return out;
}
/** The confidence threshold of a window as text: one value, or the range of its blocks' when they differ. */
const methylThrText = (w: MethylWindow) => {
  const v = w.thresholds.map(t => t.threshold), lo = Math.min(...v), hi = Math.max(...v);
  return !v.length || lo === hi ? w.threshold.toFixed(2) : `${lo.toFixed(2)}–${hi.toFixed(2)} (one per block)`;
};
/** Height of a track's methylation panel: a header, the island differences (several samples), the ribbon, and the difference of the haplotypes when the reads are tagged. */
const methylPanelH = (e: MethylEntry | undefined, diffRow = false): number => METHYL_GAP + METHYL_HEAD_H + (diffRow ? METHYL_DIFF_H : 0) + METHYL_RIBBON_H + (e?.prefix?.tagged ? METHYL_DELTA_H : 0) + 4;

/**
 * A read's CpG ticks as three paths (methylated, unmethylated, below the confidence threshold), vertical lines at the
 * middle of each CpG in bases from the read's start: built once per read, threshold and row height, then moved by
 * transforms only. Kept on the read object, so they go with the reads.
 */
/** a read's ticks, and its calls' positions with running counts per class (`pre[cls][k]`: calls of the class before call k) */
const methylTickCache = new WeakMap<AlignedRead, { thr: string; h: number; mod: string; unmod: string; low: string; runs: [string, string, string]; pos: Int32Array; pre: [Int32Array, Int32Array, Int32Array] }>();
/**
 * Wide views (under METHYL_TICK_FINE_PX_PER_BP pixels per base) draw a read's calls coarser: consecutive calls of one class
 * within METHYL_RUN_GAP_BP of each other as one rectangle. A 120× window then rasterises a few thousand shapes instead
 * of a few hundred thousand lines, which a pan frame could not afford; zoomed in, every call is its own line again.
 */
const METHYL_TICK_FINE_PX_PER_BP = 0.08, METHYL_RUN_GAP_BP = 100;
const METHYL_TICK_READS_BUDGET = 400, METHYL_SETTLE_MS = 200;
/** the reads track is laid out for the view itself once the view has not moved for this long (ms) */
const READS_SETTLE_MS = 200;
function methylReadTicks(r: AlignedRead, thrAt: (pos: number) => number, thr: string, h: number) {
  const c = methylTickCache.get(r);
  if (c && c.thr === thr && c.h === h) return c;
  const parts: string[][] = [[], [], []], runs: string[][] = [[], [], []], me = r.me ?? [];
  const m = me.length >> 1, at = new Int32Array(m), pre: [Int32Array, Int32Array, Int32Array] = [new Int32Array(m + 1), new Int32Array(m + 1), new Int32Array(m + 1)];
  let run: { cls: number; a: number; b: number } | null = null;
  const flush = () => { if (run) { const w = run.b - run.a; runs[run.cls].push(`M${run.a - r.s},0h${w}v${h}h${-w}z`); run = null; } };
  for (let k = 0; k < me.length; k += 2) {
    const pos = me[k], cls = callClass(me[k + 1], thrAt(pos)), j = k >> 1;
    parts[cls].push(`M${pos + 1 - r.s},0v${h}`);
    at[j] = pos;
    for (let c = 0; c < 3; c++) pre[c][j + 1] = pre[c][j] + (c === cls ? 1 : 0);
    if (run && run.cls === cls && pos - run.b <= METHYL_RUN_GAP_BP) run.b = pos + 2;
    else { flush(); run = { cls, a: pos, b: pos + 2 }; }
  }
  flush();
  const out = { thr, h, mod: parts[0].join(''), unmod: parts[1].join(''), low: parts[2].join(''), runs: runs.map(x => x.join('')) as [string, string, string], pos: at, pre };
  methylTickCache.set(r, out);
  return out;
}
/** Adds to `n` the calls of a read's ticks (methylReadTicks) at CpGs in [a, b), by class. */
function methylTicksIn(t: { pos: Int32Array; pre: [Int32Array, Int32Array, Int32Array] }, a: number, b: number, n: number[]) {
  const lower = (x: number) => { let lo = 0, hi = t.pos.length; while (lo < hi) { const mid = (lo + hi) >> 1; if (t.pos[mid] < x) lo = mid + 1; else hi = mid; } return lo; };
  const i = lower(a), j = lower(b);
  for (let c = 0; c < 3; c++) n[c] += t.pre[c][j] - t.pre[c][i];
}

/** A track's deepest base over [start, end), the opposite strand's included when the strands are split. */
function trackMaxDepth(t: { coverage: CoverageRun[]; anti?: { coverage: CoverageRun[] } }, start: number, end: number): number {
  return Math.max(maxDepthIn(t.coverage, start, end), t.anti ? maxDepthIn(t.anti.coverage, start, end) : 0);
}

/**
 * The deletion-type arcs of split reads (and clipped reads placed by realignment): the source merges them with the CIGAR
 * deletions of the same span (`deletions`, by their sources); `splits` holds them in evidence gathered before that.
 */
function deletionSplits(sv: StructuralEvidence): SvArc[] {
  return [...sv.splits, ...sv.deletions.filter(d => Object.entries(d.sources ?? {}).some(([k, n]) => k !== 'cigar' && n > 0))];
}

/** haplotypes 1, 2 (and DRAGEN's higher copy labels): the chip of a consensus row, the band of a group of reads */
const HAP_COLORS = ['#0369a1', '#be185d', '#4d7c0f', '#92400e'];
/**
 * Phase sets of a phased file: a haplotag (HP) only means something within its set (PS), so each set takes a hue of
 * its own, the same in the reads, the variants' haplotype lanes and the methylation panel: HP 1 the mid tone, HP 2 the
 * light one, `ink` for text. Sets are numbered in PS order (≈ genomic order), so neighbouring sets differ; reads tagged
 * without PS are grey. Mid and light tones stay pale enough for the mismatch colours drawn over the reads.
 */
interface PsTone { hp: [string, string]; ink: string }
const PS_TONES: PsTone[] = [
  { hp: ['#6b93cf', '#b9cff0'], ink: '#1e40af' },
  { hp: ['#c79a55', '#ecd3a8'], ink: '#92400e' },
  { hp: ['#9a85c9', '#d6cdee'], ink: '#5b21b6' },
  { hp: ['#6fae95', '#c3e3d6'], ink: '#065f46' },
];
const PS_NONE_TONE: PsTone = { hp: ['#8796a8', '#d1d5db'], ink: '#374151' };
/** a read of a discordant pair (mate on another chromosome, not a proper pair, or an insert far above the median) */
const READ_DISCORDANT_FILL = '#fcd34d';
/**
 * Discordant pairs of genomic DNA by orientation, as IGV colours them ("color by insert size and pair orientation"):
 * mates facing each other far apart (→ ←, deletion-type), facing away (← →, the junction of a tandem duplication read
 * across) and on the same strand (→ → or ← ←, inversion-type); read fill and the line joining the mates.
 */
type PairClass = 'deletion' | 'duplication' | 'inversion' | 'other';
const PAIR_CLASS_FILL: Record<PairClass, string> = { deletion: '#fca5a5', duplication: '#86efac', inversion: '#93c5fd', other: READ_DISCORDANT_FILL };
const PAIR_CLASS_LINE: Record<PairClass, string> = { deletion: '#b91c1c', duplication: '#15803d', inversion: '#2563eb', other: '#d97706' };
const PAIR_CLASS_LABEL: Record<PairClass, string> = { deletion: 'mates → ← far apart (deletion-type)', duplication: 'mates ← → facing away (tandem duplication-type)', inversion: 'mates on one strand (inversion-type)', other: 'mate elsewhere, or not a proper pair' };
/** Mates facing away at least this far apart (and twice the median insert) are a duplication's (alignments.ts, OUTWARD_MIN_BP). */
const OUTWARD_MIN = 300;
/** Bases the reverse mate of an outward pair may reach past the forward mate's start (alignments.ts, OUTWARD_OVERLAP_BP). */
const OUTWARD_OVERLAP = 20;
/** Clip at the outer end of each mate for a pair to be read as one molecule across a junction (alignments.ts, CROSSING_MIN_CLIP). */
const CROSSING_MIN_CLIP = 10;
/**
 * The counts behind a DNA track's structural arcs (StructuralEvidence.diagnostics), for the track label's tooltip: the
 * records examined, the discordant pairs by class and those left out, the CIGAR insertions and the tandem copies found,
 * the reference used, and every arc with its support against the minimum drawn. It tells why an expected arc is missing.
 */
function svDiagnosticsText(sv: StructuralEvidence, minReads: number): string {
  const d = sv.diagnostics!;
  const n = (x: number) => Math.round(x).toLocaleString('en-US');
  const span = (a: number, b: number) => `${(a + 1).toLocaleString('en-US')}-${b.toLocaleString('en-US')}`;
  const lines = [
    `Structural evidence (arcs drawn from ${n(minReads)} reads or pairs):`,
    `${n(d.records)} records with possible evidence · median insert ${sv.insertMedian != null ? `${n(sv.insertMedian)} bp` : 'unknown'}`,
    `discordant pairs: ${n(d.pairs.deletion)} deletion-type, ${n(d.pairs.duplication)} duplication-type, ${n(d.pairs.inversion)} inversion-type`,
  ];
  if (d.pairsWithDeletion || d.pairsWithInsertion) lines.push(`left out: ${n(d.pairsWithDeletion)} pairs with a deletion ≥ 50 bp in a mate, ${n(d.pairsWithInsertion)} deletion- or inversion-type pairs with an insertion ≥ 50 bp in a mate`);
  for (const g of d.insertionGroups.slice(0, 6)) lines.push(`insertion of ${n(g.len)} bp at ${n(g.pos + 1)} in ${n(g.reads)} reads (${n(g.bases)} bases read): ${g.copy ? `tandem copy of ${span(g.copy[0], g.copy[1])}` : g.bases < 48 ? 'no sequence to compare' : d.reference ? 'not a copy of the reference nearby' : 'no reference to compare'}`);
  lines.push(d.reference ? `reference used: ${span(d.reference.start, d.reference.end)}` : 'reference: none fetched');
  if (d.referenceError) lines.push(`reference not available: ${d.referenceError}`);
  const arcs: [string, { start: number; end: number; count: number }[]][] = [['deletion', sv.deletions], ['duplication', sv.duplications ?? []], ['inversion', sv.inversions ?? []],
    ...(['deletion', 'duplication', 'inversion'] as const).map(k => [`pairs ${k}-type`, sv.discordant.filter(j => (j.kind ?? 'deletion') === k)] as [string, DiscordantArc[]])];
  for (const [what, list] of arcs) for (const j of [...list].sort((p, q) => q.count - p.count).slice(0, 4))
    lines.push(`arc ${what} ${span(j.start, j.end)}: ${n(j.count)}${j.count < minReads ? ' (below the minimum, not drawn)' : ''}`);
  return lines.join('\n');
}

/**
 * What a duplicated or deleted stretch holds of the transcript drawn: the whole exons inside, their coding bases and the
 * frame the change leaves (a tandem copy of exons 13–14 of LDLR, 141 + 152 = 293 coding bases, shifts it), and the
 * exons its ends cut. For a tooltip; `approx` when the ends come from pairs (binned, a few hundred bases off).
 */
function exonContent(tx: TxModel | null, a: number, b: number, what: 'duplicated' | 'deleted', approx: boolean): string {
  if (!tx) return '';
  const whole = tx.exons.filter(e => e.start >= a && e.end <= b).sort((x, y) => x.rank - y.rank);
  const cut = tx.exons.filter(e => e.start < b && e.end > a && !(e.start >= a && e.end <= b)).sort((x, y) => x.rank - y.rank);
  const caveat = approx ? ' (ends from the pairs, a few hundred bases uncertain: split reads, when there are any, place them to the base)' : '';
  if (!whole.length && !cut.length) return `\n${what} stretch: no exon of ${tx.transcriptId}, intronic${caveat}`;
  const ranks = whole.map(e => e.rank);
  const run = ranks.length > 1 && ranks[ranks.length - 1] - ranks[0] === ranks.length - 1 ? `exons ${ranks[0]}–${ranks[ranks.length - 1]}` : ranks.length ? `exon${ranks.length > 1 ? 's' : ''} ${ranks.join(', ')}` : '';
  let coding = 0;
  if (tx.cdsStart != null && tx.cdsEnd != null) for (const e of whole) coding += Math.max(0, Math.min(e.end, tx.cdsEnd) - Math.max(e.start, tx.cdsStart));
  const frame = !whole.length ? '' : !coding ? ': no coding base' : coding % 3
    ? `: ${coding} coding bases, not a multiple of 3, so the reading frame shifts ${what === 'duplicated' ? 'when the copy is spliced in tandem' : 'without them'}`
    : `: ${coding} coding bases, the frame kept (${coding / 3} codons ${what === 'duplicated' ? 'repeated' : 'lost'})`;
  return `\n${what} stretch of ${tx.transcriptId}: ${run ? `whole ${run}${frame}` : 'no whole exon'}` +
    (cut.length ? `; its ends cut exon${cut.length > 1 ? 's' : ''} ${cut.map(e => e.rank).join(', ')}` : '') + caveat;
}
const PAIR_LINK_COLOR = '#8796a8';
const CLIP_FILL = '#0f766e';          // soft-clipped bases when too small for letters
const HARD_CLIP_FILL = '#8796a8';     // hard-clipped stub (bases in the primary record)
const SPLIT_LINK_COLOR = '#7c3aed';   // line joining the parts of a split read
/** Same chromosome whatever the "chr" prefix. */
const sameChromName = (a: string, b: string) => a === b || a.replace(/^chr/i, '') === b.replace(/^chr/i, '');
/** Query bases a record consumes (aligned, inserted and soft-clipped): the whole read minus its hard clips. */
const queryLength = (r: AlignedRead) => r.c[0] + r.c[1] + r.b.reduce((n, [a, b]) => n + (b - a), 0) + r.i.reduce((n, [, l]) => n + l, 0);
const INSERTION_COLOR = '#7c3aed';
const STAR_COLOR = '#f59e0b';
const SNP_SNV_COLOR = '#2563eb';
const SNP_INDEL_COLOR = '#b45309';
const SNP_KNOWN_RING = '#2563eb';
// Neighbouring genes: same transcription direction as the queried gene vs antisense
const SAME_SENSE_COLOR = '#475569';
const ANTISENSE_COLOR = '#7c3aed';
// Reading-frame glyphs next to the read counts of non-canonical junctions
const FRAME_IN_COLOR = '#16a34a';
const FRAME_OUT_COLOR = '#dc2626';
const FRAME_UTR_COLOR = '#8796a8';
const FRAME_GLYPH_R = 6.5;
// Amino acids: alternating codon fills, start and stop highlighted
const AA_FILLS = ['#cbd5e1', '#94a3b8'];
const AA_NAMES: Record<string, string> = {
  A: 'Alanine', R: 'Arginine', N: 'Asparagine', D: 'Aspartate', C: 'Cysteine', Q: 'Glutamine', E: 'Glutamate', G: 'Glycine',
  H: 'Histidine', I: 'Isoleucine', L: 'Leucine', K: 'Lysine', M: 'Methionine', F: 'Phenylalanine', P: 'Proline', S: 'Serine',
  T: 'Threonine', W: 'Tryptophan', Y: 'Tyrosine', V: 'Valine', X: 'unknown',
};
const AA_START_COLOR = '#16a34a';
const AA_STOP_COLOR = '#dc2626';

/** Five-point star path centred on (cx, cy). */
const starPath = (cx: number, cy: number, R: number): string => {
  const r = R * 0.45;
  let d = '';
  for (let i = 0; i < 10; i++) {
    const rad = i % 2 ? r : R, a = -Math.PI / 2 + (i * Math.PI) / 5;
    d += `${i ? 'L' : 'M'}${(cx + rad * Math.cos(a)).toFixed(1)},${(cy + rad * Math.sin(a)).toFixed(1)}`;
  }
  return d + 'Z';
};

const withAlpha = (hex: string, alpha: number) => {
  const r = parseInt(hex.slice(1, 3), 16), g = parseInt(hex.slice(3, 5), 16), b = parseInt(hex.slice(5, 7), 16);
  return `rgba(${r}, ${g}, ${b}, ${alpha})`;
};

const isEnsemblId = (id: string) => /^ENST/i.test(id);
/** How the displayed model was chosen, worded for its source (RefSeq via UCSC, or Ensembl as fallback). */
function modelKindLabel(m: { transcriptId: string; modelKind: string; sourceFile?: string; maneUnknown?: boolean }): string {
  if (m.modelKind === 'chosen') return 'chosen in the transcript list';
  if (m.sourceFile) return `${m.modelKind === 'canonical' ? 'tagged canonical' : 'longest CDS, else longest'} in ${m.sourceFile}`;
  // an ENST model not from a file comes from Ensembl, the fallback when UCSC did not answer: said, not only shown by the id
  if (m.modelKind === 'mane') return isEnsemblId(m.transcriptId) ? 'MANE Select (from Ensembl)' : 'MANE Select';
  // the source did not say which model is MANE Select: nothing is said of it
  if (m.maneUnknown) return m.modelKind === 'canonical' ? (isEnsemblId(m.transcriptId) ? 'Ensembl canonical (MANE status not given)' : 'RefSeq Select (MANE status not given)') : isEnsemblId(m.transcriptId) ? 'Ensembl longest CDS (MANE status not given)' : 'longest CDS (MANE status not given)';
  if (m.modelKind === 'canonical') return isEnsemblId(m.transcriptId) ? 'Ensembl canonical (no MANE Select)' : 'RefSeq Select (no MANE Select)';
  return isEnsemblId(m.transcriptId) ? 'longest CDS (no MANE Select, no canonical flag)' : 'longest CDS (no MANE Select, no RefSeq Select)';
}

/** One line on the codon phases of a coding exon, for its tooltip and panel. */
function phaseTitle(p: ExonPhase): string {
  const rem = p.cds % 3;
  const skip = p.hasStart && p.hasStop ? 'holds the whole CDS' : p.hasStart ? 'holds the start codon' : p.hasStop ? 'holds the stop codon' : p.symmetric ? 'skipping keeps the frame' : `skipping shifts the frame (${rem} base${rem === 1 ? '' : 's'} over a multiple of 3)`;
  return `${p.cds.toLocaleString('en-US')} coding bases (3n${rem ? `+${rem}` : ''}) · codon phase ${p.phaseIn} | ${p.phaseOut} · ${skip}`;
}

/** A neighbouring gene (1-based, from the data source) as a 0-based transcript model; exons ranked in transcription order. */
function toNeighbourModel(g: GeneModel, chrom: string): TxModel & { geneId: string; biotype: string; isCanonical: boolean; geneStart: number; geneEnd: number; otherExons: { start: number; end: number }[] } {
  const sorted = [...g.exons].map(e => ({ start: e.start - 1, end: e.end })).sort((a, b) => a.start - b.start);
  const n = sorted.length;
  const exons = sorted.map((e, i) => ({ ...e, rank: g.strand >= 0 ? i + 1 : n - i }));
  const hasCds = g.cds_start != null && g.cds_end != null;
  // the model spans its own exons; the gene's span (every transcript of it) can reach much further, a longer isoform's
  // first exon upstream: drawn as an intron line of this model it read as a gene without exons there
  const geneStart = g.start - 1, geneEnd = g.end;
  return {
    geneName: g.gene_name, transcriptId: g.transcript_id, isMane: false, modelKind: g.is_canonical ? 'canonical' : 'longest', chrom,
    strand: g.strand < 0 ? -1 : 1, start: n ? sorted[0].start : geneStart, end: n ? Math.max(...sorted.map(e => e.end)) : geneEnd, geneStart, geneEnd, exons,
    otherExons: (g.other_exons ?? []).map(e => ({ start: e.start - 1, end: e.end })),
    cdsStart: hasCds ? (g.cds_start as number) - 1 : null, cdsEnd: hasCds ? (g.cds_end as number) : null,
    geneId: g.gene_id, biotype: g.biotype, isCanonical: g.is_canonical,
  };
}

/** One end of a fusion junction, snapped to the nearest exon boundary of the models within FUSION_SNAP_BP. */
type FusionEndAt = { pos: number; gene: string; exon: number | null; role: 'donor' | 'acceptor' | null; strand: number | null; snapped: boolean; model: TxModel | null };
function fusionEndAt(p: number, models: TxModel[]): FusionEndAt {
  let best: FusionEndAt | null = null, bestD = FUSION_SNAP_BP + 1;
  for (const m of models) for (const e of m.exons) for (const [b, side] of [[e.start, 'start'], [e.end, 'end']] as const) {
    const dist = Math.abs(b - p);
    if (dist < bestD) { bestD = dist; best = { pos: b, gene: m.geneName, exon: e.rank, role: (m.strand > 0) === (side === 'end') ? 'donor' : 'acceptor', strand: m.strand, snapped: true, model: m }; }
  }
  if (best) return best;
  // inside a gene: its whole span (a neighbour's other transcripts included), not only the model drawn
  const inside = models.find(m => p >= ((m as { geneStart?: number }).geneStart ?? m.start) && p < ((m as { geneEnd?: number }).geneEnd ?? m.end));
  return { pos: p, gene: inside?.geneName ?? '', exon: null, role: null, strand: inside?.strand ?? null, snapped: false, model: null };
}

const frameLabel = (f: FrameInfo) => f.frame === 'in' ? 'in frame' : f.frame === 'out' ? 'out of frame' : f.frame === 'utr' ? 'UTR only' : 'unknown';

/**
 * Reading-frame glyph: a red "no entry" disc (white bar) for a frameshift, a green disc with "=" when the
 * frame is kept, a grey "=" when the change stays in the UTR. Nothing is drawn when the frame cannot be judged.
 */
function renderFrameGlyph(cx: number, cy: number, f: FrameInfo, key: string): JSX.Element | null {
  const r = FRAME_GLYPH_R;
  if (f.frame === 'out') {
    return (
      <g key={key}>
        <circle cx={cx} cy={cy} r={r} fill={FRAME_OUT_COLOR} stroke="#ffffff" strokeWidth={1} />
        <rect x={cx - r * 0.62} y={cy - 1.3} width={r * 1.24} height={2.6} rx={1} fill="#ffffff" />
      </g>
    );
  }
  if (f.frame === 'in' || f.frame === 'utr') {
    const color = f.frame === 'in' ? FRAME_IN_COLOR : FRAME_UTR_COLOR;
    return (
      <g key={key}>
        <circle cx={cx} cy={cy} r={r} fill={color} stroke="#ffffff" strokeWidth={1} />
        <rect x={cx - r * 0.55} y={cy - 2.9} width={r * 1.1} height={1.8} fill="#ffffff" />
        <rect x={cx - r * 0.55} y={cy + 1.1} width={r * 1.1} height={1.8} fill="#ffffff" />
      </g>
    );
  }
  return null;
}

// ======================== Component ========================

export default function SashimiViewer({
  geneName, geneId, chrom, geneStart, geneEnd, sampleId, sampleName, runId, onClose, embedded, closable, onSnapshot,
  dataSource, links: linksProp, toolbarExtra, onNavigator, onInGeneNavigator, onViewControl, hideSamplePicker, allowPrimarySwitch, onPrimaryChange, initialView, initialMark, initialReads, sampleNames, knownVariantsVersion, onAddKnown, isoformFocus, sampleTypes, sampleStrands, onStrandEvidence, onLibraryEvidence, initialSettings, onStateChange, svHints = true, liftover = null, build = 'GRCh38', bare = false, compact = false, idPrefix = '',
}: SashimiViewerProps) {
  // the plot's margins: the depth axis and the track labels on the left, the tracks' remove buttons on the right; on a phone the grips only
  const PLOT_LEFT = compact ? 30 : PLOT_LEFT_FULL, PLOT_RIGHT_PAD = compact ? 6 : PLOT_RIGHT_PAD_FULL;
  const init = initialSettings ?? {};
  // the ruler grows by a line when the other build's coordinates are shown
  const RULER_H = RULER_BASE_H + (liftover ? LIFT_ROW_H : 0);
  const ds = dataSource;
  const [snapshotState, setSnapshotState] = useState<'idle' | 'busy' | 'done' | 'error'>('idle');
  const svgRef = useRef<SVGSVGElement>(null);
  const containerRef = useRef<HTMLDivElement>(null);

  // ---- Gene / region state (0-based half-open internally) ----
  const [currentGeneName, setCurrentGeneName] = useState(geneName);
  const [currentGeneId, setCurrentGeneId] = useState(geneId);
  const [currentChrom, setCurrentChrom] = useState(chrom);
  const [currentGeneStart, setCurrentGeneStart] = useState(geneStart - 1);
  const [currentGeneEnd, setCurrentGeneEnd] = useState(geneEnd);

  const linearDefault = defaultGeneView;
  const [viewStart, setViewStart] = useState(() => (initialView ? Math.max(0, initialView.start - 1) : linearDefault(geneStart - 1, geneEnd)[0]));
  const [viewEnd, setViewEnd] = useState(() => (initialView ? Math.max(initialView.end, initialView.start) : linearDefault(geneStart - 1, geneEnd)[1]));
  /** Locus the user asked for by coordinates, drawn as a band / line across the plot until the next gene search. */
  const [locusMark, setLocusMark] = useState<{ chrom: string; start: number; end: number } | null>(() => (initialMark ? { chrom, start: initialMark.start - 1, end: initialMark.end } : initialMark === null ? null : initialView ? { chrom, start: initialView.start - 1, end: initialView.end } : null));
  const [searchError, setSearchError] = useState<string | null>(null);
  const [svgWidth, setSvgWidth] = useState(1200);

  // ---- Options ----
  const [equalIntrons, setEqualIntrons] = useState(init.equalIntrons ?? false);
  const [intronWidth, setIntronWidth] = useState<number | null>(init.intronWidth ?? null);
  const [depthAxis, setDepthAxis] = useState<DepthAxis>(init.depthAxis ?? 'relative');
  const [coverageH, setCoverageH] = useState<number>(() => Math.min(COVERAGE_H_MAX, Math.max(COVERAGE_H_MIN, init.coverageHeight ?? COVERAGE_H_DEFAULT)));
  /** the height of every track's coverage area (the layout and the drawing read it under its old constant's name) */
  const COVERAGE_H = coverageH;
  /**
   * Autoscale: the sample tracks (their arcs, coverage and strips; not the annotations above them, nor the reads tracks)
   * share the window's height. Off by default; a height set by hand turns it off, and unticking it brings back the
   * height from before.
   */
  const [coverageAuto, setCoverageAuto] = useState<boolean>(init.coverageAuto ?? false);
  const manualCoverageH = useRef(coverageH);
  /**
   * Autoscale with more samples than fit at the smallest height set by hand: the arcs are lowered too (their apex
   * heights times arcK) and their count pills made smaller (down to 65 %), so that every track still fits.
   */
  const [arcK, setArcK] = useState(1);
  const pillK = Math.max(0.65, Math.min(1, arcK * 1.25));
  /**
   * Autoscale without room for the label bands: each sample's name goes inside its track (top left, over the plot),
   * without the band above the arcs, and its chips (reads, make primary) are left out.
   */
  const [compactLabels, setCompactLabels] = useState(false);
  const labelBandH = compactLabels ? 0 : TRACK_LABEL_H;
  const setCoverageByHand = (v: number) => { setCoverageAuto(false); setArcK(1); setCompactLabels(false); setCoverageH(Math.round(Math.min(COVERAGE_H_MAX, Math.max(COVERAGE_H_MIN, v)))); };
  const toggleCoverageAuto = (on: boolean) => {
    if (on) { manualCoverageH.current = coverageH; setCoverageAuto(true); } else { setCoverageAuto(false); setArcK(1); setCompactLabels(false); setCoverageH(manualCoverageH.current); }
  };
  /** dragging a coverage's baseline: the height follows the pointer */
  const startCoverageResize = (e: React.PointerEvent) => {
    e.preventDefault(); e.stopPropagation();
    setCoverageAuto(false); setArcK(1); setCompactLabels(false);
    const y0 = e.clientY, h0 = coverageH;
    const move = (ev: PointerEvent) => setCoverageH(Math.round(Math.min(COVERAGE_H_MAX, Math.max(COVERAGE_H_MIN, h0 + ev.clientY - y0))));
    const up = () => { removeEventListener('pointermove', move); removeEventListener('pointerup', up); document.body.style.cursor = ''; };
    document.body.style.cursor = 'ns-resize';
    addEventListener('pointermove', move); addEventListener('pointerup', up);
  };
  // ---- Sample groups (aggregate view): one pooled track per group ----
  const links = useMemo(() => (linksProp ?? []).filter(l => l.sampleIds.length > 1), [linksProp]);
  /** the analysis a sample belongs to (its linked conditions), if any */
  const linkOf = useCallback((sid: number) => links.find(l => l.sampleIds.includes(sid)), [links]);
  const linksRef = useRef(links);
  linksRef.current = links;
  /** a condition's label: the one given, else the sample's name */
  const conditionLabel = (sid: number, name: string) => linkOf(sid)?.labels?.[String(sid)] ?? name;
  const [groups, setGroups] = useState<SampleGroup[]>(() => (init.groups ?? []).map((g, i) => ({ id: i + 1, name: g.name, sampleIds: [...g.sampleIds], color: g.color })));
  /** Arcs hidden by a click on them ("chrom:start-end"); they still count in the percentages, like arcs under the thresholds. */
  const [hiddenArcs, setHiddenArcs] = useState<string[]>(() => init.hiddenJunctions ?? []);
  /** Label size factor per junction ("chrom:start-end"), for pills the user enlarged or shrank from the junction panel. */
  const [labelScales, setLabelScales] = useState<Record<string, number>>(() => ({ ...(init.labelScales ?? {}) }));
  const LABEL_SCALE_MIN = 0.7, LABEL_SCALE_MAX = 2.5, LABEL_SCALE_STEP = 1.2;
  const setLabelScale = useCallback((k: string, v: number) => setLabelScales(prev => {
    const sc = Math.round(Math.min(LABEL_SCALE_MAX, Math.max(LABEL_SCALE_MIN, v)) * 100) / 100;
    const next = { ...prev };
    if (Math.abs(sc - 1) < 0.01) delete next[k]; else next[k] = sc;
    return next;
  }), []);
  /** Transcript models removed from the "All transcripts" list, in removal order; undo restores the last one. */
  const [hiddenTranscripts, setHiddenTranscripts] = useState<string[]>(() => [...(init.hiddenTranscripts ?? [])]);
  const [hiddenAnnTracks, setHiddenAnnTracks] = useState<string[]>(() => [...(init.hiddenAnnTracks ?? [])]);
  const [expandedAnnTracks, setExpandedAnnTracks] = useState<string[]>(() => [...(init.expandedAnnTracks ?? [])]);
  const hideTranscript = useCallback((id: string) => setHiddenTranscripts(prev => (prev.includes(id) ? prev : [...prev, id])), []);
  const undoHideTranscript = useCallback(() => setHiddenTranscripts(prev => prev.slice(0, -1)), []);
  /** Arc under the pointer (track:junction), which shows the hide button on its pill. */
  const [hoverArc, setHoverArc] = useState<string | null>(null);
  const groupIdSeq = useRef((init.groups?.length ?? 0) + 1);
  const [viewMode, setViewMode] = useState<'samples' | 'groups'>(init.viewMode === 'groups' && (init.groups ?? []).some(g => g.sampleIds.length) ? 'groups' : 'samples');
  const [showGroupsDialog, setShowGroupsDialog] = useState(false);
  /** Arc labels of the sample tracks: spliced reads, or the usage of each event against its canonical junction (the Groups view always shows usage). */
  const [arcLabel, setArcLabel] = useState<'reads' | 'usage'>(init.arcLabels ?? 'reads');
  const showUsage = viewMode === 'groups' || arcLabel === 'usage';
  const [minMapq, setMinMapq] = useState(init.minMapq ?? 0);
  const [showSecondary, setShowSecondary] = useState(init.secondary ?? false);
  const [showStrands, setShowStrands] = useState(init.strands ?? false);
  /** reads an RNA track's junction arc needs; the DNA tracks' structural hints have theirs (dnaMinReads) */
  const [minJunctionCount, setMinJunctionCount] = useState(init.minJunctionReads ?? MIN_READS_DEFAULT);
  /** In % usage mode, events below this usage are hidden (junctions without a share fall back to Min reads). */
  const [minUsagePct, setMinUsagePct] = useState(init.minUsagePct ?? 1);
  /** Count intron retention in the usage percentages (IR pills, and retention in the canonical arc's denominator). */
  const [includeRetention, setIncludeRetention] = useState(init.intronRetention ?? true);
  // Reads, min VAF and the least reads: a set for the RNA tracks, one for the DNA tracks
  const [initDna] = useState(() => dnaSettingsOf({ ...init, reads: init.reads ?? !!initialReads }));
  /** the reads tracks of each kind: shown or not, whose (null: the kind's first track), or under every one of them */
  const [readsOf, setReadsOf] = useState<Record<TrackKind, { on: boolean; sample: number | null; all: boolean }>>(() => ({
    rna: { on: init.reads ?? !!initialReads, sample: init.readsSample ?? null, all: init.readsAll ?? false },
    dna: { on: initDna.reads, sample: initDna.readsSample, all: initDna.readsAll },
  }));
  const showReadsRef = useRef(false);
  showReadsRef.current = readsOf.rna.on || readsOf.dna.on;
  const setReads = useCallback((kind: TrackKind, patch: Partial<{ on: boolean; sample: number | null; all: boolean }>) => setReadsOf(p => ({ ...p, [kind]: { ...p[kind], ...patch } })), []);
  const [collapseReads, setCollapseReads] = useState(init.collapseReads ?? false);
  /** variant sites need at least this alternate-allele fraction, % */
  const [minVafPct, setMinVafPct] = useState<Record<TrackKind, number>>(() => ({ rna: init.minVafPct ?? 10, dna: initDna.minVafPct }));
  const setMinVaf = useCallback((kind: TrackKind, v: number) => setMinVafPct(p => ({ ...p, [kind]: Math.round(v) })), []);
  /** reads a DNA track's structural hint needs; `set`: typed by the user, it applies as it is, deep tracks included */
  const [dnaMinReads, setDnaMinReads] = useState({ n: initDna.minReads, set: !!initDna.minReadsSet });
  // long reads (ONT, PacBio): their sequencing errors would paint every read with mismatches and small indels
  const [consensusMode, setConsensusMode] = useState(init.consensusMode ?? true);
  const [showPairs, setShowPairs] = useState(init.pairs ?? true);
  const [haplotypes, setHaplotypes] = useState<2 | 'any'>(init.haplotypes === 'any' ? 'any' : 2);
  const [phaseSource, setPhaseSource] = useState<'auto' | 'reads'>(init.phaseSource === 'reads' ? 'reads' : 'auto');
  const [readsGroup, setReadsGroup] = useState<'none' | 'hp' | 'phase'>(init.readsGroup === 'hp' || init.readsGroup === 'phase' ? init.readsGroup : 'none');
  const [readsWindow, setReadsWindow] = useState<number>(() => readsWindowOf(init.readsWindow));
  const [showClipped, setShowClipped] = useState(init.clippedBases ?? false);
  const [showClipMarks, setShowClipMarks] = useState(init.clipMarks ?? false);
  const [showInserted, setShowInserted] = useState(init.insertedBases ?? false);
  const [readsColor, setReadsColor] = useState<'none' | 'strand' | 'first'>(init.readsColor === 'strand' || init.readsColor === 'first' ? init.readsColor : 'none');
  /** raw reads at least this long (bp), null: every read (readFilter.ts) */
  const [minReadLength, setMinReadLength] = useState<number | null>(init.minReadLength && init.minReadLength > 0 ? Math.round(init.minReadLength) : null);
  const [coverageVariants, setCoverageVariants] = useState(init.coverageVariants ?? false);
  const [rnaVariants, setRnaVariants] = useState(init.rnaVariants ?? true);
  const [panelOrder, setPanelOrder] = useState<string[]>(init.panelOrder ?? []);
  /** the track whose grip was clicked: its menu, where the click was (window coordinates) */
  const [trackMenu, setTrackMenu] = useState<{ key: string; x: number; y: number } | null>(null);
  /** the track whose grip the pointer is over: the track is outlined */
  const [gripHover, setGripHover] = useState<string | null>(null);
  /** opens a toolbar category's card (CategoryBar's api) */
  const catApi = useRef<((k: string) => void) | null>(null);
  /** the help of the mouse and the keys, unfolded */
  const [showHelp, setShowHelp] = useState(false);
  /** a panel being dragged by its grip: its key and where the pointer is (SVG y) */
  const [panelDrag, setPanelDrag] = useState<{ key: string; y: number } | null>(null);
  const [showMethyl, setShowMethyl] = useState(init.methylation ?? false);
  const [seqRef, setSeqRef] = useState<SparseRef & { chrom: string } | null>(null);
  /** the last fetch for the strip found no reference (no FASTA, the web APIs unreachable) */
  const [seqMiss, setSeqMiss] = useState(false);
  const [showCoverage, setShowCoverage] = useState(init.coverage ?? true);
  const [methylIslands, setMethylIslands] = useState(init.methylIslands ?? false);
  /**
   * Smallest indel called and drawn in long reads: every one. A threshold (formerly the Min indel option, 10 bp) hid
   * the random homopolymer indels of long reads, but Consensus mode already draws indels only at called sites (3
   * reads, Min VAF (long)), and it also hid every real indel under its size; homopolymer calls that reach a site are
   * flagged by the variants track's HP check instead.
   */
  const minIndelBp = 1;
  const [longReadMinVafPct, setLongReadMinVafPct] = useState(init.longReadMinVafPct ?? 20);
  const [showAllTx, setShowAllTx] = useState(init.allTranscripts ?? false);
  /** a human build: the annotations of the human genome (dbSNP, GTEx, STRchive, ClinVar, DGV…) apply; not on a custom genome */
  const human = build === 'GRCh38' || build === 'GRCh37';
  const [showSnpsAsked, setShowSnps] = useState(init.commonSnps ?? false);
  const showSnps = showSnpsAsked && human;
  /** the gene names of the user's annotation files, for the gene box */
  const suggestFromFiles = useMemo(() => (ds.suggestGenes ? (q: string) => ds.suggestGenes!(q) : undefined), [ds]);
  const [snpMinAf, setSnpMinAf] = useState(init.snpMinAf ?? 0.01);
  /** the variants (VCF tracks, ClinVar track) drawn on the protein of the transcript shown (its domains under them) instead of the genome */
  const [vcfProtein, setVcfProtein] = useState(!!init.vcfProtein);
  const [noIntronsAsked, setNoIntronsAsked] = useState(!!init.noIntrons);
  const [protOff, setProtOff] = useState<string[]>(() => [...(init.proteinOff ?? [])]);
  /** the protein switched on or off: on, every variant track goes onto it (one taken off earlier too) */
  const switchProtein = (on: boolean) => { setVcfProtein(on); setJunctionOffsets({}); if (on) setProtOff([]); };
  /** the variants studied with SpliceAI-lookup (a query never left loading by a session: it is asked again on a click) */
  const [spliceStudies, setSpliceStudies] = useState<SpliceStudy[]>(() => (init.spliceStudies ?? []).filter(x => x.status === 'done'));
  const spliceKey = (x: { chrom: string; pos: number; ref: string; alt: string }) => `${x.chrom.replace(/^chr/i, '')}-${x.pos}-${x.ref}-${x.alt}`;
  // ---- ClinVar: pathogenic / likely pathogenic short variants of the window (UCSC's clinvarMain track) ----
  const [showClinvarAsked, setShowClinvar] = useState(init.clinvar ?? false);
  // ---- Conservation: phyloP of each base (100 vertebrates, UCSC), for windows up to CONS_MAX_BP ----
  const [showConsAsked, setShowCons] = useState(init.conservation ?? false);
  // the score drawn: phyloP (each base on its own, −4 to +7.5) or phastCons (the probability of a conserved element, 0–1)
  const [consScore, setConsScore] = useState<'phylop' | 'phastcons'>(init.consScore ?? 'phylop');
  const showCons = showConsAsked && human && !!ds.getConservation;
  // ---- Multiz: the UCSC 100-vertebrate alignment as a logo (a codon a column in the CDS), windows up to BASE_TRACKS_MAX_BP ----
  const [showMultizAsked, setShowMultiz] = useState(init.multiz ?? false);
  const showMultiz = showMultizAsked && human && !!ds.getMultiz;
  const [multizRows, setMultizRows] = useState(init.multizRows ?? false);
  // ---- Regulatory track: ENCODE's candidate cis-regulatory elements (registry v4, UCSC), GRCh38, windows up to REG_MAX_BP ----
  const [showRegAsked, setShowReg] = useState(init.regulatory ?? false);
  const showReg = showRegAsked && build === 'GRCh38' && !!ds.getCcres;
  // the view and half of it on each side read, so that a pan stays within what was read
  const [regTiles, regVer] = useViewTiles(showReg, currentChrom, viewStart, viewEnd, REG_MAX_BP, REG_TILE, (viewEnd - viewStart) / 2, (a, b) => ds.getCcres!(currentChrom, a, b));
  const regData = useMemo(() => {
    if (!regTiles) return null;
    const got = regTiles.collect(viewStart, viewEnd, REG_TILE), seen = new Set<string>();
    // an element across two tiles comes with both
    return { items: got.items.filter(c => !seen.has(c.id) && !!seen.add(c.id)), error: got.error, gaps: got.gaps };
  }, [regTiles, regVer, Math.floor(viewStart / REG_TILE), Math.floor(viewEnd / REG_TILE)]); // eslint-disable-line react-hooks/exhaustive-deps
  // ---- CADD track: PHRED of the three substitutions of each base (CADD 1.7, UCSC), for windows up to CADD_MAX_BP ----
  const [showCaddAsked, setShowCadd] = useState(init.caddTrack ?? false);
  const showCadd = showCaddAsked && human && !!ds.getCaddBases;
  const showClinvar = showClinvarAsked && human && !!ds.getClinvar;
  const [clinvarVus, setClinvarVus] = useState(init.clinvarVus ?? false);
  /**
   * ClinVar is read by tiles of CLINVAR_TILE bp (VUS included, filtered when drawn): a tile answers whatever the window
   * has become meanwhile, the track fills as the tiles come, and a failed tile is asked once more by itself a moment
   * later, then left to the track's "retry".
   */
  const [clinvarTiles, clinvarVer] = useViewTiles(showClinvar, currentChrom, viewStart, viewEnd, CLINVAR_MAX_WINDOW, CLINVAR_TILE, CLINVAR_TILE, (a, b) => {
    const get = () => ds.getClinvar!('snv', currentChrom, a, b, { vus: true });
    return get().catch(() => new Promise(res => window.setTimeout(res, 2500)).then(get));
  });
  const [altTx, setAltTx] = useState<{ geneName: string; data: AllTranscripts } | null>(null);
  const [altTxError, setAltTxError] = useState<string | undefined>();

  // ---- Data ----
  const [transcript, setTranscript] = useState<TranscriptData | null>(null);
  const [transcriptMissing, setTranscriptMissing] = useState<string | false>(false);
  /** the tracks as loaded; `tracks` (below) is what is drawn: with the strands shown, a stranded sample's gene strand */
  const [rawTracks, setTracks] = useState<TrackData[]>([]);
  const [runSamples, setRunSamples] = useState<{ id: number; name: string }[]>([]);
  type ReadsEntry = { sampleId: number; fetched: FetchWindow; mode: 'reads' | 'collapsed'; /** collapsed with the strands split, the gene's (ReadsOptions.strands) */ strands?: 'plus' | 'minus'; haplotypes: 2 | 'any'; phaseSource: 'auto' | 'reads'; minSupport: number; minVaf: number; minIndel: number; longVaf: number; data: ReadsResponse; /** the reads carry their CpG calls */ methyl?: boolean; /** the reads carry their haplotype from read-based phasing (`ph`) */ phased?: boolean; /** only the reads supporting this arc (supportKey) */ support?: string; /** only the reads this long (raw reads) */ minLen?: number };
  /** "Show supporting reads" of an arc's panel: the reads tracks hold only the reads supporting it (and their mates) */
  /** `side`: a junction of the gene's strand (sense) or of the opposite one (anti), on the stranded samples (supportFor) */
  const [readsSupport, setReadsSupport] = useState<{ arc: ArcSupport; label: string; side?: 'sense' | 'anti'; /** of these tracks only: a splice junction's, the RNA ones */ only?: TrackKind } | null>(null);
  const supportKey = readsSupport ? `${readsSupport.arc.kind}:${readsSupport.arc.pairKind ?? ''}:${readsSupport.arc.start}-${readsSupport.arc.end}:${readsSupport.arc.tol}:${readsSupport.side ?? ''}${readsSupport.arc.allele ? `:${readsSupport.arc.allele.kind}${readsSupport.arc.allele.length}${readsSupport.arc.allele.alt}` : ''}` : undefined;
  // Per sample, so that "all samples" keeps one reads track under each coverage track
  const [readsData, setReadsData] = useState<Record<number, ReadsEntry>>({});
  const [readsLoading, setReadsLoading] = useState<Record<number, boolean>>({});
  const [readsError, setReadsError] = useState<Record<number, string | undefined>>({});
  /** Variant sites of DNA tracks without a reads track, from the "variants" chip (the reads of the window, sampled only past the scan's budget); nothing is read until the user asks. */
  type DnaSites = { fetched: FetchWindow; minVaf: number; minIndel: number; longVaf: number; sites: VariantSite[]; total: number; error?: string; /** long reads (the homopolymer check is stricter) */ long?: boolean; /** the whole window was scanned (the "variants" chip), not just the reads drawn */ full?: boolean; /** a tile was deeper than the scan's budget: one read in `rate` was read, the counts scaled back */ rate?: number; /** reads over the window carrying a haplotag (HP): the sites have their counts by haplotype */ haplotagged?: number };
  const [dnaSites, setDnaSites] = useState<Record<number, DnaSites>>({});
  const [dnaSitesLoading, setDnaSitesLoading] = useState<Record<number, boolean>>({});
  /** Fraction of the window the running full scan has covered, per sample. */
  const [dnaSitesProgress, setDnaSitesProgress] = useState<Record<number, number>>({});
  const dnaSitesSeq = useRef(new Map<number, number>());
  const dnaSitesAbort = useRef(new Map<number, AbortController>());
  const readsSeq = useRef(new Map<number, number>());

  // ---- UI state ----
  const [geneSearch, setGeneSearch] = useState('');
  const [geneSearchLoading, setGeneSearchLoading] = useState(false);
  const [showPicker, setShowPicker] = useState(false);
  /** Dropdowns open to the right of their button unless that would leave the window (the toolbar wraps on narrow screens). */
  const [pickerSide, setPickerSide] = useState<'left' | 'right'>('left');
  const openDropdown = (e: React.MouseEvent, width: number, toggle: (v: (p: boolean) => boolean) => void) => {
    const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
    setPickerSide(r.left + width + 16 > window.innerWidth ? 'right' : 'left');
    toggle(p => !p);
  };
  // ---- GTEx tissue tracks (median junction reads, exon usage from them), chosen from the GTEx tissue list ----
  const [gtexTracks, setGtexTracks] = useState<TrackData[]>([]);
  const [gtexTissues, setGtexTissues] = useState<GtexTissue[] | null>(null);
  const [gtexError, setGtexError] = useState<string | undefined>();
  const [showGtexPicker, setShowGtexPicker] = useState(false);
  const [gtexSearch, setGtexSearch] = useState('');
  const [gtexFavourites, setGtexFavourites] = useState<string[]>(loadGtexFavourites);
  const gtexIdSeq = useRef(-1);
  const [pickerSearch, setPickerSearch] = useState('');
  const [dragging, setDragging] = useState(false);
  /** a drag across the plot: Ctrl zooms to it, Shift selects it for the repeat inspector */
  const [regionSelect, setRegionSelect] = useState<{ startX: number; currentX: number; repeat?: boolean } | null>(null);
  /** a stretch selected with Shift+drag (0-based half-open), offered to the repeat inspector */
  const [repeatSel, setRepeatSel] = useState<{ start: number; end: number; busy?: boolean; error?: string } | null>(null);
  /** reference bases selected on the sequence row once its letters show (a click; Shift+click extends), 0-based half-open */
  const [baseSel, setBaseSel] = useState<{ start: number; end: number } | null>(null);
  /** the variant editor of a selected stretch (a right click on it), where it opens */
  const [varEdit, setVarEdit] = useState<{ start: number; end: number; x: number; y: number } | null>(null);
  /** the base under a point of the sequence row, while its letters show (set once the panel's place is known) */
  const seqBaseAt = useRef<(p: { x: number; y: number }) => number | null>(() => null);
  /** a press on the reference letters: the base it started on, whether it moved, whether that base alone was selected */
  const baseDrag = useRef<{ from: number; moved: boolean; wasSel: boolean } | null>(null);
  /** a variant just added from the editor: the known variants there were before it, to open the new one in the panel */
  const openAdded = useRef<Set<string> | null>(null);
  useEffect(() => { setBaseSel(null); setVarEdit(null); }, [currentChrom]);
  /** the repeat inspector's locus, while it is open */
  const [inspect, setInspect] = useState<RepeatLocus | null>(null);
  /**
   * The position probed: the crosshair and the panel of coordinates and depths, at the point of the plot last clicked
   * (a plain left click, not a drag); a click on the same spot or Escape closes it. Not on mere hover: the panel
   * followed the pointer everywhere over the plot.
   */
  const [hover, setHover] = useState<{ px: number; py: number } | null>(null);
  const probeBefore = useRef<{ px: number; py: number } | null>(null);
  /** Detail popover opened by clicking a junction arc or an exon (HTML, never exported). */
  const [popover, setPopover] = useState<
    | { kind: 'junction'; key: string; j: JunctionArc; x: number; y: number }
    | { kind: 'structural'; key: string; j: JunctionArc; sv: SvKind; x: number; y: number; /** a fusion junction of an RNA track */ fusion?: boolean; /** the DNA track the arc belongs to */ sampleId?: number }
    /** a junction of the opposite strand of a stranded sample, drawn under the baseline */
    | { kind: 'anti'; key: string; j: JunctionArc; x: number; y: number }
    /** split reads of an RNA track continuing on another chromosome (a translocation's fusion junction); `j` marks the breakpoint here */
    | { kind: 'trans'; key: string; j: JunctionArc; e: ElsewhereLink; x: number; y: number }
    | { kind: 'exon'; exon: { start: number; end: number; rank: number }; x: number; y: number }
    /** an intron retention pill (usage mode): the intron [start, end) of the model */
    | { kind: 'retention'; key: string; start: number; end: number; fromExon: number; toExon: number; x: number; y: number }
    | null>(null);
  /** the bases of the retained intron of the popover, with RETENTION_FLANK exon bases each side (its reading frame) */
  const [irSeq, setIrSeq] = useState<{ key: string; seq: string | null; error?: string } | null>(null);
  const dragMoved = useRef(false);
  /** Splicing cartoon opened from a junction popover (experimental). */
  const [cartoon, setCartoon] = useState<{ j: JunctionArc; model: TxModel; label: string; color: string; sample: string; /** a fusion transcript: its two partners */ fusion?: { five: FusionEnd; three: FusionEnd } } | null>(null);
  const [cartoonState, setCartoonState] = useState<{ story: SpliceStory | null; loading: string | null; error?: string }>({ story: null, loading: null });
  /** Structural arcs of one DNA track picked with shift-click (their drag keys), and the SV cartoon opened on them. */
  const [svPicked, setSvPicked] = useState<{ sampleId: number; keys: string[] } | null>(null);
  const [svCartoon, setSvCartoon] = useState<{ sampleId: number; keys: string[] } | null>(null);
  const pickSvArc = useCallback((sampleId: number, key: string) => setSvPicked(prev => {
    if (!prev || prev.sampleId !== sampleId) return { sampleId, keys: [key] };
    const keys = prev.keys.includes(key) ? prev.keys.filter(k => k !== key) : [...prev.keys, key];
    return keys.length ? { sampleId, keys } : null;
  }), []);
  /** The SV cartoon's genes and annotations, from the data source when it can give them. */
  const svGeneLoaders = useMemo(() => ({
    getTranscripts: ds.getRegionTranscripts ? (c: string, a: number, b: number) => ds.getRegionTranscripts!(c, a, b) : undefined,
    getAnnotations: ds.getGeneAnnotations ? (c: string, a: number, b: number, sy: string[]) => ds.getGeneAnnotations!(c, a, b, sy) : undefined,
    getCytobands: human && ds.getCytobands ? (c: string) => ds.getCytobands!(c) : undefined,
    getPopulationSvs: human && ds.getPopulationSvs ? (c: string, a: number, b: number) => ds.getPopulationSvs!(c, a, b) : undefined,
    getClinvar: human && ds.getClinvar ? (w: 'sv' | 'snv', c: string, a: number, b: number) => ds.getClinvar!(w, c, a, b) : undefined,
  }), [ds, human]);
  /** The toolbar chip of the picked arcs: opens the SV cartoon on them, or unpicks them. */
  const svPickedChip = () => svPicked && (
    <span className="inline-flex items-center h-[30px] rounded-[6px] border border-accent-200 bg-accent-50 text-accent-800 text-[12.5px] font-medium overflow-hidden" title="Structural arcs picked with Shift + click on one DNA track: they are read as the junctions of one event">
      <button onClick={() => setSvCartoon({ sampleId: svPicked.sampleId, keys: svPicked.keys })} className="inline-flex items-center gap-1.5 h-full px-2.5 hover:bg-accent-100" title="Animated cartoon: the chromosome rebuilt from the picked junctions, the segments lost or copied, and the copy number of each against the read depth (experimental)">🎬 {svPicked.keys.length} arc{svPicked.keys.length > 1 ? 's' : ''} picked · rebuild the SV</button>
      <button onClick={() => setSvPicked(null)} className="h-full px-2 border-l border-accent-200 text-accent-600 hover:bg-accent-100" title="Unpick the arcs" aria-label="Unpick the arcs">×</button>
    </span>
  );
  /** Per-exon depth of every sample of the run (the cohort of the exon-usage statistics), one fetch per gene. */
  const [exonDepths, setExonDepths] = useState<{ key: string; data: ExonUsageResponse | null; error?: string } | null>(null);
  const [junctionOffsets, setJunctionOffsets] = useState<Record<string, number>>({});
  const junctionDrag = useRef<{ key: string; startY: number; startOffset: number } | null>(null);
  const dragStart = useRef<{ x: number; vStart: number; vEnd: number } | null>(null);
  const rafPending = useRef<number | null>(null);
  const latestMouse = useRef<{ x: number; y: number }>({ x: 0, y: 0 });
  const [reloadTrigger, setReloadTrigger] = useState(0);

  // ---- Responsive width ----
  useEffect(() => {
    const obs = new ResizeObserver(entries => {
      // as narrow as a phone held upright (the phone page), never narrower
      for (const e of entries) setSvgWidth(Math.max(300, e.contentRect.width));
    });
    if (containerRef.current) obs.observe(containerRef.current);
    return () => obs.disconnect();
  }, []);

  // ---- Transcript model, axis and scale ----
  const tx: TxModel | null = useMemo(() => (transcript ? toTxModel(transcript) : null), [transcript]);
  /** no gene model for the view (a locus without a gene, or a gene the lookup could not find): the gene row lists the window's genes */
  const geneless = !tx && !!transcriptMissing;
  const txRef = useRef(tx);
  txRef.current = tx;

  // ---- Strands ----
  /** a stranded RNA sample, when the strands are shown: its coverage is asked for split by strand */
  const wantsStrands = useCallback((sid: number) => sid > 0 && splitsStrands(showStrands, sampleTypes?.[sid], sampleStrands?.[sid]), [showStrands, sampleTypes, sampleStrands]);
  const wantsStrandsRef = useRef(wantsStrands);
  wantsStrandsRef.current = wantsStrands;
  /**
   * Which strand of the split (reverse rule) is the gene's for a sample: + for a reverse library on a + gene or a forward
   * library on a − gene. Null when the sample is not split.
   */
  const senseOf = useCallback((sid: number): 'plus' | 'minus' | null => {
    if (!tx || !wantsStrands(sid)) return null;
    return (sampleStrands?.[sid] === 'reverse') === (tx.strand >= 0) ? 'plus' : 'minus';
  }, [tx, wantsStrands, sampleStrands]);
  /**
   * The supporting reads asked of a sample: on a sample whose strands are shown, a junction's reads of the strand it is
   * drawn on (the gene's for an arc above the baseline, the other for one below), as its count; every read elsewhere.
   */
  const supportFor = useCallback((sid: number): { arc: ArcSupport; key: string } | undefined => {
    if (!readsSupport || !supportKey || (readsSupport.only && (sampleTypes?.[sid] === 'dna' ? 'dna' : 'rna') !== readsSupport.only)) return undefined;
    const sense = readsSupport.side ? senseOf(sid) : null;
    const strand = !sense ? undefined : readsSupport.side === 'sense' ? sense : sense === 'plus' ? 'minus' : 'plus';
    return { arc: strand ? { ...readsSupport.arc, strand } : readsSupport.arc, key: `${supportKey}:${strand ?? ''}` };
  }, [readsSupport, supportKey, senseOf, sampleTypes]);
  const tracks = useMemo(() => rawTracks.map(t => {
    const pick = senseOf(t.sampleId);
    if (!pick || !t.strands) return t;
    const sense = t.strands[pick], anti = t.strands[pick === 'plus' ? 'minus' : 'plus'];
    return { ...t, coverage: sense.coverage, junctions: sense.junctions, spanning: sense.spanning ?? t.spanning, anti: { coverage: anti.coverage, junctions: anti.junctions } };
  }), [rawTracks, senseOf]);
  // a minus-strand gene is drawn 5′→3′ (coordinates decreasing) for RNA; a page of DNA samples only keeps the genomic orientation
  const dnaOnly = tracks.length > 0 && tracks.every(t => sampleTypes?.[t.sampleId] === 'dna');
  const reverse = tx?.strand === -1 && !dnaOnly;
  /**
   * The x axis of a model: the genome, Equal introns, or No introns: the introns removed
   * (REMOVED_INTRON_V: the exons touch, and the axis stays invertible; the flanks compressed as Equal introns compresses them). Every track (variants, reads, coverage, junctions) is drawn on
   * it, so that zooming, panning and clicking work as on the genome.
   */
  const axisOf = useCallback((m: TxModel | null | undefined): VirtualAxis => {
    if (!m) return LINEAR_AXIS;
    if (noIntronsAsked) return equalIntronAxis(m, REMOVED_INTRON_V, defaultIntronV(m));
    return equalIntrons ? equalIntronAxis(m, intronWidth) : LINEAR_AXIS;
  }, [noIntronsAsked, equalIntrons, intronWidth]);
  const axis: VirtualAxis = useMemo(() => axisOf(tx), [axisOf, tx]);
  /**
   * The base-wise tracks (phyloP / phastCons, CADD, Multiz) are read and drawn over the bases the axis displays at full
   * scale (displayedSegments: exons, and what it does not compress; the whole view on the genome), and shown while
   * those are within BASE_TRACKS_MAX_BP: the coding exons of a large gene with its introns removed fit, though its
   * genomic span does not. A compressed intron or flank is neither read nor drawn.
   */
  const shownBp = useMemo(() => displayedBp(axis, viewStart, viewEnd), [axis, viewStart, viewEnd]);
  const baseClip = useMemo<TileClip | null>(() => (axis.segments ? (a, b) => displayedSegments(axis, a, b) : null), [axis]);
  // Multiz: a tile of 1 kb read whole when any of it is displayed (its codons need their neighbours)
  const mzClip = useMemo<TileClip | null>(() => (axis.segments ? (a, b) => (displayedSegments(axis, a, b).length ? [[a, b]] : []) : null), [axis]);
  const baseTooWide = shownBp > BASE_TRACKS_MAX_BP;
  /**
   * The view lies wholly in a compressed intron or flank: the base-wise tracks have nothing to read or draw there, and
   * their status says why (not "reading…"); null when some of the view is displayed at full scale (always on the genome)
   */
  const noIntrons = noIntronsAsked && !!axis.segments;
  /** a junction the axis gives a width to: with the introns removed, one joining neighbouring exons has none (the ruler marks it), one skipping an exon does */
  const hasWidth = (j: { start: number; end: number }) => !noIntrons || axis.toV(j.end) - axis.toV(j.start) > 0.5;
  const baseNoneShown = axis.segments && shownBp === 0 && viewEnd > viewStart
    ? `${noIntrons ? 'the introns are removed (Introns: none)' : 'the introns are compressed (Introns: equal)'}: not read or drawn here; zoom onto an exon, or set Introns to real, to read them`
    : null;
  /**
   * The narrowest base displayed in view, in px (each run of displayedSegments at its own scale): the letter level of
   * phyloP and CADD (7 px a base) is told from it, not from the px of a virtual unit, which a compressed stretch shares
   */
  const basePx = (sc: Scale) => {
    let m = Infinity;
    for (const [a] of displayedSegments(axis, viewStart, viewEnd)) m = Math.min(m, Math.abs(sc.x(a + 1) - sc.x(a)));
    return m;
  };
  /** the status of a base-wise track zoomed out too far */
  const zoomInText = (max: number) => `zoom in below ${formatBp(max)}${axis.segments ? ' of displayed bases' : ''}`;
  // the view and half of it on each side read, so that a pan stays within what was read
  // the score is part of the tiles' key: another score reads them again
  const [consTiles, consVer] = useViewTiles(showCons, `${currentChrom}\t${consScore}`, viewStart, viewEnd, CONS_MAX_BP, BASE_TILE, (viewEnd - viewStart) / 2,
    (a, b) => ds.getConservation!(currentChrom, a, b, { score: consScore }).then(r => [r]), 0, baseClip, shownBp);
  // what the status needs: the stretches still to come, the last failure
  const consData = useMemo(() => {
    if (!consTiles) return null;
    const got = consTiles.collect(viewStart, viewEnd, BASE_TILE, baseClip);
    return { error: got.error, gaps: got.gaps };
  }, [consTiles, consVer, baseClip, Math.floor(viewStart / BASE_TILE), Math.floor(viewEnd / BASE_TILE)]); // eslint-disable-line react-hooks/exhaustive-deps
  // the view and a quarter of it on each side (the tiles are heavy); past 10 kb displayed the view alone
  const [caddTiles, caddVer] = useViewTiles(showCadd, currentChrom, viewStart, viewEnd, CADD_MAX_BP, BASE_TILE, shownBp > 10_000 ? 0 : (viewEnd - viewStart) / 4,
    (a, b) => ds.getCaddBases!(currentChrom, a, b).then(r => [r]), 0, baseClip, shownBp);
  const caddBaseData = useMemo(() => {
    if (!caddTiles) return null;
    const got = caddTiles.collect(viewStart, viewEnd, BASE_TILE, baseClip);
    return { error: got.error, gaps: got.gaps };
  }, [caddTiles, caddVer, baseClip, Math.floor(viewStart / BASE_TILE), Math.floor(viewEnd / BASE_TILE)]); // eslint-disable-line react-hooks/exhaustive-deps
  // the Multiz alignment read by tiles as the other base-wise tracks (the same rhythm: centre first, a wave the way the
  // view moves), each tile with the bases across introns of the codons split at its exons' ends; the transcript is part
  // of the key (another one splits other codons)
  const [mzTiles, mzVer] = useViewTiles(showMultiz, `${currentChrom}\t${tx?.transcriptId ?? ''}`, viewStart, viewEnd, BASE_TRACKS_MAX_BP, MZ_TILE, Math.max(MZ_AHEAD, (viewEnd - viewStart) / 2), async (a, b) => {
    // the track draws the coding sequence only: a tile touching none of it reads nothing (introns, UTRs, between genes)
    const t0 = txRef.current;
    if (!t0 || t0.cdsStart == null || t0.cdsEnd == null || b <= t0.cdsStart || a >= t0.cdsEnd || !t0.exons.some(e => e.end > Math.max(a, t0.cdsStart!) && e.start < Math.min(b, t0.cdsEnd!))) return [];
    const win = await ds.getMultiz!(currentChrom, a, b);
    const more = await Promise.all((t0 ? splitCodonNeeds(t0, a, b) : []).map(([x, y]) => ds.getMultiz!(currentChrom, x, y).catch(() => null)));
    return [win, ...more.filter((w): w is MultizLike => !!w)];
  }, MZ_KEEP, mzClip, shownBp);
  /** the protein view is on: the variant tracks are shown on the transcript's coding axis, with the protein under them */
  const onProtein = vcfProtein && !!tx && tx.cdsStart != null && tx.cdsEnd != null;
  const plotWidth = svgWidth - PLOT_LEFT - PLOT_RIGHT_PAD;
  const scale: Scale = useMemo(
    () => makeScale(axis, viewStart, viewEnd, PLOT_LEFT, plotWidth, reverse),
    [axis, viewStart, viewEnd, plotWidth, reverse],
  );
  /**
   * The anchored scale of the tracks drawn per base or per pixel (conservation, CADD, Multiz, cCREs, common SNPs): their
   * shapes are built on it over two views and kept while the view pans less than a quarter of its width, only shifted; past
   * that, rebuilt at once. A zoom keeps the shapes built until it rests (ZOOM_REST ms): meanwhile they are stretched to
   * the view (panXf), so a zoom gesture rebuilds none of them a step. A pan or a zoom then redraws them only once.
   */
  const { anchor: panA, span: panSpan } = panAnchor(scale);
  const livePan = useMemo(() => makePanScale(axis, panA, panSpan, PLOT_LEFT, plotWidth, reverse), [axis, panA, panSpan, plotWidth, reverse]);
  const [restPan, setRestPan] = useState(livePan);
  const restOk = restPan.axis === livePan.axis && restPan.plotLeft === livePan.plotLeft && restPan.plotRight === livePan.plotRight && restPan.reverse === livePan.reverse;
  // a pan (the same span), another axis or width: at once; a zoom: once it rests
  const sameSpan = Math.abs((restPan.vEnd - restPan.vStart) - (livePan.vEnd - livePan.vStart)) <= 1e-9 * (livePan.vEnd - livePan.vStart);
  useEffect(() => {
    if (restPan === livePan) return;
    if (!restOk || sameSpan) { setRestPan(livePan); return; }
    const id = window.setTimeout(() => setRestPan(livePan), ZOOM_REST);
    return () => window.clearTimeout(id);
  }, [livePan]); // eslint-disable-line react-hooks/exhaustive-deps
  const panScale = restOk ? restPan : livePan;
  // chunks of the base-wise tracks left to build (CHUNK_BUILDS a frame): the next frame builds more
  const chunksDue = useRef(false), [, chunksTick] = useReducer((x: number) => x + 1, 0);
  useEffect(() => {
    if (!chunksDue.current) return;
    chunksDue.current = false;
    const id = requestAnimationFrame(() => chunksTick());
    return () => cancelAnimationFrame(id);
  });
  // the anchored drawing onto the view: x_view = panK * x_anchored + panB (a shift alone after a pan)
  const panB = scale.vToPx(panScale.pxToV(0)), panK = scale.vToPx(panScale.pxToV(1)) - panB;
  /**
   * The base-wise tracks (phyloP / phastCons, CADD) drawn as map tiles are: by chunks CHUNK_PX px wide at a zoom level
   * (the rested scale's px per virtual unit, to the nearest power of 2), each built once in its own coordinates and
   * placed on the view by a transform. A pan, a zoom within the level, or a tile coming in (only the chunks over it are
   * built again: their key holds the tiles in) rebuild none of the others; chunks of another level are let go.
   * Zooming out, the level follows the live scale as soon as the view is twice as wide as at rest (the chunks of the
   * rested level would hold ever more bases), and the chunks built meanwhile carry no per-base marks (rich: off): a
   * zoom-out from the bases never builds thousands of letters it shrinks at once. At most CHUNK_BUILDS chunks are built a
   * frame; a chunk not built yet is stood in for by the chunks kept over its stretch (another level), the rest next frame.
   * Only the bases displayed at full scale are drawn (displayedSegments): nothing over a compressed intron or flank.
   */
  const kView = Math.abs(scale.vToPx(1) - scale.vToPx(0)), kRest = Math.abs(panScale.vToPx(1) - panScale.vToPx(0)) || 1;
  const zoomingOut = kView < kRest * (1 - 1e-6);
  const lodK = 2 ** Math.round(Math.log2(kView < kRest / 2 ? kView || 1 : kRest));
  const chunkRich = !zoomingOut;
  let chunkBudget = CHUNK_BUILDS;
  const chunked = (cache: Map<string, JSX.Element | null>, sig: (g0: number, g1: number) => string, draw: (sc: ChunkScale, g0: number, g1: number) => JSX.Element | null) => {
    const chunkV = CHUNK_PX / lodK, span = scale.vEnd - scale.vStart, sgn = reverse ? -1 : 1, lvl = `${lodK}|${chunkRich ? 1 : 0}|`;
    const c0 = Math.floor((scale.vStart - span / 2) / chunkV), c1 = Math.floor((scale.vEnd + span / 2) / chunkV);
    const out: JSX.Element[] = [], seen = new Set<string>();
    let waiting = false;
    for (let c = c0; c <= c1; c++) {
      // 2 px more each side: neighbouring chunks overlap, no seam where they meet
      const v0 = c * chunkV, g0 = Math.max(0, Math.floor(axis.fromV(v0 - 2 / lodK))), g1 = Math.ceil(axis.fromV(v0 + chunkV + 2 / lodK));
      if (g1 <= g0) continue;
      const key = `${lvl}${c}|${sig(g0, g1)}`;
      seen.add(key);
      let el = cache.get(key);
      if (el === undefined) {
        if (chunkBudget <= 0) {
          // not built this frame: the chunks kept over its stretch stand in (drawn below at their own level)
          waiting = true;
          for (const [k, o] of cache) {
            if (!o || seen.has(k)) continue;
            const [ks, , cs] = k.split('|'), k2 = +ks, ov0 = +cs * (CHUNK_PX / k2);
            if (ov0 < v0 + chunkV && ov0 + CHUNK_PX / k2 > v0) { seen.add(k); out.push(<g key={k} transform={`translate(${scale.vToPx(ov0)},0) scale(${kView / k2},1)`}>{o}</g>); }
          }
          continue;
        }
        chunkBudget--;
        const sc: ChunkScale = { x: p => sgn * (axis.toV(p) - v0) * lodK, plotLeft: -Infinity, plotRight: Infinity, rich: chunkRich };
        const runs = displayedSegments(axis, g0, g1);
        el = runs.length === 1 ? draw(sc, runs[0][0], runs[0][1]) : (() => { const els = runs.map(([a, b]) => draw(sc, a, b)); return els.some(Boolean) ? <>{els.map((e, j) => e && <g key={j}>{e}</g>)}</> : null; })();
        cache.set(key, el);
      }
      if (el) out.push(<g key={key} transform={`translate(${scale.vToPx(v0)},0) scale(${kView / lodK},1)`}>{el}</g>);
    }
    if (waiting) chunksDue.current = true;
    // the chunks of this level kept (a pan back finds them), others let go (once every chunk of the view is built); a
    // bound against a long walk at one level
    else for (const k of cache.keys()) if (!seen.has(k) && (!k.startsWith(lvl) || cache.size > 400)) cache.delete(k);
    return out;
  };
  const panXf = (y: number) => (Math.abs(panK - 1) < 1e-6 ? `translate(${panB},${y})` : `translate(${panB},${y}) scale(${panK},1)`);
  /** the genomic stretch the anchored scale covers */
  const panRange = useMemo(() => {
    const a = axis.fromV(panScale.vStart), b = axis.fromV(panScale.vEnd);
    return [Math.floor(Math.min(a, b)), Math.ceil(Math.max(a, b))] as const;
  }, [axis, panScale]);
  // ---- Signal tracks (bedGraph, bigWig): a track a file, read at the view's finest resolution ----
  const signalFiles = useMemo<SignalInfo[]>(() => ds.signalTrackFiles?.() ?? [], [ds]);
  /** a bedGraph is a sample (a patient's coverage, log2 ratios, methylation): drawn with the samples, in a sample's colour; a bigWig is a track under the gene model */
  const isSigSample = (f: SignalInfo) => f.format === 'bedgraph';
  const [hiddenSignals, setHiddenSignals] = useState<string[]>(() => [...(init.hiddenSignals ?? [])]);
  const [signalOpts, setSignalOpts] = useState<Record<string, { scale?: SignalScale; graph?: SignalGraph; height?: number }>>(() => ({ ...(init.signalOpts ?? {}) }));
  const shownSignals = useMemo(() => signalFiles.filter(f => !hiddenSignals.includes(f.file)), [signalFiles, hiddenSignals]);
  /** a track's choices: its scale (fixed when its kind has a range, else the view's), graph (bars) and height */
  const sigOpt = (f: SignalInfo): { scale: SignalScale; graph: SignalGraph; height: number } => {
    const o = signalOpts[f.file] ?? {}, graph = o.graph ?? 'bar';
    return { scale: o.scale ?? (f.profile.fixed ? 'fixed' : 'auto'), graph, height: o.height ?? (graph === 'heat' ? SIG_HEAT_H : SIG_PANEL_H) };
  };
  const setSigOpt = (file: string, patch: { scale?: SignalScale; graph?: SignalGraph; height?: number }) => setSignalOpts(p => ({ ...p, [file]: { ...p[file], ...patch } }));
  const [sigData, setSigData] = useState<Record<string, { chrom: string; start: number; end: number; res: number; w: SignalWindow | null } | { chrom: string; start: number; end: number; res: number; error: string }>>({});
  const sigSeq = useRef(0);
  useEffect(() => {
    if (!shownSignals.length || !ds.getSignal) return;
    // the finest bases a pixel over the view (equal introns: the exons'): the resolution asked
    let res = Infinity;
    for (let i = 0; i < 64; i++) {
      const px = PLOT_LEFT + ((i + 0.5) * plotWidth) / 64;
      const bpp = Math.abs(scale.invert(px + 1) - scale.invert(px));
      if (bpp > 0 && bpp < res) res = bpp;
    }
    res = Math.max(1, Math.floor(Number.isFinite(res) ? res : (viewEnd - viewStart) / Math.max(1, plotWidth)));
    const s = Math.max(0, Math.floor(viewStart)), e = Math.ceil(viewEnd), pad = Math.round((e - s) / 2);
    const todo = shownSignals.filter(f => {
      const d = sigData[f.file];
      return !d || d.chrom !== currentChrom || d.start > s || d.end < e || 'error' in d || d.res > res || d.res * 4 < res;
    });
    if (!todo.length) return;
    const seq = ++sigSeq.current;
    const timer = window.setTimeout(() => {
      const a = Math.max(0, s - pad), b = e + pad;
      void Promise.all(todo.map(f => ds.getSignal!(f.file, currentChrom, a, b, res).then(w => ({ f, w, err: null as string | null }), err => ({ f, w: null, err: errText(err) })))).then(rs => {
        if (seq !== sigSeq.current) return;
        setSigData(p => ({ ...p, ...Object.fromEntries(rs.map(r => [r.f.file, r.err ? { chrom: currentChrom, start: a, end: b, res, error: r.err } : { chrom: currentChrom, start: a, end: b, res, w: r.w }])) }));
      });
    }, 120);
    return () => window.clearTimeout(timer);
  }, [shownSignals, currentChrom, viewStart, viewEnd, scale, sigData]); // eslint-disable-line react-hooks/exhaustive-deps
  /** each shown track's pixel columns (min, max, mean under each), and the extent of each kind over them (shared scales) */
  const sigCols = useMemo(() => {
    const cols: Record<string, SignalColumns> = {}, kinds: Partial<Record<SignalKind, [number, number]>> = {};
    for (const f of shownSignals) {
      const d = sigData[f.file];
      if (!d || 'error' in d || !d.w || d.chrom !== currentChrom) continue;
      const c = signalColumns(d.w, p => scale.x(p), PLOT_LEFT, plotWidth);
      cols[f.file] = c;
      const ext = columnsExtent(c);
      if (ext) { const k = kinds[f.profile.kind]; kinds[f.profile.kind] = k ? [Math.min(k[0], ext[0]), Math.max(k[1], ext[1])] : ext; }
    }
    return { cols, kinds };
  }, [shownSignals, sigData, currentChrom, scale, plotWidth]);
  const [sigHover, setSigHover] = useState<{ file: string; col: number } | null>(null);
  /** the marks of the variant tracks zoomed in to the bases: ×1 at a base a pixel or less, up to ×1.9 at 8 px a base */
  const markZoom = 1 + 0.9 * Math.min(1, Math.max(0, Math.log2(plotWidth / Math.max(1, viewEnd - viewStart)) / 3));

  /** Default window for a gene in a given axis mode. */
  const defaultView = useCallback((gs: number, ge: number, ax: VirtualAxis): [number, number] => {
    if (ax.kind === 'equal-intron') {
      const pad = ax.intronV * 0.5;
      return [Math.max(0, Math.round(ax.fromV(ax.toV(gs) - pad))), Math.round(ax.fromV(ax.toV(ge) + pad))];
    }
    return linearDefault(gs, ge);
  }, []);

  /** Set the view window from virtual coordinates, enforcing zoom limits. */
  const setViewFromV = useCallback((vs: number, ve: number, ax: VirtualAxis = axis) => {
    if (ve - vs < MIN_V_SPAN) {
      const c = (vs + ve) / 2;
      vs = c - MIN_V_SPAN / 2; ve = c + MIN_V_SPAN / 2;
    }
    let gs = Math.round(ax.fromV(vs));
    let ge = Math.round(ax.fromV(ve));
    if (ge - gs > MAX_VIEW_BP) return;
    if (gs < 0) { ge -= gs; gs = 0; }
    if (ge <= gs) ge = gs + 1;
    setViewStart(gs);
    setViewEnd(ge);
  }, [axis]);

  // the introns removed, a view lying in one of them has no width left: it opens on the bases around the exon join
  useEffect(() => {
    if (!noIntrons) return;
    const a = axis.toV(viewStart), b = axis.toV(viewEnd);
    if (b - a < MIN_V_SPAN / 2) setViewFromV(a, b);
  }, [noIntrons, axis, viewStart, viewEnd, setViewFromV]);

  const regionStr = useMemo(() => {
    const fmt = (n: number) => n.toLocaleString('en-US');
    return `${currentChrom}:${fmt(viewStart + 1)}-${fmt(viewEnd)} · ${formatBp(viewEnd - viewStart)}`;
  }, [currentChrom, viewStart, viewEnd]);

  // ---- Load transcript ----
  // The gene span handed by the host (outlier tables) lets the data source skip the symbol lookup.
  const hintRef = useRef<RegionHint | undefined>(chrom && geneEnd > geneStart ? { chrom, start: geneStart, end: geneEnd } : undefined);
  useEffect(() => {
    let cancelled = false;
    setTranscriptMissing(false);
    // a region opened without a gene: its name is its coordinates (a custom genome's contig names may not be known yet)
    const locus = parseLocus(currentGeneName, ds.contigs?.());
    if (locus || (!human && /^\S+:\d[\d,]*-\d[\d,]*$/.test(currentGeneName))) {
      setTranscript(null);
      const none = ds.contigs?.() ? 'no gene model at this locus' : 'no RefSeq gene at this locus';
      if (!human || !locus) { setTranscriptMissing(none); return; }
      // the opening search asked already (a cached answer); offline it failed, which says nothing about genes being there
      ds.getRegionGenes(locus.chrom, locus.start, locus.end).then(() => { if (!cancelled) setTranscriptMissing(none); },
        () => { if (!cancelled) setTranscriptMissing('the gene lookup could not be reached (network), so genes here are not shown'); });
      return () => { cancelled = true; };
    }
    ds.getTranscript(currentGeneName, currentGeneId, hintRef.current, { onLocus: l => { if (!cancelled) readAheadRef.current(l); } })
      .then(t => { if (!cancelled) setTranscript(t); })
      .catch(e => { if (!cancelled) { setTranscript(null); setTranscriptMissing(String(e?.message || e || 'lookup failed').replace(/^.*?(No transcript model|not found)/, '$1')); } });
    return () => { cancelled = true; };
  }, [currentGeneName, currentGeneId]);

  // ---- All transcript models of the gene (on demand) ----
  useEffect(() => {
    if (!showAllTx || (altTx && altTx.geneName === currentGeneName)) return;
    let cancelled = false;
    setAltTxError(undefined);
    ds.getAllTranscripts(currentGeneName, currentGeneId, hintRef.current)
      .then(d => { if (!cancelled) setAltTx({ geneName: currentGeneName, data: d }); })
      .catch(e => { if (!cancelled) setAltTxError(errText(e)); });
    return () => { cancelled = true; };
  }, [showAllTx, currentGeneName, currentGeneId, altTx]);

  /** Transcript models in 0-based half-open coordinates, for the current gene. */
  const altModels = useMemo(() => {
    if (!showAllTx || !altTx || altTx.geneName !== currentGeneName) return null;
    return altTx.data.transcripts.filter(m => !hiddenTranscripts.includes(m.id)).slice(0, ALT_TX_MAX_ROWS).map(m => ({
      ...m,
      exons: [...m.exons].map(e => ({ start: e.start - 1, end: e.end })).sort((a, b) => a.start - b.start),
      start: m.start - 1,
      cdsStart: m.cds_start != null && m.cds_end != null ? m.cds_start - 1 : null,
      cdsEnd: m.cds_start != null && m.cds_end != null ? m.cds_end : null,
    }));
  }, [showAllTx, altTx, currentGeneName, hiddenTranscripts]);
  /** Models of this gene the user removed from the list (the undo and "show all" links of the panel). */
  const hiddenHereTx = useMemo(() => (altTx && altTx.geneName === currentGeneName ? hiddenTranscripts.filter(id => altTx.data.transcripts.some(m => m.id === id)) : []), [altTx, currentGeneName, hiddenTranscripts]);
  /** Make one of the listed transcripts the displayed reference model (exon numbering, junction classes, HGVS, usage percentages). */
  const applyModel = useCallback((t: TranscriptModel) => {
    const sorted = [...t.exons].sort((a, b) => a.start - b.start);
    setTranscript(prev => ({
      gene_name: prev?.gene_name ?? currentGeneName, transcript_id: t.id, translation_id: null, is_mane_select: t.is_mane,
      model_kind: t.is_mane ? 'mane' : 'chosen', biotype: t.biotype, source: t.source, chrom: currentChrom, strand: t.strand,
      start: t.start, end: t.end,
      exons: sorted.map((e, i) => ({ start: e.start, end: e.end, rank: t.strand > 0 ? i + 1 : sorted.length - i })),
      cds_start: t.cds_start ?? null, cds_end: t.cds_end ?? null,
    }));
  }, [currentGeneName, currentChrom]);
  const chooseModel = useCallback((id: string) => {
    const t = altTx?.data.transcripts.find(x => x.id === id);
    if (t) applyModel(t);
  }, [altTx, applyModel]);
  // A session that chose a reference transcript: look it up in the gene's transcript list once the default model is in
  const wantedTxRef = useRef(init.transcriptId);
  useEffect(() => {
    const want = wantedTxRef.current;
    if (!want || !tx || tx.transcriptId === want) return;
    let cancelled = false;
    const list = altTx && altTx.geneName === currentGeneName ? Promise.resolve(altTx.data) : ds.getAllTranscripts(currentGeneName, currentGeneId, hintRef.current);
    list.then(d => {
      if (cancelled) return;
      wantedTxRef.current = undefined;
      const t = d.transcripts.find(x => x.id === want);
      if (t) applyModel(t);
    }).catch(() => { wantedTxRef.current = undefined; });
    return () => { cancelled = true; };
  }, [tx, altTx, currentGeneName, currentGeneId, applyModel]);
  /** junction key → transcript ids whose consecutive exons form that intron (for arc tooltips). */
  const altJunctionIndex = useMemo(() => {
    const idx = new Map<string, string[]>();
    for (const m of altModels || []) {
      for (let i = 0; i + 1 < m.exons.length; i++) {
        const k = `${m.exons[i].end}-${m.exons[i + 1].start}`;
        idx.set(k, [...(idx.get(k) || []), m.id]);
      }
    }
    return idx;
  }, [altModels]);
  const altPanelH = showAllTx ? ALT_TX_HEADER_H + Math.max(1, altModels?.length ?? 1) * ALT_TX_ROW_H + 8 : 0;

  // ---- Common SNPs of the window (browser-side, by SNP_CHUNK tiles): the view and up to 200 kb on each side ----
  const [snpTiles, snpVer] = useViewTiles(showSnps, currentChrom, viewStart, viewEnd, SNP_MAX_WINDOW, SNP_CHUNK, Math.min(200_000, viewEnd - viewStart), (a, b) => ds.getCommonSnps(currentChrom, a, b));
  const snps = useMemo(() => {
    if (!snpTiles) return null;
    const got = snpTiles.collect(viewStart, viewEnd, SNP_CHUNK), seen = new Set<string>();
    // a variant across two tiles comes with both
    const list = got.items.filter(v => { const k = `${v.id}:${v.start}`; return !seen.has(k) && !!seen.add(k); });
    return { list, error: got.error, gaps: viewEnd - viewStart > SNP_MAX_WINDOW ? [] : got.gaps };
  }, [snpTiles, snpVer, Math.floor(viewStart / SNP_CHUNK), Math.floor(viewEnd / SNP_CHUNK), viewEnd - viewStart > SNP_MAX_WINDOW]); // eslint-disable-line react-hooks/exhaustive-deps
  const snpStatus = { loading: !!snps?.gaps.length, error: viewEnd - viewStart > SNP_MAX_WINDOW ? `zoom in below ${formatBp(SNP_MAX_WINDOW)} to load common SNPs` : snps?.error ? errText(snps.error) : undefined };

  /** the ClinVar variants of the tiles read over the window, each once; how many tiles are still being read, or failed */
  // by the tiles under the view (not at each frame of a pan: the layout keeps to the view)
  const cvT0 = Math.floor(Math.max(0, viewStart) / CLINVAR_TILE), cvT1 = Math.floor(Math.max(0, viewEnd - 1) / CLINVAR_TILE), cvTooWide = viewEnd - viewStart > CLINVAR_MAX_WINDOW;
  const clinvarView = useMemo(() => {
    const out: ClinvarVariant[] = [], seen = new Set<string>();
    if (!clinvarTiles || cvTooWide) return { list: out, loading: 0, total: 0, failed: 0, error: null, gaps: [] };
    const got = clinvarTiles.collect(cvT0 * CLINVAR_TILE, (cvT1 + 1) * CLINVAR_TILE, CLINVAR_TILE);
    for (const x of got.items) { const k = `${x.id}:${x.start}:${x.end}`; if (!seen.has(k)) { seen.add(k); out.push(x); } }
    return { list: out, loading: got.gaps.length, total: got.tiles, failed: got.failed, error: got.error, gaps: got.gaps };
  }, [clinvarTiles, clinvarVer, cvT0, cvT1, cvTooWide]);
  const retryClinvar = useCallback(() => clinvarTiles?.retry(), [clinvarTiles]);
  /** "retry" after a track's failure (its failed tiles asked again): a host that did not answer is asked again by hand, never in a loop */
  const retryTiles = (tiles: { retry(): void } | null, track: string) => <>
    <tspan fill={INK.muted}>{'  ·  '}</tspan>
    <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); tiles?.retry(); }} data-export="skip" data-track-retry={track}>retry</tspan>
  </>;

  /** Common SNPs in the window above the frequency threshold, and a position index for the read variant sites. */
  const visibleSnps = useMemo(() => {
    if (!showSnps || !snps) return [];
    return snps.list.filter(v => v.maxAf >= snpMinAf && v.end > viewStart && v.start < viewEnd);
  }, [showSnps, snps, snpMinAf, viewStart, viewEnd]);
  const snpByPos = useMemo(() => {
    const m = new Map<number, CommonSnp[]>();
    for (const v of visibleSnps) m.set(v.start, [...(m.get(v.start) || []), v]);
    return m;
  }, [visibleSnps]);
  /** The common SNP matching a variant site called from the reads (same position, same alternate allele for SNVs). */
  const knownSnp = useCallback((st: VariantSite): CommonSnp | null => {
    const at = snpByPos.get(st.pos) || [];
    if (st.kind === 'snv') return at.find(v => v.cls === 'snv' && v.alts.includes(st.alt)) ?? null;
    return at.find(v => v.cls !== 'snv') ?? at[0] ?? null;
  }, [snpByPos]);
  const snpText = (v: CommonSnp) => {
    const af = (x: number) => `${(x * 100).toFixed(x < 0.01 ? 2 : 1)} %`;
    const main = v.afs.filter(a => ['1000Genomes', 'TOPMED', 'GnomAD', 'GnomAD_exomes'].includes(a.source));
    const shown = (main.length ? main : v.afs.slice(0, 3)).map(a => `${a.source} ${af(a.af)}`).join(', ');
    return `${v.id} · ${v.ref || '-'}>${v.alts.join('/') || '-'} · ${v.cls}${v.impact ? ` · ${v.impact}` : ''}\nmax AF ${af(v.maxAf)}${shown ? ` (${shown})` : ''}`;
  };

  // ---- Known variants of the loaded samples (clinical indication, diagnostic, chromosome map) ----
  const [knownVariants, setKnownVariants] = useState<Map<number, KnownVariant[]>>(() => new Map());
  const [showKnown, setShowKnown] = useState(init.knownVariants ?? true);
  const knownRequested = useRef<Set<number>>(new Set());
  // the host changed the variants: forget what was fetched, the effect below fetches again
  const knownVersionSeen = useRef(knownVariantsVersion);
  if (knownVersionSeen.current !== knownVariantsVersion) { knownVersionSeen.current = knownVariantsVersion; knownRequested.current.clear(); }
  useEffect(() => {
    if (!ds.getKnownVariants) return;
    // Without any alignment (sampleId 0) the host may still hand over variants, e.g. from a deep link
    const ids = tracks.length ? tracks.map(t => t.sampleId) : [sampleId];
    for (const sid of ids) {
      if (sid < 0 || knownRequested.current.has(sid)) continue;
      knownRequested.current.add(sid);
      ds.getKnownVariants(sid)
        .then(list => setKnownVariants(prev => new Map(prev).set(sid, list)))
        .catch(e => { knownRequested.current.delete(sid); console.warn('[sashimi] known variants unavailable:', e?.message || e); });
    }
  }, [tracks, ds, sampleId, knownVariantsVersion]);
  const chromKey = (c: string) => (c.startsWith('chr') ? c : `chr${c}`).replace(/^chrMT$/, 'chrM');
  /** Variants of a sample placed on the current chromosome (a bare g. notation of the queried gene counts as here). */
  const knownOnChrom = useCallback((sid: number): KnownVariant[] => {
    const here = chromKey(currentChrom);
    return (knownVariants.get(sid) ?? []).filter(v => (v.chrom ? chromKey(v.chrom) === here : v.gene?.toUpperCase() === currentGeneName.toUpperCase()));
  }, [knownVariants, currentChrom, currentGeneName]);
  const primaryId = tracks[0]?.sampleId ?? sampleId;
  const primaryKnown = knownVariants.get(primaryId) ?? [];
  const primaryKnownHere = useMemo(() => knownOnChrom(primaryId), [knownOnChrom, primaryId]);
  const primaryKnownElsewhere = primaryKnown.length - primaryKnownHere.length;
  /** Title line of the known-variant panel: the sample and how many of its variants fall on this chromosome. */
  const knownStatus = `${primaryKnownHere.length} on ${currentChrom}${primaryKnownElsewhere ? ` · ${primaryKnownElsewhere} elsewhere (${[...new Set(primaryKnown.filter(v => !primaryKnownHere.includes(v)).map(v => v.chrom || '?'))].join(', ')})` : ''}`;
  /** the variant opened in the variant panel (a VCF, ClinVar or known variant) */
  const [vcfSel, setVcfSel] = useState<VcfSelection | null>(null);
  /** Centre the window on a known variant (bands get a 10 % margin, points a 1 kb window at most). */
  // ---- Neighbouring genes: canonical transcript of every other gene overlapping the window ----
  // The data sources cache 500 kb chunks, so panning only costs a request when a new chunk is entered. A view without a
  // gene model asks the same, once the model is known to be missing: its gene row is the window's genes.
  /** a neighbouring gene's drawn model; geneStart / geneEnd: the span of all its transcripts (≥ the model's) */
  interface NeighbourModel extends TxModel { geneId: string; biotype: string; isCanonical: boolean; geneStart: number; geneEnd: number; otherExons: { start: number; end: number }[] }
  const [neighbours, setNeighbours] = useState<{ chrom: string; start: number; end: number; models: NeighbourModel[] } | null>(null);
  const [neighbourError, setNeighbourError] = useState<string | undefined>();
  const neighbourSeq = useRef(0);
  useEffect(() => {
    if (!tx && !geneless) return;
    // Nothing to look for while the window sits inside the queried gene body (no other gene can show its exons there
    // unless it overlaps the gene, which the chunk cache makes cheap to check anyway on the first pan).
    const seq = ++neighbourSeq.current;
    const timer = window.setTimeout(() => {
      ds.getRegionGenes(currentChrom, viewStart + 1, viewEnd, currentGeneName)
        .then(list => {
          if (seq !== neighbourSeq.current) return;
          const models: NeighbourModel[] = list.map(g => toNeighbourModel(g, currentChrom));
          setNeighbours({ chrom: currentChrom, start: viewStart, end: viewEnd, models });
          setNeighbourError(undefined);
        })
        .catch(e => { if (seq === neighbourSeq.current) setNeighbourError(errText(e)); });
    }, 250);
    return () => window.clearTimeout(timer);
  }, [tx, geneless, currentChrom, viewStart, viewEnd, currentGeneName]); // eslint-disable-line react-hooks/exhaustive-deps

  // ---- Exon usage cohort: fetched when a popover first needs it, cached per gene / read filter ----
  const usageKey = tx ? `${runId}|${tx.transcriptId}|q${minMapq}` : null;
  const usageRequested = useRef<string | null>(null);
  const popoverOpen = popover != null;
  useEffect(() => {
    if (!popoverOpen || !tx || !usageKey || usageRequested.current === usageKey) return;
    usageRequested.current = usageKey;
    const key = usageKey;
    setExonDepths({ key, data: null });
    const ivs = usageIntervals(tx);
    ds.getExonUsage(runId, currentChrom, tx.strand, ivs.map(iv => [iv.start, iv.end] as [number, number]), minMapq)
      .then(d => setExonDepths(prev => (prev?.key === key ? { key, data: d } : prev)))
      .catch(e => {
        if (usageRequested.current === key) usageRequested.current = null;   // allow a retry on the next click
        setExonDepths(prev => (prev?.key === key ? { key, data: null, error: e?.message || String(e) } : prev));
      });
  }, [popoverOpen, usageKey]); // eslint-disable-line react-hooks/exhaustive-deps

  /**
   * Depth-based usage of one exon (by index in the MANE model) for every sample of the run:
   * usage = median depth of the exon / median of the median depths of the other coding exons.
   * Controls of a sample = all other samples of the run; relative = usage / median(controls).
   */
  const usageOf = useCallback((idx: number) => {
    const data = exonDepths?.data;
    if (!tx || !data || exonDepths?.key !== usageKey) return null;
    const ivs = usageIntervals(tx);
    const refIdx = referenceExons(ivs, idx);
    const per = data.samples.filter(smp => !smp.error && smp.exons.length === ivs.length)
      .map(smp => ({ sample: smp, u: exonUsage(smp.exons, idx, refIdx) }));
    const values = per.map(p => p.u.usage).filter((v): v is number => v != null);
    const forSample = (sampleId: number) => {
      const me = per.find(p => p.sample.sample_id === sampleId);
      const controls = usageCohort(per.filter(p => p.sample.sample_id !== sampleId).map(p => p.u.usage).filter((v): v is number => v != null));
      const rel = me?.u.usage != null && controls.median ? me.u.usage / controls.median : null;
      return { me, controls, rel, z: usageZ(me?.u.usage ?? null, controls) };
    };
    return { interval: ivs[idx], refIdx, per, values, forSample, failed: data.samples.filter(smp => smp.error).length };
  }, [exonDepths, tx, usageKey]);

  // ---- Cartoon data: reference sequence of the blocks of both isoforms + protein domains, then the story ----
  useEffect(() => {
    if (!cartoon) { setCartoonState({ story: null, loading: null }); return; }
    let cancelled = false;
    const { j, model, fusion } = cartoon;
    const others = tracks.flatMap(t => t.junctions);
    setCartoonState({ story: null, loading: 'fetching the reference sequence…' });
    (async () => {
      // per chromosome: a translocation's partners lie on two
      const windows = fusion ? fusionWindows(fusion.five, fusion.three) : storyWindows(spliceEvent(j, model, others)).map(([start, end]) => ({ chrom: currentChrom, start, end }));
      const seqs = await Promise.all(windows.map(w => ds.getReference(w.chrom, w.start, w.end)));
      if (cancelled) return;
      if (seqs.some(x => x == null)) { setCartoonState({ story: null, loading: null, error: 'No reference sequence available for this gene (set REFERENCE_FASTA or allow access to the UCSC / Ensembl APIs).' }); return; }
      const seqAt = (a: number, b: number, chrom = currentChrom): string => {
        for (let i = 0; i < windows.length; i++) { const w = windows[i]; if (w.chrom === chrom && a >= w.start && b <= w.end) return seqs[i]!.slice(a - w.start, b - w.start); }
        return 'N'.repeat(b - a);
      };
      setCartoonState({ story: null, loading: 'fetching protein domains…' });
      const domainsOf = async (m: TxModel): Promise<import('./sashimi/types').ProteinDomain[]> => {
        if (m.cdsStart == null || m.cdsEnd == null) return [];
        try {
          return await ds.getProteinDomains({ transcriptId: m.transcriptId, translationId: m.translationId, chrom: m.chrom || currentChrom, strand: m.strand, exons: m.exons, cdsStart: m.cdsStart, cdsEnd: m.cdsEnd });
        } catch { return []; }
      };
      const [features, partnerFeatures] = await Promise.all([domainsOf(fusion ? fusion.five.model : model), fusion ? domainsOf(fusion.three.model) : Promise.resolve([])]);
      if (cancelled) return;
      try {
        setCartoonState({ story: fusion ? fusionStory(fusion.five, fusion.three, seqAt, features, partnerFeatures) : spliceStory(j, model, others, seqAt, features), loading: null });
      } catch (e: any) {
        setCartoonState({ story: null, loading: null, error: e?.message || String(e) });
      }
    })();
    return () => { cancelled = true; };
  }, [cartoon]); // eslint-disable-line react-hooks/exhaustive-deps

  /** Neighbouring genes visible in the window, packed into rows (a row holds genes that do not overlap on screen). */
  const neighbourRows = useMemo((): NeighbourModel[][] => {
    if (!tx ? !geneless || neighbours?.chrom !== currentChrom : !dnaOnly && (!neighbours || neighbours.chrom !== currentChrom)) return [];
    const plotRight = PLOT_LEFT + plotWidth;
    const others = neighbours?.chrom === currentChrom ? neighbours.models.filter(m => m.geneName !== tx?.geneName) : [];
    // DNA samples only: the queried gene is one gene among the others, drawn like them (no exon numbers, no reading-frame signs)
    const own = tx && neighbours?.chrom === currentChrom ? neighbours.models.find(m => m.geneName === tx.geneName) : undefined;
    const query: NeighbourModel[] = dnaOnly && tx ? [{ ...tx, geneId: QUERY_GENE_ID, biotype: own?.biotype ?? (tx.cdsStart != null ? 'protein_coding' : 'non-coding'), isCanonical: tx.isMane || !!own?.isCanonical,
      geneStart: Math.min(tx.start, own?.geneStart ?? tx.start), geneEnd: Math.max(tx.end, own?.geneEnd ?? tx.end), otherExons: [] }] : [];
    const visible = [...query, ...others]
      .filter(m => m.geneEnd > viewStart && m.geneStart < viewEnd)
      .sort((a, b) => a.geneStart - b.geneStart);
    const rows: { items: NeighbourModel[]; spans: [number, number][] }[] = [];
    for (const m of visible) {
      const a = scale.x(m.geneStart), b = scale.x(m.geneEnd);
      const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
      const lw = (m.geneName.length + 2) * 5.6 + 10;
      const inside = right - left > lw + 60;
      const span: [number, number] = inside ? [left - 2, right + 2] : right + 4 + lw <= plotRight ? [left - 2, right + lw + 6] : [left - lw - 6, right + 2]; // room for the name pill
      let row = rows.find(r => r.spans.every(([s0, e0]) => span[1] < s0 || span[0] > e0));
      if (!row) { row = { items: [], spans: [] }; rows.push(row); }
      row.items.push(m); row.spans.push(span);
    }
    return rows.map(r => r.items);
  }, [neighbours, currentChrom, tx, geneless, viewStart, viewEnd, scale, plotWidth, dnaOnly]);
  /** DNA samples only, or no gene model: a header line, then the gene rows (the queried gene among them) */
  const transcriptHeadH = (dnaOnly && tx) || geneless ? DNA_TX_HEAD_H : TRANSCRIPT_H;

  // ---- Annotation tracks: one per annotation file of the page (GFF3 / GTF / BED), every entity of the window ----
  const annFiles = useMemo(() => ds.annotationTrackFiles?.() ?? [], [ds]);
  const [annData, setAnnData] = useState<{ chrom: string; start: number; end: number; tracks: AnnTrackData[] } | null>(null);
  const [annStatus, setAnnStatus] = useState<{ loading?: boolean; error?: string; tooWide?: boolean }>({});
  const annSeq = useRef(0);
  const annShown = annFiles.some(f => !hiddenAnnTracks.includes(f));
  useEffect(() => {
    if (!annShown || !ds.getAnnotationTracks) return;
    if (viewEnd - viewStart > ANN_MAX_WINDOW) { setAnnStatus(st => (st.tooWide ? st : { tooWide: true })); return; }
    if (annData && annData.chrom === currentChrom && annData.start <= viewStart && annData.end >= viewEnd) { setAnnStatus(st => (st.loading || st.error || st.tooWide ? {} : st)); return; }
    // the window and as much again on each side (panning stays drawn), read once the view settles
    const seq = ++annSeq.current;
    const margin = Math.min(viewEnd - viewStart, ANN_MAX_WINDOW / 2);
    const s0 = Math.max(0, viewStart - margin), e0 = viewEnd + margin;
    const timer = window.setTimeout(() => {
      setAnnStatus({ loading: true });
      ds.getAnnotationTracks!(currentChrom, s0, e0)
        .then(tracks => { if (seq === annSeq.current) { setAnnData({ chrom: currentChrom, start: s0, end: e0, tracks }); setAnnStatus({}); } })
        .catch(e => { if (seq === annSeq.current) setAnnStatus({ error: e?.message || String(e) }); });
    }, 250);
    return () => window.clearTimeout(timer);
  }, [annShown, currentChrom, viewStart, viewEnd, annData]); // eslint-disable-line react-hooks/exhaustive-deps
  // ---- VCF variant tracks: one per sample of each VCF file, under the transcript (the file's calls, not the reads') ----
  const vcfFiles = useMemo(() => ds.vcfTrackFiles?.() ?? [], [ds]);
  /** every VCF sample (a file without sample columns: one track of its sites), as the sample picker lists them */
  const vcfAllKeys = useMemo(() => vcfFiles.flatMap(f => (f.samples.length ? f.samples : ['']).map(smp => vcfKeyOf(f.file, smp))), [vcfFiles]);
  /**
   * The VCF samples shown as tracks, chosen in the sample picker as the BAMs are. A file added shows its samples (all
   * up to VCF_DEFAULT_SHOWN, else the first); a session gives its own choice (an older one: every track it did not hide).
   */
  const [vcfShownKeys, setVcfShownKeys] = useState<string[]>(() => init.vcfShown ?? []);
  const vcfFilesSeen = useRef<Set<string> | null>(null);
  /** the files the choice covers, as reported (sessions, a remount) */
  const [vcfSeenList, setVcfSeenList] = useState<string[]>(() => init.vcfFiles ?? [...new Set((init.vcfShown ?? []).map(k => vcfKeyParts(k).file))]);
  useEffect(() => {
    // the files the choice given covers keep it (a session, the viewer remounted); the others show their defaults
    // (a file not loaded yet keeps its choice until it comes: a session is applied before its files are found)
    if (!vcfFilesSeen.current) vcfFilesSeen.current = new Set(init.vcfFiles ?? (init.vcfShown ?? []).map(k => vcfKeyParts(k).file));
    const seen = vcfFilesSeen.current;
    const fresh = vcfFiles.filter(f => !seen.has(f.file));
    if (!fresh.length) return;
    for (const f of fresh) seen.add(f.file);
    setVcfSeenList([...seen]);
    const oldHidden = new Set((init.hiddenAnnTracks ?? []).filter(k => k.startsWith('vcf:')));
    setVcfShownKeys(prev => [...prev, ...fresh.flatMap(f => {
      const keys = (f.samples.length ? f.samples : ['']).map(smp => vcfKeyOf(f.file, smp));
      return (keys.length <= VCF_DEFAULT_SHOWN ? keys : keys.slice(0, 1)).filter(k => !oldHidden.has(k) && !prev.includes(k));
    })]);
  }, [vcfFiles]); // eslint-disable-line react-hooks/exhaustive-deps
  const vcfKeys = useMemo(() => { const all = new Set(vcfAllKeys); return vcfShownKeys.filter(k => all.has(k)); }, [vcfAllKeys, vcfShownKeys]);
  const toggleVcfKey = useCallback((k: string) => setVcfShownKeys(p => (p.includes(k) ? p.filter(x => x !== k) : [...p, k])), []);
  /** consequence classes not drawn */
  const [vcfOff, setVcfOff] = useState<ConsCat[]>(() => (init.vcfOff ?? []).filter((k): k is ConsCat => CONS_CATS.some(c => c.k === k)));
  /** minimum VAF of a sample's allele, %; the highest population frequency kept (null: all) */
  const [vcfMinVaf, setVcfMinVaf] = useState(init.vcfMinVaf ?? 0);
  const [vcfMaxAf, setVcfMaxAf] = useState<number | null>(init.vcfMaxAf ?? null);
  /** the CADD PHRED filter: alleles scored below it hidden, those without a score kept */
  const [vcfMinCadd, setVcfMinCadd] = useState<number | null>(init.vcfMinCadd ?? null);
  /** a variant database's track (dataSource.dbVariantOf): its variants of a class at least this drawn (0: all) */
  const [vcfMinDbClass, setVcfMinDbClass] = useState(0);
  /** a variant database's track: only its variants seen in a patient */
  const [vcfDbPatients, setVcfDbPatients] = useState(false);
  const dbClassOf = (file: string, rec: VcfRecord) => { const v = ds.dbVariantOf?.(file, rec); return v ? latestClass(v) ?? 0 : null; };
  /** gnomAD frequencies from its API (alleleKey → frequency, null: not in gnomAD), for the alleles whose file gives none */
  const [vcfGnomadApi, setVcfGnomadApi] = useState(init.vcfGnomadApi !== false);
  const [gnomadApi, setGnomadApi] = useState<Map<string, GnomadFreq | null>>(() => new Map());
  const [gnomadStatus, setGnomadStatus] = useState<{ done: number; total: number; error?: string } | null>(null);
  const gnomadAllowed = !!ds.getGnomadFrequencies && (build === 'GRCh38' || build === 'GRCh37');
  /**
   * The gene's transcripts as the viewer asks for them (its id and region hint: one cached request, ucsc.ts), for the
   * variant panel; null for another gene. Asked ahead as soon as a variant could be opened (VCF, ClinVar, known
   * variants), so that the panel's consequences need not wait for it.
   */
  const geneTranscripts = useCallback((name: string) => (name === currentGeneName ? ds.getAllTranscripts(currentGeneName, currentGeneId, hintRef.current) : null), [ds, currentGeneName, currentGeneId]);
  const variantsHere = vcfFiles.length > 0 || showClinvarAsked || primaryKnown.length > 0;
  useEffect(() => {
    if (!variantsHere || !tx || tx.geneName !== currentGeneName) return;
    geneTranscripts(currentGeneName)?.catch(() => { /* the panel says it when it opens */ });
  }, [variantsHere, tx, currentGeneName, geneTranscripts]);

  /** an NMD test played in the splicing cartoon */
  const [vcfCartoon, setVcfCartoon] = useState<{ story: SpliceStory; tx: TxModel; label: string } | null>(null);
  type VcfFileData = { header: VcfHeader; records: VcfRecord[]; capped: boolean } | { error: string };
  const [vcfData, setVcfData] = useState<{ chrom: string; start: number; end: number; files: Record<string, VcfFileData> } | null>(null);
  const [vcfStatus, setVcfStatus] = useState<{ loading?: boolean; tooWide?: boolean }>({});
  const vcfReq = useRef(0);
  const vcfShown = vcfKeys.length > 0;
  // the window to read: the view and as much on each side
  const vcfWant = (() => {
    const margin = Math.min(viewEnd - viewStart, 500_000);
    return { a: Math.max(0, viewStart - margin), b: viewEnd + margin };
  })();
  /** what is shown now, for an answer that comes back after the view has moved */
  const vcfViewRef = useRef({ chrom: currentChrom, start: viewStart, end: viewEnd });
  vcfViewRef.current = { chrom: currentChrom, start: viewStart, end: viewEnd };
  useEffect(() => {
    if (!vcfShown || !ds.getVcfRecords) return;
    if (viewEnd - viewStart > VCF_MAX_WINDOW) { setVcfStatus(st => (st.tooWide ? st : { tooWide: true })); return; }
    const need = { a: viewStart, b: viewEnd };
    if (vcfData && vcfData.chrom === currentChrom && vcfData.start <= need.a && vcfData.end >= need.b) { setVcfStatus(st => (st.loading || st.tooWide ? {} : st)); return; }
    const seq = ++vcfReq.current, { a: s0, b: e0 } = vcfWant, chrom = currentChrom;
    const timer = window.setTimeout(() => {
      setVcfStatus({ loading: true });
      // a file whose read failed is read once more by itself; an answer is kept as long as it covers what is shown,
      // whatever was asked meanwhile (it used to be dropped, and the track stayed empty until the view moved again)
      const attempt = (n: number, have?: Record<string, VcfFileData>) => {
        const todo = vcfFiles.filter(f => !have || 'error' in (have[f.file] ?? { error: '' }));
        void Promise.all(todo.map(f => ds.getVcfRecords!(f.file, chrom, s0, e0).catch(e => ({ error: (e as Error)?.message || String(e) })))).then(res => {
          const v = vcfViewRef.current, latest = seq === vcfReq.current;
          if (!latest && !(v.chrom === chrom && s0 <= v.start && e0 >= v.end)) return;
          const files = { ...(have ?? {}), ...Object.fromEntries(todo.map((f, i) => [f.file, res[i]])) };
          setVcfData({ chrom, start: s0, end: e0, files });
          if (latest) setVcfStatus({});
          if (n < 1 && Object.values(files).some(x => 'error' in x)) window.setTimeout(() => attempt(n + 1, files), 2000);
        });
      };
      attempt(0);
    }, 200);
    return () => window.clearTimeout(timer);
  }, [vcfShown, currentChrom, viewStart, viewEnd, vcfData]); // eslint-disable-line react-hooks/exhaustive-deps
  /** the transcript shown, built from the reference: its consequences computed, its protein's length */
  /** known variants naming their bases on this chromosome, or the ClinVar track: named as VCF alleles, on the transcript's sequence */
  const knownAlleles = (showKnown && primaryKnownHere.some(v => !!v.vcf)) || showClinvar;
  const [vcfTs, setVcfTs] = useState<{ id: string; ts: TxSeq | null } | null>(null);
  useEffect(() => {
    if ((!vcfFiles.length && !repeatSel && !varEdit && !knownAlleles) || !tx || vcfTs?.id === tx.transcriptId) return;
    let off = false;
    const m = tx, ws = txWindows(m);
    Promise.all(ws.map(([x, y]) => ds.getReference(currentChrom, x, y))).then(got => {
      if (off) return;
      if (got.some(g => g == null)) { setVcfTs({ id: m.transcriptId, ts: null }); return; }
      setVcfTs({ id: m.transcriptId, ts: txSequence(m, seqFromWindows(ws, got as string[])) });
    }).catch(() => { if (!off) setVcfTs({ id: m.transcriptId, ts: null }); });
    return () => { off = true; };
  }, [vcfFiles.length, tx, !!repeatSel, !!varEdit, knownAlleles]); // eslint-disable-line react-hooks/exhaustive-deps
  const vcfTxSeq = tx && vcfTs?.id === tx.transcriptId ? vcfTs.ts : null;
  /**
   * The known-variant panel's layout: its title line; the names of the variants in view in a band (packNames: horizontal
   * when they fit, else slanted; each named as a VCF allele is, its c. name on the transcript shown (hgvsC: the 3′ rule,
   * dup), else its label; a variant naming its bases with its *predict splicing* link after its name); their marks
   * on rows under it (stacked only where intervals overlap); then the off-screen ones as edge arrows, a left and a right
   * one a row. The panel is as tall as all that: no name cut.
   */
  /** An allele's c. name on the transcript shown, as the VCF tracks name theirs (hgvsC: the 3′ rule, dup); null off it. */
  const alleleName = (chrom: string, a: { pos: number; ref: string; alt: string }): string | null => {
    if (!tx || !chrom || chromKey(chrom) !== chromKey(tx.chrom || currentChrom)) return null;
    const rec = parseVcfRecord(`${chrom}\t${a.pos}\t.\t${a.ref}\t${a.alt}\t.\t.\t.`);
    return rec ? hgvsC(alleleOf(rec, 1), tx, vcfTxSeq?.seqAt)?.replace(/^[^:]*:/, '') ?? null : null;
  };
  const knownLayout = useMemo(() => {
    if (!showKnown || !primaryKnown.length) return null;
    const right = PLOT_LEFT + plotWidth;
    const ext = (v: KnownVariant) => { const xa = scale.x(v.start), xb = scale.x(v.end); return { l: Math.min(xa, xb), r: Math.max(xa, xb) }; };
    const sorted = [...primaryKnownHere].sort((a, b) => a.start - b.start);
    const inView: KnownVariant[] = [], leftOff: KnownVariant[] = [], rightOff: KnownVariant[] = [];
    for (const v of sorted) { const { l, r } = ext(v), cx = (l + r) / 2; if (r >= PLOT_LEFT && l <= right && (cx >= PLOT_LEFT && cx <= right || !isPointVariant(v))) inView.push(v); else (cx < PLOT_LEFT ? leftOff : rightOff).push(v); }
    const xOf = (v: KnownVariant) => { const { l, r } = ext(v); return Math.min(right, Math.max(PLOT_LEFT, (l + r) / 2)); };
    // each variant a red diamond with its name in a tag beside it: its c. name on the transcript shown when it names its
    // bases (hgvsC: the 3′ rule, dup), else its label; point variants on rows under the title (a row holds the
    // diamonds and tags that do not touch), intervals (CNVs, SVs) as bands with their tag after them, on rows of their own
    const points = inView.filter(isPointVariant), spans = inView.filter(v => !isPointVariant(v));
    const cName = new Map(sorted.map(v => [v, v.vcf ? alleleName(v.chrom, v.vcf) : null]));
    const color = (_v: KnownVariant) => KNOWN_RED;
    const ink = (_v: KnownVariant) => '#b91c1c';
    const nameOf = (v: KnownVariant) => cName.get(v) || v.label;
    const linked = (v: KnownVariant) => !!(v.vcf && ds.getSplicePredictions);
    const LINK_W = 92, D = 6;
    const tags = new Map<KnownVariant, MarkTag>();
    const place = (list: KnownVariant[], from: (v: KnownVariant) => number) => {
      const pk = packTags(list.map(v => ({ x: from(v), text: nameOf(v), extra: linked(v) ? LINK_W : 0 })), D, PLOT_LEFT, right);
      list.forEach((v, i) => tags.set(v, pk.at[i]));
      return { rowOf: new Map(list.map((v, i) => [v, pk.at[i].row])), rows: pk.rows };
    };
    const { rowOf: pointRow, rows: pointRows } = place(points, xOf);
    // an interval's tag after its band (clamped to the plot)
    const { rowOf: spanRow, rows: spanRows } = place(spans, v => Math.min(right, ext(v).r) + 2);
    const ROW = KNOWN_TAG_ROW;
    const edgeRows = Array.from({ length: Math.max(leftOff.length, rightOff.length) }, (_, i) => [leftOff[i], rightOff[i]].filter((v): v is KnownVariant => !!v));
    // from the top: the title, the point rows, the interval rows, the edge arrows
    const pointsTop = KNOWN_PAD + KNOWN_ROW_H + 2;
    const pointMid = (k: number) => pointsTop + k * ROW + ROW / 2;
    const spansTop = pointsTop + pointRows * ROW;
    const spanMid = (k: number) => spansTop + k * ROW + ROW / 2;
    const edgeTop = spansTop + spanRows * ROW;
    const edgeMid = (k: number) => edgeTop + k * KNOWN_ROW_H + KNOWN_ROW_H / 2;
    const h = edgeTop + edgeRows.length * KNOWN_ROW_H + KNOWN_PAD + 2;
    return { inView, points, spans, pointRow, spanRow, tags, color, ink, nameOf, xOf, pointMid, spanMid, edgeRows, h, edgeMid, titleMid: KNOWN_PAD + KNOWN_ROW_H / 2, D, ext };
  }, [showKnown, primaryKnown.length, primaryKnownHere, scale, plotWidth, vcfSel, ds, tx, vcfTxSeq, currentChrom, markZoom]); // eslint-disable-line react-hooks/exhaustive-deps
  const knownPanelH = knownLayout?.h ?? 0;
  /** the protein's domains, for the protein view */
  const [vcfDomains, setVcfDomains] = useState<{ id: string; list: import('./sashimi/types').ProteinDomain[] } | null>(null);
  useEffect(() => {
    if (!vcfProtein || !tx || tx.cdsStart == null || tx.cdsEnd == null || vcfDomains?.id === tx.transcriptId) return;
    let off = false;
    ds.getProteinDomains({ transcriptId: tx.transcriptId, translationId: tx.translationId, chrom: tx.chrom || currentChrom, strand: tx.strand, exons: tx.exons, cdsStart: tx.cdsStart, cdsEnd: tx.cdsEnd })
      .then(f => { if (!off) setVcfDomains({ id: tx.transcriptId, list: pickDomains(f) }); })
      .catch(() => { if (!off) setVcfDomains({ id: tx.transcriptId, list: [] }); });
    return () => { off = true; };
  }, [vcfProtein, tx]); // eslint-disable-line react-hooks/exhaustive-deps
  /** `h`: its file's header; `g`: the allele as gnomAD names it (gnomadKeyOf: an indel left-aligned on the transcript's reference) */
  type VcfItem = { rec: VcfRecord; a: number; al: Allele; span: [number, number]; cons: TxConsequence & { aa: number | null }; freq: number | null; h: VcfHeader; g: ReturnType<typeof gnomadKeyOf> };
  /** a structural allele (<DEL> to its END), which has no c. name: its kind and length (DEL 110 kb); an insertion, its ALT */
  const svName = (it: VcfItem) => { const ev = svEvent(it.al, it.span); return !ev ? '' : ev.kind === 'INS' ? it.al.raw : `${ev.kind} ${formatBp(ev.end - ev.start)}`; };
  /** each file's alleles with their consequence on the transcript shown: the file's own for it, else computed */
  const vcfAnnMemo = useRef(new WeakMap<VcfRecord, { tx: string; by: { ann: TxConsequence[]; fromFile: TxConsequence | undefined; freq: number | null }[] }>());
  const vcfItems = useMemo(() => {
    const out = new Map<string, VcfItem[]>();
    if (!vcfData || vcfData.chrom !== currentChrom) return out;
    for (const f of vcfFiles) {
      const d = vcfData.files[f.file];
      if (!d || 'error' in d) continue;
      const list: VcfItem[] = [];
      for (const rec of d.records) for (let a = 1; a <= rec.alts.length; a++) {
        const al = alleleOf(rec, a);
        if (al.raw === '*' || al.raw === '<NON_REF>' || al.raw === '<*>') continue;
        const span = alleleSpan(al, rec);
        const computed = tx ? computeConsequence(al, span, tx, vcfTxSeq) : null;
        // the file's annotation and frequency of the allele: read once per record (the consequences are computed
        // again when the transcript's sequence arrives), and only the entry of the transcript shown
        let memo = vcfAnnMemo.current.get(rec);
        if (!memo || memo.tx !== (tx?.transcriptId ?? '')) vcfAnnMemo.current.set(rec, memo = { tx: tx?.transcriptId ?? '', by: [] });
        const m0 = memo.by[a] ??= (() => {
          const list = d.header.csq ? annotatedConsequences(rec, d.header, a, tx?.transcriptId ?? '#first') : [];
          const own = tx ? list.find(x => sameTranscript(x.transcript, tx.transcriptId) || Object.values(x.fields ?? {}).some(v => sameTranscript(v, tx.transcriptId))) : undefined;
          return { ann: list, fromFile: own, freq: popFreqOf(rec, a, own ?? list[0] ?? null, d.header) };
        })();
        const ann = m0.ann, fromFile = m0.fromFile;
        const cons = fromFile ? { ...fromFile, aa: computed?.aa ?? null } : computed ?? (ann[0] ? { ...ann[0], aa: null } : { transcript: '', terms: ['sequence_variant'], cat: 'other' as ConsCat, source: 'computed' as const, aa: null });
        list.push({ rec, a, al, span, cons, freq: m0.freq, h: d.header, g: gnomadKeyOf(currentChrom, rec, a, vcfTxSeq?.seqAt) });
      }
      out.set(f.file, list);
    }
    return out;
  }, [vcfData, vcfFiles, tx, vcfTxSeq, currentChrom]);
  useEffect(() => {
    if (!vcfSel) return;
    const on = (e: KeyboardEvent) => { if (e.key === 'Escape' && !vcfCartoon) setVcfSel(null); };
    window.addEventListener('keydown', on);
    return () => window.removeEventListener('keydown', on);
  }, [vcfSel, vcfCartoon]);
  /**
   * an allele's frequency from the gnomAD API when its file gives none (null: not in gnomAD; undefined: not read, or
   * not known: an indel that could not be left-aligned is never said absent, gnomAD may hold it elsewhere in its repeat)
   */
  const gnomadOfKey = (g: { key: string; exact: boolean }): GnomadFreq | null | undefined => { const f = gnomadApi.get(g.key); return f === null && !g.exact ? undefined : f; };
  const apiFreqOf = (it: VcfItem): GnomadFreq | null | undefined => (it.freq != null ? undefined : gnomadOfKey(it.g));
  /** the allele open in the panel as gnomAD names it */
  const vcfSelGnomad = vcfSel ? gnomadKeyOf(currentChrom, vcfSel.rec, vcfSel.a, vcfTxSeq?.seqAt) : null;
  const freqOfItem = (it: VcfItem): number | null => it.freq ?? apiFreqOf(it)?.af ?? null;
  // ---- CADD: the file's score (VEP's CADD_PHRED, the INFO's CADD…), else CADD 1.7's from UCSC (cadd.ts) ----
  const [caddApi, setCaddApi] = useState<Map<string, number | null>>(() => new Map());
  const caddAllowed = !!ds.getCaddScores && (build === 'GRCh38' || build === 'GRCh37');
  const fileCaddMemo = useRef(new WeakMap<VcfRecord, Map<number, number | null>>());
  /** the CADD PHRED a VCF gives an allele, else null */
  const fileCaddOf = (it: VcfItem): number | null => {
    let m = fileCaddMemo.current.get(it.rec);
    if (!m) fileCaddMemo.current.set(it.rec, m = new Map());
    if (!m.has(it.a)) m.set(it.a, scoresOf(it.rec, it.al, it.cons.source === 'file' ? it.cons : null, it.h, it.a).scores.find(s => s.name === 'CADD')?.value ?? null);
    return m.get(it.a)!;
  };
  /** an allele's CADD PHRED and where it comes from: the file, CADD 1.7 (UCSC), or none known (yet) */
  const caddOfItem = (it: VcfItem): { value: number; source: 'file' | 'api' } | null => {
    const f = fileCaddOf(it);
    if (f != null) return { value: f, source: 'file' };
    const a = caddApi.get(alleleKey(currentChrom, it.rec.pos, it.rec.ref, it.rec.alts[it.a - 1] ?? ''));
    return a != null ? { value: a, source: 'api' } : null;
  };
  // the alleles in view without a CADD score in their file, and the known variants naming their bases: CADD 1.7 asked
  useEffect(() => {
    if (!caddAllowed) return;
    const want: { pos: number; ref: string; alt: string }[] = [], seen = new Set<string>();
    const ask = (pos: number, ref: string, alt: string) => {
      if (!/^[ACGT]+$/i.test(alt) || !/^[ACGT]+$/i.test(ref)) return;
      const k = alleleKey(currentChrom, pos, ref, alt);
      if (caddApi.has(k) || seen.has(k)) return;
      seen.add(k); want.push({ pos, ref, alt });
    };
    for (const list of vcfItems.values()) for (const it of list) {
      if (it.span[1] < viewStart - 1000 || it.span[0] > viewEnd + 1000 || fileCaddOf(it) != null) continue;
      ask(it.rec.pos, it.rec.ref, it.rec.alts[it.a - 1] ?? '');
    }
    for (const v of primaryKnownHere) if (v.vcf) ask(v.vcf.pos, v.vcf.ref, v.vcf.alt);
    // the variant opened in the panel (a ClinVar variant naming its allele too): its score beside the others
    if (vcfSel && (!vcfSel.clinvar || vcfSel.clinvar.vcf)) ask(vcfSel.rec.pos, vcfSel.rec.ref, vcfSel.rec.alts[vcfSel.a - 1] ?? '');
    if (!want.length) return;
    const ctl = new AbortController();
    const timer = window.setTimeout(() => {
      ds.getCaddScores!(currentChrom, want, { signal: ctl.signal })
        .then(m => setCaddApi(prev => { const n = new Map(prev); for (const [k, v] of m) n.set(k, v); return n; }))
        .catch(() => { /* offline or refused: the file's scores alone */ });
    }, 600);
    return () => { window.clearTimeout(timer); ctl.abort(); };
  }, [vcfItems, caddAllowed, viewStart, viewEnd, primaryKnownHere, vcfProtein, vcfSel]); // eslint-disable-line react-hooks/exhaustive-deps
  // the alleles in view (on the protein: of the transcript) whose file gives no frequency, looked up in gnomAD
  useEffect(() => {
    if (!vcfGnomadApi || !gnomadAllowed) return;
    const want: { pos: number; ref: string; alt: string }[] = [], seen = new Set<string>();
    for (const list of vcfItems.values()) for (const it of list) {
      if (it.freq != null || it.span[1] < viewStart - 1000 || it.span[0] > viewEnd + 1000) continue;
      const alt = it.rec.alts[it.a - 1] ?? '';
      if (!/^[ACGTN]+$/i.test(alt) || !/^[ACGTN]+$/i.test(it.rec.ref)) continue;
      // asked as gnomAD names it (an indel left-aligned)
      const { key: k, pos, ref, alt: galt } = it.g;
      if (gnomadApi.has(k) || seen.has(k)) continue;
      seen.add(k); want.push({ pos, ref, alt: galt });
    }
    if (!want.length) return;
    const ctl = new AbortController();
    const merge = (m: Map<string, GnomadFreq | null>) => setGnomadApi(prev => { const n = new Map(prev); for (const [k, f] of m) n.set(k, f); return n; });
    const timer = window.setTimeout(() => {
      setGnomadStatus({ done: 0, total: 0 });
      ds.getGnomadFrequencies!(currentChrom, want, { signal: ctl.signal, onPartial: (done, total, found) => { merge(found); setGnomadStatus({ done, total }); } })
        .then(m => { merge(m); setGnomadStatus(null); })
        .catch(e => { if (e?.name !== 'AbortError') setGnomadStatus({ done: 0, total: 0, error: errText(e) }); });
    }, 700);
    return () => { window.clearTimeout(timer); ctl.abort(); };
  }, [vcfItems, vcfGnomadApi, gnomadAllowed, viewStart, viewEnd, vcfProtein]); // eslint-disable-line react-hooks/exhaustive-deps
  // the known variants naming their bases on this chromosome (typed, created on the reference): their gnomAD frequency,
  // asked once each as soon as they are known (for the variant panel and their tooltips)
  useEffect(() => {
    if (!gnomadAllowed) return;
    const want: { pos: number; ref: string; alt: string }[] = [], seen = new Set<string>();
    for (const v of primaryKnownHere) {
      if (!v.vcf || !/^[ACGTN]+$/i.test(v.vcf.ref) || !/^[ACGTN]+$/i.test(v.vcf.alt)) continue;
      const k = alleleKey(currentChrom, v.vcf.pos, v.vcf.ref, v.vcf.alt);
      if (gnomadApi.has(k) || seen.has(k)) continue;
      seen.add(k); want.push(v.vcf);
    }
    if (!want.length) return;
    const ctl = new AbortController();
    ds.getGnomadFrequencies!(currentChrom, want, { signal: ctl.signal })
      .then(m => setGnomadApi(prev => { const n = new Map(prev); for (const [k, f] of m) n.set(k, f); return n; }))
      .catch(e => { if (e?.name !== 'AbortError') console.warn('[sashimi] gnomAD of the known variants:', e?.message || e); });
    return () => ctl.abort();
  }, [primaryKnownHere, gnomadAllowed, currentChrom]); // eslint-disable-line react-hooks/exhaustive-deps
  /** alleles in view by consequence class (the filter's counts) */
  const vcfCounts = useMemo(() => {
    const n: Partial<Record<ConsCat, number>> = {};
    for (const list of vcfItems.values()) for (const it of list) if (it.span[1] >= viewStart && it.span[0] <= viewEnd) n[it.cons.cat] = (n[it.cons.cat] ?? 0) + 1;
    return n;
  }, [vcfItems, vcfProtein, viewStart, viewEnd]);
  // the panel of a variant whose file was removed, or of another chromosome, closes
  useEffect(() => { if (vcfSel && !vcfSel.clinvar && !vcfSel.known && !vcfKeys.includes(vcfKeyOf(vcfSel.file, vcfSel.sampleIdx != null ? vcfSel.header.samples[vcfSel.sampleIdx] : ''))) setVcfSel(null); }, [vcfKeys]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => { if (vcfSel && ((!vcfSel.clinvar && !vcfSel.known && !vcfFiles.some(f => f.file === vcfSel.file)) || !sameChromName(canonicalContig(vcfSel.rec.chrom), currentChrom))) setVcfSel(null); }, [vcfFiles, currentChrom]); // eslint-disable-line react-hooks/exhaustive-deps

  /** each track's rows: entities (folded) or transcripts (unfolded) packed left to right with room for their names */
  /**
   * The annotation file whose track and the gene model make one panel: the file the model comes from (its track shown),
   * or, with no model (a region without a gene), the first track shown. The model is drawn on the panel's first row,
   * the file's other entities under it; the separate gene row and its neighbours are not drawn.
   */
  const mergedFile = useMemo(() => {
    const shown = annFiles.filter(f => !hiddenAnnTracks.includes(f));
    if (tx?.sourceFile) return shown.includes(tx.sourceFile) ? tx.sourceFile : null;
    return !tx && transcriptMissing ? shown[0] ?? null : null;
  }, [annFiles, hiddenAnnTracks, tx, transcriptMissing]);
  /** the queried gene's entity in the merged file: drawn as the model, its sub-entities on the model's line */
  const isQueryItem = (it: TrackItem) => !!tx && (it.name === tx.geneName || it.txs.some(t => t.id === tx.transcriptId));
  const annLayout = useMemo(() => {
    const plotRight = PLOT_LEFT + plotWidth;
    const out = new Map<string, { rows: AnnUnit[][]; total: number; dropped: number; query?: TrackItem }>();
    for (const f of annFiles) {
      const td = annData?.chrom === currentChrom ? annData.tracks.find(t => t.file === f) : undefined;
      const expanded = expandedAnnTracks.includes(f);
      const units: AnnUnit[] = [];
      let total = 0, query: TrackItem | undefined;
      for (const it of td?.items ?? []) {
        if (it.end <= viewStart || it.start >= viewEnd) continue;
        total++;
        // the model's own gene is the merged panel's first row, not one of its entity rows (DNA only: it stays among them)
        if (f === mergedFile && !dnaOnly && isQueryItem(it)) { query ??= it; continue; }
        if (expanded && it.txs.length > 1) {
          it.txs.forEach((t, i) => units.push({ item: it, tx: i, start: t.exons[0][0], end: t.exons[t.exons.length - 1][1], blocks: t.exons, cdsStart: t.cdsStart, cdsEnd: t.cdsEnd, label: `${it.name} · ${t.name}` }));
        } else {
          const t = it.txs[it.shown] ?? it.txs[0];
          units.push({ item: it, tx: null, start: it.start, end: it.end, blocks: it.txs.length > 1 ? mergeBlocks(it.txs.flatMap(x => x.exons)) : t?.exons ?? [[it.start, it.end]], cdsStart: t?.cdsStart ?? null, cdsEnd: t?.cdsEnd ?? null, label: it.name });
        }
      }
      const maxRows = expanded ? ANN_MAX_ROWS_EXPANDED : ANN_MAX_ROWS;
      const rows: { items: AnnUnit[]; spans: [number, number][] }[] = [];
      let dropped = 0;
      for (const u of units) {
        const a = scale.x(u.start), b = scale.x(u.end);
        const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
        const lw = Math.min(u.label.length, 40) * 5.6 + 10;
        // the name beside the entity (its blocks stay visible), inside it only when neither side has room
        const span: [number, number] = right + 4 + lw <= plotRight ? [left - 2, right + lw + 6] : left - lw - 4 >= PLOT_LEFT ? [left - lw - 6, right + 2] : [left - 2, right + 2];
        let row = rows.find(r => r.spans.every(([s0, e0]) => span[1] < s0 || span[0] > e0));
        if (!row) { if (rows.length >= maxRows) { dropped++; continue; } row = { items: [], spans: [] }; rows.push(row); }
        row.items.push(u); row.spans.push(span);
      }
      out.set(f, { rows: rows.map(r => r.items), total, dropped, query });
    }
    return out;
  }, [annFiles, annData, currentChrom, viewStart, viewEnd, expandedAnnTracks, scale, plotWidth, mergedFile, dnaOnly, tx]); // eslint-disable-line react-hooks/exhaustive-deps
  const annPanelH = (f: string) => {
    if (hiddenAnnTracks.includes(f) || f === mergedFile) return 0;
    const L = annLayout.get(f);
    return ANN_HEAD_H + Math.max(1, L?.rows.length ?? 0) * ANN_ROW_H + (L?.dropped ? 12 : 0) + 4;
  };
  /** the merged panel: the file's header, the model's row (or a line saying there is none), the file's other entities */
  const mergedL = mergedFile ? annLayout.get(mergedFile) : undefined;
  const mergedModelH = !mergedFile ? 0 : tx && !dnaOnly ? TRANSCRIPT_H : !tx ? 18 : 0;
  const transcriptPanelH = mergedFile
    ? ANN_HEAD_H + mergedModelH + Math.max(mergedModelH ? 0 : 1, mergedL?.rows.length ?? 0) * ANN_ROW_H + (mergedL?.dropped ? 12 : 0) + 4
    : transcriptHeadH + neighbourRows.length * NEIGHBOUR_ROW_H;

  /**
   * Which gene model a junction belongs to. The queried gene is tried first; when it does not
   * annotate both ends, the neighbouring genes are tried and the best match wins (canonical >
   * exon skipping > one annotated site > novel). Junctions of a neighbour are then labelled and
   * framed with that gene's model, and their canonical ones stop being reported as "novel".
   */
  const junctionContext = useCallback((j: JunctionArc): { model: TxModel | null; info: JunctionInfo; foreign: NeighbourModel | null } => {
    const score = (i: JunctionInfo) => i.cls === 'canonical' ? 3 : i.cls === 'exon_skipping' ? 2 : i.cls === 'novel' ? 0 : 1;
    const main = classifyJunction(j, tx);
    let best = { model: tx, info: main, foreign: null as NeighbourModel | null, score: score(main) };
    if (best.score < 3) {
      for (const m of neighbours?.models || []) {
        if (m.end <= j.start || m.start >= j.end) continue;
        const info = classifyJunction(j, m);
        const sc = score(info);
        if (sc > best.score) best = { model: m, info: { ...info, label: `${m.geneName} · ${info.label}` }, foreign: m, score: sc };
      }
    }
    return { model: best.model, info: best.info, foreign: best.foreign };
  }, [tx, neighbours]);

  /**
   * Genes at the far end of the junctions that leave the queried gene, by position ("chrom:pos", 0-based: the first
   * base of the exon reached, or the last one of the exon left), looked up once each; an empty list is no gene there.
   */
  const [farGenes, setFarGenes] = useState<Map<string, NeighbourModel[]>>(() => new Map());
  const farPending = useRef(new Set<string>());
  /**
   * A junction with one end inside the queried gene (its displayed model) and the other outside: a read-through or
   * fusion transcript joining the gene to a neighbour (a deletion, a tandem duplication), or an unannotated first or last
   * exon. Its share of the reads at the gene's exon end is tiny next to the canonical junction, so it is shown from its
   * read count (Min reads) rather than its usage share, in its own colour. Null for a junction of the gene (both ends
   * inside, or annotated in another transcript of it) and for the own junctions of an overlapping neighbour gene.
   */
  const longRangeOf = useCallback((j: JunctionArc) => {
    if (!tx) return null;
    const startIn = j.start > tx.start && j.start <= tx.end, endIn = j.end >= tx.start && j.end < tx.end;
    if (startIn === endIn || altJunctionIndex.has(junctionKey(j))) return null;
    const ctx = junctionContext(j);
    if (ctx.foreign && (ctx.info.cls === 'canonical' || ctx.info.cls === 'exon_skipping')) return null;
    const farAtStart = !startIn;
    const farPos = farAtStart ? j.start - 1 : j.end;
    const nearInfo = classifyJunction(j, tx);
    const nearExon = farAtStart ? nearInfo.rightExon : nearInfo.leftExon;
    const genes = farGenes.get(`${currentChrom}:${farPos}`);
    // the partner: a gene whose exon boundary the junction reaches, else any gene covering the far end
    let partner: NeighbourModel | null = null, partnerExon: number | null = null;
    for (const m of genes ?? []) {
      const info = classifyJunction(j, m);
      const ex = farAtStart ? info.leftExon : info.rightExon;
      if (ex != null && partnerExon == null) { partner = m; partnerExon = ex; }
      else if (!partner) partner = m;
    }
    return { farAtStart, farPos, nearExon, partner, partnerExon, known: genes != null };
  }, [tx, altJunctionIndex, junctionContext, farGenes, currentChrom]);
  /**
   * The two partners of a long-range junction in transcription order, as fusionFrame takes them (the 5′ one's donor, the
   * 3′ one's acceptor): on one strand, both ends on their gene's exon boundaries. Null otherwise.
   */
  const longRangeEnds = useCallback((j: JunctionArc, lr: NonNullable<ReturnType<typeof longRangeOf>>): { five: FusionEnd; three: FusionEnd } | null => {
    if (!tx || !lr.partner || lr.partner.strand !== tx.strand || lr.partnerExon == null || lr.nearExon == null || lr.partner.geneName === tx.geneName) return null;
    const left: TxModel = lr.farAtStart ? lr.partner : tx, right: TxModel = lr.farAtStart ? tx : lr.partner;
    return tx.strand > 0 ? { five: { model: left, pos: j.start }, three: { model: right, pos: j.end } } : { five: { model: right, pos: j.end }, three: { model: left, pos: j.start } };
  }, [tx]);
  /** The long-range junction of an arc in words: the two genes in transcription order (5′ partner first), with their exons. */
  const longRangeLabel = useCallback((j: JunctionArc, lr: NonNullable<ReturnType<typeof longRangeOf>>): string => {
    const me = `${tx?.geneName ?? 'the gene'}${lr.nearExon != null ? ` exon ${lr.nearExon}` : ' (unannotated site)'}`;
    const farWhere = `${currentChrom}:${(lr.farPos + 1).toLocaleString('en-US')}`;
    const other = lr.partner
      ? `${lr.partner.geneName}${lr.partnerExon != null ? ` exon ${lr.partnerExon}` : ' (inside the gene, off its exon boundaries)'}`
      : lr.known ? `no annotated gene (${farWhere})` : `${farWhere} (looking up the gene there…)`;
    const [left, right] = lr.farAtStart ? [other, me] : [me, other];
    const plus = (tx?.strand ?? 1) > 0;
    const strand = lr.partner && tx ? (lr.partner.strand === tx.strand ? 'same strand' : 'opposite strand: not a sense read-through') : '';
    return `long-range junction, leaves ${tx?.geneName ?? 'the gene'}: ${plus ? `${left} → ${right}` : `${right} → ${left}`}` +
      `${strand ? ` (${strand})` : ''} · read-through or fusion transcript?` +
      `\nshown from its read count (Min reads), whatever its share of the reads at the exon end (Min usage)`;
  }, [tx, currentChrom]);

  /**
   * A structural arc of an RNA track (split reads, clipped reads placed by realignment) read as a fusion junction. Each
   * end is drawn on the nearest exon boundary within FUSION_SNAP_BP (the evidence rounds breakpoints to 5 bp, and the
   * bases the two partners share at a junction let the aligner place it a few bases either way) of the queried gene, a
   * gene of the view or a gene looked up at the far end, and named after it. The partner whose end is a splice donor
   * comes first (5′). A deletion-type arc is kept only when it joins two genes (or leaves the gene for no gene): inside
   * one gene it is splicing, which the junction arcs already show. Arcs under FUSION_MIN_BP (library artefacts) and
   * those with no end on an exon boundary are left out too. Null when it is left out.
   */
  const fusionOf = useCallback((j: SvArc, kind: 'split' | 'duplication' | 'inversion') => {
    const models: TxModel[] = [...(tx ? [tx] : []), ...(neighbours?.chrom === currentChrom ? neighbours.models : [])];
    for (const p of [j.start, j.end]) for (const m of farGenes.get(`${currentChrom}:${p}`) ?? []) if (!models.some(x => x.geneName === m.geneName)) models.push(m);
    const a = fusionEndAt(j.start, models), b = fusionEndAt(j.end, models);
    if (kind === 'split' && a.gene === b.gene) return null;
    // a fusion junction joins parts far apart, and at least one of its ends is a splice site of the model
    if (Math.abs(b.pos - a.pos) < FUSION_MIN_BP || !(a.snapped || b.snapped)) return null;
    const known = (p: number) => (p >= viewStart && p < viewEnd) || farGenes.has(`${currentChrom}:${p}`);
    const name = (e: FusionEndAt) => e.gene
      ? `${e.gene}${e.exon != null ? ` exon ${e.exon}` : ' (off its exons)'}`
      : `${currentChrom}:${(e.pos + 1).toLocaleString('en-US')}${known(e.pos) ? ' (no gene)' : ''}`;
    const rightFirst = b.role === 'donor' || a.role === 'acceptor';
    const [first, second] = rightFirst ? [b, a] : [a, b];
    const what = kind === 'inversion' ? 'inversion junction: a fusion transcript across an inversion (the read continues on the other strand)'
      : kind === 'duplication' ? (a.gene && a.gene === b.gene ? 'duplication-type junction (the read goes back): a back-splice (circular RNA) or a tandem duplication' : 'duplication-type junction (the read goes back): a fusion transcript')
      : 'deletion-type junction joining two genes: a read-through or fusion transcript';
    // the reading frame across the junction, from the two partners' coding sequences: a donor of one gene to an acceptor
    // of another (fusionFrame.ts)
    const frame = first.role === 'donor' && second.role === 'acceptor' && first.model && second.model && first.gene !== second.gene
      ? fusionFrame({ model: first.model, pos: first.pos }, { model: second.model, pos: second.pos }) : null;
    return { start: Math.min(a.pos, b.pos), end: Math.max(a.pos, b.pos), label: `${name(first)} → ${name(second)}`, what, ends: [a, b] as const,
      oriented: first.role === 'donor' || second.role === 'acceptor', frame,
      five: frame ? { model: first.model!, pos: first.pos } : null, three: frame ? { model: second.model!, pos: second.pos } : null };
  }, [tx, neighbours, farGenes, currentChrom, viewStart, viewEnd]);
  /**
   * Split reads of an RNA track continuing on another chromosome, read as a fusion junction (a translocation): the end
   * here snapped on the genes of the view, the far end (where most of the reads continue) on the genes looked up there,
   * and named as fusionOf names them, the partner whose end is a donor first. Null without the far position (a page
   * exported before it was kept).
   */
  const transOf = useCallback((e: ElsewhereLink) => {
    if (e.kind !== 'split' || e.farPos == null) return null;
    const here: TxModel[] = [...(tx ? [tx] : []), ...(neighbours?.chrom === currentChrom ? neighbours.models : [])];
    const there = farGenes.get(`${e.chrom}:${e.farPos}`);
    const a = fusionEndAt(e.pos, here), b = fusionEndAt(e.farPos, there ?? []);
    const where = (x: FusionEndAt, chrom: string) => `${chrom}:${(x.pos + 1).toLocaleString('en-US')}`;
    const nameA = a.gene ? `${a.gene}${a.exon != null ? ` exon ${a.exon}` : ' (off its exons)'}` : `${where(a, currentChrom)} (no gene)`;
    const nameB = b.gene ? `${b.gene}${b.exon != null ? ` exon ${b.exon}` : ' (off its exons)'}` : there ? `${where(b, e.chrom)} (no gene)` : `${where(b, e.chrom)} (looking up the gene there…)`;
    const farFirst = b.role === 'donor' || a.role === 'acceptor';
    const [first, second] = farFirst ? [b, a] : [a, b];
    const frame = first.role === 'donor' && second.role === 'acceptor' && first.model && second.model && first.gene !== second.gene
      ? fusionFrame({ model: first.model, pos: first.pos }, { model: second.model, pos: second.pos }) : null;
    return {
      label: farFirst ? `${nameB} (${e.chrom}) → ${nameA}` : `${nameA} → ${nameB} (${e.chrom})`,
      partner: b.gene || null, partnerChrom: e.chrom, here: a, far: b, oriented: first.role === 'donor' || second.role === 'acceptor', frame,
      five: frame ? { model: first.model!, pos: first.pos } : null, three: frame ? { model: second.model!, pos: second.pos } : null,
    };
  }, [tx, neighbours, farGenes, currentChrom]);

  // ---- Coverage loading (with margin, stale-response protection) ----
  const viewRef = useRef<{ chrom: string; start: number; end: number; minMapq: number; secondary: boolean; minLen: number; strands?: boolean }>({ chrom: currentChrom, start: viewStart, end: viewEnd, minMapq, secondary: showSecondary, minLen: minReadLength ?? 0 });
  viewRef.current = { chrom: currentChrom, start: viewStart, end: viewEnd, minMapq, secondary: showSecondary, minLen: minReadLength ?? 0 };
  const reqSeq = useRef<Map<number, number>>(new Map());
  /**
   * The request in flight per sample. A pan that moves on supersedes it: dropping the answer is not enough,
   * because the decoding it started keeps the thread for as long as the window is deep. It is aborted instead.
   */
  const covAbort = useRef<Map<number, AbortController>>(new Map());
  const readsAbort = useRef<Map<number, AbortController>>(new Map());
  const isAbort = (err: unknown) => (err as { name?: string })?.name === 'AbortError';

  // ---- The other build's coordinates (liftover): the pieces of a window three times the view's, fetched again when
  // the view leaves it ----
  const [lift, setLift] = useState<{ to: string; chrom: string; start: number; end: number; segs: LiftSegment[] } | null>(null);
  const [liftStatus, setLiftStatus] = useState<{ loading: boolean; error?: string }>({ loading: false });
  const [liftCopied, setLiftCopied] = useState(false);
  useEffect(() => {
    if (!liftover) { setLift(null); setLiftStatus({ loading: false }); return; }
    if (lift && lift.to === liftover.to && lift.chrom === currentChrom && lift.start <= viewStart + 1 && lift.end >= viewEnd) return;
    const ctl = new AbortController();
    const span = viewEnd - viewStart, start = Math.max(1, viewStart + 1 - span), end = viewEnd + span;
    const timer = setTimeout(() => {
      setLiftStatus({ loading: true });
      liftover.segments(currentChrom, start, end, ctl.signal)
        .then(segs => { setLift({ to: liftover.to, chrom: currentChrom, start, end, segs }); setLiftStatus({ loading: false }); })
        .catch(e => { if (!isAbort(e)) setLiftStatus({ loading: false, error: errText(e) }); });
    }, 300);
    return () => { clearTimeout(timer); ctl.abort(); };
  }, [liftover, currentChrom, viewStart, viewEnd]); // eslint-disable-line react-hooks/exhaustive-deps
  /** the pieces for the view, when they are the current build's and chromosome's */
  const liftHere = liftover && lift && lift.to === liftover.to && lift.chrom === currentChrom ? lift.segs : null;
  /** The known repeat loci (STRchive) of the view, in the view's build: their stretch, 0-based half-open. */
  const strHere = useMemo(() => {
    const out: { entry: StrLocus; start: number; end: number }[] = [];
    if (!human) return out;
    for (const entry of STR_LOCI) {
      if (chromKeyOf(entry.chrom) !== chromKeyOf(currentChrom)) continue;
      const [start, end] = build === 'GRCh37' ? entry.hg19 : entry.hg38;
      if (end > viewStart && start < viewEnd) out.push({ entry, start, end });
    }
    return out;
  }, [currentChrom, viewStart, viewEnd, build, human]);
  /**
   * The sequence strip's bases: those the axis displays (displayedSegments: the exons, with the introns equal or
   * removed; the whole view on the genome), over the view and as much again on each side, fetched once the view is
   * narrow enough to draw them. Its width is the axis's, so an intron counts for what it is drawn, not for its length.
   */
  const seqSpan = axis.toV(viewEnd) - axis.toV(viewStart);
  const seqWanted = seqSpan <= SEQ_MAX_BP;
  /** the displayed runs of the view, widened on each side by so many bases of the axis */
  const seqRuns = (by: number) => displayedSegments(axis, Math.max(0, Math.floor(axis.fromV(axis.toV(viewStart) - by))), Math.ceil(axis.fromV(axis.toV(viewEnd) + by)));
  useEffect(() => {
    // with 3 bases on each side: the codon at an edge may end on the next exon
    if (!seqWanted || (seqRef && seqRef.chrom === currentChrom && holdsRuns(seqRef, seqRuns(axis.segments ? 3 : 0)))) return;
    const runs = joinRuns(seqRuns(seqSpan), SEQ_JOIN_BP), view = seqRuns(0);
    if (!view.length) return;
    let live = true;
    const chrom = currentChrom;
    const timer = setTimeout(() => {
      void Promise.all(runs.map(([a, b]) => ds.getReference(chrom, a, b).then(seq => (seq && !/^N*$/.test(seq) ? { start: a, seq } : null), () => null))).then(got => {
        if (!live) return;
        const ref = sparseRef(got.filter((p): p is { start: number; seq: string } => !!p));
        if (ref) setSeqRef({ chrom, ...ref });
        setSeqMiss(!ref || !holdsRuns(ref, view));
      });
    }, 120);
    return () => { live = false; clearTimeout(timer); };
  }, [seqWanted, currentChrom, viewStart, viewEnd, ds, axis]); // eslint-disable-line react-hooks/exhaustive-deps

  /**
   * Opens the repeat inspector on a known locus (its motifs) or on a stretch picked by hand (the motif of its reference).
   * The reference around it comes from the source (a FASTA, the network), else from the reads' answer (an exported page).
   */
  const openRepeat = useCallback(async (where: { start: number; end: number }, entry?: StrLocus) => {
    const pad = 2000, a = Math.max(0, where.start - pad), b = where.end + pad;
    if (!entry) setRepeatSel(p => p && { ...p, busy: true, error: undefined });
    try {
      let ref: { start: number; seq: string } | null = null;
      const s = await ds.getReference(currentChrom, a, b).catch(() => null);
      if (s && !/^N*$/.test(s)) ref = { start: a, seq: s };
      if (!ref) {
        const sid = tracksRef.current.find(t => t.sampleId > 0 && !t.gtex)?.sampleId;
        if (sid) ref = (await ds.getReads(sid, currentChrom, where.start - REPEAT_FLANK - 50, where.end + REPEAT_FLANK + 50, 0, 50, 'reads', 0, 1, {}).catch(() => null))?.reference ?? null;
      }
      if (!ref) throw new Error('no reference sequence for this stretch (add the FASTA, or check the network)');
      let motif: string | undefined;
      if (!entry) {
        const sel = ref.seq.slice(Math.max(0, where.start - ref.start), Math.max(0, where.end - ref.start));
        const m = detectMotif(sel);
        if (!m) throw new Error('no tandem repeat in the selection: select the repeat itself');
        motif = m.motif;
      }
      const locus = makeLocus(ref.seq, ref.start, currentChrom, where, entry, motif);
      if (!locus) throw new Error(entry ? `the ${entry.gene} repeat was not found in the reference here (another build?)` : 'the repeat is too close to the end of the known reference to take its flanks');
      setInspect(locus);
      setRepeatSel(null);
    } catch (e: any) {
      if (entry) setRepeatSel({ start: where.start, end: where.end, error: e?.message ?? String(e) });
      else setRepeatSel(p => p && { ...p, busy: false, error: e?.message ?? String(e) });
    }
  }, [ds, currentChrom]);
  /** a 0-based position in the other build, as text (its chromosome when it lands on another one), or null */
  const liftedText = useCallback((pos0: number, withChrom = false) => {
    if (!liftHere) return null;
    const p = liftPos(liftHere, pos0 + 1);
    if (!p) return null;
    return `${withChrom || p.chrom.replace(/^chr/i, '') !== currentChrom.replace(/^chr/i, '') ? `${p.chrom}:` : ''}${p.pos.toLocaleString('en-US')}`;
  }, [liftHere, currentChrom]);

  const fetchWindowFor = (v: { chrom: string; start: number; end: number; minMapq: number; secondary?: boolean; minLen?: number }): FetchWindow => {
    const span = v.end - v.start;
    const margin = Math.min(span, Math.max(0, Math.floor((MAX_FETCH_BP - span) / 2)));
    return { chrom: v.chrom, start: Math.max(0, v.start - margin), end: v.end + margin, minMapq: v.minMapq, secondary: !!v.secondary, minLen: v.minLen ?? 0 };
  };
  /** counts split by strand answer a request without the split, not the reverse */
  const covers = (f: FetchWindow | undefined, v: { chrom: string; start: number; end: number; minMapq: number; secondary?: boolean; minLen?: number; strands?: boolean }) =>
    !!f && f.chrom === v.chrom && f.minMapq === v.minMapq && !!f.secondary === !!v.secondary && (f.minLen ?? 0) === (v.minLen ?? 0) && (!v.strands || !!f.strands) && f.start <= v.start && f.end >= v.end;

  const onLibraryEvidenceRef = useRef(onLibraryEvidence);
  onLibraryEvidenceRef.current = onLibraryEvidence;
  /** DNA samples: no splicing, so no arcs, pills, usage or retention on their tracks. */
  const isDnaSample = useCallback((sid: number) => sampleTypes?.[sid] === 'dna', [sampleTypes]);
  const kindOf = useCallback((sid: number): TrackKind => (isDnaSample(sid) ? 'dna' : 'rna'), [isDnaSample]);
  /** a sample's Min VAF as a fraction, and the least reads of its collapsed groups: its kind's */
  const minVafOf = useCallback((sid: number) => Math.min(1, Math.max(0, minVafPct[kindOf(sid)] / 100)), [minVafPct, kindOf]);
  const minGroupReadsOf = useCallback((sid: number) => (isDnaSample(sid) ? dnaMinReads.n : minJunctionCount), [isDnaSample, dnaMinReads.n, minJunctionCount]);
  /**
   * Structural evidence is asked for with the coverage of every sample not known to be RNA. A sample whose type is still
   * unknown (no aligner in the header) is often recognised as DNA only from the reads of that first coverage: asked for
   * DNA only, the evidence then needed a second request, and the source, which cannot add it to counts made without it,
   * read the whole window again. An RNA sample asks for the evidence of an RNA library: split reads and clipped reads
   * placed by realignment only (its fusion junctions), not the pairs, which introns make look discordant.
   */
  const wantsStructuralRef = useRef((sid: number): true | 'rna' => (sampleTypes?.[sid] === 'rna' ? 'rna' : true));
  wantsStructuralRef.current = (sid: number) => (sampleTypes?.[sid] === 'rna' ? 'rna' : true);
  /**
   * A gene being opened: as soon as the lookup knows where it is (UCSC's search answered), each shown sample's
   * alignments over the gene's default view are read ahead (warmCoverage), while the transcript models are still on
   * their way; the coverage request made once they are there then finds the view counted. With the counts this view
   * will ask for (MAPQ aside, applied when counting is sliced): structural evidence, strands, secondary, read length.
   */
  const readAheadRef = useRef<(l: { chrom: string; start: number; end: number }) => void>(() => {});
  readAheadRef.current = (l: { chrom: string; start: number; end: number }) => {
    if (!ds.warmCoverage || !(l.end > l.start)) return;
    const [s, e] = linearDefault(l.start, l.end);
    for (const t of tracksRef.current) {
      if (t.sampleId <= 0 || t.gtex || t.group) continue;
      void ds.warmCoverage(t.sampleId, l.chrom, Math.max(0, s), e, { structural: svHints && wantsStructuralRef.current(t.sampleId), secondary: showSecondary, strands: wantsStrandsRef.current(t.sampleId), minReadLength: minReadLength || undefined });
    }
  };
  const isDnaTrack = useCallback((t: TrackData) => !t.gtex && (t.group ? t.group.dna : isDnaSample(t.sampleId)), [isDnaSample]);
  // the genes at the far end of the long-range junctions shown (at most 20 lookups at a time; cached by the source)
  useEffect(() => {
    if (!tx) return;
    const want: number[] = [];
    // the far ends of split reads continuing on another chromosome (translocation partners), "chrom:pos"
    const wantFar: string[] = [];
    for (const t of tracks) {
      if (t.gtex || isDnaTrack(t)) continue;
      for (const j of t.junctions) {
        if (j.count < minJunctionCount) continue;
        const lr = longRangeOf(j);
        const k = lr && `${currentChrom}:${lr.farPos}`;
        if (lr && !lr.known && !farPending.current.has(k!) && !want.includes(lr.farPos)) want.push(lr.farPos);
      }
      if (svHints && t.structural) for (const e of t.structural.elsewhere) {
        if (e.kind !== 'split' || e.farPos == null || e.count < minJunctionCount || e.pos < viewStart || e.pos > viewEnd) continue;
        const k = `${e.chrom}:${e.farPos}`;
        if (!farGenes.has(k) && !farPending.current.has(k) && !wantFar.includes(k)) wantFar.push(k);
      }
      // the ends of an RNA track's structural arcs outside the genes of the view (fusion partners)
      if (svHints && t.structural) for (const j of [...deletionSplits(t.structural), ...(t.structural.duplications ?? []), ...(t.structural.inversions ?? [])]) {
        if (j.count < minJunctionCount) continue;
        for (const p of [j.start, j.end]) {
          const k = `${currentChrom}:${p}`;
          if ((p >= viewStart && p < viewEnd) || farGenes.has(k) || farPending.current.has(k) || want.includes(p)) continue;
          want.push(p);
        }
      }
    }
    const jobs = [...want.map(pos => ({ chrom: currentChrom, pos })), ...wantFar.map(k => { const i = k.lastIndexOf(':'); return { chrom: k.slice(0, i), pos: +k.slice(i + 1) }; })];
    for (const { chrom, pos } of jobs.slice(0, 20)) {
      const k = `${chrom}:${pos}`;
      farPending.current.add(k);
      ds.getRegionGenes(chrom, Math.max(1, pos + 1 - FUSION_SNAP_BP), pos + 1 + FUSION_SNAP_BP, currentGeneName)
        .then(list => list.map(g => toNeighbourModel(g, chrom)), () => [])
        .then(models => { farPending.current.delete(k); setFarGenes(prev => new Map(prev).set(k, models)); });
    }
  }, [tracks, tx, minJunctionCount, currentChrom, currentGeneName, isDnaTrack, longRangeOf, svHints, viewStart, viewEnd]); // eslint-disable-line react-hooks/exhaustive-deps
  const loadCoverage = useCallback(async (sid: number, sname: string) => {
    const view = { ...viewRef.current, strands: wantsStrandsRef.current(sid) };
    const win: FetchWindow = { ...fetchWindowFor(view), strands: view.strands };
    const seq = (reqSeq.current.get(sid) || 0) + 1;
    reqSeq.current.set(sid, seq);
    covAbort.current.get(sid)?.abort();
    const ctl = new AbortController();
    covAbort.current.set(sid, ctl);
    setTracks(prev => {
      const existing = prev.find(t => t.sampleId === sid);
      if (existing) return prev.map(t => t.sampleId === sid ? { ...t, loading: true, error: undefined } : t);
      return [...prev, { sampleId: sid, sampleName: sname, coverage: [], junctions: [], loading: true }];
    });
    try {
      // a deep view is drawn as it fills: each partial answer is exact over the part it covers
      // A track already complete over the view (a reload for the same window: structural evidence, new exon boundaries)
      // keeps what it shows until the new answer is complete: its partials would redraw it from the left.
      const onProgress = (p: SampleCoverage) => {
        if (reqSeq.current.get(sid) !== seq || !p.window) return;
        const part: FetchWindow = { ...win, start: p.window.start, end: p.window.end };
        setTracks(prev => prev.map(t => t.sampleId !== sid || (!t.partial && t.coverage.length && covers(t.fetched, view) && !covers(part, view)) ? t
          : { ...t, coverage: p.coverage, junctions: p.junctions, spanning: p.spanning, sampled: p.sampled, unavailable: p.unavailable, strands: p.strands, fetched: part, partial: true }));
      };
      const data = await ds.getCoverage(sid, win.chrom, win.start, win.end, win.minMapq, boundariesOf(txRef.current),
        { core: { start: view.start, end: view.end }, maxReads: COVERAGE_MARGIN_READS, structural: svHints && wantsStructuralRef.current(sid), secondary: win.secondary, minReadLength: win.minLen || undefined, strands: win.strands, signal: ctl.signal, onProgress });
      if (reqSeq.current.get(sid) !== seq) return; // a newer request superseded this one
      // the source may have read less margin than asked for (deep library): remember what it really covered
      const fetched: FetchWindow = data.window ? { ...win, start: data.window.start, end: data.window.end } : win;
      if (data.spliced) onLibraryEvidenceRef.current?.(sid, { ...data.spliced, multiExon: (txRef.current?.exons.length ?? 0) > 1 });
      setTracks(prev => prev.map(t => t.sampleId === sid ? {
        ...t, coverage: data.coverage, junctions: data.junctions, spanning: data.spanning, sampled: data.sampled, unavailable: data.unavailable, structural: data.structural, strands: data.strands, loading: false, error: data.error, fetched, partial: false,
      } : t));
      // the coverage is counted and kept: the records decoded for it would only serve a reads track, so with none shown
      // and no other coverage still reading, they are let go now rather than at the libraries' idle timeout
      if (!showReadsRef.current && covAbort.current.size <= 1) ds.release?.('records');
    } catch (err: any) {
      if (reqSeq.current.get(sid) !== seq || isAbort(err)) return;
      setTracks(prev => prev.map(t => t.sampleId === sid ? { ...t, loading: false, partial: false, error: err.message } : t));
    } finally {
      if (covAbort.current.get(sid) === ctl) covAbort.current.delete(sid);
    }
  }, []);

  // ---- Initial load: the samples the view showed (switching views, a session), else primary sample + one random comparison ----
  const didInit = useRef(false);
  useEffect(() => {
    if (didInit.current) return;
    didInit.current = true;
    // exactly the tracks the view had: a view reduced to one sample stays so (a random comparison came back each time);
    // a view whose samples are all gone (or that had none, opened before any file) starts as a new view does
    const kept = (initialSettings?.shownSamples ?? []).filter(sid => !(sampleNames && sampleNames[sid] == null && sid !== sampleId));
    if (initialSettings?.shownSamples && (kept.length || !initialSettings.shownSamples.length)) {
      for (const sid of kept) loadCoverage(sid, sampleNames?.[sid] ?? (sid === sampleId ? sampleName : `sample ${sid}`));
    } else if (sampleId > 0) {
      loadCoverage(sampleId, sampleName);
      ds.getRandomSample(runId, sampleId)
        .then(s => loadCoverage(s.id, s.name))
        .catch(() => {}); // no other samples is fine
    }
    ds.getRunSamples(runId).then(setRunSamples).catch(() => {});
  }, []); // eslint-disable-line react-hooks/exhaustive-deps

  // Renamed samples: relabel the tracks in place
  useEffect(() => {
    if (!sampleNames) return;
    setTracks(prev => prev.some(t => sampleNames[t.sampleId] && sampleNames[t.sampleId] !== t.sampleName)
      ? prev.map(t => (sampleNames[t.sampleId] && sampleNames[t.sampleId] !== t.sampleName ? { ...t, sampleName: sampleNames[t.sampleId] } : t))
      : prev);
  }, [sampleNames]);

  /** Make a sample the primary track (first, reference of the comparisons); loads it first when not yet a track. */
  const primaryRef = useRef(sampleId);
  const setPrimary = useCallback((sid: number, name?: string) => {
    primaryRef.current = sid;
    // a linked sample brings its analysis first, the reference condition leading
    const mine = linksRef.current.find(l => l.sampleIds.includes(sid))?.sampleIds ?? [sid];
    const first = (prev: TrackData[]) => { const own = mine.map(id => prev.find(t => t.sampleId === id)).filter((t): t is TrackData => !!t); return [...own, ...prev.filter(t => !mine.includes(t.sampleId))]; };
    if (tracksRef.current.some(t => t.sampleId === sid)) {
      setTracks(first);
    } else if (name) {
      loadCoverage(sid, name);
      setTracks(prev => [...prev.filter(t => t.sampleId === sid), ...prev.filter(t => t.sampleId !== sid)]);
    }
    setJunctionOffsets({});
  }, [loadCoverage]);
  // the host changed the primary sample (standalone chips): promote it without remounting
  useEffect(() => {
    if (primaryRef.current === sampleId) return;
    primaryRef.current = sampleId;
    if (sampleId > 0) setPrimary(sampleId, sampleName);
  }, [sampleId, sampleName, setPrimary]);

  // ---- Reload tracks whose fetched window no longer covers the view (debounced) ----
  const tracksRef = useRef(tracks);
  tracksRef.current = tracks;
  useEffect(() => {
    if (tracks.length === 0) return;
    const timer = setTimeout(() => {
      for (const t of tracksRef.current) {
        if (!covers(t.fetched, { ...viewRef.current, strands: wantsStrandsRef.current(t.sampleId) })) loadCoverage(t.sampleId, t.sampleName);
      }
    }, 250);
    return () => clearTimeout(timer);
  }, [viewStart, viewEnd, currentChrom, minMapq, showSecondary, minReadLength, reloadTrigger, wantsStrands]); // eslint-disable-line react-hooks/exhaustive-deps

  // ---- Library orientation: the spliced reads of the gene's own introns, once per sample and gene ----
  const onStrandEvidenceRef = useRef(onStrandEvidence);
  onStrandEvidenceRef.current = onStrandEvidence;
  const strandReported = useRef(new Map<number, string>());
  useEffect(() => {
    if (!tx || !onStrandEvidenceRef.current) return;
    const introns = intronsOf(tx);
    if (!introns.length) return;
    const keys = new Set(introns.map(i => i.start * 1e9 + i.end));
    for (const t of rawTracks) {
      if (t.sampleId <= 0 || t.gtex || t.group || t.loading || t.partial || isDnaSample(t.sampleId)) continue;
      if (strandReported.current.get(t.sampleId) === tx.transcriptId) continue;
      let total = 0, plus = 0;
      for (const j of t.junctions) if (j.plus != null && keys.has(j.start * 1e9 + j.end)) { total += j.count; plus += j.plus; }
      if (total < STRAND_EVIDENCE_MIN_READS) continue;
      strandReported.current.set(t.sampleId, tx.transcriptId);
      onStrandEvidenceRef.current(t.sampleId, { fraction: tx.strand >= 0 ? plus / total : 1 - plus / total, reads: Math.round(total) });
    }
  }, [rawTracks, tx, isDnaSample]);

  // ---- Reads track loading (each kind's first track by default, or all of them; only below the visibility window) ----
  /** the sample whose reads a kind shows when not all of them: the one picked while it is a track, else its first track */
  const readsPick = useMemo((): Record<TrackKind, number | null> => {
    const of = (kind: TrackKind) => { const ts = tracks.filter(t => kindOf(t.sampleId) === kind); return (ts.find(t => t.sampleId === readsOf[kind].sample) ?? ts[0])?.sampleId ?? null; };
    return { rna: of('rna'), dna: of('dna') };
  }, [tracks, kindOf, readsOf]);
  // ---- Sample groups ----
  const addGroup = useCallback(() => setGroups(prev => [...prev, { id: groupIdSeq.current++, name: `Group ${prev.length + 1}`, sampleIds: [] }]), []);
  const renameGroup = useCallback((id: number, name: string) => setGroups(prev => prev.map(g => g.id === id ? { ...g, name } : g)), []);
  const setGroupColor = useCallback((id: number, color: string | undefined) => setGroups(prev => prev.map(g => g.id === id ? { ...g, color } : g)), []);
  /** an arc's key in the hidden arcs and the label sizes; `anti`: the same intron on the opposite strand, a key of its own */
  const hideKey = useCallback((j: JunctionArc, anti = false) => `${currentChrom}:${anti ? 'anti:' : ''}${junctionKey(j)}`, [currentChrom]);
  const hideArc = useCallback((j: JunctionArc, anti = false) => { const k = hideKey(j, anti); setHiddenArcs(prev => (prev.includes(k) ? prev : [...prev, k])); setHoverArc(null); }, [hideKey]);
  const hiddenHere = useMemo(() => hiddenArcs.filter(k => k.startsWith(`${currentChrom}:`)).length, [hiddenArcs, currentChrom]);
  const deleteGroup = useCallback((id: number) => setGroups(prev => prev.filter(g => g.id !== id)), []);
  const removeFromGroup = useCallback((id: number, sid: number) => setGroups(prev => prev.map(g => g.id === id ? { ...g, sampleIds: g.sampleIds.filter(x => x !== sid) } : g)), []);
  /** A sample belongs to one group: adding it moves it out of any other. Its coverage loads at once so the group track can be drawn. */
  const addToGroup = useCallback((id: number, sid: number) => {
    setGroups(prev => prev.map(g => g.id === id
      ? { ...g, sampleIds: g.sampleIds.includes(sid) ? g.sampleIds : [...g.sampleIds, sid] }
      : { ...g, sampleIds: g.sampleIds.filter(x => x !== sid) }));
    if (!tracksRef.current.some(t => t.sampleId === sid)) { const s = runSamples.find(x => x.id === sid); if (s) loadCoverage(s.id, s.name); }
  }, [runSamples, loadCoverage]);
  // Aggregate view: every member needs its coverage (loaded as a sample track, hidden while the groups are shown)
  useEffect(() => {
    if (viewMode !== 'groups') return;
    if (!groups.length) { setViewMode('samples'); return; }
    for (const g of groups) for (const sid of g.sampleIds) {
      if (tracksRef.current.some(t => t.sampleId === sid)) continue;
      const s = runSamples.find(x => x.id === sid);
      if (s) loadCoverage(s.id, s.name);
    }
  }, [viewMode, groups, runSamples, loadCoverage]);

  // A sample recognised as DNA after its coverage was loaded: reload once for its structural evidence. Only when that
  // evidence is asked for: without structural hints it never comes, `!t.structural` stayed true, and every change of
  // the sample types (which each reload itself reports) reloaded the DNA tracks again, forever.
  useEffect(() => {
    if (!svHints) return;
    for (const t of tracksRef.current) if (!t.gtex && isDnaSample(t.sampleId) && !t.structural && !t.loading && t.fetched) loadCoverage(t.sampleId, t.sampleName);
  }, [sampleTypes, isDnaSample, loadCoverage, svHints]);

  // A new gene model: tracks whose unspliced-read counts miss one of its boundaries reload (sources that never count them are left alone)
  useEffect(() => {
    const b = boundariesOf(tx);
    if (!b) return;
    for (const t of tracksRef.current) {
      if (t.gtex || t.loading || !t.fetched || !t.spanning) continue;
      const f = t.fetched;
      const missing = b.intronStarts.some(p => p >= f.start && p < f.end && t.spanning!.intronStart[p] == null)
        || b.intronEnds.some(p => p > f.start && p <= f.end && t.spanning!.intronEnd[p] == null);
      if (missing) loadCoverage(t.sampleId, t.sampleName);
    }
  }, [tx, loadCoverage]);

  /** The reads shown carry haplotags (HP): the file was phased by a tool (WhatsHap, LongPhase, HiPhase, DRAGEN) */
  const anyHaplotagged = useMemo(() => Object.values(readsData).some(e => (e?.data.haplotags?.tagged ?? 0) > 0), [readsData]);
  /** Samples whose reads are shown, in track order. */
  const readsSampleKey = tracks.map(t => t.sampleId).filter(sid => { const k = kindOf(sid); return readsOf[k].on && (readsOf[k].all || readsPick[k] === sid); }).join(',');
  const readsSampleIds = useMemo(() => (readsSampleKey ? readsSampleKey.split(',').map(Number) : []), [readsSampleKey]);
  const showReads = readsSampleIds.length > 0;
  /** The reads track of one sample shown alone among its kind, or hidden when it is the one shown. */
  const toggleReadsOf = useCallback((sid: number) => {
    const k = kindOf(sid);
    setReadsOf(p => ({ ...p, [k]: p[k].on && !p[k].all && readsPick[k] === sid ? { ...p[k], on: false } : { on: true, all: false, sample: sid } }));
  }, [kindOf, readsPick]);
  // a sample told DNA or RNA after its reads were opened (from its own reads, or by hand) keeps them: the switch follows it
  const kindsSeen = useRef(new Map<number, TrackKind>());
  useEffect(() => {
    for (const { sampleId: sid } of tracks) {
      const now = kindOf(sid), was = kindsSeen.current.get(sid);
      kindsSeen.current.set(sid, now);
      if (!was || was === now) continue;
      const left = tracks.some(t => kindOf(t.sampleId) === was);
      setReadsOf(p => (p[was].on && !p[was].all && (p[was].sample === sid || (p[was].sample == null && !left))
        ? { ...p, [now]: { on: true, all: false, sample: sid }, [was]: { on: false, all: false, sample: null } } : p));
    }
  }, [tracks, kindOf]);
  useEffect(() => {
    if (!readsSampleIds.length) return;
    const v = viewRef.current;
    const span = v.end - v.start;
    if (span > readsWindow) return;
    const mode = collapseReads ? 'collapsed' : 'reads';
    // Collapsed groups are computed for the exact window (counts are per window); raw reads get a pan margin
    const margin = collapseReads ? 0 : Math.floor(span * 0.25);
    const want: FetchWindow = { chrom: v.chrom, start: Math.max(0, v.start - margin), end: v.end + margin, minMapq: v.minMapq, secondary: v.secondary, minLen: v.minLen };
    /**
     * A window read wider than this one was downsampled to READS_MAX over its whole width: after zooming out and back
     * in, the view holds only its share of that sample. Reading the new window again gives the view about
     * min(total / shown, old width / new width) times as many reads; worth it from 1.5×, so a small zoom step or a
     * window that was not downsampled reads nothing again.
     */
    const thin = (cur: ReadsEntry) => {
      const { shown, total } = cur.data;
      if (!(shown > 0 && total > shown)) return false;
      const gain = Math.min(total / shown, (cur.fetched.end - cur.fetched.start) / Math.max(1, want.end - want.start));
      return gain >= 1.5;
    };
    /**
     * the reads of a DNA track carry their CpG calls while Methylation is on and the view is narrow enough to draw them
     * (≤ METHYL_READS_MAX_BP): parsing the MM / ML tags of long reads over a wide window would cost the page a pause
     */
    const wantMethyl = (sid: number) => showMethyl && mode === 'reads' && span <= METHYL_READS_MAX_BP && isDnaSample(sid) && !!ds.getMethylation;
    // raw reads grouped by the page's phasing: the source phases the window's reads and says each one's haplotype
    const wantPhase = mode === 'reads' && readsGroup === 'phase' && !readsSupport;
    // collapsed reads of a stranded sample with the strands shown: each strand collapsed on its own
    const strandsFor = (sid: number) => (mode === 'collapsed' ? senseOf(sid) ?? undefined : undefined);
    // raw and collapsed reads alike, as coverage and junctions count them
    const lenFor = minReadLength ?? undefined;
    const stale = readsSampleIds.filter(sid => {
      const cur = readsData[sid];
      return !(cur && cur.mode === mode && cur.strands === strandsFor(sid) && cur.support === (mode === 'reads' ? supportFor(sid)?.key : undefined) && cur.minLen === lenFor && cur.minVaf === minVafOf(sid) && cur.minIndel === minIndelBp && cur.longVaf === longReadMinVafPct && (mode === 'reads' || (cur.minSupport === minGroupReadsOf(sid) && cur.haplotypes === haplotypes && cur.phaseSource === phaseSource)) && covers(cur.fetched, v) && !thin(cur)
        && !(wantMethyl(sid) && !cur.methyl) && !(wantPhase && !cur.phased));
    });
    if (!stale.length) return;
    const timer = setTimeout(() => {
      for (const sid of stale) {
        const seq = (readsSeq.current.get(sid) ?? 0) + 1;
        readsSeq.current.set(sid, seq);
        readsAbort.current.get(sid)?.abort();
        const ctl = new AbortController();
        readsAbort.current.set(sid, ctl);
        setReadsLoading(p => ({ ...p, [sid]: true }));
        setReadsError(p => ({ ...p, [sid]: undefined }));
        const sup = mode === 'reads' ? supportFor(sid) : undefined, support = sup?.arc;
        ds.getReads(sid, want.chrom, want.start, want.end, want.minMapq, support ? READS_SUPPORT_MAX : READS_MAX, mode, minGroupReadsOf(sid), minVafOf(sid), { longReadMinIndel: minIndelBp, longReadMinVaf: longReadMinVafPct / 100, haplotypes, phaseSource, methylation: wantMethyl(sid), phase: wantPhase, secondary: want.secondary, support, minReadLength: lenFor, strands: strandsFor(sid), signal: ctl.signal })
          .then(data => { if (readsSeq.current.get(sid) === seq) setReadsData(p => ({ ...p, [sid]: { sampleId: sid, fetched: want, mode, strands: strandsFor(sid), haplotypes, phaseSource, minSupport: minGroupReadsOf(sid), minVaf: minVafOf(sid), minIndel: minIndelBp, longVaf: longReadMinVafPct, data, methyl: wantMethyl(sid), phased: wantPhase, support: sup?.key, minLen: lenFor } })); })
          .catch((err: any) => { if (readsSeq.current.get(sid) === seq && !isAbort(err)) setReadsError(p => ({ ...p, [sid]: err.message })); })
          .finally(() => {
            if (readsAbort.current.get(sid) === ctl) readsAbort.current.delete(sid);
            if (readsSeq.current.get(sid) === seq) setReadsLoading(p => ({ ...p, [sid]: false }));
          });
      }
    }, 250);
    return () => clearTimeout(timer);
  }, [readsSampleIds, viewStart, viewEnd, currentChrom, minMapq, readsData, collapseReads, haplotypes, phaseSource, minGroupReadsOf, minVafOf, minIndelBp, longReadMinVafPct, showMethyl, supportKey, supportFor, readsWindow, readsGroup, showSecondary, senseOf, minReadLength]); // eslint-disable-line react-hooks/exhaustive-deps
  // a filter on the supporting reads of an arc belongs to its chromosome
  useEffect(() => { setReadsSupport(null); }, [currentChrom]);

  // ---- CpG methylation of the long-read DNA tracks (methylation.ts): counted in the worker, kept per sample, and drawn
  // from prefix sums, so that any zoom or pan inside the counted window costs a few binary searches per pixel ----
  const [methylData, setMethylData] = useState<Record<number, MethylEntry>>({});
  const methylAbort = useRef(new Map<number, AbortController>());
  const methylWasOn = useRef(false);
  /**
   * The view is being moved (a pan or zoom frame less than METHYL_SETTLE_MS ago): a reads track with more than
   * METHYL_TICK_READS_BUDGET coloured reads leaves their CpG calls out until it settles. Such a window (a deep, short-read
   * long-read library) holds thousands of tick paths whose rows are repacked at every pan frame; redrawing them each
   * frame halved the frame rate, and the calls are only readable once the view stops anyway.
   */
  const [viewMoving, setViewMoving] = useState(false);
  const settleTimer = useRef<ReturnType<typeof setTimeout> | null>(null);
  useEffect(() => {
    if (!showMethyl) return;
    setViewMoving(true);
    if (settleTimer.current) clearTimeout(settleTimer.current);
    settleTimer.current = setTimeout(() => setViewMoving(false), METHYL_SETTLE_MS);
    return () => { if (settleTimer.current) clearTimeout(settleTimer.current); };
  }, [viewStart, viewEnd, showMethyl]);
  useEffect(() => {
    if (!showMethyl) {
      // switched off: stop what runs, forget the counts here and in the worker, and the CpG calls carried by the reads
      if (!methylWasOn.current) return;
      methylWasOn.current = false;
      for (const c of methylAbort.current.values()) c.abort();
      methylAbort.current.clear();
      setMethylData({});
      ds.release?.('methylation');
      setReadsData(p => Object.values(p).some(e => e.methyl)
        ? Object.fromEntries(Object.entries(p).map(([k, e]) => [k, e.methyl ? { ...e, methyl: false, data: { ...e.data, reads: e.data.reads.map(({ me: _, ...r }) => r) } } : e]))
        : p);
      return;
    }
    methylWasOn.current = true;
    if (!ds.getMethylation) return;
    const v = viewRef.current, span = v.end - v.start;
    if (span > METHYL_MAX_VIEW_BP) return;
    const sids = tracks.filter(t => !t.gtex && !t.group && isDnaSample(t.sampleId)).map(t => t.sampleId);
    const stale = sids.filter(sid => { const e = methylData[sid]; return !(e && e.chrom === v.chrom && e.start <= v.start && e.end >= v.end); });
    if (!stale.length) return;
    // the view and half of it on each side: panning and zooming out a little count nothing new
    const margin = Math.max(0, Math.floor(Math.min(span * 0.5, (METHYL_MAX_VIEW_BP - span) / 2)));
    const want = { chrom: v.chrom, start: Math.max(0, v.start - margin), end: v.end + margin };
    const timer = setTimeout(() => {
      for (const sid of stale) {
        methylAbort.current.get(sid)?.abort();
        const ctl = new AbortController();
        methylAbort.current.set(sid, ctl);
        const same = (e?: MethylEntry) => !!e && e.chrom === want.chrom && e.start === want.start && e.end === want.end;
        // what was counted before stays drawn (where it overlaps) until the new window arrives
        setMethylData(p => ({ ...p, [sid]: { ...want, w: p[sid]?.chrom === want.chrom ? p[sid]?.w : undefined, prefix: p[sid]?.chrom === want.chrom ? p[sid]?.prefix : undefined, loading: true, progress: 0 } }));
        ds.getMethylation!(sid, want.chrom, want.start, want.end, {
          signal: ctl.signal,
          onProgress: f => setMethylData(p => same(p[sid]) && p[sid].loading ? { ...p, [sid]: { ...p[sid], progress: f } } : p),
        }).then(w => { if (!ctl.signal.aborted) setMethylData(p => ({ ...p, [sid]: { ...want, w, prefix: methylPrefix(w), loading: false, progress: 1 } })); })
          .catch((err: any) => { if (!isAbort(err)) setMethylData(p => ({ ...p, [sid]: { ...want, loading: false, progress: 0, error: err?.message ?? String(err) } })); });
      }
    }, 300);
    return () => clearTimeout(timer);
  }, [showMethyl, viewStart, viewEnd, currentChrom, tracks, methylData, isDnaSample, ds]); // eslint-disable-line react-hooks/exhaustive-deps
  /** the samples whose panel has the two haplotype lanes: the only thing of the counts the track heights depend on */
  const methylTagged = useMemo(() => Object.entries(methylData).filter(([, e]) => e.prefix?.tagged).map(([k]) => k).join(','), [methylData]);
  /** the confidence threshold of each sample's counts, the only thing of them the reads colours depend on */
  const methylThresholds = useMemo(() => Object.entries(methylData).map(([k, e]) => `${k}:${e.w?.thresholds.map(t => `${t.start}=${t.threshold}`).join('/') ?? ''}`).join(','), [methylData]);
  /** what each panel draws for the current view: O(plot width · log CpGs) per sample, whatever the zoom */
  const methylDraws = useMemo(() => {
    const m = new Map<number, MethylDraw | null>();
    if (!showMethyl) return m;
    for (const [sid, e] of Object.entries(methylData)) if (e.chrom === currentChrom) m.set(Number(sid), methylDraw(e, scale, viewStart, viewEnd, methylIslands));
    return m;
  }, [showMethyl, methylData, scale, viewStart, viewEnd, currentChrom, methylIslands]);

  /** The phase sets met on the chromosome (reads, variant scans, methylation), in PS order: each one's hue (PS_TONES). */
  const psRank = useMemo(() => {
    const seen = new Set<number>();
    for (const e of Object.values(readsData)) if (e?.fetched.chrom === currentChrom) for (const r of e.data.reads) if (r.hp && r.ps != null) seen.add(r.ps);
    for (const e of Object.values(dnaSites)) if (e.fetched.chrom === currentChrom) for (const st of e.sites) if (st.hap?.ps != null) seen.add(st.hap.ps);
    for (const e of Object.values(methylData)) if (e.chrom === currentChrom && e.w?.ps) for (const p of e.w.ps) if (!Number.isNaN(p) && p >= 0) seen.add(p);
    return new Map([...seen].sort((a, b) => a - b).map((p, i) => [p, i]));
  }, [readsData, dnaSites, methylData, currentChrom]);
  const psTone = useCallback((ps: number | null | undefined): PsTone => {
    if (ps == null || Number.isNaN(ps) || ps < 0) return PS_NONE_TONE;
    const i = psRank.get(ps);
    return i == null ? PS_NONE_TONE : PS_TONES[i % PS_TONES.length];
  }, [psRank]);

  /** Forgets the variants of a sample: its running scan is stopped and its sites dropped (plain coverage again until the chip is clicked). */
  const forgetVariants = useCallback((sid: number) => {
    dnaSitesAbort.current.get(sid)?.abort();
    dnaSitesAbort.current.delete(sid);
    dnaSitesSeq.current.set(sid, (dnaSitesSeq.current.get(sid) ?? 0) + 1);
    setDnaSitesLoading(p => ({ ...p, [sid]: false }));
    setDnaSites(p => { const { [sid]: _, ...rest } = p; return rest; });
  }, []);

  /**
   * Overlays switched off let their data go: the variants of every DNA track (scans stopped, sites dropped, the allele
   * counts kept in the worker released) and the reads of the reads track. They are read again when switched back on;
   * until then the page holds and redraws nothing for them, so it stays as light as before they were asked for.
   */
  const variantsWereOn = useRef(false), rnaVariantsWereOn = useRef(false), readsWereOn = useRef({ rna: false, dna: false });
  /** the variants of the DNA (or RNA) tracks let go; the worker's counts too once neither kind wants them */
  const dropVariants = (dna: boolean, other: boolean) => {
    const sids = new Set([...Object.keys(dnaSites).map(Number), ...dnaSitesAbort.current.keys()]);
    for (const sid of sids) if (isDnaSample(sid) === dna) { dnaSitesAbort.current.get(sid)?.abort(); forgetVariants(sid); }
    if (!other) ds.release?.('variants');
  };
  useEffect(() => {
    if (coverageVariants) { variantsWereOn.current = true; return; }
    if (!variantsWereOn.current) return;
    variantsWereOn.current = false;
    dropVariants(true, rnaVariants);
  }, [coverageVariants]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => {
    if (rnaVariants) { rnaVariantsWereOn.current = true; return; }
    if (!rnaVariantsWereOn.current) return;
    rnaVariantsWereOn.current = false;
    dropVariants(false, coverageVariants);
  }, [rnaVariants]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => {
    const was = readsWereOn.current, off = (['rna', 'dna'] as const).filter(k => was[k] && !readsOf[k].on);
    readsWereOn.current = { rna: readsOf.rna.on, dna: readsOf.dna.on };
    if (!off.length) return;
    const gone = (sid: number) => off.includes(kindOf(sid)), without = <T,>(p: Record<number, T>) => Object.fromEntries(Object.entries(p).filter(([sid]) => !gone(Number(sid)))) as Record<number, T>;
    for (const [sid, c] of [...readsAbort.current]) if (gone(sid)) { c.abort(); readsAbort.current.delete(sid); }
    for (const [sid, n] of readsSeq.current) if (gone(sid)) readsSeq.current.set(sid, n + 1);   // an answer still on its way is dropped
    setReadsData(without); setReadsLoading(without);
    if (!readsOf.rna.on && !readsOf.dna.on) ds.release?.('records');   // and the decoded records the libraries kept for the next pan
  }, [readsOf.rna.on, readsOf.dna.on]); // eslint-disable-line react-hooks/exhaustive-deps

  /**
   * Scans the reads of one or more ranges of the current chromosome for a sample (tile by tile, sampled only where a tile is deeper than the scan's budget, whatever
   * the width) and stores the sites: replacing what the sample had, or merged into it (`extend`) when the ranges are the
   * parts of the window not scanned yet. The thresholds of the call are the current ones.
   */
  const scanVariants = useCallback((sid: number, ranges: { start: number; end: number }[], extend: boolean) => {
    if (!ds.getVariantSites || !ranges.length) return;
    const v = viewRef.current;
    const minVaf = minVafOf(sid);
    dnaSitesAbort.current.get(sid)?.abort();
    const ctl = new AbortController();
    dnaSitesAbort.current.set(sid, ctl);
    const seq = (dnaSitesSeq.current.get(sid) ?? 0) + 1;
    dnaSitesSeq.current.set(sid, seq);
    setDnaSitesLoading(p => ({ ...p, [sid]: true }));
    setDnaSitesProgress(p => ({ ...p, [sid]: 0 }));
    // a scan that starts over (other chromosome, other thresholds, window elsewhere) drops the old sites at once; an extension keeps them
    if (!extend) setDnaSites(p => { if (!p[sid]) return p; const { [sid]: _, ...rest } = p; return rest; });
    const live = () => dnaSitesSeq.current.get(sid) === seq;
    const span = ranges.reduce((t, r) => t + (r.end - r.start), 0);
    const opts = { longReadMinIndel: minIndelBp, longReadMinVaf: longReadMinVafPct / 100, secondary: v.secondary, minReadLength: v.minLen || undefined, signal: ctl.signal };
    (async () => {
      const sites: VariantSite[] = [];
      let total = 0, done = 0, rate = 1, long = false, haplotagged = 0;
      for (const r of ranges) {
        const res = await ds.getVariantSites!(sid, v.chrom, r.start, r.end, v.minMapq, minVaf,
          { ...opts, onProgress: f => { if (live()) setDnaSitesProgress(p => ({ ...p, [sid]: (done + f * (r.end - r.start)) / span })); } });
        sites.push(...res.sites); total += res.total; done += r.end - r.start;
        rate = Math.max(rate, res.sampled?.rate ?? 1);
        long = long || res.long_reads;
        haplotagged += res.haplotagged ?? 0;
      }
      return { sites, total, rate, long, haplotagged };
    })()
      .then(data => {
        if (!live()) return;
        setDnaSites(p => {
          const old = p[sid];
          const lo = Math.min(...ranges.map(r => r.start)), hi = Math.max(...ranges.map(r => r.end));
          const keep = extend && old && !old.error && old.fetched.chrom === v.chrom;
          const fetched: FetchWindow = { chrom: v.chrom, minMapq: v.minMapq, secondary: v.secondary, minLen: v.minLen, start: keep ? Math.min(old.fetched.start, lo) : lo, end: keep ? Math.max(old.fetched.end, hi) : hi };
          const sites = keep ? [...old.sites, ...data.sites].sort((x, y) => x.pos - y.pos) : data.sites;
          const rate = Math.max(data.rate, keep ? old.rate ?? 1 : 1);
          const haplotagged = (keep ? old.haplotagged ?? 0 : 0) + data.haplotagged;
          return { ...p, [sid]: { fetched, minVaf, minIndel: minIndelBp, longVaf: longReadMinVafPct, sites, total: (keep ? old.total : 0) + data.total, full: true, rate: rate > 1 ? rate : undefined, long: data.long, ...(haplotagged ? { haplotagged } : {}) } };
        });
      })
      .catch((err: any) => { if (live() && err?.name !== 'AbortError') setDnaSites(p => ({ ...p, [sid]: { fetched: { chrom: v.chrom, start: v.start, end: v.end, minMapq: v.minMapq, secondary: v.secondary, minLen: v.minLen }, minVaf, minIndel: minIndelBp, longVaf: longReadMinVafPct, sites: [], total: 0, error: err?.message || String(err) } })); })
      .finally(() => { if (live()) { setDnaSitesLoading(p => ({ ...p, [sid]: false })); if (dnaSitesAbort.current.get(sid) === ctl) dnaSitesAbort.current.delete(sid); } });
  }, [minVafOf, minIndelBp, longReadMinVafPct]); // eslint-disable-line react-hooks/exhaustive-deps

  // the sites of a sample no longer shown are forgotten (its scan stopped), so a sample added later under the same id starts clean
  useEffect(() => {
    const shown = new Set(tracks.map(t => t.sampleId));
    for (const k of Object.keys(dnaSites)) { const sid = Number(k); if (!shown.has(sid)) forgetVariants(sid); }
  }, [tracks]); // eslint-disable-line react-hooks/exhaustive-deps
  /** The "variants" chip of a DNA track: scans the whole current window. */

  // a request still running when the viewer unmounts is stopped, whatever started it
  useEffect(() => () => {
    for (const m of [dnaSitesAbort.current, covAbort.current, readsAbort.current]) { for (const c of m.values()) c.abort(); m.clear(); }
  }, []);

  // ---- Mouse interaction ----
  /**
   * The popover of an arc, exon or site: in the window's coordinates (the plot's scroll box would cut it), next to the
   * click, below it or above it whichever has more room, as tall as that room (its content scrolls past it); it follows
   * the page when it scrolls.
   */
  const [, popoverMoved] = useReducer((x: number) => x + 1, 0);
  const popoverShown = !!popover;
  useEffect(() => {
    if (!popoverShown) return;
    addEventListener('scroll', popoverMoved, true); addEventListener('resize', popoverMoved);
    return () => { removeEventListener('scroll', popoverMoved, true); removeEventListener('resize', popoverMoved); };
  }, [popoverShown]);
  const popoverPlace = (p: { x: number; y: number }): React.CSSProperties => {
    const r = svgRef.current?.getBoundingClientRect();
    const px = (r?.left ?? 0) + p.x, py = (r?.top ?? 0) + p.y;
    const w = Math.min(560, innerWidth - 16), left = Math.max(8, Math.min(px + 12, innerWidth - w - 8));
    const below = innerHeight - py - 20, above = py - 20;
    return below >= 420 || below >= above
      ? { left, width: w, top: py + 12, maxHeight: Math.max(160, below - 4) }
      : { left, width: w, bottom: innerHeight - py + 12, maxHeight: Math.max(160, above - 4) };
  };
  const svgPoint = (e: { clientX: number; clientY: number }) => {
    const rect = svgRef.current?.getBoundingClientRect();
    return { x: rect ? e.clientX - rect.left : 0, y: rect ? e.clientY - rect.top : 0 };
  };

  /** Sequence panel (HTML, never exported): the clipped, inserted and hard-clipped bases of a read, or the consensus of a soft-clip cluster. */
  type SeqItem = { label: string; seq?: string; note?: string; action?: { label: string; run: () => void } };
  const [seqPanel, setSeqPanel] = useState<{ title: string; subtitle?: string; x: number; y: number; items: SeqItem[]; busy?: string; error?: string } | null>(null);
  /** The evidence of one variant site, from the reads decoded around it (HTML panel, never exported). */
  const [variantPanel, setVariantPanel] = useState<{ sid: number; name: string; site: VariantSite; long: boolean; x: number; y: number; busy?: boolean; error?: string; ev?: ReadEvidence;
    /** the reference around the site (an indel's anchor base) and, for an insertion, the inserted bases most reads carry */
    ref?: { start: number; seq: string } | null; insSeq?: string } | null>(null);
  /** the coordinate text last copied from the variant panel (a tick on its chip for a moment) */
  const [variantCopied, setVariantCopied] = useState<string | null>(null);
  const variantSeq = useRef(0);
  /** where the variant panel was dragged to: the next ones open there too (until the page is reloaded) */
  const [variantPanelAt, setVariantPanelAt] = useState<{ left: number; top: number } | null>(null);
  /** The phasing panel: a site against positions typed in its variant panel (`chr:pos; …`), from the reads. */
  const [phaseWith, setPhaseWith] = useState('');
  const [pairPanel, setPairPanel] = useState<{ origin: PairPhaseOrigin; text: string; x: number; y: number } | null>(null);
  /** picking the phasing panel's sites by clicking them in the variants track, and the last one clicked */
  const [pairPicking, setPairPicking] = useState(false);
  const [pairPicked, setPairPicked] = useState<PairPicked | null>(null);
  /** picking for the phasing panel, for the handlers built in memos (the IR labels) */
  const pairPickingRef = useRef(false);
  pairPickingRef.current = !!pairPanel && pairPicking;
  const openVariantPanel = useCallback(async (sid: number, name: string, site: VariantSite, long: boolean, x: number, y: number) => {
    const v = viewRef.current, seq = ++variantSeq.current;
    setVariantPanel({ sid, name, site, long, x, y, busy: true });
    try {
      const end = site.pos + (site.kind === 'del' ? site.length : 1);
      const data = await ds.getReads(sid, v.chrom, Math.max(0, site.pos - 1), end + 1, v.minMapq, 5000, 'reads', 1, 0.01, { secondary: v.secondary, minReadLength: v.minLen || undefined });
      if (variantSeq.current !== seq) return;
      // an insertion's bases: the sequence most of its reads carry
      let insSeq: string | undefined;
      if (site.kind === 'ins') {
        const n = new Map<string, number>();
        for (const r of data.reads) r.i.forEach(([p, l], k) => { const b = r.is?.[k]; if (p === site.pos && l === site.length && b) n.set(b, (n.get(b) ?? 0) + 1); });
        insSeq = [...n].sort((a, b) => b[1] - a[1])[0]?.[0];
      }
      setVariantPanel(p => p && { ...p, busy: false, ev: readEvidence(data.reads, site), ref: data.reference ?? null, insSeq });
    } catch (err: any) {
      if (variantSeq.current === seq) setVariantPanel(p => p && { ...p, busy: false, error: err?.message ?? String(err) });
    }
  }, [ds]);
  const copyText = (text: string) => { try { void navigator.clipboard?.writeText(text); } catch { /* no clipboard */ } };
  const fetchHardClips = useCallback(async (sid: number, r: AlignedRead) => {
    if (!ds.getPrimaryRecord || !r.h) return;
    setSeqPanel(p => p && { ...p, busy: 'reading the primary record…', error: undefined });
    try {
      let found: { seq: string; flags: number; cigar: string } | null = null, where = '';
      for (const part of parseSa(r.sa)) {
        found = await ds.getPrimaryRecord(sid, part.chrom, part.start, r.n);
        if (found) { where = `${part.chrom}:${(part.start + 1).toLocaleString('en-US')}`; break; }
      }
      if (!found) throw new Error('the primary record was not found at the positions the SA tag names');
      const hc = hardClippedBases({ h: r.h, c: r.c, r: r.r, queryLen: queryLength(r) }, found);
      if (!hc) throw new Error(`the primary record at ${where} (${found.cigar}) does not have the length the clips imply`);
      setSeqPanel(p => p && { ...p, busy: undefined, items: [
        ...p.items.filter(it => !it.label.startsWith('hard clips')),
        ...(hc[0] ? [{ label: `left hard clip · ${hc[0].length} bp`, seq: hc[0], note: `from the primary record at ${where}` }] : []),
        ...(hc[1] ? [{ label: `right hard clip · ${hc[1].length} bp`, seq: hc[1], note: `from the primary record at ${where}` }] : []),
      ] });
    } catch (err: any) {
      setSeqPanel(p => p && { ...p, busy: undefined, error: err.message });
    }
  }, [ds]);
  const openReadPanel = useCallback((sid: number, r: AlignedRead, e: { clientX: number; clientY: number }) => {
    const { x, y } = svgPoint(e);
    const chrom = viewRef.current.chrom;
    const items: SeqItem[] = [];
    (['left', 'right'] as const).forEach((side, k) => {
      if (!r.c[k]) return;
      const seq = r.cs?.[k];
      const partial = !!seq && seq.length < r.c[k];
      items.push({
        label: `${side} soft clip · ${r.c[k].toLocaleString('en-US')} bp`, seq: seq || undefined,
        note: !seq ? 'sequence not available'
          : partial ? `the ${seq.length.toLocaleString('en-US')} bases next to the alignment only: the source keeps no more of a clip; the rest of a long clip is usually the read's other part` : undefined,
      });
    });
    r.i.forEach(([pos, len], k) => items.push({ label: `insertion · ${len} bp after ${chrom}:${pos.toLocaleString('en-US')}`, seq: r.is?.[k] || undefined, note: r.is?.[k] ? undefined : 'sequence not available' }));
    const sa = parseSa(r.sa);
    for (const p of sa) items.push({ label: 'other part of this read', note: `${p.chrom}:${(p.start + 1).toLocaleString('en-US')} (${p.strand}) · ${p.cigar} · MAPQ ${p.mapq}` });
    if (r.h && (r.h[0] || r.h[1])) {
      const reachable = !!ds.getPrimaryRecord && sa.length > 0 && !/^read \d+$/.test(r.n);
      items.push({ label: `hard clips · ${r.h[0]} / ${r.h[1]} bp`, note: reachable ? 'the bases sit in the primary record' : 'the bases sit in the primary record, which this page cannot reach',
        action: reachable ? { label: 'Fetch from the primary record', run: () => void fetchHardClips(sid, r) } : undefined });
    }
    setSeqPanel({ title: r.n, subtitle: `${chrom}:${(r.s + 1).toLocaleString('en-US')}-${r.e.toLocaleString('en-US')} · ${r.r ? '−' : '+'} strand · MAPQ ${r.q}${r.f & 2048 ? ' · supplementary record' : ''}`, x, y, items });
  }, [ds, fetchHardClips]);   // eslint-disable-line react-hooks/exhaustive-deps
  const openClipConsensus = useCallback((sid: number, pos: number, side: 'left' | 'right', count: number, x: number, y: number) => {
    const v = viewRef.current;
    const title = `Soft-clip cluster · ${side === 'left' ? 'before' : 'after'} ${v.chrom}:${(pos + (side === 'left' ? 1 : 0)).toLocaleString('en-US')}`;
    setSeqPanel({ title, subtitle: `${count.toLocaleString('en-US')} reads clipped by ${SV_MIN_CLIP} bases or more`, x, y, items: [], busy: 'reading the clipped reads…' });
    ds.getReads(sid, v.chrom, Math.max(0, pos - 1), pos + 1, v.minMapq, 5000, 'reads', 1, 0.05, { secondary: v.secondary, minReadLength: v.minLen || undefined })
      .then(res => {
        const k = side === 'left' ? 0 : 1;
        const reads = res.reads.filter(r => (side === 'left' ? r.s === pos : r.e === pos) && r.c[k] >= SV_MIN_CLIP);
        const seqs = reads.map(r => r.cs?.[k] ?? '').filter(Boolean);
        if (!seqs.length) throw new Error(reads.length ? 'the clipped sequences are not available for these reads' : 'no read clipped at this position among the reads read back');
        const cons = clipConsensus(seqs, side);
        const longest = [...seqs].sort((a, b) => b.length - a.length)[0];
        setSeqPanel(p => p && { ...p, busy: undefined, items: [
          { label: `consensus of ${seqs.length} clipped sequences · ${cons.seq.length} bp`, seq: cons.seq, note: `${side === 'left' ? 'ends at the breakpoint' : 'starts at the breakpoint'}, reference strand, N where fewer than 60 % agree · paste into BLAT to place the other side` },
          { label: `longest clipped sequence · ${longest.length} bp`, seq: longest },
        ] });
      })
      .catch((err: any) => setSeqPanel(p => p && { ...p, busy: undefined, error: err.message }));
  }, [ds]);

  /**
   * The press that started the pan has moved the view: the click that ends it is not a click on what lies under it (a
   * variant site), so the site marks let the press through to the pan and ignore such a click.
   */
  const panMoved = useRef(false);
  /**
   * A stretch's length [start, end) and whether it keeps the reading frame: its bases, and (when it touches the CDS of
   * the transcript shown) its coding bases alone, the exonic ones within the CDS, which decide a deletion's frame.
   */
  const frameOf = (start: number, end: number): { n: number; coding: number | null } => {
    const n = Math.max(0, end - start);
    if (!tx || tx.cdsStart == null || tx.cdsEnd == null) return { n, coding: null };
    const a = Math.max(start, tx.cdsStart), b = Math.min(end, tx.cdsEnd);
    if (b <= a) return { n, coding: null };
    let coding = 0;
    for (const e of tx.exons) coding += Math.max(0, Math.min(b, e.end) - Math.max(a, e.start));
    return { n, coding: coding || null };
  };
  /**
   * The protein side of a selected stretch, on the transcript shown: the residues its coding bases encode (codons cut by
   * the selection's ends included), and the protein change if the stretch were deleted (computeConsequence, as for a
   * VCF deletion: c. and p. names, 3′ rule). Null without a coding transcript, its sequence, or coding bases selected.
   */
  const selProtein = (start: number, end: number): { first: number; last: number; residues: string; partial: boolean; hgvsc?: string; hgvsp?: string; term?: string } | null => {
    if (!tx || tx.cdsStart == null || !vcfTxSeq) return null;
    const prot = vcfTxSeq.canonical.protein;
    const codes: number[] = [];
    for (let p = start; p < end; p++) { const c = cdnaPosition(p, tx); if (c.kind === 'cds' && /^\d+$/.test(c.bare)) codes.push(Number(c.bare)); }
    if (!codes.length) return null;
    const lo = Math.min(...codes), hi = Math.max(...codes), first = Math.ceil(lo / 3), last = Math.ceil(hi / 3);
    const residues = Array.from({ length: last - first + 1 }, (_, k) => prot[first - 1 + k] ?? '*').join('');
    const partial = (lo - 1) % 3 !== 0 || hi % 3 !== 0 || codes.length !== hi - lo + 1;
    const ref = vcfTxSeq.seqAt(start, end).toUpperCase();
    if (!/^[ACGT]+$/.test(ref)) return { first, last, residues, partial };
    const c = computeConsequence({ pos0: start, ref, alt: '', kind: 'del', raw: '' }, [start, end], tx, vcfTxSeq);
    return { first, last, residues, partial, hgvsc: c.hgvsc?.replace(/^[^:]*:/, ''), hgvsp: c.hgvsp?.replace(/^[^:]*:/, ''), term: c.terms[0] };
  };
  const handleMouseDown = useCallback((e: React.MouseEvent) => {
    if (e.button !== 0) return;
    const { x } = svgPoint(e);
    setPopover(null); setSeqPanel(null);
    const onBase = seqBaseAt.current(svgPoint(e));
    if (onBase != null && e.shiftKey && !(e.ctrlKey || e.metaKey)) {
      // Shift+click on the reference letters: the base selection reaches that base
      setBaseSel(prev => prev ? { start: Math.min(prev.start, onBase), end: Math.max(prev.end, onBase + 1) } : { start: onBase, end: onBase + 1 });
      setVarEdit(null);
      return;
    }
    if (onBase != null && !(e.ctrlKey || e.metaKey)) {
      // a press on the reference letters selects bases (a drag a stretch), it does not pan
      setBaseSel(prev => { baseDrag.current = { from: onBase, moved: false, wasSel: !!prev && prev.start === onBase && prev.end === onBase + 1 }; return { start: onBase, end: onBase + 1 }; });
      setVarEdit(null);
      setHover(null); probeBefore.current = null;
      return;
    }
    if (e.ctrlKey || e.metaKey || e.shiftKey) {
      setRegionSelect({ startX: x, currentX: x, repeat: e.shiftKey && !(e.ctrlKey || e.metaKey) });
      setRepeatSel(null);
    } else {
      setDragging(true);
      dragStart.current = { x: e.clientX, vStart: scale.vStart, vEnd: scale.vEnd };
      panMoved.current = false;
    }
    // the probe closes while the press lasts (a pan moves the view under it); the click puts it back or moves it
    setHover(prev => { probeBefore.current = prev; return null; });
  }, [scale]);
  /** a plain click on the plot (no drag, not on an arc, a pill or a mark: those stop the click) probes the position */
  const handlePlotClick = useCallback((e: React.MouseEvent) => {
    if (e.button !== 0 || panMoved.current || e.ctrlKey || e.metaKey || e.shiftKey) return;
    const p = svgPoint(e);
    if (p.x < PLOT_LEFT || p.x > PLOT_LEFT + plotWidth) return;
    // the reference letters select bases (press, drag and release: handleMouseDown / Move / Up)
    if (seqBaseAt.current(p) != null) return;
    const was = probeBefore.current;
    probeBefore.current = null;
    if (was && Math.abs(was.px - p.x) < 4 && Math.abs(was.py - p.y) < 4) return;   // the same spot: closed
    setHover({ px: p.x, py: p.y });
  }, [plotWidth]);

  const handleMouseMove = useCallback((e: React.MouseEvent) => {
    latestMouse.current = { x: e.clientX, y: e.clientY };
    if (rafPending.current !== null) return;
    rafPending.current = requestAnimationFrame(() => {
      rafPending.current = null;
      const m = latestMouse.current;
      if (junctionDrag.current) {
        const dy = m.y - junctionDrag.current.startY;
        if (Math.abs(dy) > 3) dragMoved.current = true;
        const key = junctionDrag.current.key, base = junctionDrag.current.startOffset;
        setJunctionOffsets(prev => ({ ...prev, [key]: base + dy }));
        return;
      }
      const p = svgPoint({ clientX: m.x, clientY: m.y });
      if (baseDrag.current) {
        const d = baseDrag.current, pos = Math.floor(scale.invert(Math.max(PLOT_LEFT + 0.5, Math.min(PLOT_LEFT + plotWidth - 0.5, p.x))));
        if (pos !== d.from) d.moved = true;
        if (d.moved) setBaseSel({ start: Math.min(d.from, pos), end: Math.max(d.from, pos) + 1 });
        return;
      }
      if (regionSelect) {
        setRegionSelect(prev => prev ? { ...prev, currentX: p.x } : null);
        return;
      }
      if (dragging && dragStart.current) {
        const dx = m.x - dragStart.current.x;
        if (Math.abs(dx) > 3) panMoved.current = true;
        const vSpan = dragStart.current.vEnd - dragStart.current.vStart;
        const dv = (reverse ? 1 : -1) * (dx / plotWidth) * vSpan;
        setViewFromV(dragStart.current.vStart + dv, dragStart.current.vEnd + dv);
        return;
      }
    });
  }, [dragging, regionSelect, reverse, plotWidth, setViewFromV, scale]);

  const handleMouseUp = useCallback(() => {
    if (junctionDrag.current) { junctionDrag.current = null; return; }
    if (baseDrag.current) {
      // a click (no drag) on the base that alone was selected unselects it
      if (!baseDrag.current.moved && baseDrag.current.wasSel) setBaseSel(null);
      baseDrag.current = null;
      return;
    }
    if (regionSelect) {
      const x1 = Math.min(regionSelect.startX, regionSelect.currentX);
      const x2 = Math.max(regionSelect.startX, regionSelect.currentX);
      if (x2 - x1 > 5) {
        if (regionSelect.repeat) {
          const a = Math.floor(scale.invert(x1)), b = Math.ceil(scale.invert(x2));
          setRepeatSel({ start: Math.min(a, b), end: Math.max(a, b) });
        } else {
          const va = scale.pxToV(x1), vb = scale.pxToV(x2);
          setViewFromV(Math.min(va, vb), Math.max(va, vb));
        }
      }
      setRegionSelect(null);
      return;
    }
    setDragging(false);
    dragStart.current = null;
  }, [regionSelect, scale, setViewFromV]);

  const handleMouseLeave = useCallback(() => { handleMouseUp(); }, [handleMouseUp]);

  // Ctrl+wheel zoom around the cursor. Registered natively because React's wheel
  // listener is passive and cannot prevent the page from scrolling.
  const scaleRef = useRef(scale);
  scaleRef.current = scale;
  const setViewFromVRef = useRef(setViewFromV);
  setViewFromVRef.current = setViewFromV;
  useEffect(() => {
    const el = svgRef.current;
    if (!el) return;
    const onWheel = (e: WheelEvent) => {
      if (!(e.ctrlKey || e.metaKey)) return;
      e.preventDefault();
      const sc = scaleRef.current;
      const rect = el.getBoundingClientRect();
      const px = Math.min(sc.plotRight, Math.max(sc.plotLeft, e.clientX - rect.left));
      const vAt = sc.pxToV(px);
      const factor = e.deltaY > 0 ? 1.18 : 1 / 1.18;
      setViewFromVRef.current(vAt - (vAt - sc.vStart) * factor, vAt + (sc.vEnd - vAt) * factor);
    };
    el.addEventListener('wheel', onWheel, { passive: false });
    // touch: two fingers pinch to zoom (the point between them stays under them), one finger drawn sideways pans; one
    // drawn up or down scrolls the page as usual (the plot lets vertical panning through: touch-action pan-y)
    type Touch0 = { mode: 'pinch' | 'pan' | 'undecided'; x0: number; y0: number; d0: number; vStart: number; vEnd: number; vMid: number };
    let t0: Touch0 | null = null, frame = 0;
    const local = (x: number) => x - el.getBoundingClientRect().left;
    // the share of the plot's width left of a pixel, counted along the axis (a mirrored axis: from the right)
    const fracOf = (sc: typeof scaleRef.current, px: number) => { const f = (px - sc.plotLeft) / Math.max(1, sc.plotRight - sc.plotLeft); return sc.reverse ? 1 - f : f; };
    const vOfPx = (sc: typeof scaleRef.current, px: number, vs: number, ve: number) => vs + fracOf(sc, px) * (ve - vs);
    const begin = (e: TouchEvent) => {
      const sc = scaleRef.current;
      if (e.touches.length >= 2) {
        const [a, b] = [e.touches[0], e.touches[1]], mid = local((a.clientX + b.clientX) / 2);
        t0 = { mode: 'pinch', x0: mid, y0: 0, d0: Math.max(10, Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY)), vStart: sc.vStart, vEnd: sc.vEnd, vMid: vOfPx(sc, mid, sc.vStart, sc.vEnd) };
      } else if (e.touches.length === 1) {
        const a = e.touches[0];
        t0 = { mode: 'undecided', x0: a.clientX, y0: a.clientY, d0: 0, vStart: sc.vStart, vEnd: sc.vEnd, vMid: 0 };
      }
    };
    const onTouchMove = (e: TouchEvent) => {
      if (!t0) return;
      const sc = scaleRef.current, w = Math.max(1, sc.plotRight - sc.plotLeft);
      let next: [number, number] | null = null;
      if (t0.mode === 'pinch' && e.touches.length >= 2) {
        e.preventDefault();
        const [a, b] = [e.touches[0], e.touches[1]], d = Math.max(10, Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY)), mid = local((a.clientX + b.clientX) / 2);
        const span = (t0.vEnd - t0.vStart) * (t0.d0 / d), left = t0.vMid - fracOf(sc, mid) * span;
        next = [left, left + span];
      } else if (e.touches.length === 1) {
        const a = e.touches[0], dx = a.clientX - t0.x0, dy = a.clientY - t0.y0;
        if (t0.mode === 'undecided') { if (Math.hypot(dx, dy) < 8) return; t0.mode = Math.abs(dx) > Math.abs(dy) ? 'pan' : 'pinch'; if (t0.mode === 'pinch') { t0 = null; return; } }
        if (t0.mode !== 'pan') return;
        e.preventDefault();
        const dv = (sc.reverse ? 1 : -1) * (dx / w) * (t0.vEnd - t0.vStart);
        next = [t0.vStart + dv, t0.vEnd + dv];
      }
      if (!next) return;
      const [s0, e0] = next;
      cancelAnimationFrame(frame);
      frame = requestAnimationFrame(() => setViewFromVRef.current(s0, e0));
    };
    const end = (e: TouchEvent) => { if (e.touches.length) begin(e); else t0 = null; };
    el.addEventListener('touchstart', begin, { passive: true });
    el.addEventListener('touchmove', onTouchMove, { passive: false });
    el.addEventListener('touchend', end); el.addEventListener('touchcancel', end);
    return () => {
      el.removeEventListener('wheel', onWheel);
      el.removeEventListener('touchstart', begin); el.removeEventListener('touchmove', onTouchMove);
      el.removeEventListener('touchend', end); el.removeEventListener('touchcancel', end);
      cancelAnimationFrame(frame);
    };
  }, []);

  const zoomBy = useCallback((factor: number) => {
    const c = (scale.vStart + scale.vEnd) / 2, half = (scale.vEnd - scale.vStart) / 2 * factor;
    setViewFromV(c - half, c + half);
  }, [scale, setViewFromV]);

  const resetZoom = useCallback(() => {
    const [s, e] = defaultView(currentGeneStart, currentGeneEnd, axis);
    setViewStart(s); setViewEnd(e);
  }, [currentGeneStart, currentGeneEnd, axis, defaultView]);

  // Keeps the current genomic window: the same bases stay in view, only the axis changes.
  const setIntrons = useCallback((v: 'real' | 'equal' | 'none') => {
    setEqualIntrons(v === 'equal'); setNoIntronsAsked(v === 'none');
    setJunctionOffsets({});
  }, []);

  // ---- Track management ----
  /** Samples "Show all" added and has not loaded yet (a track removed meanwhile leaves the set and is not loaded). */
  const showAllPending = useRef(new Set<number>());
  const removeTrack = useCallback((sid: number) => {
    showAllPending.current.delete(sid);
    if (sid < 0) { setGtexTracks(prev => prev.filter(t => t.sampleId !== sid)); return; }
    setTracks(prev => prev.filter(t => t.sampleId !== sid));
    reqSeq.current.set(sid, (reqSeq.current.get(sid) || 0) + 1); // drop in-flight responses
  }, []);

  /**
   * A linked sample shown brings its analysis: when a sample appears among the tracks (added, made primary, a session
   * loaded) or a link is made, the conditions of its analysis not shown yet are loaded too. A condition removed by
   * itself afterwards stays removed (only a sample appearing, or a new link, loads the others).
   */
  const seenTracks = useRef(new Set<number>());
  useEffect(() => {
    const now = new Set(tracks.map(t => t.sampleId));
    const fresh = [...now].filter(id => !seenTracks.current.has(id));
    seenTracks.current = now;
    for (const id of fresh) for (const m of links.find(l => l.sampleIds.includes(id))?.sampleIds ?? []) {
      if (now.has(m)) continue;
      const name = runSamples.find(x => x.id === m)?.name ?? sampleNames?.[m];
      if (name) { now.add(m); loadCoverage(m, name); }
    }
  }, [tracks]); // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => {
    const now = new Set(tracksRef.current.map(t => t.sampleId));
    for (const l of links) if (l.sampleIds.some(id => now.has(id))) for (const m of l.sampleIds) {
      if (now.has(m)) continue;
      const name = runSamples.find(x => x.id === m)?.name ?? sampleNames?.[m];
      if (name) { now.add(m); loadCoverage(m, name); }
    }
  }, [links]); // eslint-disable-line react-hooks/exhaustive-deps

  /** Load (or reload for a new gene) the GTEx profile of one tissue track. */
  const loadGtex = useCallback((sid: number, tissue: GtexTissue, geneName: string, geneId?: string) => {
    setGtexTracks(prev => prev.map(t => (t.sampleId === sid ? { ...t, loading: true, error: undefined } : t)));
    ds.getGtexProfile(geneName, geneId, tissue)
      .then(p => setGtexTracks(prev => prev.map(t => (t.sampleId === sid ? {
        ...t, loading: false, coverage: [], junctions: p.junctions,
        gtex: { tissue, dataset: p.dataset, unit: p.unit, warning: p.warning, tpm: p.tpm, lowCoverage: p.tpm != null && p.tpm < GTEX_MIN_TPM, exons: p.exons.map(e => ({ start: e.start, end: e.end })) },
      } : t))))
      .catch(e => setGtexTracks(prev => prev.map(t => (t.sampleId === sid ? { ...t, loading: false, coverage: [], junctions: [], error: e?.message || String(e) } : t))));
  }, [ds]);
  const addGtexTissue = useCallback((tissue: GtexTissue) => {
    setShowGtexPicker(false); setGtexSearch('');
    if (gtexTracks.some(t => t.gtex?.tissue.id === tissue.id)) return;
    const sid = gtexIdSeq.current--;
    setGtexTracks(prev => [...prev, { sampleId: sid, sampleName: tissue.name, coverage: [], junctions: [], loading: true, gtex: { tissue, dataset: 'gtex_v10', unit: '', tpm: null, lowCoverage: false } }]);
    setGtexFavourites(prev => { const next = [tissue.id, ...prev.filter(x => x !== tissue.id)].slice(0, 8); saveGtexFavourites(next); return next; });
    loadGtex(sid, tissue, currentGeneName, currentGeneId);
  }, [gtexTracks, loadGtex, currentGeneName, currentGeneId]);
  useEffect(() => {
    if (!showGtexPicker || gtexTissues) return;
    setGtexError(undefined);
    ds.getGtexTissues().then(setGtexTissues).catch(e => setGtexError(e?.message || String(e)));
  }, [showGtexPicker, gtexTissues]); // eslint-disable-line react-hooks/exhaustive-deps
  // a new gene: every tissue track is reloaded for it
  const gtexGeneRef = useRef(currentGeneName);
  useEffect(() => {
    if (gtexGeneRef.current === currentGeneName) return;
    gtexGeneRef.current = currentGeneName;
    for (const t of gtexTracks) if (t.gtex) loadGtex(t.sampleId, t.gtex.tissue, currentGeneName, currentGeneId);
  }, [currentGeneName, currentGeneId, gtexTracks, loadGtex]);
  /**
   * Sample tracks followed by the GTEx tissue tracks, as drawn. A tissue track's profile is the usage of
   * each exon (0–1) computed from the tissue's junction medians at both exon boundaries: GTEx's own collapsed gene
   * model, whatever the transcript shown, and the exons its junctions imply outside it; tissues
   * where the gene's median TPM is below GTEX_MIN_TPM show nothing but "low coverage".
   */
  /** One pooled track per sample group: summed coverage, summed junction reads, per-intron shares of every splicing event. */
  const groupTracks = useMemo((): TrackData[] => groups.map((g, gi) => {
    const members = g.sampleIds.map(sid => tracks.find(t => t.sampleId === sid)).filter((t): t is TrackData => !!t);
    const { junctions, samplesWith } = poolJunctions(members);
    const spanning = poolSpanning(members);
    const structural = poolStructural(members);
    const failed = members.filter(m => m.error && !m.coverage.length);
    const pending = g.sampleIds.filter(sid => !members.some(m => m.sampleId === sid) && runSamples.some(x => x.id === sid));
    const dna = g.sampleIds.length > 0 && g.sampleIds.every(sid => isDnaSample(sid));
    const sampledMembers = members.filter(m => m.sampled);
    const sampled = sampledMembers.length
      ? { rate: Math.max(...sampledMembers.map(m => m.sampled!.rate)), total: sampledMembers.reduce((a, m) => a + m.sampled!.total, 0), decoded: sampledMembers.reduce((a, m) => a + m.sampled!.decoded, 0) }
      : undefined;
    return {
      sampleId: GROUP_ID_BASE - g.id, sampleName: g.name || `Group ${g.id}`,
      coverage: sumCoverage(members.map(m => m.coverage)), junctions, spanning, sampled, structural,
      loading: members.some(m => m.loading) || pending.length > 0,
      error: failed.length ? `${failed.map(m => m.sampleName).join(', ')}: ${failed[0].error}` : undefined,
      group: { id: g.id, n: g.sampleIds.length, loaded: members.length, agg: aggregateJunctions(dna ? [] : junctions, tx, includeRetention && !dna ? spanning : undefined), samplesWith, color: g.color || TRACK_COLORS[gi % TRACK_COLORS.length], dna },
    };
  }), [groups, tracks, tx, runSamples, includeRetention, isDnaSample]);

  const displayTracks = useMemo(() => {
    const withProfile = gtexTracks.map(t => {
      if (!t.gtex || t.gtex.lowCoverage) return { ...t, coverage: [], junctions: t.gtex?.lowCoverage ? [] : t.junctions };
      // GTEx's own gene model (its collapsed exons: the tissue's profile does not change with the transcript shown; the
      // transcript's exons only when GTEx's could not be placed), and the exons the tissue's junctions imply outside it (an
      // acceptor followed by a donor within GTEX_ALT_EXON_MAX_BP: a cryptic exon), each at its usage from the junction
      // medians at its two boundaries; overlapping ones split at every boundary, the higher usage drawn
      const model = t.gtex.exons?.length ? t.gtex.exons : tx?.exons;
      if (!model) return t;
      const segs = model.map(e => ({ start: e.start, end: e.end }));
      const inModel = (a: number, b: number) => model.some(e => e.start < b && e.end > a);
      const donors = [...new Set(t.junctions.map(j => j.start))].sort((x, y) => x - y);
      for (const a of new Set(t.junctions.map(j => j.end))) {
        const b = donors.find(d => d > a);
        if (b != null && b - a <= GTEX_ALT_EXON_MAX_BP && !inModel(a, b)) segs.push({ start: a, end: b });
      }
      const usage = segs.map(sg => exonSiteUsage(sg, t.junctions).usage ?? 0);
      const cuts = [...new Set(segs.flatMap(sg => [sg.start, sg.end]))].sort((x, y) => x - y);
      const coverage: CoverageRun[] = [];
      for (let k = 0; k + 1 < cuts.length; k++) {
        const x = cuts[k], y = cuts[k + 1];
        let d = -1;
        segs.forEach((sg, i) => { if (sg.start <= x && sg.end >= y) d = Math.max(d, usage[i]); });
        coverage.push({ start: x, end: y, depth: Math.max(0, d) });
      }
      return { ...t, coverage };
    });
    return [...(viewMode === 'groups' ? groupTracks : tracks), ...withProfile];
  }, [tracks, gtexTracks, tx, viewMode, groupTracks]);

  // ---- Gene navigation ----
  /**
   * Shows a locus (1-based inclusive): a position gets a 1 kb window, a range is shown as typed plus `pad` on each side
   * (capped to the zoom limit). On another chromosome the gene at the locus (coding first, then the largest overlap)
   * becomes the queried gene; without one the window opens alone, in genomic (sense) orientation.
   */
  const goToLocus = useCallback(async (locus: { chrom: string; start: number; end: number }, pad = 0, around = 500) => {
    const point = locus.start === locus.end;
    let s = point ? Math.max(0, locus.start - 1 - around) : Math.max(0, locus.start - 1 - pad), e = point ? locus.start + around : locus.end + pad;
    if (e - s > MAX_VIEW_BP) { const c = (s + e) / 2; s = Math.max(0, Math.round(c - MAX_VIEW_BP / 2)); e = s + MAX_VIEW_BP; }
    let ax = axis;
    if (chromKey(locus.chrom) !== chromKey(currentChrom)) {
      // Another chromosome: the gene at the locus (coding first, then the largest overlap) becomes the queried gene
      const genes = await ds.getRegionGenes(locus.chrom, locus.start, locus.end).catch(() => [] as GeneModel[]);
      const ov = (g: GeneModel) => Math.min(g.end, locus.end) - Math.max(g.start, locus.start);
      const best = [...genes].sort((a, b) => Number(b.biotype === 'protein_coding') - Number(a.biotype === 'protein_coding') || ov(b) - ov(a))[0];
      setCurrentChrom(locus.chrom);
      setCurrentGeneId(undefined);
      let opened = false;
      if (best) {
        try {
          hintRef.current = { chrom: locus.chrom, start: best.start, end: best.end };
          const txData = await ds.getTranscript(best.gene_name, undefined, hintRef.current);
          const model = toTxModel(txData);
          setCurrentGeneName(txData.gene_name);
          setCurrentGeneStart(model.start); setCurrentGeneEnd(model.end);
          setTranscript(txData); setTranscriptMissing(false);
          ax = axisOf(model);
          opened = true;
        } catch (err) { console.warn('[sashimi] gene at the locus could not be opened:', err); }
      }
      if (!opened) {
        hintRef.current = undefined;
        setCurrentGeneName(`${locus.chrom}:${locus.start.toLocaleString('en-US')}`);
        setCurrentGeneStart(s); setCurrentGeneEnd(e);
        setTranscript(null); setTranscriptMissing(ds.contigs?.() ? 'no gene model at this locus' : 'no RefSeq gene at this locus');
        ax = LINEAR_AXIS;
      }
    }
    setLocusMark({ chrom: locus.chrom, start: locus.start - 1, end: locus.end });
    setViewFromV(ax.toV(s), ax.toV(e), ax);
    setJunctionOffsets({});
    setReloadTrigger(n => n + 1);
  }, [axis, currentChrom, equalIntrons, intronWidth, setViewFromV]); // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => { onNavigator?.((l, pad) => { void goToLocus(l, pad).catch(e => setSearchError(String((e as Error)?.message || e))); }); }, [goToLocus, onNavigator]);

  /**
   * On the model in view: a c./n. position or range (c.234, c.*30, c.234+5, c.123_125del), or an exon by its number
   * (12, exon 12, exons 3-5). Both are read on the transcript that is drawn, so they only mean anything while one is
   * open. Null when the view went there; else why not (not such a query: 'not a c. position or an exon number').
   */
  const goInGene = useCallback(async (query: string, opts?: { around?: number }): Promise<string | null> => {
    const cdna = parseCdna(query);
    const exonQ = cdna ? null : parseExonQuery(query);
    if (!cdna && !exonQ) return 'not a c. position or an exon number';
    // a transcript asked for at opening (initialSettings.transcriptId) is read on it, not on the default model drawn
    // while it loads: wait for it (a few seconds at most; then on the model drawn, which the gene model names)
    const want = wantedTxRef.current;
    for (let i = 0; want && i < 80 && txRef.current?.transcriptId !== want && (wantedTxRef.current || i < 2); i++) await new Promise(r => setTimeout(r, 100));
    const model = txRef.current;
    if (!model) return cdna ? 'a c. position is read on a transcript: open a gene first' : 'an exon number is read on a transcript: open a gene first';
    const r = cdna ? cdnaGenomicRange(cdna, model) : exonGenomicRange(exonQ!, model);
    if ('error' in r) return r.error;
    // a single base opens the 1 kb window goToLocus gives a point; an exon or a range gets enough flanking intron to
    // show both of its splice sites
    const pad = r.end - r.start > 1 ? Math.max(100, Math.round((r.end - r.start) * 0.25)) : 0;
    // a single base: the window around it (500 bases each side unless asked: a phone reads its letters closer)
    const one = r.end - r.start <= 1;
    await goToLocus({ chrom: model.chrom, start: r.start + 1, end: one ? r.start + 1 : r.end }, pad, opts?.around);
    return null;
  }, [goToLocus]);
  useEffect(() => { onInGeneNavigator?.(goInGene); }, [goInGene, onInGeneNavigator]);
  // the window and the mark set as the initial state sets them (initialView, initialMark), and No introns as its pill does
  const viewControl = useMemo<ViewControl>(() => ({
    show: (v, mark) => {
      setViewStart(Math.max(0, v.start - 1)); setViewEnd(Math.max(v.end, v.start));
      setLocusMark(mark ? { chrom: currentChrom, start: mark.start - 1, end: mark.end } : null);
    },
    noIntrons: (on: boolean) => setIntrons(on ? 'none' : 'real'),
  }), [currentChrom, setIntrons]);
  useEffect(() => { onViewControl?.(viewControl); }, [viewControl, onViewControl]);

  const navigateToGene = useCallback(async () => {
    const query = geneSearch.trim();
    if (!query) return;
    setGeneSearchLoading(true);
    setSearchError(null);
    try {
      const locus = parseLocus(query, ds.contigs?.());
      if (locus) {
        await goToLocus(locus);
        setGeneSearch('');
        setGeneSearchLoading(false);
        return;
      }
      // a place of the model in view (goInGene): neither can be confused with a gene symbol or with chr:pos, which is
      // why they are tried here and not before parseLocus
      if (parseCdna(query) || parseExonQuery(query)) {
        const err = await goInGene(query);
        if (err) setSearchError(err); else setGeneSearch('');
        setGeneSearchLoading(false);
        return;
      }

      const isEnsg = query.toUpperCase().startsWith('ENSG');
      const txData = await ds.getTranscript(query, isEnsg ? query : undefined, undefined, { onLocus: l => readAheadRef.current(l) });
      const model = toTxModel(txData);
      hintRef.current = { chrom: txData.chrom, start: txData.start, end: txData.end };
      setLocusMark(null);
      setCurrentGeneName(txData.gene_name);
      setCurrentGeneId(undefined);
      setCurrentChrom(txData.chrom);
      setCurrentGeneStart(model.start);
      setCurrentGeneEnd(model.end);
      setTranscript(txData);
      const ax = axisOf(model);
      const [s, e] = defaultView(model.start, model.end, ax);
      setViewStart(s); setViewEnd(e);
      setJunctionOffsets({});
      setReloadTrigger(n => n + 1);
      setGeneSearch('');
    } catch (e: any) {
      // not found: keep the current view, say why
      const m = String(e?.message || e || 'not found').replace(/^Error:\s*/, '');
      // a network failure says nothing about the term: say what could not be reached and what still works
      setSearchError(/failed to fetch|networkerror|load failed/i.test(m) ? `"${query}": the gene lookup could not be reached (network). A position works without it: chr17:43044295-43125483` : m);
    }
    setGeneSearchLoading(false);
  }, [geneSearch, equalIntrons, intronWidth, defaultView, goToLocus, goInGene]); // eslint-disable-line react-hooks/exhaustive-deps

  /** Centres the view on a known variant; on another chromosome the gene at the variant is opened first (the window alone, sense orientation, when there is none). */
  const jumpToVariant = useCallback((v: KnownVariant) => {
    if (v.chrom && chromKey(v.chrom) !== chromKey(currentChrom)) {
      const pad = isPointVariant(v) ? 0 : Math.max(50, Math.round((v.end - v.start) * 0.1));
      setGeneSearchLoading(true); setSearchError(null);
      goToLocus({ chrom: v.chrom, start: v.start + 1, end: v.end }, pad).catch((e: any) => setSearchError(String(e?.message || e))).finally(() => setGeneSearchLoading(false));
      return;
    }
    const span = v.end - v.start;
    let s: number, e: number;
    if (isPointVariant(v)) { const half = Math.min(500, Math.max(MIN_V_SPAN, (viewEnd - viewStart) / 2)); s = Math.floor((v.start + v.end) / 2 - half); e = Math.ceil((v.start + v.end) / 2 + half); }
    else { const m = Math.max(50, Math.round(span * 0.1)); s = v.start - m; e = v.end + m; }
    if (e - s > MAX_VIEW_BP) { const c = (s + e) / 2; s = Math.round(c - MAX_VIEW_BP / 2); e = Math.round(c + MAX_VIEW_BP / 2); }
    setViewFromV(axis.toV(Math.max(0, s)), axis.toV(e));
  }, [axis, setViewFromV, viewStart, viewEnd, currentChrom, goToLocus]);

  // ---- SVG export (white background, full plot) ----
  const exportSvg = useCallback(() => {
    if (!svgRef.current) return;
    const blob = new Blob([serializePlotSvg(svgRef.current)], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `sashimi_${currentGeneName}_${currentChrom}_${viewStart + 1}-${viewEnd}${noIntrons ? '_no-introns' : equalIntrons ? '_equal-introns' : ''}.svg`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }, [currentGeneName, currentChrom, viewStart, viewEnd, equalIntrons, noIntrons]);

  // ======================== Derived rendering data ========================

  const globalMaxDepth = useMemo(
    () => Math.max(1, ...tracks.map(t => trackMaxDepth(t, viewStart, viewEnd))),
    [tracks, viewStart, viewEnd],
  );

  /** Junction keys seen (above threshold) in the comparison tracks, for "unique to primary" highlighting. */
  /** Tracks compared for the "unique to the first track" highlight: the samples, or the groups in aggregate view. */
  const comparedTracks = viewMode === 'groups' ? groupTracks : tracks;
  /** Comparison tracks that can carry junctions: DNA tracks are left out, otherwise every junction of the primary would look unique. */
  /** the primary analysis (the first track and its linked conditions, samples view): judged together, never against each other */
  const primaryOwn = useMemo(() => (viewMode === 'groups' ? new Set([comparedTracks[0]?.sampleId]) : primaryAnalysis(comparedTracks.map(t => t.sampleId), links).own), [comparedTracks, links, viewMode]);
  const rnaOthers = useMemo(() => comparedTracks.filter((t, i) => i > 0 && !primaryOwn.has(t.sampleId) && !isDnaTrack(t)), [comparedTracks, isDnaTrack, primaryOwn]);
  const otherTrackJunctionKeys = useMemo(() => {
    const keys = new Set<string>();
    for (const t of rnaOthers) for (const j of t.junctions) if (j.count >= minJunctionCount) keys.add(junctionKey(j));
    return keys;
  }, [rnaOthers, minJunctionCount]);

  const plotRight = PLOT_LEFT + plotWidth;

  // ---- Reads track (memoised: thousands of nodes must not re-render on hover) ----
  /** Tooltip text for a variant site. */
  const siteLabel = useCallback((st: VariantSite) => {
    const what = st.kind === 'snv' ? `${st.ref}>${st.alt}` : st.kind === 'ins' ? `insertion ${st.alt} bp` : `deletion ${st.alt.slice(1)} bp`;
    const k = knownSnp(st);
    return `${currentChrom}:${(st.pos + 1).toLocaleString('en-US')} · ${what} · ${st.alt_count}/${st.depth} reads (${(st.vaf * 100).toFixed(0)} %)${st.anti ? ' of the gene\'s strand' : ''}` +
      (st.anti ? `\nopposite strand: ${st.anti.alt}/${st.anti.depth} reads${st.anti.depth ? ` (${Math.round((100 * st.anti.alt) / st.anti.depth)} %)` : ''}` : '') +
      (k ? `\nknown common variant ${k.id} · max AF ${(k.maxAf * 100).toFixed(1)} %` : showSnps && visibleSnps.length ? '\nnot a common variant (dbSNP 155 common)' : '');
  }, [currentChrom, knownSnp, showSnps, visibleSnps.length]);

  /**
   * The reference rows over the view, from `top` down: the amino acids of the MANE CDS (codon by codon, once letters
   * are legible), the transcript strand of a minus-strand gene drawn 5′→3′, and the + strand bases: bars from 1 px per
   * base, letters from 7 px. Only the exons in equal-intron mode (compressed introns and flanks have no linear scale).
   * Drawn by the sequence strip under the gene model and above the reads.
   */
  const sequenceRows = (ref: { start: number; seq: string } | null | undefined, top: number, aaMinPx = 7) => {
    const segments: [number, number][] = [];
    if (ref) {
      const refEnd = ref.start + ref.seq.length;
      if (axis.kind === 'equal-intron' && tx) {
        for (const ex of tx.exons) {
          const a = Math.max(viewStart, ref.start, ex.start), b = Math.min(viewEnd, refEnd, ex.end);
          if (b > a) segments.push([a, b]);
        }
      } else {
        segments.push([Math.max(viewStart, ref.start), Math.min(viewEnd, refEnd)]);
      }
    }
    const pxPerBaseOf = (from: number) => Math.abs(scale.x(from + 1) - scale.x(from));
    const basePx = (pos: number) => { const a = scale.x(pos), b = scale.x(pos + 1); return { left: Math.min(a, b), w: Math.max(1, Math.abs(b - a)) }; };
    const aaShown = segments.some(([from, to]) => to - from <= SEQ_MAX_BP && pxPerBaseOf(from) >= aaMinPx);
    // one row of amino acids per coding gene over the view: the gene drawn, then its neighbours (their own models), each
    // in its own reading frame and orientation
    const aaModels: TxModel[] = [];
    if (ref && aaShown) {
      const cands: TxModel[] = [...(tx ? [tx] : []), ...(axis.kind === 'equal-intron' || neighbours?.chrom !== currentChrom ? [] : neighbours.models)];
      for (const m of cands) {
        if (m.cdsStart == null || m.cdsEnd == null || m.cdsEnd <= Math.max(viewStart, ref.start) || m.cdsStart >= Math.min(viewEnd, ref.start + ref.seq.length)) continue;
        if (aaModels.some(x => x.geneName === m.geneName)) continue;
        aaModels.push(m);
      }
    }
    const aaRowH = aaModels.length * AA_ROW_H;
    const revRowH = ref && reverse ? READS_SEQ_ROW_H : 0;
    const seqRowH = ref ? READS_SEQ_ROW_H : 0;
    const els: JSX.Element[] = [];
    aaModels.forEach((model, row) => {
      if (!ref) return;
      const rowY = top + row * AA_ROW_H;
      const gene = aaModels.length > 1 ? `${model.geneName} · ` : '';
      const seen = new Set<number>();
      for (const [from, to] of segments) {
        if (to - from > SEQ_MAX_BP || pxPerBaseOf(from) < aaMinPx) continue;
        for (const c of codonsInWindow(model, ref.seq, ref.start, from, to)) {
          if (seen.has(c.index)) continue;
          seen.add(c.index);
          const fill = c.aa === '*' ? AA_STOP_COLOR : c.index === 1 && c.aa === 'M' ? AA_START_COLOR : AA_FILLS[c.index % 2];
          const title = gene + (c.aa === '*' ? `stop codon (codon ${c.index})` : `${AA_NAMES[c.aa] ?? c.aa}${c.aa !== 'X' ? ` (${c.aa})` : ''} · codon ${c.index}${c.segments.length > 1 ? ' · spans a splice junction' : ''}`);
          // the parts of a codon over a splice junction, one box where they touch (the introns removed)
          const spans: { left: number; w: number }[] = [];
          for (const sp of c.segments.map(([gs, ge]) => { const a = scale.x(gs), b = scale.x(ge); return { left: Math.min(a, b), w: Math.abs(b - a) }; }).sort((x, y) => x.left - y.left)) {
            const last = spans[spans.length - 1];
            if (last && sp.left - (last.left + last.w) < 0.5) last.w = sp.left + sp.w - last.left; else spans.push(sp);
          }
          const widest = spans.reduce((best, sp) => (sp.w > best.w ? sp : best), spans[0]);
          els.push(
            <g key={`aa${row}:${c.index}`}>
              <title>{title}</title>
              {spans.map((sp, k) => <rect key={k} x={sp.left + 0.5} y={rowY + 2} width={Math.max(1, sp.w - 1)} height={AA_ROW_H - 4} rx={2.5} fill={fill} opacity={c.aa === '*' || (c.index === 1 && c.aa === 'M') ? 0.9 : 0.75} />)}
              {widest.w >= 9 && <text x={widest.left + widest.w / 2} y={rowY + AA_ROW_H - 4.5} textAnchor="middle" fill={c.aa === '*' || (c.index === 1 && c.aa === 'M') ? '#ffffff' : INK.text} fontSize={10} fontWeight={700}>{c.aa}</text>}
            </g>,
          );
        }
      }
    });
    let note = '';
    if (ref) {
      const revY = top + aaRowH, rowY = revY + revRowH;
      let drawn = false;
      for (const [from, to] of segments) {
        if (to - from > SEQ_MAX_BP) continue;
        const pxPerBase = pxPerBaseOf(from);
        if (pxPerBase < 1) continue;
        drawn = true;
        for (let pos = from; pos < to; pos++) {
          const base = ref.seq[pos - ref.start];
          const { left, w } = basePx(pos);
          els.push(<rect key={`rb${pos}`} x={left} y={rowY + 2} width={Math.max(0.5, w - (w > 3 ? 0.5 : 0))} height={seqRowH - 4} fill={BASE_COLORS[base] || BASE_COLORS.N} opacity={pxPerBase >= 7 ? 0.22 : 0.85} />);
          if (pxPerBase >= 7) els.push(<text key={`rt${pos}`} x={left + w / 2} y={rowY + seqRowH - 5} textAnchor="middle" fill={BASE_COLORS[base] || BASE_COLORS.N} fontSize={Math.min(11, pxPerBase * 0.9)} fontWeight={700}>{base}</text>);
          if (revRowH) {
            const comp = COMPLEMENT[base] || 'N';
            els.push(<rect key={`vb${pos}`} x={left} y={revY + 2} width={Math.max(0.5, w - (w > 3 ? 0.5 : 0))} height={revRowH - 4} fill={BASE_COLORS[comp] || BASE_COLORS.N} opacity={pxPerBase >= 7 ? 0.22 : 0.85} />);
            if (pxPerBase >= 7) els.push(<text key={`vt${pos}`} x={left + w / 2} y={revY + revRowH - 5} textAnchor="middle" fill={BASE_COLORS[comp] || BASE_COLORS.N} fontSize={Math.min(11, pxPerBase * 0.9)} fontWeight={700}>{comp}</text>);
          }
        }
      }
      if (!drawn) note = axis.kind === 'equal-intron' ? 'reference · zoom in to see exon bases (introns are compressed)' : 'reference · zoom in to see bases';
    }
    return { aaRowH, aaModels, revRowH, seqRowH, els, note, drawn: els.length > 0 };
  };

  type ReadsTrack = {
    height: number;
    /** the track, or (in motion) the track given the transform that places its reads, built on `shift`, on the view */
    el: JSX.Element | ((xf: string) => JSX.Element);
    shift?: Scale;
    sites: VariantSite[]; /** reads of the window are shown (not a placeholder message) */ loaded: boolean; /** only an arc's or a variant's supporting reads: `sites` are theirs */ subset?: boolean;
  };
  /**
   * The reads track in motion. At rest the reads are packed and drawn for the view itself. Once the view moves again
   * within READS_SETTLE_MS of its last move (a pan or zoom gesture), the raw reads are laid out once over two views (the
   * anchored scale, livePan) and that layer is only moved by a transform at each frame; it is laid out again when the
   * view leaves it (or is zoomed in more than twice), and for the view itself once the view rests. Meanwhile the track
   * keeps its height, row height, rows at most, header and variant sites from rest. A single move (a click on a gene, a
   * step) is drawn for the view at once, as before.
   */
  const readsMotion = useRef({ key: '', chrom: '', at: -Infinity, moving: false, layer: null as Scale | null });
  const readsRest = useRef(new Map<number, { chrom: string; span: number; height: number; info: string; fresh: boolean; sites: VariantSite[]; rowH: number; nRows: number }>());
  const [, readsSettled] = useReducer((x: number) => x + 1, 0);
  const readsViewKey = `${currentChrom}:${viewStart}-${viewEnd}`;
  {
    const m = readsMotion.current;
    if (m.key !== readsViewKey) {
      const now = performance.now();
      m.moving = m.chrom === currentChrom && now - m.at < READS_SETTLE_MS;
      m.at = now; m.key = readsViewKey; m.chrom = currentChrom;
    }
    const panOk = m.moving && showReads && !collapseReads && readsSampleIds.length > 0 && readsSampleIds.every(sid => readsRest.current.get(sid)?.chrom === currentChrom);
    m.layer = !panOk ? null : m.layer && panLayerHolds(m.layer, scale) ? m.layer : livePan;
  }
  const readsLayer = readsMotion.current.layer;
  useEffect(() => {
    if (!readsMotion.current.moving) return;
    const id = window.setTimeout(() => { readsMotion.current.moving = false; readsMotion.current.layer = null; readsSettled(); }, READS_SETTLE_MS);
    return () => window.clearTimeout(id);
  }, [readsViewKey]);
  /** where the reads are laid out: the view (at rest), or the layer in motion over its genomic stretch */
  const readsLay = useMemo(() => {
    if (!readsLayer) return { rsc: scale, vLo: viewStart, vHi: viewEnd, pan: false };
    const a = axis.fromV(readsLayer.vStart), b = axis.fromV(readsLayer.vEnd);
    return { rsc: readsLayer, vLo: Math.floor(Math.min(a, b)), vHi: Math.ceil(Math.max(a, b)), pan: true };
  }, [readsLayer ?? scale]); // eslint-disable-line react-hooks/exhaustive-deps
  /** One reads track per shown sample (Map in track order); each is drawn under its sample's coverage track. */
  const readsTracks = useMemo((): Map<number, ReadsTrack> => {
    const out = new Map<number, ReadsTrack>();
    if (!showReads) return out;
    const { rsc, vLo, vHi, pan } = readsLay;
    const yOff = 0; // drawn in local coordinates; placed under its sample's coverage track with a translate
    const build = (sid: number): ReadsTrack => {
    const rest = pan ? readsRest.current.get(sid)! : null;
    if (!pan) readsRest.current.delete(sid);   // set again below once its raw reads are drawn
    const span = rest ? rest.span : vHi - vLo;
    const name = tracks.find(t => t.sampleId === sid)?.sampleName ?? '';
    const clipId = `${idPrefix}sashimi-clip-reads-${sid}`;
    const frame = (h: number) => <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />;
    const filtered = !!supportFor(sid) && !collapseReads;
    const header = (text: string, color = INK.muted) => (
      <text x={PLOT_LEFT + 8} y={yOff + 14} fontSize={10}>
        <tspan fill={INK.text} fontWeight={700}>{collapseReads ? (haplotypes === 'any' ? 'Consensus reads' : 'Haplotypes') : filtered ? 'Supporting reads' : 'Reads'}</tspan>
        {filtered && (
          <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setReadsSupport(null); }}>
            {'  '}✕ all reads<title>Back to every read of the window</title>
          </tspan>
        )}
        <tspan fill={color}>{'  '}{name}{name ? ' · ' : ''}{text}</tspan>
      </text>
    );
    const message = (text: string, color?: string) => ({ height: 36, el: <g key={`reads${sid}`} fontFamily={FONT}>{frame(36)}{header(text, color)}</g>, sites: [] as VariantSite[], loaded: false });

    if (span > readsWindow) return message(`zoom in below ${formatBp(readsWindow)} to load reads (window is ${formatBp(span)}), or widen the reads window`);
    const mode = collapseReads ? 'collapsed' : 'reads';
    const entry = readsData[sid];
    const current = entry && entry.fetched.chrom === currentChrom && entry.mode === mode ? entry.data : null;
    if (readsError[sid] && !current) return message(readsError[sid]!, UNIQUE_COLOR);
    if (!current) return message(collapseReads ? (haplotypes === 'any' ? 'collapsing reads…' : 'phasing reads…') : 'loading reads…');
    // The entry answers the window and the options in force; an older one (a request still running, or one that failed)
    // keeps its reads on screen while the new answer comes, but its variant sites are not the window's: none go to the coverage.
    const fresh = rest ? rest.fresh : !!entry && covers(entry.fetched, { chrom: currentChrom, start: vLo, end: vHi, minMapq, secondary: showSecondary, minLen: minReadLength ?? 0 }) &&
      entry.support === (mode === 'reads' ? supportFor(sid)?.key : undefined) && entry.minLen === (minReadLength ?? undefined) &&
      entry.minVaf === minVafOf(sid) && entry.minIndel === minIndelBp && entry.longVaf === longReadMinVafPct &&
      (mode === 'reads' || (entry.minSupport === minGroupReadsOf(sid) && entry.haplotypes === haplotypes && entry.phaseSource === phaseSource && entry.strands === (senseOf(sid) ?? undefined)));

    const ref = current.reference;
    // Strands shown on a stranded sample: a read's strand under the library's orientation, the opposite strand's reads
    // tinted and packed after the others, the variant sites counted on the gene's strand only (the other's in the tooltip)
    const sensePick = senseOf(sid);
    const antiOf = sensePick ? (r: AlignedRead) => (plusStrand(r.f) ? 'plus' : 'minus') !== sensePick : null;
    // only the supporting reads of an arc or a variant: the variants they carry, called from them (at least 3 of them
    // and Min VAF of those over the site), take the place of the window's in the variants track and the stars: the
    // variant picked reads ~100 %, a variant in cis with it high, one in trans or elsewhere not at all
    const subset = mode === 'reads' && !!entry?.support;
    let sites: VariantSite[] = rest ? rest.sites : fresh ? (current.sites || []).filter(st => st.pos >= vLo && st.pos < vHi) : [];
    if (antiOf && fresh && mode === 'reads' && !rest) {
      const senseReads = current.reads.filter(r => !antiOf(r)), antiReads = current.reads.filter(antiOf);
      const long = !!current.long_reads, minVaf = long ? Math.min(1, Math.max(0, longReadMinVafPct / 100)) : minVafOf(sid);
      sites = callSites(senseReads, vLo, vHi, ref?.seq ?? null, ref?.start ?? 0, 3, minVaf, 20, long ? minIndelBp : 1);
      if (sites.length) {
        const altOf = new Map(callSites(antiReads, vLo, vHi, ref?.seq ?? null, ref?.start ?? 0, 1, 0, 20, long ? minIndelBp : 1).map(x => [`${x.pos}\t${x.kind}\t${x.alt}`, x]));
        const depthAt = (pos: number) => { let n = 0; for (const r of antiReads) if (r.s <= pos && r.e > pos && r.b.some(([bs, be]) => bs <= pos && be > pos)) n++; return n; };
        sites = sites.map(st => { const a = altOf.get(`${st.pos}\t${st.kind}\t${st.alt}`); return { ...st, anti: { alt: a?.alt_count ?? 0, depth: a?.depth ?? depthAt(st.pos) } }; });
      }
    }
    const sitesRowH = 0; // stars are drawn in a strip above the sample's sashimi track, not here
    const basePx = (pos: number) => { const a = rsc.x(pos), b = rsc.x(pos + 1); return { left: Math.min(a, b), w: Math.max(1, Math.abs(b - a)) }; };

    // no reference rows over the reads: the sequence strip under the gene model shows the bases and amino acids already
    const aaRowH = 0, revRowH = 0, seqRowH = 0;
    const bodyTop = yOff + READS_HEADER_H + sitesRowH + aaRowH + revRowH + seqRowH;

    const refSourceLabel: Record<string, string> = { fasta: 'REFERENCE_FASTA', ensembl: 'Ensembl (server)', browser: 'UCSC API (browser)' };
    const commonInfo = (ref ? ` · reference: ${refSourceLabel[current.reference_source ?? ''] ?? current.reference_source}` : ' · no reference genome (no REFERENCE_FASTA on the server, and the browser could not fetch bases from the UCSC / Ensembl APIs); mismatches only from MD tags') +
      (sites.length ? ` · ${sites.length} variant site${sites.length > 1 ? 's' : ''} ★` : '') + (readsLoading[sid] ? ' · updating…' : !fresh && readsError[sid] ? ` · could not update: ${readsError[sid]}` : !fresh ? ' · updating…' : '');

    const wrap = (height: number, info: string, body: JSX.Element[], _bodyHeight: number) => ({
      height,
      sites,
      loaded: true,
      subset,
      el: (
        <g key={`reads${sid}`} fontFamily={FONT}>
          <defs><clipPath id={clipId}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={height} /></clipPath></defs>
          {frame(height)}
          {header(info, !fresh && readsError[sid] ? UNIQUE_COLOR : undefined)}
          <g clipPath={`url(#${clipId})`}>{body}</g>
        </g>
      ),
    });

    /**
     * The collapsed rows of one answer from `bodyTop` down: the whole window, or with the strands split the gene's strand
     * and then the opposite one's, each phased or grouped on its own reads (ReadsOptions.strands)
     */
    type CollapsedAnswer = Pick<ReadsResponse, 'total' | 'shown' | 'sites' | 'groups' | 'phase' | 'haplotypes'>;
    const collapsedPart = (current: CollapsedAnswer, bodyTop: number): { rows: JSX.Element[]; bodyHeight: number; info: string } | null => {
      // ======================= Collapsed mode, two haplotypes: consensus rows =======================
      // From the file's haplotags (HP/PS) or the in-page phasing: each phase set gets one row per haplotype, the consensus
      // of its reads (covered stretches, the variants at least half of them carry); sets side by side share a lane.
      if (collapseReads && current.haplotypes) {
        const hv = current.haplotypes;
        const ph = current.phase;
        const rowStep = GROUP_ROW_H + 4;
        const unit = hv.source === 'tags' ? 'reads' : 'fragments';
        const sets = hv.sets.filter(st => st.end > vLo && st.start < vHi);
        const laneEnd: number[] = [], laneOf: number[] = [];
        for (const st of sets) { let k = laneEnd.findIndex(e => e <= st.start); if (k < 0) { k = laneEnd.length; laneEnd.push(0); } laneEnd[k] = st.end; laneOf.push(k); }
        const hapsPerLane = laneEnd.map(() => 2);
        sets.forEach((st, i) => { hapsPerLane[laneOf[i]] = Math.max(hapsPerLane[laneOf[i]], st.haps.length); });
        const laneTop: number[] = [];
        let hapRows = 0;
        for (const n of hapsPerLane) { laneTop.push(hapRows); hapRows += n; }
        const posTxt = (p: number) => `${currentChrom}:${(p + 1).toLocaleString('en-US')}`;
        const siteTxt = (x: VariantSite) => x.kind === 'snv' ? `${posTxt(x.pos)} ${x.ref}>${x.alt}` : x.kind === 'ins' ? `${posTxt(x.pos)} insertion of ${x.length} bp` : `${posTxt(x.pos)} deletion of ${x.length} bp`;
        const rows: JSX.Element[] = [];
        sets.forEach((st, i) => {
          const a = rsc.x(st.start), z = rsc.x(st.end), setLeft = Math.min(a, z);
          st.haps.forEach((h, hi) => {
            const row = laneTop[laneOf[i]] + hi;
            const top = bodyTop + 4 + row * rowStep, mid = top + GROUP_ROW_H / 2;
            // the set's hue (the file's PS, or the block's rank for the page's own phasing), HP 1 the darker
            const tone = hv.source === 'tags' ? psTone(st.ps) : PS_TONES[i % PS_TONES.length];
            const color = h.hap === 1 ? tone.ink : h.hap === 2 ? tone.hp[0] : HAP_COLORS[(h.hap - 1) % HAP_COLORS.length];
            const parts: JSX.Element[] = [];
            for (const [cs, ce] of h.covered) {
              const x1 = rsc.x(cs), x2 = rsc.x(ce);
              parts.push(<rect key={`c${cs}`} x={Math.min(x1, x2)} y={top + 3} width={Math.max(1, Math.abs(x2 - x1))} height={GROUP_ROW_H - 6} fill={READ_FILL} rx={1} />);
            }
            // splice junctions of the haplotype (RNA): a line across each intron, an arc over the introns of another
            // junction (an exon skip); in the haplotype's colour where the two haplotypes use it differently
            const js = (h.junctions ?? []).filter(j => j.end > vLo && j.start < vHi);
            for (const j of js) {
              const x1 = rsc.x(j.start), x2 = rsc.x(j.end), l = Math.min(x1, x2), r = Math.max(x1, x2);
              const al = st.allelic?.find(a => a.start === j.start && a.end === j.end);
              const nested = js.some(o => o !== j && o.start >= j.start && o.end <= j.end);
              const stroke = al ? color : '#5b6b7e', sw = al ? 2 : 1.2, op = Math.max(0.35, j.psi);
              const pctTxt = (x: number) => `${Math.round(x * 100)} %`;
              const tip = `${junctionContext({ start: j.start, end: j.end, count: j.n }).info.label} (${posTxt(j.start)}-${j.end.toLocaleString('en-US')}): ${j.n.toLocaleString('en-US')} fragment${j.n === 1 ? '' : 's'} of H${h.hap} carry it, ${j.other.toLocaleString('en-US')} go another way at its donor or acceptor (${pctTxt(j.psi)})` +
                (al ? `\nused differently by the haplotypes: H1 ${pctTxt(al.psi[0])} (${al.n[0]} of ${al.n[0] + al.other[0]}), H2 ${pctTxt(al.psi[1])} (${al.n[1]} of ${al.n[1] + al.other[1]}), Fisher p = ${al.p < 1e-4 ? al.p.toExponential(0) : al.p.toFixed(4)}: a splice change in cis with this haplotype's alleles` : '');
              const peak = top + 1;
              parts.push(
                <g key={`j${j.start}-${j.end}`}><title>{tip}</title>
                  {nested
                    ? <path d={`M${l},${mid} Q${(l + r) / 2},${peak - 6} ${r},${mid}`} fill="none" stroke={stroke} strokeWidth={sw} opacity={op} />
                    : <line x1={l} y1={mid} x2={r} y2={mid} stroke={stroke} strokeWidth={sw} opacity={op} />}
                  {r - l > 26 && <text x={(l + r) / 2} y={nested ? peak + 1 : mid - 2.5} textAnchor="middle" fill={al ? color : INK.muted} fontSize={8} fontWeight={al ? 700 : 400}>{j.n}</text>}
                </g>);
            }
            for (const x of h.sites) {
              const tip = `${siteTxt(x)} · carried by ${x.alt_count} of ${x.depth} reads of H${h.hap}`;
              if (x.kind === 'del') {
                const x1 = rsc.x(x.pos), x2 = rsc.x(x.pos + x.length), l = Math.min(x1, x2), w = Math.max(1, Math.abs(x2 - x1));
                parts.push(<g key={`d${x.pos}-${x.length}`}><title>{tip}</title><rect x={l} y={top + 2} width={w} height={GROUP_ROW_H - 4} fill={INK.bg} /><line x1={l} y1={mid} x2={l + w} y2={mid} stroke="#111827" strokeWidth={2} /></g>);
              } else if (x.kind === 'ins') {
                const xi = rsc.x(x.pos);
                parts.push(<g key={`i${x.pos}-${x.length}`}><title>{tip}</title><rect x={xi - 1} y={top + 1} width={2} height={GROUP_ROW_H - 2} fill={INSERTION_COLOR} /></g>);
              } else {
                const { left, w } = basePx(x.pos);
                const ww = Math.max(w, 2);
                parts.push(
                  <g key={`m${x.pos}${x.alt}`}><title>{tip}</title>
                    <rect x={left + w / 2 - ww / 2} y={top + 3} width={ww} height={GROUP_ROW_H - 6} fill={BASE_COLORS[x.alt] || BASE_COLORS.N} />
                    {w >= 7 && <text x={left + w / 2} y={top + GROUP_ROW_H - 5.5} textAnchor="middle" fill="#fff" fontSize={Math.min(9, w)} fontWeight={700}>{x.alt}</text>}
                  </g>);
              }
            }
            const label = `H${h.hap} · ${st.id} · ${h.reads.toLocaleString('en-US')} ${unit}`;
            const lx = Math.min(plotRight - label.length * 5.4 - 20, Math.max(PLOT_LEFT + 3, setLeft + 3)), lw = label.length * 5.4 + 16;
            parts.push(
              <g key="lab">
                <rect x={lx} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.92} />
                <rect x={lx + 3} y={mid - 4} width={7} height={8} rx={1.5} fill={color} />
                <text x={lx + 13} y={mid + 3.5} fill={INK.text} fontSize={9} fontWeight={700}>{label}</text>
              </g>);
            const variants = h.sites.map(siteTxt);
            const title = `H${h.hap} of ${st.id} (${posTxt(st.start)}-${st.end.toLocaleString('en-US')}): consensus of ${h.reads.toLocaleString('en-US')} ${hv.source === 'tags' ? `reads tagged HP ${h.hap}` : 'fragments phased to this haplotype'}` +
              (h.pc != null ? ` · median PC ${h.pc}` : '') +
              `\nvariants carried by at least half of them: ${variants.length ? variants.slice(0, 15).join(', ') + (variants.length > 15 ? ` … (${variants.length})` : '') : 'none (reference)'}` +
              `\ngrey where at least ${HAP_MIN_DEPTH} of its reads cover, blank where fewer` +
              (sets.length > 1 ? '\nhaplotypes are linked within a phase set, not across: H1 here is unrelated to H1 of another set' : '');
            rows.push(<g key={`${st.id}h${h.hap}`}><title>{title}</title>{parts}</g>);
          });
          if (i > 0) rows.push(<line key={`sep${st.id}`} x1={setLeft} y1={bodyTop + 2} x2={setLeft} y2={bodyTop + 4 + hapRows * rowStep} stroke={INK.faint} strokeWidth={1} strokeDasharray="3 3"><title>{`${st.id} starts: the haplotypes are not linked across this line`}</title></line>);
        });
        let ri = hapRows;
        // heterozygous sites the haplotypes do not split, and (in-page phasing) the unphased ones
        const why: Record<UnphasedSite['reason'], string> = { low: `below ${HET_MIN * 100} % alternate allele: mosaic, subclonal or errors`, unlinked: 'no fragment links it to another heterozygous site', conflict: 'the links contradict each other' };
        const flagged = [
          ...hv.notSplit.map(n => ({ pos: n.pos, text: `${posTxt(n.pos)} ${n.alt}: not split by the haplotypes of ${n.set} (alternate allele on ${n.fractions.map(f => `${Math.round(f * 100)} %`).join(' / ')} of the H1 / H2 ${unit}): mis-phased, mosaic, a third haplotype or a collapsed duplication` })),
          ...(ph ? ph.unphased.map(u => ({ pos: ph.sites[u.site].pos, text: `${posTxt(ph.sites[u.site].pos)} ${ph.sites[u.site].alt} (${(ph.sites[u.site].vaf * 100).toFixed(0)} % of ${ph.sites[u.site].depth} reads): unphased, ${why[u.reason]}` })) : []),
        ].filter(f => f.pos >= vLo && f.pos < vHi);
        if (flagged.length) {
          const top = bodyTop + 4 + ri * rowStep, mid = top + GROUP_ROW_H / 2;
          ri++;
          const parts = flagged.map((f, k) => { const { left, w } = basePx(f.pos); const ww = Math.max(w, 7); return <g key={`f${f.pos}-${k}`}><title>{f.text}</title><rect x={left + w / 2 - ww / 2} y={top + 2} width={ww} height={GROUP_ROW_H - 4} fill={INK.bg} stroke={INK.muted} strokeWidth={1} strokeDasharray="2 1.5" rx={2} /></g>; });
          const label = `${hv.notSplit.length ? 'not split' : 'unphased'} · ${flagged.length}`;
          parts.push(<g key="lab"><rect x={PLOT_LEFT + 3} y={mid - 7} width={label.length * 5.6 + 8} height={14} rx={3} fill={INK.bg} opacity={0.9} /><text x={PLOT_LEFT + 7} y={mid + 3.5} fill={INK.muted} fontSize={9} fontWeight={700}>{label}</text></g>);
          rows.push(<g key="flagged">{parts}</g>);
        }
        if (!sets.length) rows.push(<text key="none" x={PLOT_LEFT + 8} y={bodyTop + 14} fill={INK.muted} fontSize={10}>{!current.total ? 'no reads in this window' : hv.source === 'tags' ? 'no haplotagged read in this window' : `no phase block in this window (heterozygous sites ${HET_MIN * 100}–${HET_MAX * 100} %, linked by at least 2 fragments)`}</text>);
        const bodyHeight = Math.max(1, ri) * rowStep + 6;
        const nAllelic = sets.reduce((n, st) => n + (st.allelic?.filter(a => a.end > vLo && a.start < vHi).length ?? 0), 0);
        const info = `${hv.source === 'tags' ? 'haplotags of the file (HP, PS)' : 'read-based phasing'} · ${sets.length} phase set${sets.length === 1 ? '' : 's'} · ${hv.assigned.toLocaleString('en-US')} reads on a haplotype, ${hv.unassigned.toLocaleString('en-US')} not` +
          (hv.checked ? ` · ${hv.checked} heterozygous site${hv.checked === 1 ? '' : 's'} checked: ${hv.notSplit.length} not split, ${hv.conflicting.toLocaleString('en-US')} ${unit} against their haplotype` : '') +
          (nAllelic ? ` · ${nAllelic} junction${nAllelic === 1 ? '' : 's'} used differently by the haplotypes` : '') +
          (current.shown < current.total ? ` (from ${current.shown.toLocaleString('en-US')} sampled reads)` : '') + commonInfo;
        return { rows, bodyHeight, info };
      }

      // ======================= Collapsed mode, two haplotypes: phase blocks =======================
      if (collapseReads && current.phase) {
        const ph = current.phase;
        const allSites = ph.sites;
        const rowStep = GROUP_ROW_H + 4;
        const posTxt = (si: number) => `${currentChrom}:${(allSites[si].pos + 1).toLocaleString('en-US')}`;
        const alleleTxt = (si: number, al: 'ref' | 'alt') => { const st = allSites[si]; return st.kind === 'snv' ? `${st.ref}>${al === 'alt' ? st.alt : st.ref}` : al === 'alt' ? st.alt : 'ref'; };
        /** allele glyph of one site on one row (the same drawing as the consensus groups; muted = homozygous or unphased) */
        const glyph = (si: number, al: 'ref' | 'alt', top: number, muted: boolean, dashed = false, title?: string) => {
          const st = allSites[si];
          const { left, w } = basePx(st.pos);
          const ww = Math.max(w, 9), cx = left + w / 2;
          const isAlt = al === 'alt';
          const letter = st.kind === 'snv' ? (isAlt ? st.alt : st.ref) : (isAlt ? st.alt : '=');
          const color = st.kind === 'snv' ? (BASE_COLORS[letter] || BASE_COLORS.N) : st.kind === 'ins' ? INSERTION_COLOR : '#111827';
          return (
            <g key={`al${si}`} opacity={muted ? 0.55 : 1}>
              {title && <title>{title}</title>}
              <rect x={cx - ww / 2} y={top} width={ww} height={GROUP_ROW_H} fill={isAlt ? color : INK.bg} stroke={isAlt ? color : INK.faint} strokeWidth={isAlt ? 0 : 0.8} rx={2} strokeDasharray={dashed ? '2 1.5' : undefined} />
              <text x={cx} y={top + GROUP_ROW_H - 4.5} textAnchor="middle" fill={isAlt ? '#fff' : INK.muted} fontSize={letter.length > 1 ? 7 : 9} fontWeight={700}>{letter}</text>
            </g>
          );
        };
        const labelEl = (label: string, mid: number, strong: boolean) => {
          const lw = label.length * 5.6 + 8;
          return (
            <g key="label">
              <rect x={PLOT_LEFT + 3} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.9} />
              <text x={PLOT_LEFT + 7} y={mid + 3.5} fill={strong ? INK.text : INK.muted} fontSize={9} fontWeight={700}>{label}</text>
            </g>
          );
        };
        const badgeEl = (text: string, xRight: number, mid: number, strong: boolean) => {
          const bw = text.length * 5.6 + 10;
          const bx = Math.min(plotRight - 2 - bw, Math.max(PLOT_LEFT + 2, xRight));
          return (
            <g key="badge">
              <rect x={bx} y={mid - 7} width={bw} height={14} rx={7} fill={INK.bg} stroke={strong ? '#5b6b7e' : INK.faint} strokeWidth={0.8} />
              <text x={bx + bw / 2} y={mid + 3.5} textAnchor="middle" fill={INK.text} fontSize={9} fontWeight={700}>{text}</text>
            </g>
          );
        };
        const blocks = ph.blocks.filter(b => b.end > vLo && b.start < vHi);
        const homIn = ph.hom.filter(si => allSites[si].pos >= vLo && allSites[si].pos < vHi);
        const unphasedIn = ph.unphased.filter(u => allSites[u.site].pos >= vLo && allSites[u.site].pos < vHi);
        const rows: JSX.Element[] = [];
        let ri = 0;
        const reasonTxt: Record<'no link' | 'conflict', string> = { 'no link': 'no fragment links it to the previous block', conflict: 'the links to the previous block contradict each other (a third haplotype, mosaic alleles or errors)' };
        for (const b of blocks) {
          const nFrag = b.support[0] + b.support[1];
          const a = rsc.x(b.start), z = rsc.x(b.end);
          const left = Math.min(a, z), right = Math.max(a, z);
          const adjacent = b.sites.slice(0, -1).map((si, k) => { const sj = b.sites[k + 1]; const l = b.links.find(x => (x.a === si && x.b === sj) || (x.a === sj && x.b === si)); return `${posTxt(si).split(':')[1]}–${posTxt(sj).split(':')[1]}: ${l ? `${l.same} same, ${l.diff} opposite` : 'no fragment'}`; });
          const common = `${b.id}: ${currentChrom}:${(b.start + 1).toLocaleString('en-US')}-${b.end.toLocaleString('en-US')} · ${b.sites.length} heterozygous sites` +
            `\nfragments (read + mate): ${b.support[0].toLocaleString('en-US')} on H1, ${b.support[1].toLocaleString('en-US')} on H2` +
            (b.ambiguous ? `, ${b.ambiguous.toLocaleString('en-US')} fitting both equally` : '') + (b.conflicting ? `, ${b.conflicting.toLocaleString('en-US')} disagreeing with their haplotype at one site or more` : '') +
            (b.breakBefore ? `\nstarts a new block: ${reasonTxt[b.breakBefore]}` : '') +
            (adjacent.length ? `\nlinks between neighbouring sites: ${adjacent.join('; ')}` : '');
          ([b.h1, b.h2] as const).forEach((hap, hi) => {
            const top = bodyTop + 4 + ri * rowStep, mid = top + GROUP_ROW_H / 2;
            ri++;
            const parts: JSX.Element[] = [];
            parts.push(<rect key="bar" x={left} y={top + 3} width={Math.max(2, right - left)} height={GROUP_ROW_H - 6} fill={READ_FILL} opacity={0.4} rx={1} />);
            b.sites.forEach((si, k) => parts.push(glyph(si, hap[k], top, false)));
            const share = nFrag ? b.support[hi] / nFrag : 0;
            parts.push(badgeEl(`${b.support[hi].toLocaleString('en-US')} fragments · ${(share * 100).toFixed(share < 0.1 ? 1 : 0)}%`, right + 6, mid, true));
            parts.push(labelEl(`H${hi + 1} · ${b.id}`, mid, true));
            const alleles = b.sites.map((si, k) => `${posTxt(si)} ${alleleTxt(si, hap[k])}${hap[k] === 'ref' ? ' (ref)' : ''}`).join(', ');
            rows.push(<g key={`${b.id}h${hi}`}><title>{`H${hi + 1} of ${common}\nalleles: ${alleles}`}</title>{parts}</g>);
          });
        }
        if (homIn.length) {
          const top = bodyTop + 4 + ri * rowStep, mid = top + GROUP_ROW_H / 2;
          ri++;
          const parts: JSX.Element[] = homIn.map(si => glyph(si, 'alt', top, true, false, `${posTxt(si)} ${alleleTxt(si, 'alt')}: homozygous (${(allSites[si].vaf * 100).toFixed(0)} % of ${allSites[si].depth} reads), on both haplotypes`));
          parts.push(labelEl(`both haplotypes · ${homIn.length} homozygous`, mid, false));
          rows.push(<g key="hom">{parts}</g>);
        }
        if (unphasedIn.length) {
          const top = bodyTop + 4 + ri * rowStep, mid = top + GROUP_ROW_H / 2;
          ri++;
          const why: Record<UnphasedSite['reason'], string> = { low: `below ${HET_MIN * 100} % alternate allele: mosaic, subclonal or errors`, unlinked: 'no fragment links it to another heterozygous site', conflict: 'the links contradict each other' };
          const parts: JSX.Element[] = unphasedIn.map(u => glyph(u.site, 'alt', top, true, true, `${posTxt(u.site)} ${alleleTxt(u.site, 'alt')} (${(allSites[u.site].vaf * 100).toFixed(0)} % of ${allSites[u.site].depth} reads): unphased, ${why[u.reason]}`));
          parts.push(labelEl(`unphased · ${unphasedIn.length}`, mid, false));
          rows.push(<g key="unphased">{parts}</g>);
        }
        if (!ri) rows.push(<text key="none" x={PLOT_LEFT + 8} y={bodyTop + 14} fill={INK.muted} fontSize={10}>{current.total ? `no heterozygous site in this window (${HET_MIN * 100}–${HET_MAX * 100} % alternate allele, at least 3 reads and ${minVafPct} % of the depth)` : 'no reads in this window'}</text>);
        const bodyHeight = Math.max(1, ri) * rowStep + 6;
        const info = `${current.total.toLocaleString('en-US')} reads · ${ph.fragments.toLocaleString('en-US')} fragments · ${ph.het} heterozygous site${ph.het === 1 ? '' : 's'} → ${ph.blocks.length} phase block${ph.blocks.length === 1 ? '' : 's'}` +
          (ph.unphased.length ? ` · ${ph.unphased.length} unphased` : '') + (current.shown < current.total ? ` (from ${current.shown.toLocaleString('en-US')} sampled reads)` : '') + commonInfo;
        return { rows, bodyHeight, info };
      }

      // ======================= Collapsed mode: consensus rows =======================
      if (collapseReads) {
        // Consensus rows in display order (left to right on the plot) so that the groups of one phase
        // block sit next to each other; ambiguous buckets follow, the minor bucket last.
        const leftPx = (g: ReadGroup) => Math.min(...g.blocks.map(([bs, be]) => Math.min(rsc.x(bs), rsc.x(be))));
        const rank = { consensus: 0, ambiguous: 1, minor: 2 } as const;
        const groups: ReadGroup[] = [...(current.groups || [])].sort((a, b) => rank[a.kind] - rank[b.kind] || (a.kind === 'consensus' ? leftPx(a) - leftPx(b) : b.n - a.n));
        const allSites: VariantSite[] = current.sites || [];
        const hNum = (id: string) => parseInt(id.slice(1)) || 0;
        const ambLabel = (g: ReadGroup) => {
          const ids = [...(g.compatible || [])].sort((a, b) => hNum(a) - hNum(b));
          return ids.length > 3 ? `? · ${ids.length} groups` : `${ids.join('|')} ?`;
        };
        const rowStep = GROUP_ROW_H + 4;
        const bodyHeight = Math.max(1, groups.length) * rowStep + 6;
        const rows = groups.map((g, gi) => {
          const top = bodyTop + 4 + gi * rowStep, mid = top + GROUP_ROW_H / 2;
          const isCons = g.kind === 'consensus';
          const fill = isCons ? READ_FILL : '#e2e5ea';
          const parts: JSX.Element[] = [];
          for (const [bs, be] of g.blocks) {
            const a = rsc.x(bs), b = rsc.x(be);
            parts.push(<rect key={`u${bs}`} x={Math.min(a, b)} y={top + 3} width={Math.max(1, Math.abs(b - a))} height={GROUP_ROW_H - 6} fill={fill} opacity={0.4} rx={1} />);
          }
          for (const [bs, be] of g.dense) {
            const a = rsc.x(bs), b = rsc.x(be);
            parts.push(<rect key={`d${bs}`} x={Math.min(a, b)} y={top} width={Math.max(1, Math.abs(b - a))} height={GROUP_ROW_H} fill={fill} rx={1.5}
              strokeDasharray={isCons ? undefined : '3 2'} stroke={isCons ? undefined : INK.faint} strokeWidth={isCons ? 0 : 0.8} />);
          }
          for (const [js, je] of g.chain) {
            parts.push(<line key={`j${js}`} x1={rsc.x(js)} y1={mid} x2={rsc.x(je)} y2={mid} stroke="#5b6b7e" strokeWidth={1.4} />);
          }
          if (!g.chain.length) {
            for (let k = 0; k + 1 < g.blocks.length; k++) {
              parts.push(<line key={`c${k}`} x1={rsc.x(g.blocks[k][1])} y1={mid} x2={rsc.x(g.blocks[k + 1][0])} y2={mid} stroke={INK.faint} strokeWidth={1} strokeDasharray="2 3" />);
            }
          }
          // Alleles at the variable sites
          const alleleTxt: string[] = [];
          allSites.forEach((st, si) => {
            const al = g.alleles[si];
            if (!al || al === '.') return;
            const { left, w } = basePx(st.pos);
            const ww = Math.max(w, 9), cx = left + w / 2;
            const isAlt = al !== 'ref';
            const letter = st.kind === 'snv' ? (al === 'alt' ? st.alt : al === 'ref' ? st.ref : al) : (isAlt ? st.alt : '=');
            const color = st.kind === 'snv' ? (BASE_COLORS[letter] || BASE_COLORS.N) : st.kind === 'ins' ? INSERTION_COLOR : '#111827';
            parts.push(
              <g key={`al${si}`}>
                <rect x={cx - ww / 2} y={top} width={ww} height={GROUP_ROW_H} fill={isAlt ? color : INK.bg} stroke={isAlt ? color : INK.faint} strokeWidth={isAlt ? 0 : 0.8} rx={2} />
                <text x={cx} y={top + GROUP_ROW_H - 4.5} textAnchor="middle" fill={isAlt ? '#fff' : INK.muted} fontSize={letter.length > 1 ? 7 : 9} fontWeight={700}>{letter}</text>
              </g>,
            );
            alleleTxt.push(`${currentChrom}:${(st.pos + 1).toLocaleString('en-US')} ${st.kind === 'snv' ? `${st.ref}>${letter}` : `${isAlt ? st.alt : 'ref'}`}${isAlt ? '' : ' (ref)'}`);
          });
          // Support badge just after the last block (or pinned inside the right edge)
          const xs = g.blocks.flatMap(([bs, be]) => [rsc.x(bs), rsc.x(be)]);
          const rightEnd = Math.min(plotRight - 4, Math.max(...xs) + 6);
          const badge = `${g.n.toLocaleString('en-US')} reads · ${(g.frac * 100).toFixed(g.frac < 0.1 ? 1 : 0)}%`;
          const bw = badge.length * 5.6 + 10;
          const bx = rightEnd + bw > plotRight - 2 ? plotRight - 2 - bw : rightEnd;
          parts.push(
            <g key="badge">
              <rect x={bx} y={mid - 7} width={bw} height={14} rx={7} fill={INK.bg} stroke={isCons ? '#5b6b7e' : INK.faint} strokeWidth={0.8} />
              <text x={bx + bw / 2} y={mid + 3.5} textAnchor="middle" fill={INK.text} fontSize={9} fontWeight={700}>{badge}</text>
            </g>,
          );
          // Row label at the left edge
          const label = g.kind === 'minor' ? `minor · ${g.patterns} pattern${g.patterns === 1 ? '' : 's'}` : g.kind === 'ambiguous' ? ambLabel(g) : g.id;
          const lw = label.length * 5.6 + 8;
          parts.push(
            <g key="label">
              <rect x={PLOT_LEFT + 3} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.9} />
              <text x={PLOT_LEFT + 7} y={mid + 3.5} fill={isCons ? INK.text : INK.muted} fontSize={9} fontWeight={700}>{label}</text>
            </g>,
          );
          const chainTxt = g.chain.map(([js, je]) => junctionContext({ start: js, end: je, count: g.n }).info.label).join('; ');
          const title = (g.kind === 'consensus' ? `${g.id}: consensus of ${g.n.toLocaleString('en-US')} reads (${(g.frac * 100).toFixed(1)} %)${g.absorbed ? `, ${g.absorbed.toLocaleString('en-US')} absorbed as compatible` : ''}`
            : g.kind === 'ambiguous' ? `${g.n.toLocaleString('en-US')} reads compatible with ${[...(g.compatible || [])].sort((a, b) => hNum(a) - hNum(b)).join(', ')} (not informative between them)`
            : `${g.n.toLocaleString('en-US')} reads in ${g.patterns} pattern${g.patterns === 1 ? '' : 's'} below ${minGroupReadsOf(sid)} reads`) +
            (chainTxt ? `\nsplicing: ${chainTxt}` : '\nsplicing: none (unspliced)') +
            (alleleTxt.length ? `\nalleles: ${alleleTxt.join(', ')}` : '');
          return <g key={g.id}><title>{title}</title>{parts}</g>;
        });
        if (!groups.length) rows.push(<text key="none" x={PLOT_LEFT + 8} y={bodyTop + 14} fill={INK.muted} fontSize={10}>no reads in this window</text>);
        const nCons = groups.filter(g => g.kind === 'consensus').length;
        const info = `${current.total.toLocaleString('en-US')} reads → ${nCons} consensus group${nCons === 1 ? '' : 's'}` +
          (current.shown < current.total ? ` (from ${current.shown.toLocaleString('en-US')} sampled reads)` : '') + ` · min ${minGroupReadsOf(sid)} reads` + commonInfo;
        return { rows, bodyHeight, info };
      }
      return null;
    };
    if (collapseReads) {
      const main = collapsedPart(current, bodyTop);
      if (main) {
        // each strand's rows in a group of their own: both are keyed alike (block 1h1, H1…)
        const rows = [<g key="sense">{main.rows}</g>];
        let bodyHeight = main.bodyHeight, info = main.info;
        if (current.anti) {
          // the opposite strand under a band of its own, tinted like its reads
          const bandTop = bodyTop + main.bodyHeight;
          const anti = collapsedPart(current.anti, bandTop + ANTI_BAND_H);
          if (anti) {
            const label = `opposite strand · ${current.anti.total.toLocaleString('en-US')} read${current.anti.total === 1 ? '' : 's'}`;
            rows.push(
              <g key="antiband">
                <title>{`reads of the strand opposite to ${tx?.geneName ?? 'the gene'} under the library's orientation (${sampleStrands?.[sid] ?? ''}), ${collapseReads && haplotypes !== 'any' ? 'phased' : 'grouped'} on their own: an antisense transcript, or the few % of reads of the wrong strand every stranded library has\n${anti.info.replace(commonInfo, '')}`}</title>
                <rect x={PLOT_LEFT} y={bandTop + 2} width={plotWidth} height={ANTI_BAND_H + anti.bodyHeight - 2} fill={withAlpha(ANTI_COLOR, 0.05)} />
                <rect x={PLOT_LEFT} y={bandTop + 2} width={3} height={ANTI_BAND_H + anti.bodyHeight - 2} fill={ANTI_COLOR} />
                <line x1={PLOT_LEFT} y1={bandTop + 2} x2={plotRight} y2={bandTop + 2} stroke={ANTI_COLOR} strokeWidth={0.8} opacity={0.6} />
                <text x={PLOT_LEFT + 8} y={bandTop + ANTI_BAND_H - 3} fill={ANTI_COLOR} fontSize={9} fontWeight={700}>▼ {label}</text>
              </g>,
              <g key="anti">{anti.rows}</g>,
            );
            bodyHeight += ANTI_BAND_H + anti.bodyHeight;
            info = `gene's strand: ${main.info.replace(commonInfo, '')} · ${label}${commonInfo}`;
          }
        }
        const height = READS_HEADER_H + sitesRowH + aaRowH + revRowH + seqRowH + bodyHeight + 4;
        return wrap(height, info, rows, bodyHeight);
      }
    }

    // ======================= Raw mode: packed alignments =======================
    // With clipped bases shown, a read extends beyond its alignment by its soft clips, and by its hard clips when
    // another part of the read is in the window (the stub then leads to it; alone, a hard clip is only in the tooltip)
    const extAll = (r: AlignedRead): { s: number; e: number } => showClipped
      ? { s: r.s - r.c[0] - (r.h?.[0] ?? 0), e: r.e + r.c[1] + (r.h?.[1] ?? 0) }
      : { s: r.s, e: r.e };
    const visible = current.reads.filter(r => { const x = extAll(r); return x.e > vLo && x.s < vHi; });
    // Pairs: two mates both in the window share one row (their span packed as one unit) and are joined by a line
    const pairMode = showPairs && visible.some(r => r.mp != null);
    // Split reads: the parts of one read (SA tag) in the window share a row too, joined by a line
    const splitMode = showClipped && visible.some(r => r.sa);
    const mateOf = new Int32Array(visible.length).fill(-1);
    const partsOf: number[][] = visible.map(() => []);
    const byStart = new Map<number, number[]>();
    visible.forEach((r, i) => { const l = byStart.get(r.s); if (l) l.push(i); else byStart.set(r.s, [i]); });
    if (splitMode) visible.forEach((r, i) => {
      if (!r.sa) return;
      for (const part of parseSa(r.sa)) {
        if (!sameChromName(part.chrom, currentChrom)) continue;
        for (const j of byStart.get(part.start) ?? []) {
          // the other record must point back at this one (same read, whatever the names say)
          if (j !== i && visible[j].sa && parseSa(visible[j].sa).some(q => q.start === r.s && sameChromName(q.chrom, currentChrom)) && !partsOf[i].includes(j)) partsOf[i].push(j);
        }
      }
    });
    /** drawn extent of each visible read: soft clips always (when shown), hard clips only next to another part of the read */
    // with only an arc's supporting reads, every one of them gets a row (up to READS_SUPPORT_MAX_ROWS)
    const rowCap = rest ? rest.nRows : current.supporting ? READS_SUPPORT_MAX_ROWS : READS_MAX_ROWS;
    const extOf = visible.map((r, i) => showClipped
      ? { s: r.s - r.c[0] - (partsOf[i].length ? r.h?.[0] ?? 0 : 0), e: r.e + r.c[1] + (partsOf[i].length ? r.h?.[1] ?? 0 : 0) }
      : { s: r.s, e: r.e });
    let rows: Int32Array, nRows: number, hidden: number;
    // Group by haplotype: the reads of each haplotag (HP 1, HP 2, …), or of each haplotype of the page's phasing (H1, H2),
    // packed under a label row of their own, untagged or unphased last
    const byPhase = readsGroup === 'phase';
    const hapOf = (r: AlignedRead) => (byPhase ? r.ph : r.hp), setOf = (r: AlignedRead) => (byPhase ? r.pb : r.ps);
    const grouped = readsGroup !== 'none' && visible.some(r => hapOf(r));
    // grouped by haplotype, a read takes its phase set's hue (HP 1 the mid tone, HP 2 the light one): a haplotag only means
    // something within its set, so two sets in one group never look alike. The page's own phasing: its block's hue.
    const blockRank = byPhase ? new Map([...new Set(visible.map(r => r.pb).filter((p): p is number => p != null))].sort((a, b) => a - b).map((p, i) => [p, i])) : null;
    const phaseFill = (r: AlignedRead): string | null => {
      if (!grouped) return null;
      const h = hapOf(r);
      if (h !== 1 && h !== 2) return null;
      return (byPhase ? PS_TONES[(blockRank!.get(r.pb!) ?? 0) % PS_TONES.length] : psTone(r.ps)).hp[h - 1];
    };
    const strandSplit = !!antiOf && visible.some(antiOf);
    const groupRows: { row: number; rows: number; hp: number; reads: number; sets: number; anti: boolean; header: boolean }[] = [];
    if (pairMode || splitMode || grouped || strandSplit) {
      // union-find over the reads: mates and split parts end up in one unit
      const parent = new Int32Array(visible.length); for (let i = 0; i < parent.length; i++) parent[i] = i;
      const find = (i: number): number => { while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
      const union = (a: number, b: number) => { const x = find(a), y = find(b); if (x !== y) parent[x] = y; };
      if (pairMode) pairMates(visible).forEach((j, i) => { if (j > i) { mateOf[i] = j; mateOf[j] = i; union(i, j); } });
      if (splitMode) partsOf.forEach((list, i) => { for (const j of list) union(i, j); });
      const unitIndex = new Map<number, number>();
      const units: { s: number; e: number }[] = [];
      const unitOf = new Int32Array(visible.length);
      visible.forEach((r, i) => {
        const root = find(i);
        let u = unitIndex.get(root);
        const x = extOf[i];
        if (u == null) { u = units.length; unitIndex.set(root, u); units.push({ s: x.s, e: x.e }); }
        else { units[u].s = Math.min(units[u].s, x.s); units[u].e = Math.max(units[u].e, x.e); }
        unitOf[i] = u;
      });
      if (grouped || strandSplit) {
        // a unit (pair, split read) takes the haplotag of its first tagged read, and the strand of its first read (its
        // mates agree under the library's orientation); the gene's strand first, then the opposite one
        const hpOf = new Int32Array(units.length), antiU = new Uint8Array(units.length), seenU = new Uint8Array(units.length);
        visible.forEach((r, i) => {
          const u = unitOf[i];
          if (grouped) { const h = hapOf(r); if (h && !hpOf[u]) hpOf[u] = h; }
          if (antiOf && !seenU[u]) { seenU[u] = 1; antiU[u] = antiOf(r) ? 1 : 0; }
        });
        const keyOf = (u: number) => antiU[u] * 1e6 + (hpOf[u] || 999999);
        const keys = [...new Set(units.map((_, u) => keyOf(u)))].sort((a, b) => a - b);
        rows = new Int32Array(visible.length).fill(-1); hidden = 0;
        // the rows are shared out when the groups need more than rowCap together: each in proportion to what it
        // needs, with a few at least, so that a small group last (the opposite strand, untagged reads) still shows
        const want = keys.map(k => (grouped || k >= 1e6 ? 1 : 0) + packReads(units.filter((_, u) => keyOf(u) === k), rowCap).nRows);
        const sum = want.reduce((x, y) => x + y, 0);
        const budget = sum <= rowCap ? want : want.map(w => Math.max(Math.min(w, 8), Math.floor((rowCap * w) / sum)));
        let next = 0;
        keys.forEach((k, ki) => {
          const anti = k >= 1e6, hp = k % 1e6 === 999999 ? 0 : k % 1e6;
          // a label row over each haplotype, and over the opposite strand's reads; the gene's strand alone needs none
          const header = grouped || anti, head = header ? 1 : 0;
          const members = units.map((_, u) => u).filter(u => keyOf(u) === k);
          const inGroup = visible.map((_, i) => i).filter(i => keyOf(unitOf[i]) === k);
          const cap = Math.min(budget[ki], rowCap - next);
          if (cap <= head) { hidden += inGroup.length; return; }
          const packed = packReads(members.map(u => units[u]), cap - head);
          const rowOfUnit = new Map(members.map((u, j) => [u, packed.rows[j] < 0 ? -1 : next + head + packed.rows[j]]));
          for (const i of inGroup) { rows[i] = rowOfUnit.get(unitOf[i])!; if (rows[i] < 0) hidden++; }
          groupRows.push({ row: next, rows: head + packed.nRows, hp, reads: inGroup.length, sets: grouped ? new Set(inGroup.map(i => setOf(visible[i])).filter(x => x != null)).size : 0, anti, header });
          next += head + packed.nRows;
        });
        nRows = next;
      } else {
        const packed = packReads(units, rowCap);
        rows = new Int32Array(visible.length); hidden = 0;
        visible.forEach((_, i) => { rows[i] = packed.rows[unitOf[i]]; if (rows[i] < 0) hidden++; });
        nRows = packed.nRows;
      }
    } else {
      ({ rows, nRows, hidden } = packReads(extOf, rowCap));
    }
    // discordance: mate elsewhere, not flagged as a proper pair, or (genomic DNA) an insert far above the median
    // the median insert of the proper pairs shown (the discordant ones would raise it: with only the supporting reads of an
    // arc shown, 4 kb pairs of a duplication made their own median), else the window's from the structural scan
    const inserts = visible.filter(r => r.f & 2).map(r => Math.abs(r.tl ?? 0)).filter(t => t > 0).sort((a, b) => a - b);
    const medianInsert = inserts.length >= 20 ? inserts[inserts.length >> 1] : tracks.find(t => t.sampleId === sid)?.structural?.insertMedian ?? (inserts.length ? inserts[inserts.length >> 1] : 0);
    const dnaTrack = isDnaSample(sid);
    /** bases a read skips on the reference inside its alignment (CIGAR D and N): its span minus its aligned blocks */
    const innerGap = (r: AlignedRead) => { let g = r.e - r.s; for (const [bs, be] of r.b) g -= be - bs; return Math.max(0, g); };
    const discordantOf = (r: AlignedRead, idx: number): { text: string; cls: PairClass } | null => {
      if (r.mp == null) return null;
      if (r.mc) return { text: `mate on ${r.mc}:${(r.mp + 1).toLocaleString('en-US')}`, cls: 'other' };
      // the template length runs across the deletions and introns the two reads carry: those are not a long insert
      const mate = mateOf[idx] >= 0 ? visible[mateOf[idx]] : null;
      const insert = Math.abs(r.tl ?? 0) - innerGap(r) - (mate ? innerGap(mate) : 0);
      // a mate carrying a deletion or an insertion of 50 bp or more in its CIGAR: the event is in the alignment (drawn as
      // such), and the pair's positions, taken without it, would read as another (alignments.ts)
      // (a mate carrying an insertion keeps only the duplication reading: see alignments.ts)
      const carriesDel = (x: AlignedRead | null) => !!x && x.d.some(([a, b]) => b - a >= 50);
      const carriesIns = (x: AlignedRead | null) => !!x && x.i.some(([, l]) => l >= 50);
      const inAlignment = { text: 'not a proper pair (the event is in the alignment of the pair: a deletion or insertion of 50 bp or more in its CIGAR)', cls: 'other' as PairClass };
      if (dnaTrack && (carriesDel(r) || carriesDel(mate))) return !(r.f & 2) ? inAlignment : null;
      const insPair = dnaTrack && (carriesIns(r) || carriesIns(mate));
      if (dnaTrack) {
        // orientation first (genomic DNA only: on RNA, mates facing away are back-splicing, circular RNA)
        const rev = r.r === 1, mateRev = (r.f & 32) !== 0, apart = Math.abs(r.mp - r.s);
        if (rev === mateRev) return { text: `both mates on the ${rev ? '−' : '+'} strand, ${apart.toLocaleString('en-US')} bp apart: inversion-type`, cls: 'inversion' };
        // facing away: the reverse mate ends before the forward one starts (its end, not its start: a reverse mate with a
        // deletion in its CIGAR starts before a forward mate clipped at the junction, and ends past it)
        const mateEnd = mate ? mate.e : r.mp + (r.e - r.s - innerGap(r));
        const revStart = rev ? r.s : r.mp, revEnd = rev ? r.e : mateEnd, fwdStart = rev ? r.mp : r.s;
        // both mates across one junction, each aligned on its own side (forward mate clipped at its start, reverse mate at
        // its end): the junction goes from the reverse mate's end to the forward mate's start (alignments.ts)
        if (mate && Math.abs(fwdStart - revEnd) >= 50) {
          const fwd = rev ? mate : r, rv = rev ? r : mate;
          if (fwd.c[0] + (fwd.h?.[0] ?? 0) >= CROSSING_MIN_CLIP && rv.c[1] + (rv.h?.[1] ?? 0) >= CROSSING_MIN_CLIP) return fwdStart > revEnd
            ? { text: `both mates across one junction (forward mate clipped at its start, reverse mate at its end): the molecule jumps ${(fwdStart - revEnd).toLocaleString('en-US')} bp forward, deletion-type`, cls: 'deletion' }
            : { text: `both mates across one junction (forward mate clipped at its start, reverse mate at its end): the molecule goes back ${(revEnd - fwdStart).toLocaleString('en-US')} bp, the junction of a tandem duplication`, cls: 'duplication' };
        }
        if (revStart < fwdStart && revEnd <= fwdStart + OUTWARD_OVERLAP && fwdStart - revStart > Math.max(OUTWARD_MIN, 2 * medianInsert)) return { text: `mates facing away (← →), ${apart.toLocaleString('en-US')} bp apart: the junction of a tandem duplication, read across`, cls: 'duplication' };
        if (insPair) return !(r.f & 2) ? inAlignment : null;
        if (medianInsert > 0 && insert > Math.max(1000, 5 * medianInsert)) return { text: `insert ${insert.toLocaleString('en-US')} bp, far above the median (${medianInsert.toLocaleString('en-US')} bp): deletion-type`, cls: 'deletion' };
      }
      if (!(r.f & 2)) return { text: 'not a proper pair', cls: 'other' };
      return null;
    };
    const rowH = rest ? rest.rowH : nRows > 300 ? 2 : nRows > 60 ? 5 : 9; // squished rows beyond 60, like IGV's squished mode; dense beyond 300
    const bodyHeight = Math.max(1, nRows) * (rowH + 1) + 6;
    const height = rest ? rest.height : READS_HEADER_H + sitesRowH + aaRowH + revRowH + seqRowH + bodyHeight + 4;
    const showLetters = rowH >= 9;
    const readsTop = bodyTop + 2;

    // the reads through an exon–intron boundary are named in their tooltip on RNA tracks only (every read crosses one on a DNA
    // track); they are not outlined, the IR pills give the retention; long reads get their noise filters
    const modelBoundaries = isDnaSample(sid) ? undefined : boundariesOf(tx);
    const longReads = !!current.long_reads;
    const indelMin = longReads ? minIndelBp : 1;
    // consensus drawing (mismatches and indels only at called sites) for long reads and for every genomic DNA track
    const consensus = consensusMode;
    const snvSites = new Set(current.sites.filter(s => s.kind === 'snv').map(s => `${s.pos}\t${s.alt}`));
    const insSites = new Set(current.sites.filter(s => s.kind === 'ins').map(s => s.pos));
    const delSites = new Set(current.sites.filter(s => s.kind === 'del').map(s => s.pos));
    // CpG calls of the reads (Methylation on, narrow view). On a linear axis each read's ticks are built once, relative to
    // its start (methylReadTicks), and the layer is placed by one transform: a pan or zoom frame then changes two
    // attributes instead of rebuilding and re-parsing tens of thousands of rectangles
    const methylOn = showMethyl && !!readsData[sid]?.methyl && span <= METHYL_READS_MAX_BP;
    // each call against the confidence threshold of its block (methylation.ts), the key naming them for the ticks' cache
    const methylW = methylData[sid]?.w, methylThrAt = (pos: number) => (methylW ? thresholdAt(methylW, pos) : 0);
    const methylThrKey = methylW ? methylW.thresholds.map(t => `${t.start}=${t.threshold}`).join('/') : '';
    const linearAxis = rsc.axis.kind === 'linear', tickOrigin = entry?.fetched.start ?? 0;
    const pxPerBp = linearAxis ? (rsc.x(tickOrigin + 10000) - rsc.x(tickOrigin)) / 10000 : 0, tickFine = Math.abs(pxPerBp) >= METHYL_TICK_FINE_PX_PER_BP;
    const meMod: string[] = [], meUnmod: string[] = [], meLow: string[] = [];
    const meLayer: JSX.Element[] = [], meN = [0, 0, 0];
    const mmPaths = new Map<string, string[]>(), mmLetters: JSX.Element[] = [];
    const meDeferred = methylOn && viewMoving && visible.reduce((n, r, i) => n + (rows[i] >= 0 && r.me ? 1 : 0), 0) > METHYL_TICK_READS_BUDGET;
    // a read's key: its name, start and flags, numbered when another read has them too (React would otherwise keep the
    // nodes of both and add more at each render)
    const keyCount = new Map<string, number>();
    const readEls = visible.map((r: AlignedRead, idx: number) => {
      const row = rows[idx];
      if (row < 0) return null;
      const rk0 = `${r.n}\t${r.s}\t${r.f}`, rkN = keyCount.get(rk0) ?? 0, readKey = rkN ? `${rk0}\t${rkN}` : rk0;
      keyCount.set(rk0, rkN + 1);
      if (methylOn && !meDeferred && r.me) {
        const t0 = readsTop + row * (rowH + 1);
        if (linearAxis) {
          const c = methylReadTicks(r, methylThrAt, methylThrKey, rowH);
          methylTicksIn(c, vLo, vHi, meN);   // the calls in the view, as the panel counts them
          // two nodes per read at most (the page's cost grows with its nodes): calls below the confidence threshold are
          // left uncoloured, the read's own grey reading as "no confident call"
          const [dm, du] = tickFine ? [c.mod, c.unmod] : c.runs, at = `translate(${r.s - tickOrigin},${t0})`, key = readKey;
          if (du) meLayer.push(<path key={`u${key}`} transform={at} d={du} stroke={METHYL_COLORS[0]} fill={tickFine ? 'none' : METHYL_COLORS[0]} vectorEffect="non-scaling-stroke" />);
          if (dm) meLayer.push(<path key={`m${key}`} transform={at} d={dm} stroke={METHYL_COLORS[METHYL_COLORS.length - 1]} fill={tickFine ? 'none' : METHYL_COLORS[METHYL_COLORS.length - 1]} vectorEffect="non-scaling-stroke" />);
        } else {
          // a virtual axis (equal introns): positions are not an affine map of the genome, drawn frame by frame
          const hh = rowH.toFixed(1);
          const me: number[] = r.me;
          for (let k = 0; k < me.length; k += 2) {
            const pos = me[k];
            if (pos < vLo - 2 || pos >= vHi) continue;
            const xa = rsc.x(pos), xb = rsc.x(pos + 2), mid = (xa + xb) / 2, w = Math.max(1.5, Math.abs(xb - xa) - 0.5);
            const cls = callClass(me[k + 1], methylThrAt(pos));
            (cls === 2 ? meLow : cls === 0 ? meMod : meUnmod).push(`M${(mid - w / 2).toFixed(1)},${t0}h${w.toFixed(1)}v${hh}h${(-w).toFixed(1)}z`);
            if (pos >= vLo) meN[cls]++;
          }
        }
      }
      const top = readsTop + row * (rowH + 1);
      const mid = top + rowH / 2;
      const forward = r.r === 0;
      const tipX = rsc.x(forward ? r.e : r.s);
      const parts: JSX.Element[] = [];
      // an ambiguous placement (MAPQ under LOW_MAPQ, a multi-mapped read) drawn hollow, as IGV draws MAPQ 0 reads
      const lowMapq = r.q < LOW_MAPQ;
      const spans = readSpansBoundary(r, modelBoundaries);
      const discordant = pairMode ? discordantOf(r, idx) : null;
      // the colours that say something win (a discordant pair, the opposite strand); the strand colours go to the others
      const fill = discordant ? PAIR_CLASS_FILL[discordant.cls] : antiOf?.(r) ? ANTI_READ_FILL : readsColor === 'none' ? phaseFill(r) ?? READ_FILL
        : (readsColor === 'first' && (r.f & 1) && (r.f & 128) ? (r.f & 32) === 0 : r.r === 0) ? READ_FWD_FILL : READ_REV_FILL;
      const body = lowMapq ? { fill: INK.bg, stroke: fill, strokeWidth: 0.8 } : { fill };
      // the line to the mate, drawn once per pair from the left mate
      const mate = pairMode && mateOf[idx] >= 0 ? visible[mateOf[idx]] : null;
      if (mate && (r.s < mate.s || (r.s === mate.s && idx < mateOf[idx]))) {
        const a = rsc.x(Math.min(r.e, mate.e)), b = rsc.x(Math.max(r.s, mate.s));
        if (Math.abs(b - a) > 0.5) parts.push(<line key="pair" x1={a} y1={mid} x2={b} y2={mid} stroke={discordant ? PAIR_CLASS_LINE[discordant.cls] : PAIR_LINK_COLOR} strokeWidth={discordant ? 1.5 : 1} />);
      }
      // the line to the other parts of a split read, drawn once from the left part (parts that overlap on the reference get none)
      for (const j of partsOf[idx]) {
        const o = visible[j];
        if (o.s < r.s || (o.s === r.s && j < idx)) continue;
        const xr = extOf[idx], xo = extOf[j];
        if (xo.s <= xr.e) continue;
        parts.push(<line key={`split${j}`} x1={rsc.x(xr.e)} y1={mid} x2={rsc.x(xo.s)} y2={mid} stroke={SPLIT_LINK_COLOR} strokeWidth={1.2} strokeDasharray="4 2" />);
      }
      // clipped bases beyond the alignment: letters or base-coloured bars when the zoom allows, one bar otherwise; hard clips as stubs
      const clipTxt: string[] = [];
      if (showClipped && (r.c[0] || r.c[1] || r.h)) {
        const pxb = Math.abs(rsc.x(r.s + 1) - rsc.x(r.s));
        ([0, 1] as const).forEach(side => {
          const len = r.c[side], seq = r.cs?.[side] ?? '';
          const hard = r.h?.[side] ?? 0;
          const from = side === 0 ? r.s - len : r.e;   // genomic start of the soft clip
          if (len) {
            // A source may keep only the clipped bases next to the alignment (docs/embedded-format.md 3.3): the end of a
            // left clip, the start of a right one. They are drawn where they are, and only within the view (a long
            // read's clip can be tens of kb); the rest of the clip, whose bases are not stored, as a plain bar.
            const known = Math.min(seq.length, len);
            const kFrom = side === 0 ? r.s - known : r.e;          // genomic start of the stored bases
            if (seq && pxb >= 2.5) {
              for (let pos = Math.max(kFrom, vLo), end = Math.min(kFrom + known, vHi); pos < end; pos++) {
                const base = seq[pos - kFrom] ?? 'N';
                const { left, w } = basePx(pos);
                const same = !!ref && ref.seq[pos - ref.start] === base;
                parts.push(<rect key={`c${side}${pos}`} x={left} y={top} width={Math.max(1, w - (w > 3 ? 0.5 : 0))} height={rowH} fill={BASE_COLORS[base] || BASE_COLORS.N} opacity={same ? 0.28 : 0.95} rx={0.5} />);
                if (showLetters && w >= 7) parts.push(<text key={`ct${side}${pos}`} x={left + w / 2} y={top + rowH - 1.5} textAnchor="middle" fill="#fff" fontSize={Math.min(9, w)} fontWeight={700}>{base}</text>);
              }
              if (known < len) {
                const ua = side === 0 ? from : r.e + known, ub = ua + (len - known);
                const xa = rsc.x(ua), xb = rsc.x(ub);
                parts.push(<rect key={`cu${side}`} x={Math.min(xa, xb)} y={top + 1} width={Math.max(1, Math.abs(xb - xa))} height={Math.max(1, rowH - 2)} fill={HARD_CLIP_FILL} opacity={0.45} rx={1} />);
              }
            } else {
              const xa = rsc.x(from), xb = rsc.x(from + len);
              parts.push(<rect key={`c${side}`} x={Math.min(xa, xb)} y={top + 1} width={Math.max(1, Math.abs(xb - xa))} height={Math.max(1, rowH - 2)} fill={seq ? CLIP_FILL : HARD_CLIP_FILL} opacity={seq ? 0.6 : 0.45} rx={1} />);
            }
            const kept = seq && known < len ? ` (the ${known.toLocaleString('en-US')} bases next to the alignment are stored)` : '';
            clipTxt.push(`${side === 0 ? 'left' : 'right'} soft clip ${len.toLocaleString('en-US')} bp${kept}${seq ? `: ${seq.length > 40 ? (side === 0 ? `…${seq.slice(-40)}` : `${seq.slice(0, 40)}…`) : seq}` : ''}`);
          }
          if (hard && partsOf[idx].length) {
            const hs = side === 0 ? r.s - len - hard : r.e + len;
            const xa = rsc.x(hs), xb = rsc.x(hs + hard);
            parts.push(<rect key={`h${side}`} x={Math.min(xa, xb)} y={top + 1.5} width={Math.max(1, Math.abs(xb - xa))} height={Math.max(1, rowH - 3)} fill={HARD_CLIP_FILL} opacity={0.25} stroke="#5b6b7e" strokeWidth={0.8} strokeDasharray="2 2" rx={1} />);
            clipTxt.push(`${side === 0 ? 'left' : 'right'} hard clip ${hard} bp (bases in the primary record)`);
          } else if (hard) clipTxt.push(`${side === 0 ? 'left' : 'right'} hard clip ${hard} bp (bases in the primary record, outside the window)`);
        });
      }
      r.b.forEach(([bs, be], k) => {
        const xa = rsc.x(bs), xb = rsc.x(be);
        const left = Math.min(xa, xb), right = Math.max(xa, xb), w = Math.max(1, right - left);
        const isTipBlock = forward ? k === r.b.length - 1 : k === 0;
        if (isTipBlock && w > 8) {
          const tipRight = tipX >= right - 0.5;
          const d = tipRight
            ? `M${left},${top} H${right - 4} L${right},${mid} L${right - 4},${top + rowH} H${left} Z`
            : `M${right},${top} H${left + 4} L${left},${mid} L${left + 4},${top + rowH} H${right} Z`;
          parts.push(<path key={`b${k}`} d={d} {...body} />);
        } else {
          parts.push(<rect key={`b${k}`} x={left} y={top} width={w} height={rowH} {...body} />);
        }
        if (k + 1 < r.b.length) {
          const gs = be, ge = r.b[k + 1][0];
          const isDel = r.d.some(dd => dd[0] === gs);
          const g1 = rsc.x(gs), g2 = rsc.x(ge);
          // a deletion below the long-read threshold, or absent from the called sites in consensus view, is drawn as read body;
          // one of SV_MIN_DELETION bases or more never is: it is structural evidence, not sequencing noise, and each read of
          // a large deletion often places its breakpoint a few bases apart (long reads, repeats), so no site gathers them
          const quiet = isDel && ge - gs < SV_MIN_DELETION && (ge - gs < indelMin || (consensus && !delSites.has(gs)));
          if (quiet) parts.push(<rect key={`g${k}`} x={Math.min(g1, g2)} y={top} width={Math.max(1, Math.abs(g2 - g1))} height={rowH} {...body} />);
          else if (Math.abs(g2 - g1) > 0.5) parts.push(<line key={`g${k}`} x1={g1} y1={mid} x2={g2} y2={mid} stroke={isDel ? '#111827' : '#8796a8'} strokeWidth={isDel ? 2 : 1} />);
        }
      });
      // mismatches go to the track's shared paths (one per colour and quality class), not one rectangle each: a
      // noisy library, or a reference of another build, gives each read hundreds of them
      for (const [pos, base, qual] of r.m) {
        if (pos < vLo - 1 || pos > vHi) continue;
        if (consensus && !snvSites.has(`${pos}\t${base}`)) continue;
        const { left, w } = basePx(pos);
        const key = `${BASE_COLORS[base] || BASE_COLORS.N}|${qual < 10 ? 0.3 : qual < 20 ? 0.6 : 1}`;
        const d = `M${left.toFixed(1)},${top}h${w.toFixed(1)}v${rowH}h-${w.toFixed(1)}z`;
        const l = mmPaths.get(key); if (l) l.push(d); else mmPaths.set(key, [d]);
        if (showLetters && w >= 7) mmLetters.push(<text key={`mt${idx}:${pos}`} x={left + w / 2} y={top + rowH - 1.5} textAnchor="middle" fill="#fff" fontSize={Math.min(9, w)} fontWeight={700}>{base}</text>);
      }
      r.i.forEach(([pos, len], k) => {
        if (len < SV_MIN_DELETION && (len < indelMin || (consensus && !insSites.has(pos)))) return;   // large ones always, as deletions
        const x = rsc.x(pos);
        const seq = r.is?.[k] ?? '';
        const label = `insertion of ${len} bp at ${currentChrom}:${pos.toLocaleString('en-US')}${seq ? `: ${seq}` : ''}`;
        const pxb = Math.abs(rsc.x(pos + 1) - rsc.x(pos));
        if (showInserted && seq && showLetters && pxb >= 4) {
          // the inserted bases written in a box over the insertion point (they have no width on the reference)
          const shown = seq.length > 14 ? `${seq.slice(0, 13)}…` : seq;
          const bw = shown.length * 5.6 + 6;
          parts.push(
            <g key={`i${pos}`}>
              <title>{label}</title>
              <rect x={x - 1} y={top} width={2} height={rowH} fill={INSERTION_COLOR} />
              <rect x={x - bw / 2} y={top - 1} width={bw} height={rowH + 2} rx={2} fill={INSERTION_COLOR} stroke={INK.bg} strokeWidth={0.8} />
              <text x={x} y={top + rowH - 1.5} textAnchor="middle" fill="#fff" fontSize={8} fontWeight={700} fontFamily="ui-monospace, monospace">{shown}</text>
            </g>,
          );
          return;
        }
        parts.push(
          <g key={`i${pos}`}>
            <title>{label}</title>
            <rect x={x - 1} y={top} width={2} height={rowH} fill={INSERTION_COLOR} />
            <rect x={x - 2.5} y={top} width={5} height={1.5} fill={INSERTION_COLOR} />
            <rect x={x - 2.5} y={top + rowH - 1.5} width={5} height={1.5} fill={INSERTION_COLOR} />
          </g>,
        );
      });
      // Built on hover, not here: this runs for every drawn read on every pan frame, and the string costs
      // more than the rectangles around it (a dozen toLocaleString calls and two parseSa passes per read).
      // The <title> below is empty until the pointer enters the group, well before the browser's tooltip delay.
      const titleText = () => `${r.n}\n${currentChrom}:${(r.s + 1).toLocaleString('en-US')}-${r.e.toLocaleString('en-US')} · ${forward ? '+' : '−'} strand · MAPQ ${r.q}${r.nh != null ? ` · NH ${r.nh}` : ''}${r.f & 256 ? ' · secondary alignment' : ''}${r.f & 2048 ? ' · supplementary alignment' : ''}${lowMapq ? ` · drawn hollow: MAPQ under ${LOW_MAPQ}, an ambiguous placement` : ''}\n` +
        `${r.b.length - 1 - r.d.length} splice gap${r.b.length - 1 - r.d.length === 1 ? '' : 's'} · ${r.m.length} mismatch${r.m.length === 1 ? '' : 'es'} · ${r.i.length} ins · ${r.d.length} del` +
        `${r.c[0] || r.c[1] ? ` · soft clips ${r.c[0]}/${r.c[1]}` : ''}` +
        (r.mp != null ? `\nmate ${r.mc ? `on ${r.mc}` : 'at'}:${(r.mp + 1).toLocaleString('en-US')}${r.tl ? ` · insert ${Math.abs(r.tl).toLocaleString('en-US')} bp` : ''}${mate ? ' · drawn on this row, joined by the line' : ''}${discordant ? ` · discordant: ${discordant.text}` : ''}` : '') +
        (spans ? `\nruns unspliced through an exon–intron boundary of the model (≥ ${SPAN_EXON_ANCHOR} exonic and ≥ ${SPAN_INTRON_ANCHOR} intronic bases): counted for intron retention` : '') +
        (clipTxt.length ? `\n${clipTxt.join(' · ')}` : '') +
        (r.hp ? `\nhaplotag: HP ${r.hp}${r.ps != null ? ` · phase set PS ${r.ps.toLocaleString('en-US')}` : ''}${r.pc != null ? ` · confidence PC ${r.pc}` : ''}` : '') +
        (r.sa ? `\nsplit read: other part${parseSa(r.sa).length > 1 ? 's' : ''} at ${parseSa(r.sa).map(p => `${p.chrom}:${(p.start + 1).toLocaleString('en-US')} (${p.strand})`).join(', ')}${partsOf[idx].length ? ' · drawn on this row, joined by the dashed line' : ''}` : '') +
        `\nclick for the sequences (clipped, inserted, hard-clipped from the primary record)`;
      return (
        <g key={readKey} style={{ cursor: 'pointer' }}
          onClick={e => { e.stopPropagation(); openReadPanel(sid, r, e); }}
          onMouseEnter={e => { const t = e.currentTarget.firstChild as SVGTitleElement | null; if (t) t.textContent = titleText(); }}
          onMouseLeave={e => { const t = e.currentTarget.firstChild as SVGTitleElement | null; if (t) t.textContent = ''; }}>
          <title />{parts}
        </g>
      );
    });

    const groupEls = groupRows.filter(g => g.header).map(g => {
      const top = readsTop + g.row * (rowH + 1), color = !grouped ? ANTI_COLOR : g.hp ? INK.muted : INK.faint;
      const strandTxt = g.anti ? 'opposite strand' : '';
      const label = !grouped
        ? `opposite strand · ${g.reads.toLocaleString('en-US')} read${g.reads === 1 ? '' : 's'}`
        : `${strandTxt ? `${strandTxt} · ` : ''}${g.hp ? `${byPhase ? 'H' : 'HP '}${g.hp}` : byPhase ? 'unphased' : 'untagged'} · ${g.reads.toLocaleString('en-US')} read${g.reads === 1 ? '' : 's'}${g.sets ? ` · ${g.sets} ${byPhase ? 'block' : 'phase set'}${g.sets === 1 ? '' : 's'}` : ''}`;
      return (
        <g key={`grp${g.anti ? 'a' : ''}${g.hp}`}>
          {!grouped ? <title>{`reads of the strand opposite to ${tx?.geneName ?? 'the gene'} under the library's orientation (${sampleStrands?.[sid] ?? ''}): an antisense transcript, or the few % of reads of the wrong strand every stranded library has`}</title> : <title>{byPhase
            ? (g.hp ? `reads on haplotype ${g.hp} of the page's read-based phasing: the alleles they carry at the heterozygous sites of their phase block match haplotype ${g.hp} better (H1 of one block is not tied to H1 of the next one: the blocks are listed in the collapsed mode)` : 'reads the phasing leaves unassigned: they cover no phased site, or match both haplotypes alike')
            : (g.hp ? `reads tagged HP ${g.hp} by the phasing tool: haplotype ${g.hp} within each phase set (PS). Each set has its own hue (HP 1 the darker tone, HP 2 the lighter): HP ${g.hp} of two sets need not be the same chromosome copy` : 'reads without a haplotag: they cover no phased variant, or match both haplotypes equally')}{g.anti ? ', on the strand opposite to the gene' : ''}</title>}
          <rect x={PLOT_LEFT} y={top} width={plotWidth} height={rowH} fill={color} opacity={0.1} />
          <rect x={PLOT_LEFT} y={top} width={3} height={g.rows * (rowH + 1) - 1} fill={color} />
          <text x={PLOT_LEFT + 7} y={top + rowH - 1} fill={INK.text} fontSize={Math.min(9, rowH + 3)} fontWeight={700}>{label}</text>
        </g>
      );
    });
    const info = (current.supporting && readsSupport
      ? `${current.shown.toLocaleString('en-US')} of ${current.total.toLocaleString('en-US')} read${current.total === 1 ? '' : 's'} supporting ${readsSupport.label}${current.shown < current.total ? ` (spread evenly over all of them, ${READS_SUPPORT_MAX.toLocaleString('en-US')} at most)` : ''}${current.supporting.mates ? ` + ${current.supporting.mates.toLocaleString('en-US')} mate${current.supporting.mates === 1 ? '' : 's'}` : ''}`
      : `${current.shown.toLocaleString('en-US')} of ${current.total.toLocaleString('en-US')} reads`) +
      (entry?.minLen ? ` · only reads ≥ ${entry.minLen.toLocaleString('en-US')} bp${subset ? '' : ' (variant sites called from them)'}` : '') +
      (subset ? ' · variants: those of these reads' : '') +
      (grouped && !strandSplit ? ` · grouped by ${byPhase ? 'read-based phasing' : 'haplotag'}: ${groupRows.filter(g => g.hp).map(g => `${byPhase ? 'H' : 'HP '}${g.hp} ${g.reads.toLocaleString('en-US')}`).join(', ')}${groupRows.some(g => !g.hp) ? `, ${byPhase ? 'unphased' : 'untagged'} ${groupRows.find(g => !g.hp)!.reads.toLocaleString('en-US')}` : ''}` : '') +
      (strandSplit ? (() => { const a = groupRows.filter(g => g.anti).reduce((n, g) => n + g.reads, 0); return ` · ${a.toLocaleString('en-US')} on the opposite strand (violet, packed last${grouped ? `, grouped by ${byPhase ? 'read-based phasing' : 'haplotag'} within each strand` : ''})`; })() : '') +
      (current.shown < current.total && !current.supporting ? ' (downsampled, zoom in for all)' : '') +
      (hidden ? ` · ${hidden.toLocaleString('en-US')} more not drawn (${rowCap} rows max)` : '') +
      (consensus ? " · mismatches and indels at called sites only (Consensus)" : longReads ? " · long reads: every mismatch and indel" : "") +
      (showClipped ? (() => { const c = visible.filter(r => r.c[0] || r.c[1] || r.h).length, sp = visible.filter(r => r.sa).length; return c || sp ? ` · ${c.toLocaleString('en-US')} clipped read${c === 1 ? '' : 's'}${sp ? `, ${sp.toLocaleString('en-US')} split` : ''}` : ''; })() : '') +
      (pairMode ? (() => {
        const n = visible.filter((_, i) => mateOf[i] >= 0).length / 2;
        const by: Record<PairClass, number> = { duplication: 0, deletion: 0, inversion: 0, other: 0 };
        visible.forEach((r, i) => { const d = discordantOf(r, i); if (d) by[d.cls]++; });
        const d = by.duplication + by.deletion + by.inversion + by.other;
        const parts = (['duplication', 'deletion', 'inversion'] as const).filter(k => by[k]).map(k => `${by[k].toLocaleString('en-US')} ${k}-type`);
        return ` · ${n.toLocaleString('en-US')} pair${n === 1 ? '' : 's'} joined${d ? `, ${d.toLocaleString('en-US')} discordant read${d === 1 ? '' : 's'}${parts.length ? ` (${parts.join(', ')})` : ''}` : ''}`;
      })() : '') + commonInfo;
    const meCalls = meN[0] + meN[1] + meN[2];
    // the layer's transform: genome (relative to tickOrigin) to pixels; ticks 2 bases wide, at least 1.5 px (runs: their
    // extent, and a 1.2 px outline so a lone call stays visible)
    const methylEls = !meCalls ? [] : linearAxis ? [
      <g key="methyl" pointerEvents="none" transform={`matrix(${pxPerBp},0,0,1,${rsc.x(tickOrigin)},0)`} strokeWidth={tickFine ? Math.max(1.5, Math.abs(2 * pxPerBp) - 0.4) : 1.2}>{meLayer}</g>,
    ] : [
      <g key="methyl" pointerEvents="none">
        {meLow.length > 0 && <path d={meLow.join('')} fill="#8796a8" opacity={0.35} />}
        {meUnmod.length > 0 && <path d={meUnmod.join('')} fill={METHYL_COLORS[0]} />}
        {meMod.length > 0 && <path d={meMod.join('')} fill={METHYL_COLORS[METHYL_COLORS.length - 1]} />}
      </g>,
    ];
    const methylInfo = meDeferred ? ' · CpG calls: drawn when the view stops (deep window)' : methylOn ? ` · CpG calls of the reads drawn: ${meCalls ? `${meN[0].toLocaleString('en-US')} methylated (red), ${meN[1].toLocaleString('en-US')} unmethylated (blue)${meN[2] ? `, ${meN[2].toLocaleString('en-US')} below the confidence threshold (not coloured)` : ''}` : 'none (no MM / ML tags)'}`
      : showMethyl && isDnaSample(sid) && mode === 'reads' && span > METHYL_READS_MAX_BP ? ` · zoom in to ≤ ${formatBp(METHYL_READS_MAX_BP)} for the CpG calls of each read` : '';
    const mismatchEls = mmPaths.size ? [
      <g key="mismatches" pointerEvents="none">
        {[...mmPaths].map(([k, d]) => { const [fill, op] = k.split('|'); return <path key={k} d={d.join('')} fill={fill} opacity={+op} />; })}
        {mmLetters}
      </g>,
    ] : [];
    const moved = [...readEls.filter((e): e is JSX.Element => e !== null), ...mismatchEls, ...methylEls];
    if (rest) {
      // in motion: the header and the group rows stay, the reads layer is placed by the transform the view gives it
      const head = header(rest.info, !rest.fresh && readsError[sid] ? UNIQUE_COLOR : undefined), layer = <g>{moved}</g>;
      return {
        height, sites, loaded: true, subset, shift: rsc,
        el: (xf: string) => (
          <g key={`reads${sid}`} fontFamily={FONT}>
            <defs><clipPath id={clipId}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={height} /></clipPath></defs>
            {frame(height)}
            {head}
            <g clipPath={`url(#${clipId})`}>{groupEls}<g transform={xf}>{layer}</g></g>
          </g>
        ),
      };
    }
    readsRest.current.set(sid, { chrom: currentChrom, span, height, info: info + methylInfo, fresh, sites, rowH, nRows: Math.max(1, nRows) });
    return wrap(height, info + methylInfo, [...groupEls, ...moved], bodyHeight);
    };
    for (const sid of readsSampleIds) out.set(sid, build(sid));
    return out;
  }, [showReads, readsSampleIds, collapseReads, readsSupport, haplotypes, phaseSource, readsGroup, readsWindow, senseOf, sampleStrands, readsColor, minJunctionCount, readsLay, readsLay.pan ? null : tracks, readsData, readsLay.pan ? null : readsError, readsLay.pan ? null : readsLoading, plotWidth, currentChrom, tx, axis, junctionContext, reverse, isDnaSample, consensusMode, minIndelBp, showPairs, showClipped, showInserted, openReadPanel, showMethyl, methylThresholds, viewMoving, psTone, minReadLength]); // eslint-disable-line react-hooks/exhaustive-deps
  // Clipped reads of each DNA track rescued at the breakpoints the other DNA tracks show (second-pass style, borrowed
  // breakpoints): asked once per set of candidates, merged into the track's evidence for the panels
  const rescueAsked = useRef(new Map<number, string>());
  useEffect(() => {
    if (!ds.rescueClips) return;
    if (!svHints) return;
    const dna = tracks.filter(t => !t.gtex && !t.group && t.structural && isDnaSample(t.sampleId));
    if (dna.length < 2) return;
    const timer = setTimeout(() => {
      for (const t of dna) {
        const mine = new Set(breakpointsOf(t.structural!).map(b => `${b.kind}:${b.start}-${b.end}`));
        const cand = dna.filter(o => o !== t).flatMap(o => breakpointsOf(o.structural!)).filter(b => !mine.has(`${b.kind}:${b.start}-${b.end}`));
        const uniq = new Map(cand.map(b => [`${b.kind}:${b.start}-${b.end}`, b]));
        const sig = `${currentChrom}:${t.fetched?.start}-${t.fetched?.end}|${[...uniq.keys()].sort().join(',')}`;
        if (!uniq.size || rescueAsked.current.get(t.sampleId) === sig) continue;
        rescueAsked.current.set(t.sampleId, sig);
        const sid = t.sampleId;
        ds.rescueClips!(sid, currentChrom, [...uniq.values()], minMapq).then(found => {
          if (!found.length || rescueAsked.current.get(sid) !== sig) return;
          setTracks(prev => prev.map(x => x.sampleId === sid && x.structural ? { ...x, structural: { ...x.structural, rescued: [...(x.structural.rescued ?? []).filter(r => r.own), ...found] } } : x));
        }).catch(() => { /* optional */ });
      }
    }, 400);
    return () => clearTimeout(timer);
  }, [tracks, currentChrom, minMapq, isDnaSample, ds, svHints]);
  /** Some loaded reads are long (ONT, PacBio): the noise controls apply. */
  const anyLongReads = useMemo(() => Object.values(readsData).some(e => e.data.long_reads), [readsData]);
  /** Some loaded reads carry a mate: the Pairs option applies. */
  const anyPairs = useMemo(() => Object.values(readsData).some(e => e.data.reads.some(r => r.mp != null)), [readsData]);
  /** Some loaded reads are clipped or split: the Clipped option applies. */
  const anyClips = useMemo(() => Object.values(readsData).some(e => e.data.reads.some(r => r.c[0] || r.c[1] || r.h || r.sa)), [readsData]);
  /** Some loaded reads carry an inserted sequence: the Inserted option applies. */
  const anyInserts = useMemo(() => Object.values(readsData).some(e => e.data.reads.some(r => r.is)), [readsData]);

  // ---- Screenshot to the basket (PNG + the viewer state and effect it documents) ----
  const takeSnapshot = useCallback(async () => {
    if (!svgRef.current || !onSnapshot || snapshotState === 'busy') return;
    setSnapshotState('busy');
    try {
      const png = await svgToPng(svgRef.current, 2);
      const readsName = tracks.filter(t => readsSampleIds.includes(t.sampleId)).map(t => t.sampleName).join(', ');
      const context: SashimiSnapshotContext = {
        viewer: 'sashimi',
        gene: currentGeneName,
        transcript: tx?.transcriptId,
        region: { chrom: currentChrom, start: viewStart + 1, end: viewEnd },
        samples: displayTracks.map(t => t.sampleName),
        primarySample: tracks[0]?.sampleName ?? sampleName,
        options: {
          equalIntrons, allTranscripts: showAllTx, depthAxis, sharedY: depthAxis === 'shared', minMapq, uniqueOnly: minMapq > 0,
          reads: showReads, readsSample: showReads ? readsName : undefined, collapsed: showReads && collapseReads,
          minJunctionReads: minJunctionCount, minVafPct: minVafPct.rna, dna: anyDna ? { minReads: dnaMinReads.n, minVafPct: minVafPct.dna } : undefined, commonSnpsMinAf: showSnps ? snpMinAf : null,
          aggregate: viewMode === 'groups', arcLabels: showUsage ? 'usage' : 'reads', intronRetention: showUsage ? includeRetention : undefined,
        },
        groups: groups.length ? groups.map(g => ({ name: g.name, samples: g.sampleIds.map(id => runSamples.find(x => x.id === id)?.name ?? String(id)) })) : undefined,
        variantSites: readsTracks.get(readsSampleIds[0])?.sites.map(st => ({ pos: st.pos + 1, ref: st.ref, alt: st.alt, vaf: st.vaf, depth: st.depth })),
        knownVariants: showKnown ? primaryKnownHere.filter(v => v.end > viewStart && v.start < viewEnd).map(v => ({ kind: v.kind, chrom: v.chrom || currentChrom, start: v.start + 1, end: v.end, label: v.label, text: v.text })) : undefined,
        timestamp: new Date().toISOString(),
      };
      await onSnapshot(png, context);
      setSnapshotState('done');
    } catch (err) {
      console.error('Snapshot:', err);
      setSnapshotState('error');
    }
    setTimeout(() => setSnapshotState('idle'), 2500);
  }, [onSnapshot, snapshotState, tracks, readsSampleIds, dnaMinReads, currentGeneName, tx, currentChrom, viewStart, viewEnd, sampleName,
    equalIntrons, showAllTx, depthAxis, minMapq, showReads, collapseReads, minJunctionCount, minVafPct, readsTracks, showSnps, snpMinAf, displayTracks, showKnown, primaryKnownHere, viewMode, groups, runSamples]);

  /** width of a pill: its text and the coloured deltas after it */
  const pillWidth = (a: { text: string; deltas: { text: string }[] }) => (a.text.length + a.deltas.reduce((n, d) => n + d.text.length + 1, 0)) * 6 + 10;
  interface ArcRender {
    j: JunctionArc; key: string; dragKey: string; level: number; color: string; dashed: boolean; unique: boolean;
    /** a structural arc of a DNA track: its sample (shift-click picks it for the SV cartoon) */
    sampleId?: number;
    title: string; strokeW: number; geom: ReturnType<typeof arcGeom>;
    label: { x: number; y: number } | null;
    edge: { side: 'left' | 'right'; y: number; title: string } | null;
    /** the user's drag of this arc in px (negative = dragged up), already applied to apexH; kept for the next drag */
    offset: number;
    /** apex height above the higher of the two arc ends, in px */
    apexH: number;
    /** pill text: spliced reads, or the share at the intron for a group track */
    text: string;
    /** group tracks with several groups: this share minus the other group's, in points, in that group's colour */
    deltas: { text: string; color: string; name: string }[];
    /** size factor of the pill (user setting for this junction) */
    labelScale: number;
    /** visible horizontal extent of the arc, where its pill may slide to avoid another one */
    labelRange: [number, number];
    /** aggregate-view event of this junction (group tracks only) */
    agg?: AggEvent;
    /** Reading-frame consequence, for non-canonical junctions of a coding model. */
    frame: FrameInfo | null;
    /** structural evidence arc of a DNA track */
    sv?: SvKind;
    /** a junction leaving the queried gene (read-through or fusion transcript?) */
    longRange?: boolean;
    /** a fusion junction of an RNA track, from split reads and placed clips */
    fusion?: boolean;
    /** an arc of the opposite strand, hanging under the mirrored coverage */
    below?: boolean;
  }
  interface TrackLayout {
    track: TrackData; idx: number; color: string; yOff: number; juncH: number; yMax: number;
    /** height of the coverage area: COVERAGE_H, or 0 for a DNA track whose coverage layer is off */
    covH: number;
    paths: CoveragePaths; arcs: ArcRender[]; height: number;
    /** Height of the variant-site strip at the top of the track (0 when none). */
    strip: number;
    /** Split reads continuing on another chromosome (RNA): a stem from the breakpoint leaving by the top of the track. */
    exits: { x: number; e: ElsewhereLink; key: string; label: string; title: string; dir: 1 | -1 }[];
    /** Intron-retention pills on the baseline (usage mode). */
    retention: { x: number; y: number; text: string; title: string; deltas: { text: string; color: string; name: string }[]; color?: string; onClick?: (e: { clientX: number; clientY: number }) => void; hint?: string }[];
    /** variant sites drawn in the strip and as allele bars: from the reads track, or from the "variants" chip scan of a DNA track (none when the Variants toggle is off) */
    sites: VariantSite[];
    /** allele balance of the heterozygous common SNPs of a DNA track */
    balance?: { text: string; title: string; warn: boolean };
    /** height of the variants track under the coverage of a DNA track (0 when none) */
    variants: number;
    /** height of the CpG methylation panel under the variants track, or under the coverage (0 when none) */
    methyl: number;
    /** the panel has the row of the CpG-island differences with the other samples */
    methylDiff: boolean;
    /** height of the opposite strand's band under the baseline (0 when the strands are not split) */
    mirror: number;
    /** the opposite strand's coverage, mirrored under the baseline */
    antiPaths: CoveragePaths | null;
  }

  // the sequence strip under the gene model: the rows once bases can be drawn, else one line saying how far to zoom
  const stripRef = ((): SparseRef | null => {
    const runs = seqWanted ? seqRuns(0) : [];
    if (!runs.length) return null;
    if (seqRef && seqRef.chrom === currentChrom && holdsRuns(seqRef, runs)) return seqRef;
    // no FASTA nor network: the reference a reads window came with (an exported page)
    for (const e of Object.values(readsData)) {
      const r = e?.data.reference;
      if (r && e.fetched.chrom === currentChrom && holdsRuns(r, runs)) return r;
    }
    return null;
  })();
  const seqRows = sequenceRows(stripRef, 0, 2);
  const seqPanelH = !seqRows ? 0 : seqRows.drawn ? seqRows.aaRowH + seqRows.revRowH + seqRows.seqRowH + 2 : SEQ_NOTE_H;
  /** + strand reference bases [a, b) of the sequence row (the base before the view too: a deletion's VCF anchor), null where not read */
  const editRefAt = (a: number, b: number): string | null => {
    const r = seqRef && seqRef.chrom === currentChrom && holdsRuns(seqRef, [[a, b]]) ? seqRef : stripRef;
    return r && holdsRuns(r, [[a, b]]) ? r.seq.slice(a - r.start, b - r.start) : null;
  };
  /** A created allele's names, as the variant panel gives them: g. on the chromosome's RefSeq accession, c. and p. on the transcript shown (3′ rule, dup). */
  const describeEdit = (a: EditAllele): AlleleNames => {
    const rec = parseVcfRecord(`${currentChrom}\t${a.pos}\t.\t${a.ref}\t${a.alt}\t.\t.\t.`);
    if (!rec) return {};
    const al = alleleOf(rec, 1);
    // base by base (N where nothing is read): the 3′ rule shifts an indel as far as the reference read goes
    const seqAt = (x: number, y: number) => {
      let out = '';
      for (let q = Math.max(0, x); q < y; q++) out += editRefAt(q, q + 1) ?? vcfTxSeq?.seqAt(q, q + 1) ?? 'N';
      return out.toUpperCase();
    };
    const g = hgvsG(al, ncAccession(build, currentChrom) ?? currentChrom, seqAt);
    const onTx = tx && chromKey(tx.chrom || currentChrom) === chromKey(currentChrom);
    if (!onTx) return { g };
    if (tx.cdsStart != null && vcfTxSeq) {
      const c = computeConsequence(al, alleleSpan(al, rec), tx, vcfTxSeq);
      return { g, c: c.hgvsc ?? undefined, p: c.hgvsp?.replace(/^[^:]*:/, ''), term: c.terms[0] };
    }
    return { g, c: alleleName(currentChrom, a) ? `${tx.transcriptId}:${alleleName(currentChrom, a)}` : undefined };
  };
  /** Adds a created allele to the known variants, labelled by its gene and c. (p.) name, else its g. name. */
  const addEdited = async (a: EditAllele): Promise<string | null> => {
    if (!onAddKnown) return null;
    const nm = describeEdit(a);
    const c = nm.c?.replace(/^[^:]*:/, '');
    const label = c ? `${tx?.geneName ? `${tx.geneName} ` : ''}${c}${nm.p ? ` ${nm.p}` : ''}` : nm.g?.replace(/^[^:]*:/, `${currentChrom}:`) ?? `${currentChrom}:${a.pos} ${a.ref}>${a.alt}`;
    const before = new Set(primaryKnown.map(v => v.id));
    const err = await onAddKnown({ chrom: currentChrom, pos: a.pos, ref: a.ref, alt: a.alt, label });
    if (!err) { openAdded.current = before; setVarEdit(null); }
    return err;
  };
  const snpPanelH = showSnps ? SNP_PANEL_H : 0;
  /**
   * The protein view: the protein track, under the sequence unless moved, and on it every variant track shown (ClinVar,
   * the VCF tracks, the known variants) but those the user took off (`protOff`).
   */
  const proteinShown = onProtein;
  const protClinvar = onProtein && showClinvar && !protOff.includes('clinvar');
  const protVcf = onProtein ? vcfKeys.filter(k => !protOff.includes(k)) : [];
  const protKnown = onProtein && knownPanelH > 0 && !protOff.includes('known');
  const onProtTrack = (key: string) => (key === 'clinvar' ? protClinvar : key === 'known' ? protKnown : protVcf.includes(key));
  /** puts a variant track back onto the protein (the protein view switched on, with every track), or takes it off */
  const setOnProtein = (key: string, on: boolean) => {
    if (on && !vcfProtein) switchProtein(true);
    else setProtOff(p => (on ? p.filter(k => k !== key) : [...p.filter(k => k !== key), key]));
  };
  /** ClinVar's marks at base resolution: ×1 at one base a pixel or less, up to ×1.9 at 8 pixels a base, the track taller with them */
  /** the NMD prediction of ClinVar's loss-of-function variants of the gene shown, on its transcript (nmd.ts, as the SV browser) */
  const clinvarNmdTx = useMemo(() => (tx && tx.cdsStart != null && tx.cdsEnd != null
    ? { id: tx.transcriptId, gene: tx.geneName, strand: (tx.strand > 0 ? 1 : -1) as 1 | -1, start: tx.start, end: tx.end, exons: tx.exons, cdsStart: tx.cdsStart, cdsEnd: tx.cdsEnd, status: null } : null), [tx]);
  const clinvarZf = markZoom;
  /**
   * The ClinVar track's layout: its variants in view and their marks (variants within 3 px gathered), or a histogram when
   * too many; each single variant's name (its c. name on the transcript shown, as a VCF allele's, from ClinVar's allele) in a band beside the marks, above for those
   * drawn above the line, below for the missense ones, laid out by packNames (horizontal when they fit, else slanted;
   * pathogenic over likely pathogenic over uncertain, the selected one always named), the track as tall as its bands.
   */
  /**
   * Each ClinVar variant's class and NMD call on the transcript shown (clinvarClassOn): from ClinVar's own words (its p.
   * name, then its molecular consequence) at once, then, once the transcript's sequence is read, from its allele (the
   * consequence computed on that transcript, the VCF tracks' engine), a few at a time between frames (a gene holds
   * thousands); the layout is made again when they are all in.
   */
  const clinvarCls = useMemo(() => ({ quick: new WeakMap<ClinvarVariant, ClinvarClass>(), full: new WeakMap<ClinvarVariant, ClinvarClass>() }), [clinvarNmdTx, vcfTxSeq]); // eslint-disable-line react-hooks/exhaustive-deps
  const [clinvarClsVer, setClinvarClsVer] = useState(0);
  const clinvarClassOf = (v: ClinvarVariant): ClinvarClass => {
    const known = clinvarCls.full.get(v) ?? clinvarCls.quick.get(v);
    if (known) return known;
    const k = clinvarClassOn(v, currentChrom, tx, clinvarNmdTx, null);
    clinvarCls.quick.set(v, k);
    return k;
  };
  useEffect(() => {
    if (!showClinvar || !tx || !clinvarNmdTx || !vcfTxSeq) return;
    const todo = clinvarView.list.filter(v => v.vcf && (clinvarVus || v.code !== 'VUS') && !clinvarCls.full.has(v) && onGene(v, clinvarNmdTx));
    if (!todo.length) return;
    let i = 0, timer = 0;
    const step = () => {
      const t0 = performance.now();
      while (i < todo.length && performance.now() - t0 < 12) { const v = todo[i++]; clinvarCls.full.set(v, clinvarClassOn(v, currentChrom, tx, clinvarNmdTx, vcfTxSeq)); }
      if (i < todo.length) timer = window.setTimeout(step, 0); else setClinvarClsVer(x => x + 1);
    };
    timer = window.setTimeout(step, 0);
    return () => window.clearTimeout(timer);
  }, [clinvarCls, clinvarView, clinvarVus, showClinvar]); // eslint-disable-line react-hooks/exhaustive-deps
  // laid out on the anchored scale (two views, as the base-wise tracks), kept while the view pans a quarter of its
  // width and through a zoom gesture: the marks, bins and names are only moved (panXf), not laid out again a frame
  const clinvarLayout = useMemo(() => {
    type Side = 'lof' | 'lofesc' | 'missense' | 'mid';
    const all = clinvarView.list.filter(v => clinvarVus || v.code !== 'VUS');
    const list = all.filter(v => v.end > panRange[0] && v.start < panRange[1]);
    const PLOT_LEFT = panScale.plotLeft, plotRight = panScale.plotRight;
    // the class and NMD call on the transcript shown (clinvarClassOf: once a variant and transcript, not at each frame)
    const sideOf = (v: ClinvarVariant): Side => {
      const k = clinvarClassOf(v);
      return k.effect === 'missense' ? 'missense' : k.effect !== 'lof' ? 'mid' : k.nmd?.call === 'escape' ? 'lofesc' : 'lof';
    };
    const placed = list.map(v => ({ v, x: panScale.x((v.start + v.end) / 2), side: sideOf(v) })).filter(p => p.x >= PLOT_LEFT && p.x <= plotRight);
    // too many variants for a mark each (as the VCF tracks decide it; two views laid out), or a window past 1 Mb: the histogram alone
    const sum = placed.length > 2 * Math.max(80, plotWidth / 6) || (panRange[1] - panRange[0]) / 2 > CLINVAR_SUM_SPAN;
    const bins = new Map<string, { x: number; side: Side; vus: boolean; vs: ClinvarVariant[] }>();
    if (!sum) for (const p of placed) {
      const vus = p.v.code === 'VUS', i = Math.round((p.x - PLOT_LEFT) / 3), k = `${p.side}:${vus ? 'u' : 'p'}:${i}`;
      let b = bins.get(k); if (!b) bins.set(k, b = { x: PLOT_LEFT + i * 3, side: p.side, vus, vs: [] });
      b.vs.push(p.v);
    }
    const marks = [...bins.values()];
    // as a VCF allele: its c. name on the transcript shown from ClinVar's allele, else ClinVar's own c. name, else its p.
    // on the protein: its p. name on the transcript shown when its consequence was computed there, else ClinVar's own
    const pOf = (v: ClinvarVariant) => { const k = clinvarClassOf(v); return proteinLabel(k.source === 'allele' ? k.hgvsp : v.protein); };
    const nameOf = (v: ClinvarVariant) => (protClinvar ? pOf(v) : null) || (v.vcf ? alleleName(currentChrom, v.vcf) : null) || v.hgvs?.replace(/^[^:]*:/, '') || (v.protein ? v.protein.replace(/^p\.\(?|\)$/g, '') : '');
    const prio = (v: ClinvarVariant) => (vcfSel?.clinvar?.id === v.id ? 3 : v.code === 'PG' ? 2 : v.code === 'LP' ? 1 : 0);
    const pack = (below: boolean) => {
      const ms = marks.filter(m => m.vs.length === 1 && (m.side === 'missense') === below);
      const pk = packNames(ms.map(m => ({ x: m.x, text: nameOf(m.vs[0]), prio: prio(m.vs[0]) })), PLOT_LEFT, plotRight);
      return { band: pk.band, byMark: new Map(pk.labels.map(l => [ms[l.i], l])) };
    };
    const up = pack(false), down = pack(true);
    const base = Math.round(CLINVAR_PANEL_H + 40 * (clinvarZf - 1) / 0.9), half = (base - 18) / 2 - 9;
    return { list, placed, sum, marks, sideOf, half, left: PLOT_LEFT, bandUp: up.band, bandDown: down.band, names: new Map([...up.byMark, ...down.byMark]), h: base + up.band + down.band };
  }, [clinvarView, clinvarVus, panScale, panRange, clinvarNmdTx, clinvarCls, clinvarClsVer, vcfSel?.clinvar?.id, clinvarZf, currentChrom, plotWidth, tx, protClinvar]); // eslint-disable-line react-hooks/exhaustive-deps
  /** the ClinVar marks built for a layout and a place (see renderClinvar) */
  const clinvarMarks = useRef<{ CL: typeof clinvarLayout; at: string; els: JSX.Element[] } | null>(null);
  const clinvarH = clinvarLayout.h;
  const clinvarPanelH = showClinvar ? clinvarH : 0;
  /** the annotation panels' heights, by their key in the panel order (0: not shown, no room taken) */
  /**
   * A VCF track's layout: its alleles in view (filtered), whether they are too many for a disc each, and on the genome
   * the discs' size (larger zoomed in to the bases, up to ×1.9 at 8 px a base, as ClinVar's marks), their stacking, and
   * their c. names in a band above them (stacked discs never overlapping, up to twelve levels): horizontal, in rows, when they all fit
   * without touching in no more height than slanted names take (three rows at least, six at most);
   * else slanted, kept 20 px apart (parallel names never cross), one of close neighbours unnamed (the selected one
   * always named). The track is as tall as its band and its stacked discs: no name is cut by its top.
   */
  const vcfLayoutMemo = new Map<string, ReturnType<typeof vcfLayoutOf>>();
  const vcfLayoutOf = (key: string) => {
    const { file, sample } = vcfKeyParts(key);
    const f = vcfFiles.find(x => x.file === file);
    const sIdx = f && sample ? f.samples.indexOf(sample) : -1;
    const plotRight = PLOT_LEFT + plotWidth;
    const tooWide = viewEnd - viewStart > VCF_MAX_WINDOW;
    const d = !tooWide && vcfData?.chrom === currentChrom ? vcfData.files[file] : undefined;
    const items = (tooWide ? [] : vcfItems.get(file) ?? []).filter(it => (sIdx < 0 || zygosityOf(it.rec, sIdx, it.a) != null));
    // a variant database's track (dataSource.isVariantDb): discs a size larger, holding the class's number
    const isDb = !!ds.isVariantDb?.(file);
    const shown = items.filter(it => !vcfOff.includes(it.cons.cat)
      && !(vcfMaxAf != null && (freqOfItem(it) ?? 0) > vcfMaxAf)
      // CADD below the filter: hidden; no score (not known, or CADD has none): kept
      && !(vcfMinCadd != null && (caddOfItem(it)?.value ?? Infinity) < vcfMinCadd)
      && !(vcfMinDbClass > 0 && (dbClassOf(file, it.rec) ?? 5) < vcfMinDbClass)
      && !(isDb && vcfDbPatients && !ds.dbVariantOf?.(file, it.rec)?.patients.length)
      && !(sIdx >= 0 && vcfMinVaf > 0 && (vafOf(it.rec, sIdx, it.a) ?? 1) * 100 < vcfMinVaf));
    const xOf = (it: VcfItem): number | null => {
      if (it.span[1] < viewStart || it.span[0] > viewEnd) return null;
      const x = scale.x((it.span[0] + Math.max(it.span[0] + 1, it.span[1])) / 2);
      // a long allele (a structural variant to its END) whose middle is out of view: its disc at the middle of the part
      // in view, so that it stays when zoomed inside it (its bar shows the span: renderVcfTrack)
      if (x >= PLOT_LEFT - 2 && x <= plotRight + 2) return x;
      return scale.x((Math.max(it.span[0], viewStart) + Math.min(Math.max(it.span[0] + 1, it.span[1]), viewEnd)) / 2);
    };
    const placed = shown.map(it => ({ it, x: xOf(it) })).filter((p): p is { it: VcfItem; x: number } => p.x != null && p.x >= PLOT_LEFT - 2 && p.x <= plotRight + 2).sort((p, q) => p.x - q.x);
    const dense = placed.length > Math.max(80, plotWidth / 6);
    const genome = !protVcf.includes(key);
    const zf = clinvarZf, r0 = (isDb ? 6.5 : 5) * zf;
    let step = (isDb ? 14 : 9) * zf, gap = (isDb ? 15 : 13) * zf;
    // on the protein: loss of function above the protein, missense and in-frame below it, the others on it
    const sides = placed.map(({ it }): 'up' | 'down' | 'on' => (genome || VCF_LOF.has(it.cons.cat) ? 'up' : it.cons.cat === 'missense' || it.cons.cat === 'inframe' ? 'down' : 'on'));
    // close neighbours stacked: each disc on the lowest level free where it stands (up to twelve; the track grows with
    // them), its neighbours a disc's width and a pixel away; on the protein, each side by itself
    const levels: number[] = Array(placed.length).fill(0);
    for (const sd of ['up', 'down'] as const) {
      const idx = placed.map((_, j) => j).filter(j => sides[j] === sd), lv = stackLevels(idx.map(j => placed[j].x), r0);
      idx.forEach((j, k) => { levels[j] = lv[k]; });
    }
    const maxLevelOf = (sd: 'up' | 'down') => levels.reduce((m, l, j) => (sides[j] === sd ? Math.max(m, l) : m), 0), maxLevel = maxLevelOf('up');
    const isSel = (it: VcfItem) => !!vcfSel && vcfSel.rec === it.rec && vcfSel.a === it.a && vcfSel.file === file && (vcfSel.sampleIdx ?? -1) === sIdx;
    let labels: (PackedName & { j: number })[] = [], band = 0, bandDown = 0;
    let tight: Record<'up' | 'down', { idx: number[]; at: (MarkTag & { row: number })[]; rows: number }> | null = null;
    if (!dense) {
      // a database variant: its name on the transcript shown, else the database's own; the higher classes named first
      const dbAnn = (it: VcfItem) => { const v = isDb ? ds.dbVariantOf?.(file, it.rec) : null; return v ? v.ann.find(a => tx && a.gene === tx.geneName) ?? v.ann[0] : undefined; };
      const cName = (it: VcfItem) => it.cons.hgvsc?.replace(/^[^:]*:/, '') || dbAnn(it)?.c || svName(it);
      // on the protein: its p. name, else its c. name (a splice variant, no p. known)
      const pName = (it: VcfItem) => proteinLabel(it.cons.hgvsp || dbAnn(it)?.p) ?? cName(it);
      const LOF_PRIO = 5;
      const named = (sd: 'up' | 'down') => {
        const idx = placed.map((_, j) => j).filter(j => sides[j] === sd);
        return { idx, cands: idx.map(j => {
          const { it, x } = placed[j], cls = isDb ? dbClassOf(file, it.rec) ?? 0 : 0, sel = isSel(it);
          // a database on the protein: its classes 1 and 2 not named
          const text = genome ? cName(it) : isDb && !sel && (cls === 1 || cls === 2) ? '' : pName(it);
          return { x, text, prio: (sel ? 100 : 0) + cls * 10 + (!genome && VCF_LOF.has(it.cons.cat) ? LOF_PRIO : 0) };
        }) };
      };
      const pack = (sd: 'up' | 'down') => {
        const { idx, cands } = named(sd), pk = packNames(cands, PLOT_LEFT, plotRight);
        labels.push(...pk.labels.map(l => ({ ...l, j: idx[l.i] })));
        return pk.band;
      };
      band = pack('up');
      if (!genome) {
        bandDown = pack('down');
        const rows = (sd: 'up' | 'down') => { const { idx, cands } = named(sd); return { idx, ...packTags(cands, r0, PLOT_LEFT, plotRight, 2) }; };
        tight = { up: rows('up'), down: rows('down') };
      }
    }
    const discBand = gap + maxLevel * step + r0 + 6;
    // on the protein: a lane above it and one below it, each as tall as its names and stacked discs, none when empty
    const lane = (sd: 'up' | 'down', names: number) => (!sides.includes(sd) ? 0 : dense ? (protVcf.length > 1 ? VCF_BAR_SIDE_MANY : VCF_BAR_SIDE) : Math.round(gap + maxLevelOf(sd) * step + r0 + 6 + names));
    let upH = genome ? 0 : lane('up', band), dnH = genome ? 0 : lane('down', bandDown);
    // on the protein, condensed: each name beside its disc, on as few rows as they take, where that is shorter than names in a band
    let beside: Map<number, MarkTag> | null = null;
    if (tight && upH + dnH > 0) {
      const row = 2 * r0 + (isDb ? 8 : 4), heightOf = (rows: number) => (rows ? Math.round(rows * row + 4) : 0);
      if (heightOf(tight.up.rows) + heightOf(tight.down.rows) <= upH + dnH) {
        upH = heightOf(tight.up.rows); dnH = heightOf(tight.down.rows); step = row; gap = 2 + row / 2;
        beside = new Map();
        for (const { idx, at } of [tight.up, tight.down]) idx.forEach((j, k) => { levels[j] = at[k].row; beside!.set(j, at[k]); });
        labels = []; band = bandDown = 0;
      }
    }
    const h = dense || !placed.length ? VCF_TRACK_H : Math.max(VCF_TRACK_H - 40, Math.round(18 + band + discBand + 9));
    const status = tooWide ? `zoom in below ${formatBp(VCF_MAX_WINDOW)} to read the variants`
      : d && 'error' in d ? d.error
      : !d ? 'loading…'
      : `${placed.length.toLocaleString('en-US')} allele${placed.length === 1 ? '' : 's'}${' in view'}${d && 'capped' in d && d.capped ? ' · only the first 20,000 records of the window read: zoom in' : ''}${dense ? ' · density by consequence (zoom in for each allele)' : ''}${items.length - shown.length ? ` · ${items.length - shown.length} filtered out` : ''}${d.capped ? ' · more not read: zoom in' : ''}`;
    return { file, sample, f, sIdx, d, tooWide, items, shown, placed, dense, status, zf, r0, step, gap, levels, sides, labels, beside, band, bandDown, upH, dnH, h, isSel, isDb };
  };
  const vcfLayout = (key: string) => { let l = vcfLayoutMemo.get(key); if (!l) vcfLayoutMemo.set(key, l = vcfLayoutOf(key)); return l; };
  /**
   * The known variants on the protein: their diamonds and tags on rows, loss of function above, missense and in-frame
   * below, the others (their diamond on the protein), the intervals and the off-screen ones' arrows above too.
   */
  const knownProt = useMemo(() => {
    const K = knownLayout;
    if (!protKnown || !K || !tx) return null;
    // each one's p. name on the transcript shown, else its name in its own track (its c. name, its label)
    const pNames = new Map<KnownVariant, string>(), nameOf = (v: KnownVariant) => pNames.get(v) ?? K.nameOf(v);
    const sideOf = (v: KnownVariant): 'up' | 'down' | 'on' => {
      const rec = v.vcf && parseVcfRecord(`${v.chrom}\t${v.vcf.pos}\t.\t${v.vcf.ref}\t${v.vcf.alt}\t.\t.\t.`);
      if (!rec) return 'on';
      const al = alleleOf(rec, 1), { cat, hgvsp } = computeConsequence(al, alleleSpan(al, rec), tx, vcfTxSeq), p = proteinLabel(hgvsp);
      if (p) pNames.set(v, p);
      return VCF_LOF.has(cat) ? 'up' : cat === 'missense' || cat === 'inframe' ? 'down' : 'on';
    };
    K.edgeRows.flat().forEach(sideOf);
    const sides = new Map(K.points.map(v => [v, sideOf(v)])), right = PLOT_LEFT + plotWidth;
    const ups = [...K.points.filter(v => sides.get(v) !== 'down'), ...K.spans], downs = K.points.filter(v => sides.get(v) === 'down');
    const xAt = (v: KnownVariant) => (isPointVariant(v) ? K.xOf(v) : Math.min(right, K.ext(v).r) + 2);
    const row = new Map<KnownVariant, number>(), tags = new Map<KnownVariant, MarkTag>();
    const rows = [ups, downs].map(list => {
      const pk = packTags(list.map(v => ({ x: xAt(v), text: nameOf(v) })), K.D, PLOT_LEFT, right);
      list.forEach((v, i) => { row.set(v, pk.at[i].row); tags.set(v, pk.at[i]); });
      return pk.rows;
    });
    const rowsUp = rows[0] * KNOWN_TAG_ROW;
    return { sides, row, tags, nameOf, rowsUp, upH: rowsUp + K.edgeRows.length * KNOWN_ROW_H + (rows[0] ? 6 : 0), dnH: rows[1] ? rows[1] * KNOWN_TAG_ROW + 6 : 0 };
  }, [knownLayout, protKnown, tx, vcfTxSeq, plotWidth]); // eslint-disable-line react-hooks/exhaustive-deps
  /**
   * The protein track with variants on it: the titles, then one protein and on each side of it a lane per variant track,
   * ClinVar's against the protein, then the VCF tracks', the known variants' the farthest. Places relative to its top.
   */
  const protPanel = (() => {
    const lanes = [
      ...(protClinvar ? [{ key: 'clinvar', upH: clinvarLayout.half + 10 + clinvarLayout.bandUp, dnH: clinvarLayout.half + 10 + clinvarLayout.bandDown }] : []),
      ...protVcf.map(key => ({ key, upH: vcfLayout(key).upH, dnH: vcfLayout(key).dnH })),
      ...(knownProt ? [{ key: 'known', upH: knownProt.upH, dnH: knownProt.dnH }] : []),
    ];
    if (!lanes.length) return null;
    // the titles in the order the lanes stand from the top, the known variants first, as many a line as fit; ClinVar's on its own
    const heads = new Map<string, { head: number; headX: number }>();
    let line = 0, x = 0;
    for (const { key } of [...lanes].reverse()) {
      const L = key.startsWith('vcf:') ? vcfLayout(key) : null;
      const chars = !L ? 20 + knownStatus.length : L.sample.length + L.file.length + L.status.length + 6 + (L.isDb ? 40 : 0);
      const w = key === 'clinvar' ? plotWidth : chars * 5.2 + 96;
      if (x > 0 && x + w > plotWidth - 8) { line++; x = 0; }
      heads.set(key, { head: PROT_HEAD_H + line * PROT_LINE_H, headX: PLOT_LEFT + 8 + x });
      x += w;
    }
    const barTop = PROT_HEAD_H + (line + 1) * PROT_LINE_H + 4 + lanes.reduce((t, l) => t + l.upH, 0), barBot = barTop + PROT_BAR_ROOM;
    const places = new Map<string, ProtPlace>();
    let up = barTop, dn = barBot;
    lanes.forEach(l => { places.set(l.key, { ...heads.get(l.key)!, up, dn, upH: l.upH, dnH: l.dnH, barTop, barBot }); up -= l.upH; dn += l.dnH; });
    return { places, barTop, barBot, h: dn + 4 };
  })();
  /**
   * The Splicing predictions track's layout: per variant a title line and a lane per model; in a lane, each site of the
   * models' profile drawn on its probability (0 to 1, upward): its probability with the REF allele as a grey bar behind,
   * with the ALT allele as a narrower bar in the site's colour in front (SpliceAI acceptor teal, donor blue; Pangolin
   * orange), so that a lost site is a tall grey bar with a short one inside and a new site a bar rising out of a small
   * grey one. A site whose probability moves by 0.05 or more gets an arrowhead at its ALT level (green up, red down) and
   * its name and Δ in a band above the bars (packNames: horizontal when they fit, else slanted; the largest Δ first).
   * Sites below 0.05 with both alleles and unchanged are left out (the profile lists every base reaching 0.01).
   */
  const spliceLayout = (() => {
    const right = PLOT_LEFT + plotWidth;
    type Site = { x: number; ref: number; alt: number; d: number; color: string; name: string; tip: string; k: string; off: number };
    let at = 0;
    const rows = spliceStudies.map((st, i) => {
      const r = st.result;
      const lanes = (['spliceai', 'pangolin'] as const).map(model => {
        const sites: Site[] = [];
        if (r) (model === 'spliceai' ? r.spliceai : r.pangolin).profile.forEach((p, k) => {
          const x = scale.x(p.pos - 1 + 0.5);
          if (x < PLOT_LEFT || x > right) return;
          const rel = `${p.pos - st.pos > 0 ? '+' : ''}${p.pos - st.pos} bp`;
          // SpliceAI: the acceptor and the donor probability of the base. Pangolin gives the site's probability twice, in
          // the tissue where the gain is largest (SG_*) and where the loss is (SL_*): its gain is the first pair's increase,
          // its loss the second's decrease (as its own DS_SG ≥ 0, DS_SL ≤ 0); the pair that moves most is drawn
          const pairs: [number, number, string, string, string][] = model === 'spliceai'
            ? [[p.refA, p.altA, SPLICE_ACC, 'A', 'acceptor'], [p.refD, p.altD, SPLICE_DON, 'D', 'donor']]
            : (() => { const g = Math.max(0, p.altA - p.refA), l = Math.min(0, p.altD - p.refD);
                return [g >= -l ? [p.refA, p.altA, SPLICE_PAN, '', 'splice site (the tissue of the largest gain)'] : [p.refD, p.altD, SPLICE_PAN, '', 'splice site (the tissue of the largest loss)']] as [number, number, string, string, string][]; })();
          const shown = pairs.filter(([ref, alt]) => Math.max(ref, alt) >= 0.05 || Math.abs(alt - ref) >= 0.02);
          shown.forEach(([ref, alt, color, ad, what], q) => {
            const d = alt - ref;
            const kind = model === 'spliceai' ? `${ad}${d >= 0 ? 'G' : 'L'}` : d >= 0 ? 'gain' : 'loss';
            sites.push({ x, ref, alt, d, color, name: `${kind} ${d >= 0 ? '+' : '−'}${Math.abs(d).toFixed(2)}`, k: `${model}${i}${k}${q}`,
              // an acceptor and a donor at one base: side by side
              off: shown.length > 1 ? (q ? 1 : -1) : 0,
              tip: `${model === 'spliceai' ? 'SpliceAI' : 'Pangolin'} at ${st.chrom}:${p.pos.toLocaleString('en-US')} (${rel} from the variant)\n${what}: ${ref.toFixed(2)} with REF → ${alt.toFixed(2)} with ALT (Δ ${d >= 0 ? '+' : ''}${d.toFixed(2)})` });
          });
        });
        const named = sites.filter(t => Math.abs(t.d) >= 0.05);
        const pk = packNames(named.map(t => ({ x: t.x, text: t.name, prio: Math.abs(t.d) })), PLOT_LEFT, right - 52);
        return { model, sites, names: new Map(pk.labels.map(l => [named[l.i], l] as const)), band: pk.band, h: 26 + pk.band + 4 + 2 * SPLICE_HALF + 14 };
      });
      const row = { top: at, lanes, h: SPLICE_TITLE_H + lanes[0].h + lanes[1].h + 8 };
      at += row.h;
      return row;
    });
    return { rows, h: spliceStudies.length ? SPLICE_HEAD_H + at + 4 : 0 };
  })();
  // the tiles in, over the anchored scale's stretch (two views): zoomed out past BASE_TRACKS_MAX_BP those read stay drawn
  const mzGot = useMemo(() => (mzTiles ? mzTiles.collect(panRange[0], panRange[1], MZ_TILE, mzClip) : null), [mzTiles, mzVer, panRange, mzClip]); // eslint-disable-line react-hooks/exhaustive-deps
  const mzWins = mzGot?.items.length ? mzGot.items : null;
  /** the species of the windows read, in the alignment's order */
  const mzWin = useMemo(() => (mzWins ? { species: [...new Set(mzWins.flatMap(w => w.species))] } : null), [mzWins]);
  // the columns of the whole window read (built once a window, not at each frame of a pan: the drawing keeps to the view)
  // zoomed out past BASE_TRACKS_MAX_BP the stretch read stays drawn (nothing more is read): no sudden gap, no jump of the tracks below
  // the codons of each tile computed once and kept while the tile is (a codon across two tiles: the one of its first base,
  // computed again only when its neighbour comes); let go with the track, the chromosome or the transcript
  const mzTileCols = useMemo(() => new Map<string, LogoColumn[]>(), [mzTiles]);
  const mzCols = useMemo(() => {
    if (!showMultiz || !mzWins) return null;
    const mains = mzWins.filter(w => w.end - w.start === MZ_TILE && w.start % MZ_TILE === 0).sort((a, b) => a.start - b.start), at = new Set(mains.map(w => w.start));
    const seen = new Set<string>(), out: LogoColumn[] = [];
    for (const m of mains) {
      const k = `${m.start}|${at.has(m.start - MZ_TILE)}|${at.has(m.start + MZ_TILE)}`;
      seen.add(k);
      let cols = mzTileCols.get(k);
      if (!cols) { cols = logoColumns(mzWins, tx, m.start, m.end, { own: true, codonsOnly: true }); mzTileCols.set(k, cols); }
      out.push(...cols);
    }
    for (const k of mzTileCols.keys()) if (!seen.has(k)) mzTileCols.delete(k);
    return out;
  }, [showMultiz, mzWins, tx, mzTileCols]);
  // under the logo (multizRows): how far down the tree the human residue is kept, then a row per clade, each unfolded
  // to its species when asked (folded by default)
  // kept while the species are the same (a tile coming in does not count every codon's clades again)
  const mzClades = useMemo(() => (mzWin ? MULTIZ_CLADES.map(name => ({ name, species: mzWin.species.filter(sp => cladeOf(sp) === name) })).filter(c => c.species.length) : []), [mzWin?.species.join()]); // eslint-disable-line react-hooks/exhaustive-deps
  const [mzOpen, setMzOpen] = useState<string[]>([]);
  type MzRow = { kind: 'region' } | { kind: 'pad' } | { kind: 'all' } | { kind: 'clade'; i: number } | { kind: 'species'; sp: string };
  // each codon's conservation mixed with its neighbours' (regionScores): a residue inside a conserved stretch darker
  const mzRegion = useMemo(() => (mzCols ? regionScores(mzCols) : null), [mzCols]);
  // each codon's clade cells, counted once (kept with its codon) and read by the drawing, the depth and the tooltips
  const mzCellCache = useMemo(() => new WeakMap<LogoColumn, ReturnType<typeof cladeCells>>(), [mzClades]);
  const mzCells = useMemo(() => (mzCols && mzClades.length ? new Map(mzCols.filter(c => c.kind === 'codon').map(c => { let cc = mzCellCache.get(c); if (!cc) { cc = cladeCells(c, mzClades); mzCellCache.set(c, cc); } return [c, cc]; })) : null), [mzCols, mzClades, mzCellCache]);
  // the depth of each column: the number of clades, from the closest, keeping the human residue (the depth line)
  const mzDepth = useMemo(() => (mzCells ? new Map([...mzCells].map(([c, cc]) => [c, keptDepth(cc)])) : null), [mzCells]);
  const mzRowList = useMemo<MzRow[]>(() => (multizRows && mzWin ? [{ kind: 'region' }, { kind: 'pad' }, { kind: 'all' }, ...mzClades.flatMap((cl, i): MzRow[] => [{ kind: 'clade', i }, ...(mzOpen.includes(cl.name) ? cl.species.map(sp => ({ kind: 'species' as const, sp })) : [])])] : []), [multizRows, mzWin, mzClades, mzOpen]);
  /** each clade's last row (its species' when unfolded), and the first clade row: where the depth line is drawn */
  const mzCladeEnd = useMemo(() => { const end: number[] & { first: number } = Object.assign([], { first: 0 }); let first = -1;
    mzRowList.forEach((row, r) => { if (row.kind === 'clade') { if (first < 0) first = r; end[row.i] = r; } else if (row.kind === 'species') end[end.length - 1] = r; });
    end.first = Math.max(0, first); return end; }, [mzRowList]);
  const multizH = !showMultiz ? 0 : !mzCols ? MZ_HEAD + 18 : MZ_HEAD + MZ_LOGO + MZ_HUMAN + 6 + (mzRowList.length ? mzRowList.length * MZ_ROW + 6 : 0);
  const annotH: Record<string, number> = { tx: transcriptPanelH, seq: seqPanelH, known: protKnown ? 0 : knownPanelH, cons: showCons ? CONS_PANEL_H : 0, mz: multizH, cadd: showCadd ? CADD_PANEL_H : 0, reg: showReg ? REG_PANEL_H : 0, snps: snpPanelH, clinvar: protClinvar ? 0 : clinvarPanelH, prot: proteinShown ? protPanel?.h ?? PROT_PANEL_H : 0, splice: spliceLayout.h, alt: altPanelH, ...Object.fromEntries(annFiles.map(f => [`ann:${f}`, annPanelH(f)])), ...Object.fromEntries(shownSignals.map(f => [`sig:${f.file}`, sigOpt(f).height])),
    ...Object.fromEntries(vcfKeys.map(k => [k, onProtTrack(k) ? 0 : vcfLayout(k).h])) };
  /**
   * The panels under the ruler in the order drawn: the stored order (panels dragged by their grips) of those shown, each
   * one it does not name at its default place, after the panel that comes before it by default.
   */
  const orderKeys = useMemo(() => {
    const def = [...ANNOT_KEYS, ...annFiles.map(f => `ann:${f}`), ...signalFiles.filter(f => !isSigSample(f)).map(f => `sig:${f.file}`), ...vcfKeys, ...displayTracks.map(panelKeyOf),
      ...signalFiles.filter(isSigSample).map(f => `sig:${f.file}`)];
    const present = new Set(def);
    const out = panelOrder.filter(k => present.has(k));
    const have = new Set(out);
    def.forEach((k, i) => {
      if (have.has(k)) return;
      let at = 0;
      for (let j = i - 1; j >= 0; j--) { const p = out.indexOf(def[j]); if (p >= 0) { at = p + 1; break; } }
      out.splice(at, 0, k); have.add(k);
    });
    // an analysis's conditions stay together, the reference first, where its first sample stands
    if (links.length) out.splice(0, out.length, ...groupLinkedKeys(out, links));
    // all transcripts right under the gene model (not moved by the grips); the protein right under the sequence until
    // it is moved, then wherever it was dropped (with the variant tracks drawn on it, or not)
    const rest = out.filter(k => k !== 'alt');
    rest.splice(rest.indexOf('tx') + 1, 0, 'alt');
    const pi = rest.indexOf('prot');
    if (pi >= 0 && !panelOrder.includes('prot')) { rest.splice(pi, 1); rest.splice(rest.indexOf('seq') + 1, 0, 'prot'); }
    return rest;
  }, [panelOrder, displayTracks, annFiles, signalFiles, vcfKeys, links]);
  /**
   * Each sample's colour: by its place among the sample tracks as they are drawn (panels dragged, samples added or made
   * primary included), so that the second track on screen is never orange or yellow (see TRACK_COLORS). Groups and
   * GTEx tissues keep their own colours.
   */
  const { sampleColor, signalColor } = useMemo(() => {
    const byKey = new Map(displayTracks.map(t => [panelKeyOf(t), t]));
    const m = new Map<number, string>(), sig = new Map<string, string>();
    const sigSamples = new Set(signalFiles.filter(isSigSample).map(f => `sig:${f.file}`));
    let shared = 0;
    for (const key of orderKeys) {
      // a bedGraph sample takes the next colour too, where it stands among the samples
      if (sigSamples.has(key)) { sig.set(key.slice(4), TRACK_COLORS[(m.size - shared + sig.size) % TRACK_COLORS.length]); continue; }
      const t = byKey.get(key);
      if (!t || t.gtex || t.group || m.has(t.sampleId)) continue;
      // an analysis's conditions share its colour: the colour of its first sample drawn
      const mate = links.find(l => l.sampleIds.includes(t.sampleId))?.sampleIds.find(id => m.has(id));
      if (mate != null) { m.set(t.sampleId, m.get(mate)!); shared++; continue; }
      m.set(t.sampleId, TRACK_COLORS[(m.size - shared + sig.size) % TRACK_COLORS.length]);
    }
    return { sampleColor: m, signalColor: sig };
  }, [orderKeys, displayTracks, signalFiles, links]); // eslint-disable-line react-hooks/exhaustive-deps
  const colorOfSample = (sid: number) => sampleColor.get(sid) ?? TRACK_COLORS[Math.max(0, tracks.findIndex(t => t.sampleId === sid)) % TRACK_COLORS.length];

  /** Per-sample usage events (arc labels in %), same computation as the group tracks on the sample's own junctions. */
  const usageEvents = useMemo(() => {
    const m = new Map<number, AggResult>();
    if (arcLabel === 'usage') for (const t of tracks) if (!isDnaSample(t.sampleId)) m.set(t.sampleId, aggregateJunctions(t.junctions, tx, includeRetention ? t.spanning : undefined));
    return m;
  }, [arcLabel, tracks, tx, includeRetention, isDnaSample]);
  /** At least one shown sample track is RNA (or of unknown type): the splicing controls and legend apply. */
  const anyRna = useMemo(() => displayTracks.some(t => !t.gtex && !isDnaTrack(t)) || !displayTracks.some(t => !t.gtex), [displayTracks, isDnaTrack]);
  const anyDna = useMemo(() => displayTracks.some(t => isDnaTrack(t)), [displayTracks, isDnaTrack]);
  /** sample tracks are shown (alignments, GTEx): without them (a VCF, known variants alone) the read controls are put away */
  const alignView = displayTracks.length > 0;
  /** the categories RNA and DNA took the place of, as an earlier version pinned them */
  const CAT_WAS: Record<string, string> = { arcs: 'rna', structure: 'dna', layers: 'dna' };
  /** the toolbar categories pinned open under the bar (this browser's choice, kept across pages) */
  const [pinnedCats, setPinnedCatsState] = useState<string[]>(() => { try { const v = JSON.parse(localStorage.getItem('sashimi.pinnedCategories') ?? '[]'); return Array.isArray(v) ? [...new Set(v.filter((x): x is string => typeof x === 'string').map(x => CAT_WAS[x] ?? x))] : []; } catch { return []; } });
  const setPinnedCats = useCallback((p: string[]) => { setPinnedCatsState(p); try { localStorage.setItem('sashimi.pinnedCategories', JSON.stringify(p)); } catch { /* private mode */ } }, []);
  /**
   * Median target depth of each DNA track, measured once per gene on its first complete coverage and kept while the
   * window moves inside the gene (a window inside an intron would measure something else); until a new gene is
   * measured, the track keeps the previous one's.
   */
  const svDepthRef = useRef(new Map<number, { gene: string; depth: number }>());
  const svDepth = useMemo(() => {
    const gene = `${currentChrom}:${currentGeneStart}-${currentGeneEnd}:${tx?.transcriptId ?? ''}`;
    const out = new Map<number, number>();
    for (const t of displayTracks) {
      if (!isDnaTrack(t)) continue;
      const prev = svDepthRef.current.get(t.sampleId);
      if (prev?.gene !== gene && !t.loading && !t.partial && t.fetched && t.fetched.chrom === currentChrom && t.coverage.length) {
        const depth = medianTargetDepth(t.coverage, tx, t.fetched.start, t.fetched.end);
        if (depth != null) { svDepthRef.current.set(t.sampleId, { gene, depth }); out.set(t.sampleId, depth); continue; }
      }
      if (prev) out.set(t.sampleId, prev.depth);
    }
    return out;
  }, [displayTracks, isDnaTrack, tx, currentChrom, currentGeneStart, currentGeneEnd]);
  /** Reads a structural hint of this DNA track needs: Min reads as typed, or by default 3, and 20 on a track deeper than 200×. */
  const svMinReads = useCallback((sid: number) => (!dnaMinReads.set && (svDepth.get(sid) ?? 0) > SV_DEEP_X ? SV_DEEP_MIN_READS : dnaMinReads.n),
    [dnaMinReads, svDepth]);

  /**
   * A DNA track whose variants were asked for keeps them in step with the window: when the window moves or widens,
   * only its part not scanned yet is scanned and merged; another chromosome, unique-reads switch, a lower Min VAF or a
   * changed long-read threshold start the window over. Nothing is read for a track that never had the chip clicked.
   */
  const scannedTooFar = (f: FetchWindow, v: { start: number; end: number }) => f.end - f.start > Math.max(5_000_000, 4 * (v.end - v.start));
  useEffect(() => {
    if ((!coverageVariants && !rnaVariants) || !ds.getVariantSites) return;
    const v = viewRef.current;
    if (v.end - v.start > VARIANTS_MAX_VIEW_BP) return;
    const jobs: { sid: number; ranges: { start: number; end: number }[]; extend: boolean }[] = [];
    for (const t of tracks) {
      const sid = t.sampleId;
      const e = dnaSites[sid];
      if (t.gtex || t.group || dnaSitesLoading[sid] || !(isDnaSample(sid) ? coverageVariants : rnaVariants)) continue;
      // every DNA track is scanned while Variants is on (every RNA track while its Variants pill is): its first window, or again after a failure elsewhere
      if (!e || (e.error && !covers(e.fetched, v))) { jobs.push({ sid, ranges: [{ start: v.start, end: v.end }], extend: false }); continue; }
      if (!e.full || e.error) continue;
      const f = e.fetched;
      const same = f.chrom === v.chrom && f.minMapq === v.minMapq && !!f.secondary === !!v.secondary && (f.minLen ?? 0) === (v.minLen ?? 0) && e.minIndel === minIndelBp && e.longVaf === longReadMinVafPct && e.minVaf <= minVafOf(sid);
      if (!same || v.end <= f.start || v.start >= f.end || scannedTooFar(f, v)) { jobs.push({ sid, ranges: [{ start: v.start, end: v.end }], extend: false }); continue; }
      const ranges: { start: number; end: number }[] = [];
      if (v.start < f.start) ranges.push({ start: v.start, end: f.start });
      if (v.end > f.end) ranges.push({ start: f.end, end: v.end });
      if (ranges.length) jobs.push({ sid, ranges, extend: true });
    }
    if (!jobs.length) return;
    const timer = setTimeout(() => { for (const j of jobs) scanVariants(j.sid, j.ranges, j.extend); }, 300);
    return () => clearTimeout(timer);
  }, [tracks, viewStart, viewEnd, currentChrom, minMapq, showSecondary, minReadLength, minVafOf, minIndelBp, longReadMinVafPct, dnaSites, dnaSitesLoading, coverageVariants, rnaVariants, isDnaSample, scanVariants]); // eslint-disable-line react-hooks/exhaustive-deps
  /**
   * Every annotation panel's height in one key: the layout below is laid out again whenever one changes (the ClinVar
   * track switched on, the protein view switched, a VCF track's height). Its dependencies used to name a few panels'
   * heights only, so a panel switched on kept a stale place, overlapped by the others, until the view moved.
   */
  const annotHKey = Object.keys(annotH).sort().map(k => `${k}=${annotH[k]}`).join('|');
  const { layouts, annotY } = useMemo(() => {
    let y = RULER_H;
    const out: TrackLayout[] = [];
    const annotY: Record<string, number> = {};
    const plotRight = PLOT_LEFT + plotWidth;
    const hiddenSet = new Set(hiddenArcs);
    /** difference in percentage points with another group, signed */
    const deltaText = (d: number) => (Math.abs(d) < 0.0005 ? '±0 %' : `${d < 0 ? '−' : '+'}${pctLabel(Math.abs(d))}`);
    // the samples with a methylation panel: with two or more, each panel gets the row of the island differences
    const methylDiffRow = showMethyl && !!ds.getMethylation && displayTracks.filter(t => isDnaTrack(t) && !t.gtex && !t.group).length >= 2;
    const place = (track: TrackData, idx: number) => {
      const color = track.gtex ? track.gtex.tissue.color : track.group?.color ?? colorOfSample(track.sampleId);
      const trackAgg = track.group ? track.group.agg : !track.gtex ? usageEvents.get(track.sampleId) : undefined;
      const trackEvents = trackAgg?.events;
      const otherGroups = track.group ? displayTracks.filter(o => o.group && o.sampleId !== track.sampleId) : [];
      const dnaTrack = isDnaTrack(track);
      const passes = (j: JunctionArc) => {
        if (dnaTrack) return false;
        if (hiddenSet.has(`${currentChrom}:${junctionKey(j)}`)) return false;
        if (track.gtex) return j.count >= 1;
        const ev = trackEvents?.get(junctionKey(j));
        if (ev && ev.shares.length && !longRangeOf(j)) return Math.max(...ev.shares.map(sh => sh.pct)) * 100 >= minUsagePct;
        return j.count >= minJunctionCount;
      };
      const visible = track.junctions.filter(j => passes(j) && hasWidth(j) && j.end > viewStart && j.start < viewEnd);
      const levels = layerJunctions(visible);
      const maxLevel = Math.max(1, ...levels.values());
      const readsBelow = readsTracks.get(track.sampleId);
      // sites of the coverage: the reads track's when its reads are shown, else the chip scan of a DNA track (same chromosome, thresholds not lowered since; a raised Min VAF filters at once)
      // the same rule as the chip's ✓: a full scan, same chromosome and thresholds, covering the window (or being extended to it);
      // a scan that no longer covers the window draws nothing, so the bars and the chip never disagree
      const chipSites = (): VariantSite[] => {
        const e = dnaSites[track.sampleId];
        const minVaf = minVafOf(track.sampleId);
        if (!e || !e.full || e.error || e.fetched.chrom !== currentChrom || e.fetched.minMapq !== minMapq || !!e.fetched.secondary !== showSecondary || (e.fetched.minLen ?? 0) !== (minReadLength ?? 0) || e.minIndel !== minIndelBp || e.longVaf !== longReadMinVafPct || e.minVaf > minVaf) return [];
        const covers = e.fetched.start <= viewStart && e.fetched.end >= viewEnd;
        if (!covers && !dnaSitesLoading[track.sampleId]) return [];
        return e.minVaf === minVaf ? e.sites : e.sites.filter(st => st.vaf >= minVaf);
      };
      // a DNA track's sites come from the full scan of its window (the variants track, with their quality evidence); an
      // RNA track's from the same scan while its Variants pill is on (reads track open or not), else from its reads track.
      // Strands shown with the reads open: the reads track's, counted on the gene's strand
      // with supporting reads only in the reads track, the scan of every read (its sites keep their real fractions)
      const rnaScan = !dnaTrack && rnaVariants && !(showStrands && readsBelow?.loaded) ? chipSites() : [];
      // supporting reads only in the reads track: the variants those reads carry, in place of the window's
      const sub = !!readsBelow?.subset;
      const trackSites: VariantSite[] = dnaTrack ? (coverageVariants ? (sub ? readsBelow!.sites : chipSites()) : []) : sub ? readsBelow!.sites : rnaScan.length || !readsBelow?.loaded ? rnaScan : readsBelow.sites;
      // the star strip is an RNA device; a DNA track shows its variants as allele bars on the coverage only
      const strip = !dnaTrack && trackSites.length ? SITES_STRIP_H : 0;
      // allele balance of a DNA track: heterozygous common SNPs (0.2 ≤ VAF ≤ 0.8) against homozygous ones
      let balance: TrackLayout['balance'];
      if (dnaTrack && trackSites.length) {
        const known = trackSites.filter(st => st.kind === 'snv' && knownSnp(st));
        const het = known.filter(st => st.vaf >= 0.2 && st.vaf <= 0.8), hom = known.filter(st => st.vaf > 0.8);
        if (known.length >= 3) {
          const devs = het.map(st => Math.abs(st.vaf - 0.5)).sort((a, b) => a - b);
          const medDev = devs.length ? devs[devs.length >> 1] : null;
          const imbalance = het.length >= 5 && medDev != null && medDev > 0.15;
          const noHet = het.length === 0 && hom.length >= 8;
          balance = {
            text: `  ·  ${het.length} het SNP${het.length === 1 ? '' : 's'}${medDev != null ? `, VAF ${(0.5 - medDev).toFixed(2)}–${(0.5 + medDev).toFixed(2)}` : ''}${imbalance ? ' · allele imbalance?' : noHet ? ' · no heterozygous SNP (LOH / UPD?)' : ''}`,
            warn: imbalance || noHet,
            title: `Common SNPs called from the reads in the window: ${known.length} (${het.length} heterozygous with 0.2 ≤ VAF ≤ 0.8, ${hom.length} homozygous alternate)${medDev != null ? `; median deviation of the heterozygous VAFs from 0.5: ${medDev.toFixed(2)}` : ''}.${imbalance ? ' Heterozygous SNPs far from 0.5 across the window: allele imbalance (mosaic deletion or duplication, LOH, contamination) to check.' : noHet ? ' No heterozygous SNP among the common SNPs covered: loss of heterozygosity or uniparental disomy to consider, if the region is normally polymorphic.' : ' Balanced.'} Fractions come from ${readsBelow ? `the drawn reads (up to ${READS_MAX.toLocaleString('en-US')} in the window)` : 'the whole window (variants chip)'}.`,
          };
        }
      }
      void maxLevel;
      // GTEx profiles are median reads per base and can sit well below 10: their axis floors at 0.1.
      // Relative mode draws each sample as a fraction of its own maximum in view (the axis reads 0–100 %).
      // both strands on one scale when they are split: the opposite one is mirrored under the baseline, never clipped
      const ownMax = trackMaxDepth(track, viewStart, viewEnd);
      const yMax = track.gtex ? 1 : (depthAxis === 'relative' || track.group) ? Math.max(1, ownMax) : niceMax(depthAxis === 'shared' ? globalMaxDepth : ownMax);
      // Arcs are first laid out against a baseline at y = 0 and measured; the junction area is then sized to
      // what they and their pills really occupy (rather than a fixed height per nesting level), and everything
      // is shifted down once the real baseline is known. This keeps the samples close together without any
      // arc ever reaching the sample-label band.
      const depthToY = (d: number) => -(Math.min(d, yMax) / yMax) * (COVERAGE_H - 12);

      const arcs: ArcRender[] = visible.map(j => {
        const key = junctionKey(j);
        const dragKey = `${track.sampleId}:${key}`;
        const { model, info, foreign } = junctionContext(j);
        const lr = track.gtex ? null : longRangeOf(j);
        // a GTEx tissue's arcs, as its exon usage, against GTEx's own gene model, never the transcript shown: solid when
        // both ends are boundaries of its collapsed exons, dashed when one is not (a novel or cryptic site); no frame
        const gtexModel = track.gtex ? (track.gtex.exons?.length ? track.gtex.exons : null) : null;
        const gtexKnown = gtexModel ? gtexModel.some(e => e.end === j.start) && gtexModel.some(e => e.start === j.end) : null;
        // no reading frame across two genes from one model: a fusion's frame needs both partners' coding sequences
        const frame = model && info.cls !== 'canonical' && !lr && !track.gtex ? junctionFrame(j, model, track.junctions) : null;
        const unique = (idx === 0 || (!track.group && !track.gtex && primaryOwn.has(track.sampleId))) && rnaOthers.length > 0 && !otherTrackJunctionKeys.has(key);
        const agg = trackEvents?.get(key);
        const share = agg?.shares[0];
        const approx = track.sampled ? '≈' : '';
        const text = agg && !lr ? (share ? pctLabel(share.pct) : `n=${approx}${j.count.toLocaleString('en-US')}`) : approx + j.count.toLocaleString('en-US');
        const labelScale = (labelScales[`${currentChrom}:${key}`] ?? 1) * pillK;
        const deltas = share ? otherGroups.map(o => ({ text: deltaText(share.pct - (o.group!.agg.events.get(key)?.shares[0]?.pct ?? 0)), color: o.group!.color, name: o.sampleName })) : [];
        const x1 = scale.x(j.start), x2 = scale.x(j.end);
        const y1 = depthToY(depthAt(track.coverage, j.start - 1));
        const y2 = depthToY(depthAt(track.coverage, j.end));
        const level = levels.get(key) || 1;
        // dragging an arc changes its apex height only (offset < 0 = dragged up = higher arc): both ends stay on the coverage
        const offset = junctionOffsets[dragKey] || 0;
        const apexH = Math.max(4, (18 + (level - 1) * JUNC_LEVEL_STEP) * arcK - offset);
        const geom = arcGeom(x1, y1, x2, y2, apexH);
        const lo = Math.min(x1, x2), hi = Math.max(x1, x2);
        const visLo = Math.max(lo, PLOT_LEFT), visHi = Math.min(hi, plotRight);
        const labelX = (visLo + visHi) / 2;
        const label = !track.gtex && visHi - visLo > 26 ? { x: labelX, y: arcYAtX(geom, labelX) } : null;   // GTEx arcs carry no number
        const labelRange: [number, number] = [visLo, visHi];
        // Which genomic end is off-screen? Pixel-left is the genomic start unless the axis is flipped.
        let edge: ArcRender['edge'] = null;
        const partner = (side: 'left' | 'right') => {
          const atStart = (side === 'left') !== reverse;
          const pos = atStart ? j.start : j.end;
          const exon = atStart ? info.leftExon : info.rightExon;
          if (lr && atStart === lr.farAtStart && lr.partner) return `continues to ${currentChrom}:${(atStart ? pos + 1 : pos).toLocaleString('en-US')} (${lr.partner.geneName}${lr.partnerExon != null ? ` exon ${lr.partnerExon}` : ''})`;
          return `continues to ${currentChrom}:${(atStart ? pos + 1 : pos).toLocaleString('en-US')}${exon != null ? ` (exon ${exon})` : ''}`;
        };
        if (lo < PLOT_LEFT && hi > PLOT_LEFT) edge = { side: 'left', y: arcYAtX(geom, PLOT_LEFT), title: partner('left') };
        else if (hi > plotRight && lo < plotRight) edge = { side: 'right', y: arcYAtX(geom, plotRight), title: partner('right') };
        const inAlt = altJunctionIndex.get(key);
        const aggText = agg
          ? (agg.shares.length
            ? agg.shares.map(sh => `${pctLabel(sh.pct)} ${sh.note}`).join('\n')
            : 'touches no annotated splice site: no share') +
            `\n${AGG_CLASS_LABEL[agg.cls]}${agg.partner ? ' (two arcs paired)' : ''} · ${j.count.toLocaleString('en-US')} ${track.group ? `pooled reads in ${track.group.samplesWith.get(key) ?? 0}/${track.group.loaded} samples` : `spliced read${j.count > 1 ? 's' : ''}`}\n`
          : null;
        const lrEnds = lr ? longRangeEnds(j, lr) : null;
        const title = (lr ? `${longRangeLabel(j, lr)}\n${lrEnds ? `reading frame: ${fusionFrame(lrEnds.five, lrEnds.three).text}\n` : ''}` : '') + (track.gtex ? `median ${j.count.toLocaleString('en-US')} junction reads per sample (${track.sampleName})\n` : aggText ?? `${j.count.toLocaleString('en-US')} spliced read${j.count > 1 ? 's' : ''}\n`) +
          `${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')} · intron ${formatBp(j.end - j.start)}\n` +
          (j.snapped ? `including ${j.snapped.toLocaleString('en-US')} long read${j.snapped > 1 ? 's' : ''} that placed it up to ${JUNCTION_SNAP_BP} bp off (alignment jitter; a site a few bases away used by ${Math.round(100 / JUNCTION_SNAP_RATIO)} % of the reads or more stays its own arc)\n` : '') +
          (gtexKnown != null ? (gtexKnown ? 'joins exons of GTEx\'s gene model' : 'an end off GTEx\'s gene model: a novel or cryptic site')
            : info.label + (foreign ? ` (${foreign.strand === tx?.strand ? 'same strand as' : 'antisense to'} ${tx?.geneName ?? 'the queried gene'})` : '')) +
          (inAlt ? `\nannotated in ${inAlt.slice(0, 4).join(', ')}${inAlt.length > 4 ? ` +${inAlt.length - 4}` : ''}` : '') +
          (frame ? `\nreading frame: ${frameLabel(frame)} · ${frame.text}` : '') +
          (unique ? (primaryOwn.size > 1 && !track.group ? `\nnot seen in the ${rnaOthers.length} sample${rnaOthers.length > 1 ? 's' : ''} outside this analysis (its own conditions not counted)` : `\nnot seen in the comparison ${track.group ? 'group' : 'sample'}${comparedTracks.length > 2 ? 's' : ''}`) : '') +
          (track.sampled ? `\n≈ deep window: 1 read in ${track.sampled.rate} decoded${track.group ? ' in at least one sample' : ''}, counts scaled back (estimates)` : '') +
          deltas.map(d => `\nvs ${d.name}: ${d.text} (difference of the two shares, in points)`).join('') +
          '\nclick the × on the pill to hide this arc (it still counts in the percentages)';
        return {
          j, key, dragKey, level, color: lr ? LONG_RANGE_COLOR : unique ? UNIQUE_COLOR : agg?.cls === 'pseudo_exon' ? PSEUDO_EXON_COLOR : color, dashed: gtexKnown != null ? !gtexKnown : info.cls !== 'canonical', unique, title,
          strokeW: agg && !lr ? 1 + 3.5 * (share?.pct ?? 0) : Math.min(4.5, 1 + Math.log2(Math.max(1, j.count)) * 0.55), longRange: !!lr, geom, label, edge, offset, frame, apexH, text, deltas, labelScale, labelRange, agg,
        };
      });
      // Structural evidence of a DNA track, drawn with the same arcs: deletions, split reads, discordant pairs
      if (dnaTrack && track.structural && svHints) {
        const sv = track.structural;
        const kinds: { list: SvArc[]; kind: SvKind }[] = [{ list: sv.deletions, kind: 'deletion' }, { list: sv.splits, kind: 'split' }, { list: sv.duplications ?? [], kind: 'duplication' }, { list: sv.inversions ?? [], kind: 'inversion' }, { list: sv.discordant, kind: 'discordant' }];
        const minSv = svMinReads(track.sampleId);
        const all = kinds.flatMap(k => k.list.filter(j => j.count >= minSv && j.end > viewStart && j.start < viewEnd && !hiddenSet.has(`${currentChrom}:${junctionKey(j)}`)).map(j => ({ j, kind: k.kind })));
        const svLevels = layerJunctions(all.map(x => x.j));
        const approx = track.sampled ? '≈' : '';
        for (const { j, kind } of all) {
          const key = `${kind}:${junctionKey(j)}`, dragKey = `${track.sampleId}:${key}`;
          const x1 = scale.x(j.start), x2 = scale.x(j.end);
          const y1 = depthToY(depthAt(track.coverage, j.start - 1)), y2 = depthToY(depthAt(track.coverage, j.end));
          const level = svLevels.get(junctionKey(j)) || 1;
          const offset = junctionOffsets[dragKey] || 0;
          const apexH = Math.max(4, (18 + (level - 1) * JUNC_LEVEL_STEP) * arcK - offset);
          const geom = arcGeom(x1, y1, x2, y2, apexH);
          const lo = Math.min(x1, x2), hi = Math.max(x1, x2), visLo = Math.max(lo, PLOT_LEFT), visHi = Math.min(hi, plotRight);
          const labelX = (visLo + visHi) / 2;
          const label = visHi - visLo > 26 ? { x: labelX, y: arcYAtX(geom, labelX) } : null;
          let edge: ArcRender['edge'] = null;
          if (lo < PLOT_LEFT && hi > PLOT_LEFT) edge = { side: 'left', y: arcYAtX(geom, PLOT_LEFT), title: `continues to ${currentChrom}:${(j.start + 1).toLocaleString('en-US')}` };
          else if (hi > plotRight && lo < plotRight) edge = { side: 'right', y: arcYAtX(geom, plotRight), title: `continues to ${currentChrom}:${j.end.toLocaleString('en-US')}` };
          const size = kind === 'discordant' ? `${formatBp(j.end - j.start)} between the breakpoints the pairs point to (their outermost reads for a duplication, innermost for a deletion; the breakpoint lies within an insert size of them)` : formatBp(j.end - j.start);
          const placed = (sv.realigned ?? []).filter(x => x.arc.kind === kind && x.arc.start === j.start && x.arc.end === j.end);
          const nPlaced = placed.reduce((n, x) => n + x.count, 0), nHard = placed.reduce((n, x) => n + x.hard, 0);
          const resc = (sv.rescued ?? []).filter(x => x.own && x.kind === kind && x.start === j.start && x.end === j.end);
          const nResc = resc.reduce((n, x) => n + x.count, 0), nRescHard = resc.reduce((n, x) => n + x.hard, 0);
          const nAligned = j.count - nPlaced - nResc;
          const pairKind = kind === 'discordant' ? ((j as DiscordantArc).kind ?? null) : null;
          const what = kind === 'discordant' ? (pairKind ? `discordant pairs, ${PAIR_CLASS_LABEL[pairKind]}` : SV_LABEL[kind]) : SV_LABEL[kind];
          const title = `${what}: ${approx}${j.count.toLocaleString('en-US')} ${kind === 'discordant' ? 'pair' : 'read'}${j.count > 1 ? 's' : ''}\n${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')} · ${size}` +
            (nPlaced || nResc ? `\n${approx}${nAligned.toLocaleString('en-US')} ${kind === 'deletion' ? 'read' : 'split read'}${nAligned === 1 ? '' : 's'}${kind === 'deletion' ? ' with the deletion in their CIGAR' : ' (SA tag)'}` +
              (nPlaced ? ` + ${approx}${nPlaced.toLocaleString('en-US')} clipped read${nPlaced === 1 ? '' : 's'} placed by realignment of the clipped sequence${nHard ? ` (${approx}${nHard.toLocaleString('en-US')} hard-clipped, counted with the soft-clipped reads of their cluster)` : ''}: ${placed.map(x => `clip ${x.side === 'left' ? 'before' : 'after'} ${(x.pos + (x.side === 'left' ? 1 : 0)).toLocaleString('en-US')} → ${(x.target + 1).toLocaleString('en-US')} (${x.strand}), ${x.matched} bases matched`).join('; ')}` : '') +
              (nResc ? ` + ${approx}${nResc.toLocaleString('en-US')} clipped read${nResc === 1 ? '' : 's'} rescued at this breakpoint (clipped bases matching the reference at the other end, 8 bases or more${nRescHard ? `; ${approx}${nRescHard.toLocaleString('en-US')} hard-clipped, attached by position` : ''})` : '') : '') +
            (kind === 'discordant' && sv.insertMedian ? `\nmedian insert size of the window: ${sv.insertMedian.toLocaleString('en-US')} bp` : '') +
            (pairKind === 'duplication' ? `\nmates facing away (← →): the reads at the right end continue at the left end, as across the junction of a tandem duplication of about this stretch (a gain: compare the depth inside the arc with the depth outside)` : '') +
            (kind === 'duplication' || pairKind === 'duplication' ? exonContent(tx, j.start, j.end, 'duplicated', kind === 'discordant') : '') +
            ((kind === 'deletion' || pairKind === 'deletion') && j.end - j.start >= 1000 ? exonContent(tx, j.start, j.end, 'deleted', kind === 'discordant') : '') +
            (kind !== 'discordant' ? svEvidenceText(j, approx) : '') +
            '\nevidence, not a call: open the reads to check it';
          // a deletion is drawn solid when only CIGARs carry it, dashed as soon as split or clipped reads support it
          const onlyCigar = kind === 'deletion' && !Object.entries((j as SvArc).sources ?? {}).some(([k, n]) => k !== 'cigar' && n > 0);
          arcs.push({ j, key, dragKey, level, sampleId: track.sampleId, color: pairKind ? PAIR_CLASS_LINE[pairKind] : SV_COLORS[kind], dashed: !onlyCigar, unique: false, title, strokeW: Math.min(4.5, 1 + Math.log2(Math.max(1, j.count)) * 0.55), geom, label, edge, offset, apexH, text: approx + j.count.toLocaleString('en-US'), deltas: [], labelScale: (labelScales[`${currentChrom}:${key}`] ?? 1) * pillK, labelRange: [visLo, visHi], frame: null, sv: kind });
        }
      }
      // Fusion junctions of an RNA track: its split reads and clipped reads placed by realignment (fusionOf), drawn above
      // its junction arcs, each end on the exon boundary it names; the pill gives the reads, the popover every sample's
      if (!dnaTrack && !track.gtex && track.structural && svHints) {
        const sv = track.structural;
        const approx = track.sampled ? '≈' : '';
        const cands = ([['split', deletionSplits(sv)], ['duplication', sv.duplications ?? []], ['inversion', sv.inversions ?? []]] as const)
          .flatMap(([kind, list]) => list.map(j => ({ j, kind, f: j.count >= minJunctionCount ? fusionOf(j, kind) : null })))
          .filter(x => x.f && x.f.end > viewStart && x.f.start < viewEnd && !hiddenSet.has(`${currentChrom}:${junctionKey(x.j)}`));
        const fLevels = layerJunctions(cands.map(x => ({ start: x.f!.start, end: x.f!.end, count: x.j.count })));
        const base = levels.size ? Math.max(...levels.values()) : 0;
        for (const { j, kind, f } of cands) {
          const g = { start: f!.start, end: f!.end, count: j.count };
          const key = `${kind}:${junctionKey(j)}`, dragKey = `${track.sampleId}:${key}`;
          const x1 = scale.x(g.start), x2 = scale.x(g.end);
          const y1 = depthToY(depthAt(track.coverage, g.start - 1)), y2 = depthToY(depthAt(track.coverage, g.end));
          const level = base + (fLevels.get(junctionKey(g)) || 1);
          const offset = junctionOffsets[dragKey] || 0;
          const apexH = Math.max(4, (18 + (level - 1) * JUNC_LEVEL_STEP) * arcK - offset);
          const geom = arcGeom(x1, y1, x2, y2, apexH);
          const lo = Math.min(x1, x2), hi = Math.max(x1, x2), visLo = Math.max(lo, PLOT_LEFT), visHi = Math.min(hi, plotRight);
          const labelX = (visLo + visHi) / 2;
          const label = visHi - visLo > 26 ? { x: labelX, y: arcYAtX(geom, labelX) } : null;
          const endText = (atStart: boolean) => {
            const e = f!.ends[atStart ? 0 : 1];
            return `continues to ${currentChrom}:${(atStart ? e.pos + 1 : e.pos).toLocaleString('en-US')}${e.gene ? ` (${e.gene}${e.exon != null ? ` exon ${e.exon}` : ''})` : ''}`;
          };
          let edge: ArcRender['edge'] = null;
          if (lo < PLOT_LEFT && hi > PLOT_LEFT) edge = { side: 'left', y: arcYAtX(geom, PLOT_LEFT), title: endText(!reverse) };
          else if (hi > plotRight && lo < plotRight) edge = { side: 'right', y: arcYAtX(geom, plotRight), title: endText(reverse) };
          const snapped = f!.ends.some(e => e.snapped) ? `\nends drawn on the exon boundaries within ${FUSION_SNAP_BP} bp of the evidence (${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')})` : '';
          const title = `fusion junction? ${f!.label}${f!.oriented ? '' : ' (orientation unknown: no end on a splice site)'}\n${f!.what}\n` +
            (f!.frame ? `reading frame: ${f!.frame.text} (from the two coding sequences; click for the translation)\n` : '') +
            `${approx}${j.count.toLocaleString('en-US')} read${j.count > 1 ? 's' : ''}: split reads (SA tags) and reads clipped at the junction whose clipped bases align at the other end` +
            `\n${currentChrom}:${(g.start + 1).toLocaleString('en-US')}-${g.end.toLocaleString('en-US')} · ${formatBp(g.end - g.start)} apart` + snapped +
            svEvidenceText(j, approx) + '\nevidence, not a call: open the reads (with Clipped on) to check it; click for the other samples';
          arcs.push({ j, key, dragKey, level, color: LONG_RANGE_COLOR, dashed: false, unique: false, title, strokeW: Math.min(4.5, 1.5 + Math.log2(Math.max(1, j.count)) * 0.55), geom, label, edge, offset, apexH,
            text: approx + j.count.toLocaleString('en-US'), deltas: [], labelScale: (labelScales[`${currentChrom}:${key}`] ?? 1) * pillK, labelRange: [visLo, visHi], frame: null, sv: kind, fusion: true });
        }
      }
      // The opposite strand of a stranded sample, mirrored under the baseline on the same depth scale, its arcs hanging
      // under it (laid out against a baseline at y = 0 too, downward positive)
      const antiDepth = (d: number) => (Math.min(d, yMax) / yMax) * (COVERAGE_H - 12);
      if (track.anti) {
        const anti = track.anti;
        const list = anti.junctions.filter(j => j.count >= minJunctionCount && hasWidth(j) && j.end > viewStart && j.start < viewEnd && !hiddenSet.has(`${currentChrom}:anti:${junctionKey(j)}`));
        const aLevels = layerJunctions(list);
        const approx = track.sampled ? '≈' : '';
        for (const j of list) {
          const key = `anti:${junctionKey(j)}`, dragKey = `${track.sampleId}:${key}`;
          const x1 = scale.x(j.start), x2 = scale.x(j.end);
          const y1 = antiDepth(depthAt(anti.coverage, j.start - 1)), y2 = antiDepth(depthAt(anti.coverage, j.end));
          const level = aLevels.get(junctionKey(j)) || 1;
          // dragged down (offset > 0) hangs deeper
          const offset = junctionOffsets[dragKey] || 0;
          const apexH = Math.max(4, (18 + (level - 1) * JUNC_LEVEL_STEP) * arcK + offset);
          const geom = arcGeom(x1, y1, x2, y2, apexH, true);
          const lo = Math.min(x1, x2), hi = Math.max(x1, x2);
          const visLo = Math.max(lo, PLOT_LEFT), visHi = Math.min(hi, plotRight);
          const labelX = (visLo + visHi) / 2;
          const label = visHi - visLo > 26 ? { x: labelX, y: arcYAtX(geom, labelX) } : null;
          const cont = (atStart: boolean) => `continues to ${currentChrom}:${(atStart ? j.start + 1 : j.end).toLocaleString('en-US')}`;
          let edge: ArcRender['edge'] = null;
          if (lo < PLOT_LEFT && hi > PLOT_LEFT) edge = { side: 'left', y: arcYAtX(geom, PLOT_LEFT), title: cont(!reverse) };
          else if (hi > plotRight && lo < plotRight) edge = { side: 'right', y: arcYAtX(geom, plotRight), title: cont(reverse) };
          const title = `opposite strand (antisense to ${tx?.geneName ?? 'the gene'}): ${approx}${j.count.toLocaleString('en-US')} spliced read${j.count > 1 ? 's' : ''}\n` +
            `${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')} · intron ${formatBp(j.end - j.start)}\n` +
            'a transcript of the other strand (antisense gene, readthrough), or reads of the library\'s wrong strand (a few % in any stranded library)\nclick for every sample and the gene of the other strand';
          arcs.push({ j, key, dragKey, level, color: ANTI_COLOR, dashed: false, unique: false, title, strokeW: Math.min(4.5, 1 + Math.log2(Math.max(1, j.count)) * 0.55),
            geom, label, edge, offset, apexH, text: approx + j.count.toLocaleString('en-US'), deltas: [], labelScale: (labelScales[`${currentChrom}:${key}`] ?? 1) * pillK, labelRange: [visLo, visHi], frame: null, below: true });
        }
      }
      // Colliding pills (lower arcs keep their place): a pill first slides along its own arc, alternately left and
      // right of the midpoint, to the nearest free spot, so it stays on the arc even when enlarged; only when the
      // whole visible arc is taken is it pushed upward (an arc of the opposite strand: downward).
      const placed: { x: number; y: number; w: number; h: number }[] = [];
      for (const a of [...arcs].sort((p, q) => p.level - q.level)) {
        if (!a.label) continue;
        const w = pillWidth(a) * a.labelScale + (a.frame && a.frame.frame !== 'unknown' ? FRAME_GLYPH_R * 2 + 6 : 0);
        const h = LABEL_H * a.labelScale;
        const hits = (x: number, y: number) => placed.some(p => Math.abs(p.x - x) < (p.w + w) / 2 + 4 && Math.abs(p.y - y) < (p.h + h) / 2 + 2);
        if (hits(a.label.x, a.label.y)) {
          const [lo, hi] = a.labelRange, mid = (lo + hi) / 2, step = Math.max(12, w / 2);
          let found = false;
          for (let k = 1; !found && k * step <= (hi - lo) / 2; k++) {
            for (const x of [mid - k * step, mid + k * step]) {
              if (x - w / 2 < lo || x + w / 2 > hi) continue;
              const y = arcYAtX(a.geom, x);
              if (!hits(x, y)) { a.label = { x, y }; found = true; break; }
            }
          }
          for (let iter = 0; !found && iter < 24; iter++) {
            if (!hits(a.label.x, a.label.y)) break;
            a.label.y += (a.below ? 1 : -1) * (h + 3);
          }
        }
        placed.push({ x: a.label.x, y: a.label.y, w, h });
      }
      // Highest point of the track content relative to the baseline (negative): the coverage area itself,
      // every arc apex (dragged arcs included, their apex height carries the drag), read-count pill and edge chevron.
      // An arc reaching past the view counts by its part in view: its apex may be far outside, much higher than what shows.
      const visibleExtreme = (a: typeof arcs[number], down: boolean): number => {
        const lo = Math.max(Math.min(a.geom.x1, a.geom.x2), PLOT_LEFT), hi = Math.min(Math.max(a.geom.x1, a.geom.x2), plotRight);
        const whole = down ? Math.max(a.geom.y1, a.geom.y2) + a.apexH : Math.min(a.geom.y1, a.geom.y2) - a.apexH;
        if (hi <= lo || (lo <= Math.min(a.geom.x1, a.geom.x2) && hi >= Math.max(a.geom.x1, a.geom.x2))) return whole;
        let v = down ? -Infinity : Infinity;
        for (let k = 0; k <= 16; k++) { const y = arcYAtX(a.geom, lo + ((hi - lo) * k) / 16); v = down ? Math.max(v, y) : Math.min(v, y); }
        return v;
      };
      let top = -COVERAGE_H, bottom = 0;
      for (const a of arcs) {
        if (a.below) {
          bottom = Math.max(bottom, visibleExtreme(a, true));
          if (a.label) bottom = Math.max(bottom, a.label.y + (LABEL_H * a.labelScale) / 2);
          if (a.edge) bottom = Math.max(bottom, a.edge.y + 4);
          continue;
        }
        top = Math.min(top, visibleExtreme(a, false));
        if (a.label) top = Math.min(top, a.label.y - (LABEL_H * a.labelScale) / 2);
        if (a.edge) top = Math.min(top, a.edge.y - 4);
      }
      const juncH = labelBandH + strip + Math.max(JUNC_MIN_H, -top - COVERAGE_H + JUNC_PAD);
      const baseline = y + juncH + COVERAGE_H;
      for (const a of arcs) {
        a.geom = arcGeom(a.geom.x1, a.geom.y1 + baseline, a.geom.x2, a.geom.y2 + baseline, a.apexH, a.below);
        if (a.label) a.label.y += baseline;
        if (a.edge) a.edge.y += baseline;
      }
      // DNA: a column's mean depth (copy number), dropouts as ticks; RNA: its highest (an exon's depth when zoomed out)
      const covOpts = dnaTrack ? { stat: 'mean' as const, dips: true } : { stat: 'max' as const, dips: false };
      const paths = buildCoveragePaths(track.coverage, scale, viewStart, viewEnd, baseline, d => baseline + depthToY(d), covOpts);
      const antiPaths = track.anti ? buildCoveragePaths(track.anti.coverage, scale, viewStart, viewEnd, baseline, d => baseline + antiDepth(d), covOpts) : null;
      const mirror = track.anti ? Math.ceil(Math.max(MIRROR_MIN_H, bottom, antiDepth(maxDepthIn(track.anti.coverage, viewStart, viewEnd)))) + MIRROR_PAD : 0;
      // intron retention pills: on the baseline at the middle of the visible part of each intron, above the Min % threshold
      const retention: TrackLayout['retention'] = (dnaTrack ? [] : trackAgg?.retention ?? [])
        .filter(r => r.pct * 100 >= minUsagePct && r.pct > 0 && r.end > viewStart && r.start < viewEnd)
        .map(r => {
          const xa = scale.x(Math.max(r.start, viewStart)), xb = scale.x(Math.min(r.end, viewEnd));
          const deltas = otherGroups.map(o => ({ text: deltaText(r.pct - (o.group!.agg.retention.find(x => x.start === r.start && x.end === r.end)?.pct ?? 0)), color: o.group!.color, name: o.sampleName }));
          const key = `ir:${r.start}-${r.end}`;
          return {
            x: (xa + xb) / 2, y: baseline - LABEL_H / 2 - 3, text: `IR ${pctLabel(r.pct)}`, deltas,
            hint: '\nclick for its summary: HGVS, reading frame, supporting reads',
            onClick: (e: { clientX: number; clientY: number }) => {
              // picking for the phasing panel: the intron's junction, whose use the fragments unspliced through it count against
              if (pairPickingRef.current) { setPairPicked(q => ({ n: (q?.n ?? 0) + 1, chrom: currentChrom, junction: { start: r.start, end: r.end } })); return; }
              const p = svgPoint(e);
              setPopover(prev => (prev?.kind === 'retention' && prev.key === key ? null : { kind: 'retention', key, start: r.start, end: r.end, fromExon: r.fromExon, toExon: r.toExon, x: p.x, y: p.y }));
            },
            title: `${pctLabel(r.pct)} ${r.note}\n${track.group ? 'reads pooled over the group' : track.sampleName} · unspliced through both boundaries, ≥ 6 aligned bases on the exon side and ≥ 10 on the intron side` +
              deltas.map(d => `\nvs ${d.name}: ${d.text} (difference of the two shares, in points)`).join(''),
          };
        });
      if (dnaTrack && track.structural && svHints) {
        const approx = track.sampled ? '≈' : '';
        const minSv = svMinReads(track.sampleId);
        for (const c of showClipMarks ? track.structural.clips : []) {
          if (c.count < minSv || c.pos < viewStart || c.pos > viewEnd) continue;
          retention.push({ x: scale.x(c.pos), y: baseline - LABEL_H / 2 - 3, text: `${c.side === 'left' ? '⇤' : '⇥'} ${approx}${c.count.toLocaleString('en-US')}`, deltas: [], color: SV_COLORS.clip,
            onClick: e => { const pt = svgPoint(e); openClipConsensus(track.sampleId, c.pos, c.side, c.count, pt.x, pt.y); },
            title: `soft-clip cluster: ${approx}${c.count.toLocaleString('en-US')} reads clipped by 20 bases or more ${c.side === 'left' ? 'before' : 'after'} ${currentChrom}:${(c.pos + (c.side === 'left' ? 1 : 0)).toLocaleString('en-US')} (a breakpoint candidate)\nevidence, not a call: open the reads to check it` });
        }
        for (const x of showClipMarks ? track.structural.insertions ?? [] : []) {
          if (x.count < minSv || x.pos < viewStart || x.pos > viewEnd) continue;
          retention.push({ x: scale.x(x.pos), y: baseline - LABEL_H / 2 - 3, text: `ins ${formatBp(x.len)} ${approx}${x.count.toLocaleString('en-US')}`, deltas: [], color: SV_COLORS.insertion,
            title: `insertion: ${approx}${x.count.toLocaleString('en-US')} split reads with about ${formatBp(x.len)} of unaligned sequence between two adjacent parts at ${currentChrom}:${(x.pos + 1).toLocaleString('en-US')}\nevidence, not a call: open the reads to check it` });
        }
        for (const e of showClipMarks ? track.structural.elsewhere : []) {
          if (e.count < minSv || e.pos < viewStart || e.pos > viewEnd) continue;
          retention.push({ x: scale.x(e.pos), y: baseline - LABEL_H / 2 - 3, text: `→ ${e.chrom} ${approx}${e.count.toLocaleString('en-US')}`, deltas: [], color: SV_COLORS.elsewhere,
            title: `${e.kind === 'split' ? 'split alignments' : 'mates'} on ${e.chrom}: ${approx}${e.count.toLocaleString('en-US')} reads ${e.kind === 'split' ? 'at' : 'starting in the 500 bp from'} ${currentChrom}:${(e.pos + 1).toLocaleString('en-US')} (translocation or insertion candidate)\nevidence, not a call: open the reads to check it` });
        }
      }
      const exits: TrackLayout['exits'] = [];
      if (!dnaTrack && !track.gtex && track.structural && svHints) {
        const approx = track.sampled ? '≈' : '';
        // split reads continuing on another chromosome (an interchromosomal fusion partner): a stem leaving by the top
        for (const e of track.structural.elsewhere) {
          if (e.kind !== 'split' || e.count < minJunctionCount || e.pos < viewStart || e.pos > viewEnd) continue;
          const tr = transOf(e);
          const n = `${approx}${e.count.toLocaleString('en-US')}`;
          // leaning away from the exon the junction leaves or enters, as an arc would
          const exonLeft = tr?.here.role ? (tr.here.role === 'donor') === ((tr.here.strand ?? 1) > 0) : true;
          const dir = ((exonLeft ? 1 : -1) * (reverse ? -1 : 1)) as 1 | -1;
          exits.push({ x: scale.x(e.pos), e, key: `trans:${e.chrom}:${e.pos}`, dir,
            label: `${e.chrom}${tr?.partner ? ` · ${tr.partner}` : ''} · ${n}`,
            title: `${tr ? `${tr.label}\n` : ''}${n} split read${e.count === 1 ? '' : 's'} continuing on ${e.chrom}${e.farPos != null ? ` at ${e.chrom}:${(e.farPos + 1).toLocaleString('en-US')}${e.farCount != null && e.farCount < e.count ? ` (${e.farCount} of them there exactly)` : ''}` : ''} from ${currentChrom}:${(e.pos + 1).toLocaleString('en-US')}: an interchromosomal fusion junction?` +
              `${tr?.frame ? `\nreading frame: ${tr.frame.text}` : ''}\nclick for the partners, the reading frame and the fusion cartoon` });
        }
      }
      const methyl = showMethyl && dnaTrack && !track.gtex && !track.group && !!ds.getMethylation ? methylPanelH(methylData[track.sampleId], methylDiffRow) : 0;
      const variants = coverageVariants && dnaTrack && !track.gtex && !track.group && !!ds.getVariantSites
        ? VAR_TRACK_H + ((dnaSites[track.sampleId]?.haplotagged ?? 0) > 0 && trackSites.some(st => st.hap) ? VAR_PHASE_H : 0) : 0;
      // the coverage layer switched off: a DNA track keeps its label band, then its other layers
      const hideCov = !showCoverage && dnaTrack && !track.gtex;
      const covH = hideCov ? 0 : COVERAGE_H, jH = hideCov ? TRACK_LABEL_H : juncH;
      const height = jH + covH + mirror + variants + methyl;
      out.push({ track, idx, color, yOff: y, juncH: jH, covH, yMax, paths, arcs: hideCov ? [] : arcs, height, strip, retention: hideCov ? [] : retention, exits: hideCov ? [] : exits, sites: trackSites, balance, variants, methyl, methylDiff: methyl > 0 && methylDiffRow, mirror, antiPaths });
      y += height + SASHIMI_GAP;
      if (readsBelow) y += readsBelow.height + TRACK_GAP;
    };
    // the panels in their order: an annotation takes its height, a sample its track (and its reads track); the colours
    // stay the samples' own (their place among the samples, not on the page)
    const byKey = new Map(displayTracks.map((t, idx) => [panelKeyOf(t), { t, idx }]));
    for (const k of orderKeys) {
      if (k in annotH) { annotY[k] = y; if (annotH[k]) y += annotH[k] + TRACK_GAP; continue; }
      const e = byKey.get(k);
      if (e) place(e.t, e.idx);
    }
    return { layouts: out, annotY };
  }, [labelBandH, arcK, pillK, orderKeys, annotHKey, transcriptPanelH, seqPanelH, knownPanelH, snpPanelH, altPanelH, comparedTracks, displayTracks, minJunctionCount, viewStart, viewEnd, scale, depthAxis, globalMaxDepth, tx, longRangeOf, longRangeLabel, longRangeEnds, fusionOf, transOf, otherTrackJunctionKeys, junctionOffsets, plotWidth, reverse, currentChrom, readsTracks, altJunctionIndex, junctionContext, usageEvents, minUsagePct, hiddenArcs, labelScales, isDnaTrack, dnaSites, coverageVariants, rnaVariants, showStrands, minVafPct, minIndelBp, longReadMinVafPct, knownSnp, openClipConsensus, dnaSitesLoading, minMapq, svHints, svMinReads, showMethyl, methylTagged, showCoverage, showClipMarks, coverageH]); // eslint-disable-line react-hooks/exhaustive-deps  // ---- autoscale: the coverage height that makes the sample tracks fill the window ----
  const [winH, setWinH] = useState(() => (typeof window === 'undefined' ? 800 : window.innerHeight));
  useEffect(() => {
    if (!coverageAuto) return;
    const on = () => setWinH(window.innerHeight);
    on(); addEventListener('resize', on);
    return () => removeEventListener('resize', on);
  }, [coverageAuto]);
  /** fits in a row without reaching the target (the arcs' band changes with the height): stops after a few */
  const fitTries = useRef(0);
  useEffect(() => { fitTries.current = 0; }, [coverageAuto, winH, layouts.length]);
  useEffect(() => {
    if (!coverageAuto) return;
    const withCov = layouts.filter(L => L.covH > 0);
    if (!withCov.length) return;
    // a pause after the last change (a pan, a zoom, data coming in): the tracks do not breathe while the view moves
    const id = setTimeout(() => {
      const n = withCov.length, avail = winH - Math.max(COVERAGE_AUTO_MARGIN, winH * COVERAGE_AUTO_FREE);
      const used = layouts.reduce((a, L) => a + L.height, 0) + SASHIMI_GAP * (layouts.length - 1);
      // what the tracks take besides their coverage: the arcs' band (it scales with arcK), the label bands, the rest (strips, gaps)
      const band = withCov.reduce((a, L) => a + Math.max(0, L.juncH - labelBandH - L.strip), 0);
      const fixed = used - n * coverageH - band - n * labelBandH, band1 = band / arcK;
      // full arcs and label bands over at least the smallest height set by hand; else the names go inside the tracks,
      // then the arcs shrink with the coverage
      let compact = false, k = 1, h = (avail - fixed - n * TRACK_LABEL_H - band1) / n;
      if (h < COVERAGE_H_MIN) {
        compact = true;
        h = (avail - fixed - band1) / n;
        if (h < COVERAGE_H_MIN) {
          k = Math.min(1, Math.max(0.15, (avail - fixed) / (n * COVERAGE_H_MIN + band1)));
          h = (avail - fixed - band1 * k) / n;
        }
      }
      const nextH = Math.round(Math.min(COVERAGE_H_DEFAULT, Math.max(COVERAGE_AUTO_MIN, h))), nextK = Math.round(k * 100) / 100;
      if (Math.abs(nextH - coverageH) < 2 && Math.abs(nextK - arcK) < 0.02 && compact === compactLabels) { fitTries.current = 0; return; }
      if (fitTries.current++ < 6) { setCoverageH(nextH); setArcK(nextK); setCompactLabels(compact); }
    }, 200);
    return () => clearTimeout(id);
  }, [coverageAuto, layouts, winH, coverageH, arcK, compactLabels, labelBandH]);


  /**
   * Mean methylation difference per CpG island between the first sample with a methylation panel (the primary) and each
   * of the others: computed when their counts change, not per frame (the panels only place the tags).
   */
  const methylDiffCache = useRef<{ keys: unknown[]; out: Map<number, MethylIslandDiff[]> } | null>(null);
  const methylDiffs = useMemo(() => {
    const panels = layouts.filter(L => L.methylDiff).map(L => ({ sid: L.track.sampleId, name: L.track.sampleName, e: methylData[L.track.sampleId] }))
      .filter((x): x is { sid: number; name: string; e: MethylEntry } => !!x.e?.prefix && x.e.chrom === currentChrom);
    if (panels.length < 2) return new Map<number, MethylIslandDiff[]>();
    const keys = panels.flatMap(p => [p.sid, p.e.prefix]);
    const c = methylDiffCache.current;
    if (c && c.keys.length === keys.length && c.keys.every((k, i) => k === keys[i])) return c.out;
    const out = methylIslandDiffs(panels[0], panels.slice(1));
    methylDiffCache.current = { keys, out };
    return out;
  }, [layouts, methylData, currentChrom]);

  const seqY = annotY.seq ?? RULER_H, knownY = annotY.known ?? RULER_H, snpY = annotY.snps ?? RULER_H, clinvarY = annotY.clinvar ?? RULER_H, consY = annotY.cons ?? RULER_H, caddY = annotY.cadd ?? RULER_H, altY = annotY.alt ?? RULER_H;
  /** the middle of the i-th row of the off-screen known variants' arrows: in their track, or at the top of their lane on the protein */
  const knownEdgeMid = (i: number): number => {
    const p = protPanel?.places.get('known');
    return p && knownLayout ? (annotY.prot ?? RULER_H) + p.up - p.upH + (i + 0.5) * KNOWN_ROW_H : knownY + (knownLayout?.edgeMid(i) ?? 0);
  };
  seqBaseAt.current = p => {
    if (!seqPanelH || !seqRows.drawn || !stripRef) return null;
    const top = seqY + seqRows.aaRowH, bottom = top + seqRows.revRowH + seqRows.seqRowH;
    if (p.y < top || p.y > bottom || p.x < PLOT_LEFT || p.x > plotRight) return null;
    const pos = Math.floor(scale.invert(p.x));
    if (Math.abs(scale.x(pos + 1) - scale.x(pos)) < 7 || pos < stripRef.start || pos >= stripRef.start + stripRef.seq.length) return null;   // letters only
    return pos;
  };
  const transcriptYAt = annotY.tx ?? RULER_H;
  // the bottom of the stack: its last sample (in the order drawn) or an annotation panel dragged under the samples
  const lastLayout = layouts.reduce<TrackLayout | null>((m, L) => (!m || L.yOff > m.yOff ? L : m), null);
  const annotBottom = Math.max(RULER_H, ...Object.keys(annotH).map(k => (annotH[k] ? (annotY[k] ?? RULER_H) + annotH[k] + TRACK_GAP : RULER_H)));
  // no sample yet: a line under the annotations for the hint that says so
  const lastTrackBottom = Math.max(annotBottom + (tracks.length ? 0 : 22), lastLayout ? lastLayout.yOff + lastLayout.height + TRACK_GAP : RULER_H);
  /** Each reads track sits right under the coverage track of its sample. */
  /** the transform that places a reads layer built on `from` (in motion) on the view */
  const readsShift = (from: Scale) => {
    const b = scale.vToPx(from.pxToV(0)), k = scale.vToPx(from.pxToV(1)) - b;
    return Math.abs(k - 1) < 1e-6 ? `translate(${b},0)` : `translate(${b},0) scale(${k},1)`;
  };
  const readsPlacements = [...readsTracks].map(([sid, rt]) => {
    const L = layouts.find(l => l.track.sampleId === sid);
    return { sid, rt, y: L ? L.yOff + L.height + TRACK_GAP : lastTrackBottom };
  });
  // A reads track may sit under the last coverage track, so it can extend the stack
  const tracksBottom = readsPlacements.reduce((m, p) => Math.max(m, p.y + p.rt.height + TRACK_GAP), lastTrackBottom);

  /** Each panel shown, in its order, with its extent (a sample with its reads track): what the grips move. */
  const panelSpans = orderKeys.map(k => {
    if (k in annotH) return annotH[k] ? { key: k, top: annotY[k], bottom: annotY[k] + annotH[k], name: ANNOT_NAMES[k] ?? (k.startsWith('ann:') ? `the track of ${k.slice(4)}` : k.startsWith('sig:') ? (() => { const f = signalFiles.find(x => `sig:${x.file}` === k); return `the ${f && isSigSample(f) ? 'sample' : 'signal'} ${f?.track.name || k.slice(4)}`; })() : k.startsWith('vcf:') ? `the variants of ${vcfKeyParts(k).sample || vcfKeyParts(k).file}` : k) } : null;
    const L = layouts.find(l => panelKeyOf(l.track) === k);
    if (!L) return null;
    const rt = readsPlacements.find(p => p.sid === L.track.sampleId);
    return { key: k, top: L.yOff, bottom: rt ? rt.y + rt.rt.height : L.yOff + L.height, name: L.track.sampleName };
  }).filter((x): x is { key: string; top: number; bottom: number; name: string } => !!x);
  const panelSpansRef = useRef(panelSpans);
  panelSpansRef.current = panelSpans;
  const orderKeysRef = useRef(orderKeys);
  orderKeysRef.current = orderKeys;
  /** Where a panel dragged to `y` lands: after the last other panel whose middle is above `y` (null: before them all). */
  const dropAfter = (key: string, y: number) => {
    let after: string | null = null;
    for (const sp of panelSpansRef.current) if (sp.key !== key && (sp.top + sp.bottom) / 2 < y) after = sp.key;
    return after;
  };
  /** a variant track (ClinVar, a VCF track) dragged to y over the middle of the protein track (its upper and lower
   * fifths: above or below it, as any track) */
  const dropsOnProtein = (key: string, y: number) => {
    if (key !== 'clinvar' && key !== 'known' && !key.startsWith('vcf:')) return false;
    const p = panelSpansRef.current.find(sp => sp.key === 'prot'), m = p ? (p.bottom - p.top) * 0.2 : 0;
    return !!p && y >= p.top + m && y <= p.bottom - m;
  };
  const startPanelMove = (key: string, e: React.MouseEvent) => {
    e.stopPropagation(); e.preventDefault();
    const x0 = e.clientX, y0 = e.clientY;
    let moved = false;
    const move = (ev: MouseEvent) => {
      if (!moved && Math.hypot(ev.clientX - x0, ev.clientY - y0) < 4) return;
      moved = true;
      setPanelDrag({ key, y: svgPoint(ev).y });
    };
    const up = (ev: MouseEvent) => {
      window.removeEventListener('mousemove', move); window.removeEventListener('mouseup', up);
      setPanelDrag(null);
      // a click without a drag: the track's menu
      if (!moved) { setTrackMenu(m => (m?.key === key ? null : { key, x: ev.clientX, y: ev.clientY })); return; }
      // a variant track dropped on the protein track: drawn onto the protein
      if (dropsOnProtein(key, svgPoint(ev).y)) { setOnProtein(key, true); return; }
      // all transcripts stay under the gene model
      if (key === 'alt') return;
      const after = dropAfter(key, svgPoint(ev).y);
      const order = orderKeysRef.current.filter(k => k !== key);
      const first = panelSpansRef.current.find(sp => sp.key !== key)?.key;
      const at = after != null ? order.indexOf(after) + 1 : first != null ? order.indexOf(first) : 0;
      order.splice(Math.max(0, at), 0, key);
      if (order.join('\n') !== orderKeysRef.current.join('\n')) setPanelOrder(order);
    };
    window.addEventListener('mousemove', move); window.addEventListener('mouseup', up);
  };
  /** A bracket in the margin joining the conditions of each analysis shown, in the analysis's colour. */
  const renderLinkBrackets = () => links.map(l => {
    const spans = l.sampleIds.map(id => panelSpans.find(sp => sp.key === `s:${id}`)).filter((x): x is NonNullable<typeof x> => !!x);
    if (spans.length < 2) return null;
    const top = Math.min(...spans.map(sp => sp.top)) + 22, bottom = Math.max(...spans.map(sp => sp.bottom)) - 4, c = colorOfSample(l.sampleIds[0]);
    return (
      <g key={`link-${l.sampleIds.join('-')}`} data-link-bracket={l.sampleIds.join(',')} pointerEvents="none">
        <path d={`M24 ${top}h-4V${bottom}h4`} fill="none" stroke={c} strokeWidth={2} strokeLinecap="round" strokeLinejoin="round" />
        {spans.slice(1).map(sp => <path key={sp.key} d={`M20 ${sp.top + 6}h4`} stroke={c} strokeWidth={2} strokeLinecap="round" />)}
      </g>
    );
  });
  /** A grip at the left of every panel, and while one is dragged, the line where it would land. Never exported. */
  const renderPanelGrips = () => (
    <g data-export="skip">
      {panelSpans.map(sp => {
        const dragged = panelDrag?.key === sp.key;
        return (
          <g key={`grip-${sp.key}`} style={{ cursor: panelDrag ? 'grabbing' : 'pointer' }} onMouseDown={e => startPanelMove(sp.key, e)} data-grip={sp.key} data-top={Math.round(sp.top)} data-bottom={Math.round(sp.bottom)}
            onMouseEnter={() => setGripHover(sp.key)} onMouseLeave={() => setGripHover(h => (h === sp.key ? null : h))}
            onDoubleClick={e => { e.stopPropagation(); setPanelOrder([]); }}>
            <title>{`${sp.name[0].toUpperCase()}${sp.name.slice(1)}: click for its menu (settings, move, hide); drag to move it up or down`}</title>
            {(gripHover === sp.key || trackMenu?.key === sp.key) && !panelDrag && (
              <rect x={15} y={sp.top} width={PLOT_LEFT + plotWidth - 15} height={Math.max(0, sp.bottom - sp.top)} rx={4} fill={withAlpha(INK.select, 0.05)} stroke={withAlpha(INK.select, 0.45)} strokeWidth={1} pointerEvents="none" />
            )}
            <rect x={1} y={sp.top + 1} width={13} height={18} rx={3} fill={dragged ? withAlpha(INK.select, 0.25) : INK.bg} stroke={withAlpha(INK.select, dragged ? 0.9 : 0.35)} strokeWidth={0.8} />
            {[0, 1, 2].map(r => [0, 1].map(c => <circle key={`${r}${c}`} cx={5.5 + c * 4} cy={sp.top + 5.5 + r * 4.5} r={1.1} fill={INK.select} opacity={0.8} />))}
          </g>
        );
      })}
      {panelDrag && (() => {
        const sp = panelSpans.find(x => x.key === panelDrag.key);
        if (!sp) return null;
        const prot = panelSpans.find(x => x.key === 'prot');
        if (prot && dropsOnProtein(panelDrag.key, panelDrag.y)) return (
          <g pointerEvents="none" data-prot-drop>
            <rect x={0} y={sp.top} width={PLOT_LEFT + plotWidth} height={Math.max(0, sp.bottom - sp.top)} fill={withAlpha(INK.select, 0.06)} />
            <rect x={PLOT_LEFT} y={prot.top} width={plotWidth} height={prot.bottom - prot.top} rx={5} fill={withAlpha(INK.select, 0.08)} stroke={INK.select} strokeWidth={2} strokeDasharray="6 4" />
            <rect x={PLOT_LEFT + 6} y={prot.bottom - 20} width={sp.name.length * 5.6 + 110} height={16} rx={3} fill={INK.select} />
            <text x={PLOT_LEFT + 12} y={prot.bottom - 9} fill="#fff" fontSize={10} fontWeight={600}>{`draw ${sp.name} on the protein`}</text>
          </g>
        );
        if (panelDrag.key === 'alt') return null;
        const after = dropAfter(panelDrag.key, panelDrag.y);
        const others = panelSpans.filter(x => x.key !== panelDrag.key);
        const at = after != null ? others.find(x => x.key === after)!.bottom + TRACK_GAP / 2 : (others[0]?.top ?? sp.top) - TRACK_GAP / 2;
        return (
          <g pointerEvents="none">
            <rect x={0} y={sp.top} width={PLOT_LEFT + plotWidth} height={Math.max(0, sp.bottom - sp.top)} fill={withAlpha(INK.select, 0.06)} />
            <line x1={0} y1={at} x2={PLOT_LEFT + plotWidth} y2={at} stroke={INK.select} strokeWidth={2.5} />
            <rect x={PLOT_LEFT + 6} y={at - 9} width={sp.name.length * 5.6 + 70} height={16} rx={3} fill={INK.select} />
            <text x={PLOT_LEFT + 12} y={at + 3} fill="#fff" fontSize={10} fontWeight={600}>{`move ${sp.name} here`}</text>
          </g>
        );
      })()}
    </g>
  );


  /** Legend items (local y), laid out left to right and wrapped into rows that fit the plot width. */
  const legendItems = (() => {
    const y = 14;
    const items: { w: number; el: JSX.Element }[] = [];
    const primaryColor = comparedTracks[0] && !comparedTracks[0].group && !comparedTracks[0].gtex ? colorOfSample(comparedTracks[0].sampleId) : comparedTracks[0]?.group?.color ?? TRACK_COLORS[0];
    const line = (color: string, dashed: boolean, label: string, key: string) => items.push({
      w: label.length * 5.6 + 40,
      el: (
        <g key={key}>
          <line x1={0} y1={y} x2={22} y2={y} stroke={color} strokeWidth={2} strokeDasharray={dashed ? '5 3.5' : undefined} strokeLinecap="round" />
          <text x={28} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{label}</text>
        </g>
      ),
    });
    if (anyRna) line(primaryColor, false, 'canonical junction (consecutive exons)', 'l1');
    if (anyRna) line(primaryColor, true, 'non-canonical (exon skipping, novel site)', 'l2');
    if (anyRna && layouts.some(L => L.arcs.some(a => a.fusion))) line(LONG_RANGE_COLOR, false, 'fusion junction: split or clipped reads placed across genes (inversion, duplication-type, or joining two genes)', 'l2d');
    if (anyRna && layouts.some(L => L.arcs.some(a => a.longRange))) line(LONG_RANGE_COLOR, true, 'long-range junction: leaves the gene (read-through or fusion?), shown from Min reads', 'l2c');
    if (anyRna && layouts.some(L => L.exits.length)) {
      const label = 'fusion junction with another chromosome: split reads leaving here (partner · reads); click for the frame and the cartoon';
      items.push({
        w: 30 + label.length * 5.3 + 14, el: (
          <g key="ltrans">
            <path d={`M2,${y + 6} C2,${y} 10,${y - 2} 12,${y - 6}`} fill="none" stroke={LONG_RANGE_COLOR} strokeWidth={1.8} strokeLinecap="round" />
            <path d={`M9,${y - 4} L12,${y - 7} L15,${y - 4}`} fill="none" stroke={LONG_RANGE_COLOR} strokeWidth={1.3} strokeLinecap="round" />
            <text x={28} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{label}</text>
          </g>
        ),
      });
    }
    if (anyRna && showUsage) line(PSEUDO_EXON_COLOR, true, `pseudo-exon (alt 3′ in + alt 5′ out, ≤ ${PSEUDO_EXON_MAX_BP} bp, paired)`, 'l2b');
    if (anyRna && showUsage && includeRetention) items.push({
      w: 38 + 'intron retention: unspliced reads through both boundaries, share of the intron\'s reads'.length * 5.3 + 14, el: (
        <g key="lir">
          <rect x={0} y={y - 6.5} width={32} height={13} rx={6.5} fill={INK.bg} stroke={RETENTION_COLOR} strokeWidth={1} />
          <text x={16} y={y + 3} textAnchor="middle" fill={RETENTION_COLOR} fontSize={8.5} fontWeight={700}>IR %</text>
          <text x={38} y={y + 3.5} fill={INK.muted} fontSize={9.5}>intron retention: unspliced reads through both boundaries, share of the intron's reads</text>
        </g>
      ),
    });
    if (anyRna) items.push({
      w: 150, el: (
        <g key="lf">
          {renderFrameGlyph(FRAME_GLYPH_R, y, { frame: 'in', delta: 0, cdsBases: 0, text: '' }, 'lf1')}
          <text x={FRAME_GLYPH_R * 2 + 4} y={y + 3.5} fill={INK.muted} fontSize={9.5}>in frame</text>
          {renderFrameGlyph(FRAME_GLYPH_R * 2 + 58, y, { frame: 'out', delta: 0, cdsBases: 0, text: '' }, 'lf2')}
          <text x={FRAME_GLYPH_R * 3 + 62} y={y + 3.5} fill={INK.muted} fontSize={9.5}>frameshift</text>
        </g>
      ),
    });
    if (neighbourRows.length && (tx || !mergedFile)) {   // no model and a file's track in the gene row: the window's genes are not drawn
      const g = (color: string, label: string, key: string) => items.push({
        w: label.length * 5.6 + 40,
        el: (
          <g key={key}>
            <line x1={0} y1={y} x2={22} y2={y} stroke={color} strokeWidth={1.2} />
            <rect x={4} y={y - 5} width={6} height={10} fill={color} rx={1} />
            <rect x={14} y={y - 5} width={5} height={10} fill={color} rx={1} />
            <text x={28} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{label}</text>
          </g>
        ),
      });
      if (!tx) g(SAME_SENSE_COLOR, 'gene (arrows: its direction)', 'ln0');
      else {
        g(SAME_SENSE_COLOR, 'neighbouring gene, same strand', 'ln1');
        g(ANTISENSE_COLOR, 'neighbouring gene, antisense', 'ln2');
      }
    }
    if (anyDna && svHints) {
      line(SV_COLORS.deletion, false, 'deletion ≥ 50 bp in CIGARs', 'lsv1');
      line(SV_COLORS.deletion, true, 'deletion also in split or clipped reads (nearby breakpoints merged)', 'lsv2');
      line(SV_COLORS.duplication, true, 'split reads, duplication-type', 'lsv2b');
      line(SV_COLORS.inversion, true, 'split reads, inversion', 'lsv2c');
      line(PAIR_CLASS_LINE.duplication, true, 'discordant pairs ← → (duplication-type)', 'lsv3');
      line(PAIR_CLASS_LINE.deletion, true, 'discordant pairs → ← far apart (deletion-type)', 'lsv3b');
      line(PAIR_CLASS_LINE.inversion, true, 'discordant pairs on one strand (inversion-type)', 'lsv3c');
      if (showClipMarks) {
        items.push({
          w: 250, el: (
            <g key="lsv6">
              <rect x={0} y={y - 6.5} width={52} height={13} rx={6.5} fill={INK.bg} stroke={SV_COLORS.insertion} strokeWidth={1} />
              <text x={26} y={y + 3} textAnchor="middle" fill={SV_COLORS.insertion} fontSize={8.5} fontWeight={700}>ins 1 kb n</text>
              <text x={58} y={y + 3.5} fill={INK.muted} fontSize={9.5}>insertion between two parts of a read</text>
            </g>
          ),
        });
        items.push({
          w: 290, el: (
            <g key="lsv4">
              <rect x={0} y={y - 6.5} width={30} height={13} rx={6.5} fill={INK.bg} stroke={SV_COLORS.clip} strokeWidth={1} />
              <text x={15} y={y + 3} textAnchor="middle" fill={SV_COLORS.clip} fontSize={8.5} fontWeight={700}>⇥ n</text>
              <text x={36} y={y + 3.5} fill={INK.muted} fontSize={9.5}>soft-clip cluster (≥ 3 reads clipped ≥ 20 bases)</text>
            </g>
          ),
        });
      }
      if (showClipMarks) {
        items.push({
          w: 300, el: (
            <g key="lsv5">
              <rect x={0} y={y - 6.5} width={40} height={13} rx={6.5} fill={INK.bg} stroke={SV_COLORS.elsewhere} strokeWidth={1} />
              <text x={20} y={y + 3} textAnchor="middle" fill={SV_COLORS.elsewhere} fontSize={8.5} fontWeight={700}>→ chr</text>
              <text x={46} y={y + 3.5} fill={INK.muted} fontSize={9.5}>mate or split alignment on another chromosome</text>
            </g>
          ),
        });
      }
    }
    if (anyDna && coverageVariants) {
      items.push({
        w: 176, el: (
          <g key="lvar1">
            <rect x={0} y={y - 7} width={5} height={14} fill="#8796a8" opacity={0.3} /><rect x={0} y={y - 1} width={5} height={8} fill={BASE_COLORS.T} />
            <text x={9} y={y + 3.5} fill={INK.muted} fontSize={9.5}>variant: bar = allele fraction</text>
          </g>
        ),
      });
      items.push({
        w: 20 + 'quality: BQ or homopolymer · MQ · strand · read end'.length * 5.4 + 14, el: (
          <g key="lvar2">
            {[0, 1, 2, 3].map(i => <rect key={i} x={i * 4} y={y - 3.5} width={3} height={7} fill={Q_COLORS.good} />)}
            <text x={20} y={y + 3.5} fill={INK.muted} fontSize={9.5}>quality: BQ or homopolymer · MQ · strand · read end</text>
          </g>
        ),
      });
      if (layouts.some(L => L.variants > VAR_TRACK_H)) {
        const txt = 'haplotags: H1 · H2, one hue per phase set · ⫽ sets not linked';
        items.push({
          w: 34 + txt.length * 5.4, el: (
            <g key="lphase">
              <rect x={0} y={y - 5} width={11} height={3} rx={1.5} fill={PS_TONES[0].hp[0]} /><rect x={0} y={y + 2} width={11} height={3} rx={1.5} fill={PS_TONES[0].hp[1]} />
              <rect x={11} y={y - 5} width={11} height={3} rx={1.5} fill={PS_TONES[1].hp[0]} /><rect x={11} y={y + 2} width={11} height={3} rx={1.5} fill={PS_TONES[1].hp[1]} />
              <circle cx={7} cy={y - 3.5} r={3} fill={INK.bg} stroke={BASE_COLORS.G} strokeWidth={1.5} /><circle cx={16} cy={y + 3.5} r={3} fill={INK.bg} stroke={BASE_COLORS.A} strokeWidth={1.5} />
              <text x={28} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{txt}</text>
            </g>
          ),
        });
      }
      items.push({
        w: 196, el: (
          <g key="lvar3">
            {(['good', 'warn', 'bad', 'na'] as QLevel[]).map((lv, i) => (
              <g key={lv} transform={`translate(${i * 48}, 0)`}>
                <rect x={0} y={y - 3.5} width={3} height={7} fill={Q_COLORS[lv]} />
                <text x={6} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{lv === 'good' ? 'pass' : lv === 'warn' ? 'check' : lv === 'bad' ? 'flag' : 'n.a.'}</text>
              </g>
            ))}
          </g>
        ),
      });
    }
    if (anyDna && showMethyl) {
      items.push({
        w: 92 + 'CpG 5mC 0 → 100 % (pale: < 3 calls)'.length * 5.4 + 16, el: (
          <g key="lme1">
            {METHYL_COLORS.map((c, i) => <rect key={c} x={i * 8} y={y - 5} width={8} height={10} fill={c} />)}
            <text x={94} y={y + 3.5} fill={INK.muted} fontSize={9.5}>CpG 5mC 0 → 100 % (pale: &lt; {METHYL_MIN_CALLS} calls)</text>
          </g>
        ),
      });
      items.push({
        w: 268, el: (
          <g key="lme2">
            <rect x={0} y={y - 6} width={4} height={6} fill={PS_TONES[0].ink} /><rect x={5} y={y - 3} width={4} height={3} fill={PS_TONES[0].ink} /><rect x={10} y={y} width={4} height={5} fill={PS_TONES[0].hp[0]} />
            <line x1={0} y1={y} x2={16} y2={y} stroke={INK.gridStrong} strokeWidth={0.6} />
            <text x={21} y={y + 3.5} fill={INK.muted} fontSize={9.5}>Δ HP1 − HP2</text>
            <rect x={88} y={y - 6} width={26} height={12} rx={2} fill={METHYL_ASM_COLOR} fillOpacity={0.07} stroke={METHYL_ASM_COLOR} strokeDasharray="3 2" />
            <text x={119} y={y + 3.5} fill={INK.muted} fontSize={9.5}>allele-specific methylation</text>
          </g>
        ),
      });
      if (layouts.some(L => L.methylDiff)) items.push({
        w: 290, el: (
          <g key="lme4">
            <rect x={0} y={y - 5.5} width={34} height={11} rx={5.5} fill={METHYL_COLORS[0]} stroke={METHYL_COLORS[0]} />
            <text x={17} y={y + 3} textAnchor="middle" fill="#fff" fontSize={8} fontWeight={700}>−26 %</text>
            <text x={40} y={y + 3.5} fill={INK.muted} fontSize={9.5}>CpG-island mean 5mC, primary vs other samples</text>
          </g>
        ),
      });
      items.push({
        w: 92, el: (
          <g key="lme3">
            <rect x={0} y={y - 1.5} width={16} height={3} rx={1} fill="#16a34a" opacity={0.55} />
            <text x={21} y={y + 3.5} fill={INK.muted} fontSize={9.5}>CpG island</text>
          </g>
        ),
      });
    }
    if (anyRna && rnaOthers.length > 0) line(UNIQUE_COLOR, false, primaryOwn.size > 1 ? `only in the analysis of ${tracks.find(t => t.sampleId === linkOf(comparedTracks[0].sampleId)?.sampleIds[0])?.sampleName ?? comparedTracks[0].sampleName} (${primaryOwn.size} conditions)` : `only in ${comparedTracks[0].sampleName}`, 'l3');
    if (layouts.some(L => L.antiPaths)) items.push({
      w: 300, el: (
        <g key="lanti">
          <line x1={0} y1={y - 3} x2={16} y2={y - 3} stroke={INK.gridStrong} strokeWidth={1} />
          <path d={`M0,${y - 3} L4,${y + 4} L12,${y + 4} L16,${y - 3} z`} fill={withAlpha(ANTI_COLOR, 0.3)} stroke={ANTI_COLOR} strokeWidth={0.8} />
          <text x={21} y={y + 3.5} fill={INK.muted} fontSize={9.5}>opposite strand, mirrored (coverage, arcs, reads)</text>
        </g>
      ),
    });
    items.push({
      w: 60, el: (
        <g key="l4">
          <rect x={0} y={y - 6} width={14} height={12} fill={dnaOnly ? SAME_SENSE_COLOR : INK.exon} rx={1.5} />
          <text x={19} y={y + 3.5} fill={INK.muted} fontSize={9.5}>CDS</text>
        </g>
      ),
    });
    items.push({
      w: 60, el: (
        <g key="l5">
          <rect x={0} y={y - 3} width={14} height={6} fill={dnaOnly ? SAME_SENSE_COLOR : INK.utr} rx={1.5} />
          <text x={19} y={y + 3.5} fill={INK.muted} fontSize={9.5}>UTR</text>
        </g>
      ),
    });
    if (tx && !dnaOnly && exonPhases(tx).some(p => !p.symmetric && !p.hasStart && !p.hasStop)) {
      items.push({
        w: 236, el: (
          <g key="l5b">
            <title>Sign above a coding exon whose coding length is not a multiple of three: skipping it alone shifts the reading frame. Exons holding the start or the stop codon carry no sign. Click an exon for its coding length and codon phases.</title>
            <circle cx={7} cy={y} r={4} fill={FRAME_OUT_COLOR} stroke="#ffffff" strokeWidth={1} />
            <rect x={7 - 4 * 0.62} y={y - 1} width={4 * 1.24} height={2} rx={1} fill="#ffffff" />
            <text x={16} y={y + 3.5} fill={INK.muted} fontSize={9.5}>exon whose skipping shifts the frame</text>
          </g>
        ),
      });
    }
    if (showReads && showClipped && anyClips) {
      items.push({
        w: 330, el: (
          <g key="lclip">
            {(['A', 'C', 'G', 'T'] as const).map((b, i) => <rect key={b} x={i * 7} y={y - 5} width={6} height={10} fill={BASE_COLORS[b]} opacity={i < 2 ? 0.95 : 0.28} rx={0.5} />)}
            <text x={32} y={y + 3.5} fill={INK.muted} fontSize={9.5}>clipped bases (dim: same as the reference)</text>
            <rect x={228} y={y - 4} width={14} height={8} fill={HARD_CLIP_FILL} opacity={0.25} stroke="#5b6b7e" strokeWidth={0.8} strokeDasharray="2 2" rx={1} />
            <text x={246} y={y + 3.5} fill={INK.muted} fontSize={9.5}>hard clip</text>
            <line x1={296} y1={y} x2={312} y2={y} stroke={SPLIT_LINK_COLOR} strokeWidth={1.2} strokeDasharray="4 2" />
            <text x={315} y={y + 3.5} fill={INK.muted} fontSize={9.5}>split</text>
          </g>
        ),
      });
    }
    if (showReads && anyPairs && showPairs) {
      items.push({
        w: 360, el: (
          <g key="lpair">
            <rect x={0} y={y - 4} width={10} height={8} fill={READ_FILL} /><line x1={10} y1={y} x2={24} y2={y} stroke={PAIR_LINK_COLOR} strokeWidth={1} /><rect x={24} y={y - 4} width={10} height={8} fill={READ_FILL} />
            <text x={38} y={y + 3.5} fill={INK.muted} fontSize={9.5}>mates joined</text>
            {(['duplication', 'deletion', 'inversion', 'other'] as const).map((c, i) => (
              <rect key={c} x={104 + i * 11} y={y - 4} width={10} height={8} fill={PAIR_CLASS_FILL[c]}><title>{PAIR_CLASS_LABEL[c]}</title></rect>
            ))}
            <text x={150} y={y + 3.5} fill={INK.muted} fontSize={9.5}>discordant: ← → dup · → ← del · inv · other</text>
          </g>
        ),
      });
    }
    if (showReads && !collapseReads && readsColor === 'none' && readsGroup !== 'none' && (anyHaplotagged || readsGroup === 'phase')) {
      const txt = readsGroup === 'phase' ? 'reads: one hue per phase block · H1 darker, H2 lighter' : 'reads: one hue per phase set (PS) · HP 1 darker, HP 2 lighter';
      items.push({
        w: 44 + txt.length * 5.4, el: (
          <g key="lps">
            {PS_TONES.slice(0, 3).map((t, i) => <g key={i}><rect x={i * 12} y={y - 5} width={10} height={4} rx={1} fill={t.hp[0]} /><rect x={i * 12} y={y + 1} width={10} height={4} rx={1} fill={t.hp[1]} /></g>)}
            <text x={40} y={y + 3.5} fill={INK.muted} fontSize={9.5}>{txt}</text>
          </g>
        ),
      });
    }
    if (showReads && !collapseReads && readsColor !== 'none') items.push({
      w: 200, el: (
        <g key="lstrand">
          <path d={`M0,${y - 4} H10 L14,${y} L10,${y + 4} H0 Z`} fill={READ_FWD_FILL} />
          <text x={18} y={y + 3.5} fill={INK.muted} fontSize={9.5}>forward</text>
          <path d={`M74,${y - 4} H64 L60,${y} L64,${y + 4} H74 Z`} fill={READ_REV_FILL} />
          <text x={78} y={y + 3.5} fill={INK.muted} fontSize={9.5}>reverse{readsColor === 'first' ? ' (read 1 of the pair)' : ''}</text>
        </g>
      ),
    });
    if (showReads) {
      items.push({
        w: 118, el: (
          <g key="l7">
            {(['A', 'C', 'G', 'T'] as const).map((b, i) => (
              <g key={b}>
                <rect x={i * 14} y={y - 6} width={12} height={12} fill={BASE_COLORS[b]} rx={1.5} />
                <text x={i * 14 + 6} y={y + 3.5} textAnchor="middle" fill="#fff" fontSize={8.5} fontWeight={700}>{b}</text>
              </g>
            ))}
            <text x={60} y={y + 3.5} fill={INK.muted} fontSize={9.5}>mismatch</text>
          </g>
        ),
      });
      items.push({
        w: 76, el: (
          <g key="l8">
            <rect x={0} y={y - 5} width={2} height={10} fill={INSERTION_COLOR} />
            <rect x={-1.5} y={y - 5} width={5} height={1.5} fill={INSERTION_COLOR} />
            <rect x={-1.5} y={y + 3.5} width={5} height={1.5} fill={INSERTION_COLOR} />
            <text x={8} y={y + 3.5} fill={INK.muted} fontSize={9.5}>insertion</text>
          </g>
        ),
      });
      items.push({
        w: 72, el: (
          <g key="l9">
            <line x1={0} y1={y} x2={14} y2={y} stroke="#111827" strokeWidth={2} />
            <text x={19} y={y + 3.5} fill={INK.muted} fontSize={9.5}>deletion</text>
          </g>
        ),
      });
      items.push({
        w: 90, el: (
          <g key="l10">
            <path d={starPath(6, y, 6.5)} fill={STAR_COLOR} stroke="#92400e" strokeWidth={0.8} />
            <text x={16} y={y + 3.5} fill={INK.muted} fontSize={9.5}>variant site</text>
          </g>
        ),
      });
    }
    if (showSnps) {
      items.push({
        w: 246, el: (
          <g key="l11">
            <line x1={6} y1={y + 6} x2={6} y2={y - 4} stroke={SNP_SNV_COLOR} strokeWidth={1} /><circle cx={6} cy={y - 4} r={2.6} fill={SNP_SNV_COLOR} />
            <line x1={22} y1={y + 6} x2={22} y2={y - 4} stroke={SNP_INDEL_COLOR} strokeWidth={1} /><rect x={19} y={y - 6.5} width={6} height={5} rx={1} fill={SNP_INDEL_COLOR} />
            <text x={31} y={y + 3.5} fill={INK.muted} fontSize={9.5}>common SNV / indel (height ∝ AF)</text>
          </g>
        ),
      });
      if (showReads) items.push({
        w: 118, el: (
          <g key="l12">
            <circle cx={7} cy={y} r={8} fill="none" stroke={SNP_KNOWN_RING} strokeWidth={1.4} />
            <path d={starPath(7, y, 5.5)} fill={STAR_COLOR} stroke="#92400e" strokeWidth={0.7} />
            <text x={20} y={y + 3.5} fill={INK.muted} fontSize={9.5}>known common SNP</text>
          </g>
        ),
      });
    }
    if (knownPanelH > 0) {
      items.push({
        w: 'known variant of the sample: SNV / indel, CNV / SV band'.length * 5.6 + 48, el: (
          <g key="l13">
            <path d={`M6,${y - 5} L11,${y} L6,${y + 5} L1,${y} Z`} fill={KNOWN_VARIANT_COLORS.snv} />
            <rect x={17} y={y - 4} width={16} height={8} rx={1.5} fill={KNOWN_VARIANT_COLORS.del} opacity={0.55} stroke={KNOWN_VARIANT_COLORS.del} strokeWidth={0.8} />
            <text x={39} y={y + 3.5} fill={INK.muted} fontSize={9.5}>known variant of the sample: SNV / indel, CNV / SV band</text>
          </g>
        ),
      });
    }
    items.push({
      w: 0, el: <text key="l6" x={0} y={y + 3.5} fill={INK.faint} fontSize={9}>{!anyRna ? 'genomic DNA: depth and reads, no splicing arcs' : viewMode === 'groups' ? `arc width ∝ usage · label = % of the reads competing at the intron, 100 % per intron (reads pooled over the group)${groups.length > 1 ? ' · coloured value = difference with the group of that colour, in points' : ''}` : showUsage ? 'arc width ∝ usage · label = % of the reads competing at the intron, 100 % per intron (sample reads)' : 'arc width ∝ log₂ reads · label = spliced reads'}</text>,
    });
    return items;
  })();
  const legendPlaced = (() => {
    let x = PLOT_LEFT, row = 0;
    const out: { it: { w: number; el: JSX.Element }; x: number; row: number }[] = [];
    for (const it of legendItems) {
      if (x + it.w > PLOT_LEFT + plotWidth && x > PLOT_LEFT) { x = PLOT_LEFT; row++; }
      out.push({ it, x, row });
      x += it.w;
    }
    return { placed: out, rows: row + 1 };
  })();
  const legendH = compact ? 0 : legendPlaced.rows * LEGEND_ROW_H + 8;
  const renderLegend = (yOff: number) => (
    <g fontFamily={FONT}>
      {legendPlaced.placed.map(({ it, x, row }) => <g key={it.el.key} transform={`translate(${x}, ${yOff + row * LEGEND_ROW_H})`}>{it.el}</g>)}
    </g>
  );

  const legendY = tracksBottom;
  const totalHeight = legendY + legendH;

  // ======================== Render helpers ========================

  const renderRuler = () => {
    const baseY = RULER_H - 1;
    const items: JSX.Element[] = [];
    const labelY = baseY - 10;
    /** the labelled ticks, 1-based: the other build's line labels the same ones */
    const labelled: { x: number; pos: number }[] = [];
    const tick = (x: number, label: string | null, key: string, anchor: 'middle' | 'start' | 'end' = 'middle', pos?: number) => {
      if (label && pos != null) labelled.push({ x, pos });
      return (
        <g key={key}>
          <line x1={x} y1={baseY - 6} x2={x} y2={baseY} stroke={INK.gridStrong} strokeWidth={1} />
          {label && <text x={x} y={labelY} textAnchor={anchor} fill={INK.muted} fontSize={9.5}>{label}</text>}
        </g>
      );
    };
    if (axis.kind === 'linear') {
      for (const t of niceTicks(viewStart + 1, viewEnd, Math.max(3, Math.floor(plotWidth / 130)))) {
        items.push(tick(scale.x(t - 0.5), t.toLocaleString('en-US'), `t${t}`, 'middle', t));
      }
    } else if (tx) {
      // Exon boundaries carry the coordinates; introns get a broken-axis mark, or a pointer at the exon join once removed.
      let lastLabelX = -Infinity;
      const bounds: { pos: number; label: number }[] = [];
      for (const ex of tx.exons) bounds.push({ pos: ex.start, label: ex.start + 1 }, { pos: ex.end, label: ex.end });
      bounds.sort((a, b) => scale.x(a.pos) - scale.x(b.pos));
      for (const b of bounds) {
        const x = scale.x(b.pos);
        if (x < PLOT_LEFT || x > plotRight) continue;
        const show = Math.abs(x - lastLabelX) >= 68;
        if (show) lastLabelX = x;
        items.push(tick(x, show ? b.label.toLocaleString('en-US') : null, `b${b.pos}`, 'middle', b.label));
      }
      for (const intron of intronsOf(tx)) {
        const mx = scale.x((intron.start + intron.end) / 2);
        if (mx < PLOT_LEFT + 6 || mx > plotRight - 6) continue;
        if (noIntrons) {
          const [l, g] = [tx.exons.find(e => e.end === intron.start)!.rank, tx.exons.find(e => e.start === intron.end)!.rank].sort((a, b) => a - b);
          items.push(
            <path key={`join${intron.start}`} d={`M${mx - 4},${baseY - 6}h8l-4,6.5z`} fill={INK.select} data-exon-join={l}>
              <title>{`Junction of exons ${l} and ${g} · intron removed: ${currentChrom}:${(intron.start + 1).toLocaleString('en-US')}-${intron.end.toLocaleString('en-US')} (${formatBp(intron.end - intron.start)})`}</title>
            </path>);
          continue;
        }
        items.push(
          <g key={`brk${intron.start}`} stroke={INK.gridStrong} strokeWidth={1.2} fill="none">
            <path d={`M${mx - 4},${baseY + 3} l3,-6 M${mx + 1},${baseY + 3} l3,-6`} />
          </g>,
        );
      }
    }
    return (
      <g fontFamily={FONT}>
        <line x1={PLOT_LEFT} y1={baseY} x2={plotRight} y2={baseY} stroke={INK.gridStrong} strokeWidth={1} />
        {items}
        {liftover && renderLiftRow(labelled)}
        <text x={PLOT_LEFT} y={11} fill={INK.faint} fontSize={9} fontWeight={600} letterSpacing={0.4}>
          {currentChrom.toUpperCase()}{liftover ? `  ·  ${liftover.from.toUpperCase()}` : ''}{/* a narrow plot (a phone): the chromosome alone, clear of the locus label */ plotWidth < 520 ? '' : <>{reverse ? '  ·  5′ → 3′ (reverse strand, axis flipped)' : ''}{axis.kind === 'equal-intron' ? noIntrons ? '  ·  INTRONS REMOVED' : '  ·  INTRONS DRAWN AT EQUAL WIDTH' : ''}</>}
        </text>
      </g>
    );
  };

  /**
   * The other build's line, between the chromosome label and the ruler: the lift of each labelled tick under it (one
   * column, two builds), a grey stretch where the view has no counterpart there, the build on the left (× takes the
   * line away).
   */
  const renderLiftRow = (labelled: { x: number; pos: number }[]) => {
    if (!liftover) return null;
    const top = LIFT_TOP, textY = top + 10, markY = top + 12;
    const segs = liftHere;
    const range = segs ? liftRange(segs, viewStart + 1, viewEnd) : null;
    const els: JSX.Element[] = [];
    if (segs) {
      for (const { x, pos } of labelled) {
        const p = liftPos(segs, pos);
        const other = p && p.chrom.replace(/^chr/i, '') !== currentChrom.replace(/^chr/i, '');
        els.push(
          <g key={`lt${pos}`}>
            <title>{`${currentChrom}:${pos.toLocaleString('en-US')} (${liftover.from}) = ${p ? `${p.chrom}:${p.pos.toLocaleString('en-US')}` : 'no counterpart'} (${liftover.to})`}</title>
            <line x1={x} y1={markY} x2={x} y2={markY + 4} stroke={LIFT_COLOR} strokeWidth={1} opacity={0.7} />
            <text x={x} y={textY} textAnchor="middle" fill={p ? LIFT_COLOR : INK.faint} fontSize={9.5} fontWeight={other ? 700 : 500}>
              {p ? `${other ? `${p.chrom}:` : ''}${p.pos.toLocaleString('en-US')}` : '–'}
            </text>
          </g>,
        );
      }
      // stretches of the view with no counterpart
      let at = viewStart + 1;
      const gaps: [number, number][] = [];
      for (const sg of segs) {
        if (sg.from.end < at) continue;
        if (sg.from.start > at) gaps.push([at, Math.min(viewEnd, sg.from.start - 1)]);
        at = Math.max(at, sg.from.end + 1);
        if (at > viewEnd) break;
      }
      if (at <= viewEnd) gaps.push([at, viewEnd]);
      for (const [a, b] of gaps) {
        if (b < a) continue;
        const xa = Math.max(PLOT_LEFT, Math.min(scale.x(a - 1), scale.x(b))), xb = Math.min(plotRight, Math.max(scale.x(a - 1), scale.x(b)));
        if (xb - xa < 0.5) continue;
        els.push(
          <rect key={`lg${a}`} x={xa} y={markY + 1} width={xb - xa} height={3} fill={INK.gridStrong} opacity={0.8}>
            <title>{`${currentChrom}:${a.toLocaleString('en-US')}-${b.toLocaleString('en-US')} has no ${liftover.to} counterpart in Ensembl's assembly map`}</title>
          </rect>,
        );
      }
    } else {
      els.push(
        <text key="ls" x={PLOT_LEFT} y={textY} fill={liftStatus.error ? '#b45309' : INK.faint} fontSize={9.5}>
          {liftStatus.error ? `${liftover.to} coordinates unavailable: ${liftStatus.error} (Ensembl assembly map, rest.ensembl.org)` : `lifting the window to ${liftover.to} (Ensembl assembly map)…`}
        </text>,
      );
    }
    const summary = range ? `${liftover.to}: ${range.chrom}:${range.start.toLocaleString('en-US')}-${range.end.toLocaleString('en-US')}${range.partial ? ' (part of the window has no counterpart)' : ''}${range.split ? ' (and pieces elsewhere)' : ''}` : liftover.to;
    return (
      <g data-lift="">
        <line x1={PLOT_LEFT} y1={markY + 4} x2={plotRight} y2={markY + 4} stroke={LIFT_COLOR} strokeWidth={0.8} opacity={0.35} />
        {els}
        <g style={liftover.onRemove ? { cursor: 'pointer' } : undefined} onClick={liftover.onRemove ? e => { e.stopPropagation(); liftover.onRemove!(); } : undefined}
          onMouseDown={e => e.stopPropagation()}>
          <title>{`${summary}\nThe same ticks in ${liftover.to}, lifted by Ensembl's assembly map; click the plot for any position.${liftover.onRemove ? '\nClick to remove this line.' : ''}`}</title>
          <text x={PLOT_LEFT - 6} y={textY} textAnchor="end" fill={LIFT_COLOR} fontSize={9} fontWeight={700}>{liftover.to.replace(/^GRCh/, 'GRCh ')}{liftover.onRemove ? ' ×' : ''}</text>
        </g>
      </g>
    );
  };

  /**
   * Where each site of a variants track is drawn, for the view: centre and width of its bar, the width of a base, and
   * the room its neighbours leave. An SNV or a deletion spans its bases (3 px at least); an insertion, between two
   * bases, stays thin: 3 px, or 30 % of a base zoomed in. The alleles of one position (two alternate bases, two
   * deletion lengths, or both) are stacked: `below` is the fraction of the earlier ones, drawn under this one, and the
   * first (`lead`) carries the position's reference share, label and cells for all of them (`group`).
   */
  const variantMarks = (sites: VariantSite[]) => {
    const bp = Math.abs(scale.x(viewStart + 1) - scale.x(viewStart));
    const marks = sites.filter(s => s.pos + (s.kind === 'del' ? s.length : 1) > viewStart && s.pos < viewEnd).map(s => {
      const xa = scale.x(s.pos), xb = scale.x(s.pos + (s.kind === 'del' ? s.length : s.kind === 'ins' ? 0 : 1));
      const cx = (xa + xb) / 2, w = s.kind === 'ins' ? Math.max(3, 0.3 * bp) : Math.max(3, Math.abs(xb - xa));
      return { s, cx, w, bp, room: Infinity, below: 0, lead: true, group: [s] };
    });
    const stacks = new Map<number, typeof marks>();
    for (const m of marks) {
      if (m.s.kind === 'ins') continue;
      const st = stacks.get(m.s.pos);
      if (!st) { stacks.set(m.s.pos, [m]); continue; }
      m.below = st.reduce((a, o) => a + o.s.vaf, 0); m.lead = false;
      st.push(m); st[0].group.push(m.s);
    }
    // the room between positions, not between the alleles of one: a stacked allele has its lead's
    const leads = marks.filter(m => m.lead).sort((a, b) => a.cx - b.cx);
    for (let i = 0; i < leads.length; i++) leads[i].room = Math.min(i ? leads[i].cx - leads[i - 1].cx : Infinity, i + 1 < leads.length ? leads[i + 1].cx - leads[i].cx : Infinity);
    for (const st of stacks.values()) for (const m of st) m.room = st[0].room;
    return marks.sort((a, b) => a.cx - b.cx);
  };
  /** The label of a position's alleles: their fractions (`33`, `33+30`) and, once wide, the changes too. */
  const siteLabel2 = (group: VariantSite[], pct: (s: VariantSite) => string, unit = '') => ({
    short: group.map(pct).join('+'),
    named: group.map(s => `${siteShort(s)} · ${pct(s)}${unit}`).join(' / '),
  });
  const siteShort = (s: VariantSite) => s.kind === 'snv' ? `${s.ref}>${s.alt}` : s.kind === 'ins' ? `ins ${s.length} bp` : `del ${s.length} bp`;
  const siteColor = (s: VariantSite) => s.kind === 'snv' ? (BASE_COLORS[s.alt] || BASE_COLORS.N) : s.kind === 'ins' ? INSERTION_COLOR : DEL_COLOR;
  /** a site clicked (variants track, or an RNA track's star or allele bar): its panel, or the phasing panel's list while picking */
  const clickSite = (sid: number, name: string, st: VariantSite, ev: { clientX: number; clientY: number }) => {
    if (pairPanel && pairPicking) setPairPicked(q => ({ n: (q?.n ?? 0) + 1, chrom: currentChrom, site: st }));
    else void openVariantPanel(sid, name, st, !!dnaSites[sid]?.long, ev.clientX, ev.clientY);
  };

  /**
   * The variants track of a DNA track, under its coverage: the sites of the full scan of the window, each as its
   * allele-fraction bar and quality cells (see VAR_TRACK_H). Bars, grey reference shares and cells are merged into one
   * path per colour, so a window of thousands of sites stays a handful of nodes.
   */
  const renderVariantTrack = (L: TrackLayout, top: number, clipId: string) => {
    const sid = L.track.sampleId, e = dnaSites[sid], loading = !!dnaSitesLoading[sid], span = viewEnd - viewStart;
    const y0 = top + VAR_GAP, barTop = y0 + VAR_HEAD_H, barBottom = barTop + VAR_BAR_H, cellY = barBottom + 3;
    const marks = variantMarks(L.sites), long = !!e?.long;
    const bars = new Map<string, string[]>(), refs: string[] = [], cells = new Map<QLevel, string[]>(), labels: JSX.Element[] = [];
    const push = <K,>(m: Map<K, string[]>, k: K, d: string) => { const l = m.get(k); if (l) l.push(d); else m.set(k, [d]); };
    const verdicts: Record<QLevel, number> = { good: 0, warn: 0, bad: 0, na: 0 };
    for (const { s, cx, w, bp, room, below, lead, group } of marks) {
      const h = Math.max(1, s.vaf * VAR_BAR_H), x = (cx - w / 2).toFixed(1), ww = w.toFixed(1);
      const bottom = barBottom - Math.min(1, below) * VAR_BAR_H, total = group.reduce((a, o) => a + o.vaf, 0);
      push(bars, siteColor(s), `M${x},${(bottom - h).toFixed(1)}h${ww}v${h.toFixed(1)}h-${ww}z`);
      // the reference share of the position, over all its alleles
      const hAll = Math.min(VAR_BAR_H, group.length > 1 ? total * VAR_BAR_H : h);
      if (lead && hAll < VAR_BAR_H) refs.push(`M${x},${barTop}h${ww}v${(VAR_BAR_H - hAll).toFixed(1)}h-${ww}z`);
      const { checks, worst } = cachedChecks(s, long);
      verdicts[worst]++;
      if (!lead) continue;
      // the four cells across the site's bases once they are wider than the cluster, else the cluster centred on it;
      // stacked alleles share one cell, in the worst colour of their checks
      const gChecks = group.length > 1 ? group.flatMap(o => cachedChecks(o, long).checks) : checks, gw = group.length > 1 ? worstLevel(gChecks) : worst;
      const cw = s.kind !== 'ins' && w >= VAR_CELLS_PX ? (w - 3) / 4 : 3, c0 = cw > 3 ? cx - w / 2 : cx - 7.5;
      if (checks.length && group.length === 1 && room >= VAR_CELLS_PX) checks.forEach((c, k) => push(cells, c.level, `M${(c0 + k * (cw + 1)).toFixed(1)},${cellY}h${cw.toFixed(1)}v${VAR_CELL_H}h-${cw.toFixed(1)}z`));
      else if (gChecks.length) push(cells, gw, `M${x},${cellY}h${ww}v${VAR_CELL_H}h-${ww}z`);
      // the label grows with the site (an insertion's with the base it sits on) and names the change once it is wide
      const size = Math.min(12, Math.max(8, (s.kind === 'ins' ? bp : w) / 3));
      const { short, named } = group.length > 1 ? siteLabel2(group, o => `${Math.round(o.vaf * 100)}`, ' %') : { short: String(Math.round(s.vaf * 100)), named: `${siteShort(s)} · ${Math.round(s.vaf * 100)} %` };
      const widthOf = (t: string) => t.length * size * 0.62 + 4;
      const text = (s.kind === 'ins' ? bp : w) >= 36 && room >= widthOf(named) ? named : room >= Math.max(30, widthOf(short)) ? short : null;
      if (text) labels.push(<text key={`vl${s.pos}${s.kind}${s.alt}`} x={cx} y={Math.max(barTop - 1, barBottom - hAll - 2)} textAnchor="middle" fontSize={size} fontWeight={700} fill={siteColor(s)} stroke={INK.bg} strokeWidth={2.5} paintOrder="stroke">{text}</text>);
    }
    // ---- a phased file: the two haplotype lanes of each phase set, every site on the lane(s) carrying it (sitePhase.ts) ----
    const phTop = cellY + VAR_CELL_H + 5, phased = L.variants > VAR_TRACK_H;
    const phaseBack: JSX.Element[] = [], phaseFront: JSX.Element[] = [];
    let phaseInfo = '';
    if (phased) {
      const laneY = [phTop + VAR_PHASE_LANE[0], phTop + VAR_PHASE_LANE[1]], midY = (laneY[0] + laneY[1]) / 2;
      // the phase sets: their sites over the whole scanned window, so a set reaching beyond the view keeps its extent
      const sets = new Map<string, { ps: number | null; start: number; end: number; n: number }>();
      for (const st of L.sites) {
        if (!st.hap || !(st.hap.depth[0] + st.hap.depth[1])) continue;
        const k = `${st.hap.ps}`, end = st.pos + (st.kind === 'del' ? st.length : 1), b = sets.get(k);
        if (!b) sets.set(k, { ps: st.hap.ps, start: st.pos, end, n: 1 }); else { b.start = Math.min(b.start, st.pos); b.end = Math.max(b.end, end); b.n++; }
      }
      const blocks = [...sets.values()].sort((a, b) => a.start - b.start);
      const xr = (a: number, b: number) => { const xa = scale.x(a), xb = scale.x(b); return [Math.min(xa, xb) - 5, Math.max(xa, xb) + 5]; };
      blocks.forEach((b, i) => {
        const [x0, x1] = xr(b.start, b.end);
        if (x1 < PLOT_LEFT || x0 > plotRight) return;
        const psTxt = b.ps == null ? 'tagged without PS' : `phase set PS ${b.ps.toLocaleString('en-US')}`;
        phaseBack.push(
          <g key={`pb${i}`}>
            <rect x={x0} y={phTop + 1} width={x1 - x0} height={VAR_PHASE_H - 3} rx={3} fill={psTone(b.ps).hp[1]} opacity={0.3} />
            {[0, 1].map(h => <rect key={h} x={x0 + 2} y={laneY[h] - 2.5} width={Math.max(1, x1 - x0 - 4)} height={5} rx={2.5} fill={psTone(b.ps).hp[h]} />)}
          </g>,
        );
        const lx = Math.max(PLOT_LEFT + 4, x0 + 4), label = b.ps == null ? 'no PS' : `PS ${b.ps.toLocaleString('en-US')}`;
        if (Math.min(plotRight, x1) - lx >= label.length * 5 + 6) phaseBack.push(<text key={`pt${i}`} x={lx} y={phTop + 10} fill={psTone(b.ps).ink} fontSize={8.5} fontWeight={600}>{label}<title>{`${psTxt}: ${b.n} site${b.n === 1 ? '' : 's'} of the scanned window, ${currentChrom}:${(b.start + 1).toLocaleString('en-US')}-${b.end.toLocaleString('en-US')}`}</title></text>);
        // between two sets: their haplotypes are not linked
        const nb = blocks[i + 1];
        if (nb) {
          const [, xe] = xr(b.start, b.end), [xs] = xr(nb.start, nb.end), xm = nb.start >= b.end ? (xe + xs) / 2 : xs;
          if (xm >= PLOT_LEFT && xm <= plotRight) phaseFront.push(
            <text key={`pk${i}`} x={xm} y={midY + 4} textAnchor="middle" fill="#dc2626" fontSize={12} fontWeight={800} stroke={INK.bg} strokeWidth={3} paintOrder="stroke" style={{ cursor: 'help' }}>
              ⫽<title>{`Phase sets ${b.ps ?? 'without PS'} and ${nb.ps ?? 'without PS'}: no read linked them, so the phasing tool could not tell which haplotype of one goes with which of the other. H1 here and H1 there need not be the same chromosome copy.`}</title>
            </text>,
          );
        }
      });
      // the sites: a mark on the lane(s) carrying the allele; checks and undecided sites between the lanes
      const shapes = new Map<string, string[]>(), checkD: string[] = [], greyD: string[] = [], qMarks: JSX.Element[] = [];
      const counts = { h1: 0, h2: 0, both: 0, check: 0, neither: 0, thin: 0, none: 0, flagged: 0 };
      for (const { s, cx, room } of marks) {
        const ph = sitePhase(s);
        if (!ph) { counts.none++; continue; }
        // a site the quality cells flag as a likely artefact is not phased: a grey dot, whatever its haplotypes
        if (cachedChecks(s, long).worst === 'bad') { counts.flagged++; greyD.push(`M${(cx - 1.5).toFixed(1)},${midY - 1.5}h3v3h-3z`); continue; }
        counts[ph.call]++;
        const r = Math.max(2.2, Math.min(4.5, (room - 2) / 2.6));
        const shape = (y: number) => s.kind === 'snv' ? `M${(cx - r).toFixed(1)},${y}a${r},${r} 0 1,0 ${2 * r},0a${r},${r} 0 1,0 ${-2 * r},0z`
          : s.kind === 'del' ? `M${(cx - r).toFixed(1)},${(y - r).toFixed(1)}h${2 * r}v${2 * r}h${-2 * r}zM${(cx - r * 0.6).toFixed(1)},${y}h${1.2 * r}`
          : `M${cx.toFixed(1)},${(y - r * 1.15).toFixed(1)}l${r * 1.1},${r * 2}h${-r * 2.2}z`;
        const lanes = ph.call === 'h1' ? [0] : ph.call === 'h2' ? [1] : ph.call === 'both' ? [0, 1] : [];
        for (const h of lanes) { const c = siteColor(s), l = shapes.get(c); if (l) l.push(shape(laneY[h])); else shapes.set(c, [shape(laneY[h])]); }
        if (ph.call === 'check') { const rr = Math.max(3, Math.min(6.5, room / 2.2)); checkD.push(`M${(cx - rr).toFixed(1)},${midY}a${rr},${rr} 0 1,0 ${2 * rr},0a${rr},${rr} 0 1,0 ${-2 * rr},0z`); if (room >= 10) qMarks.push(<text key={`pq${s.pos}${s.kind}${s.alt}`} x={cx} y={midY + 3.5} textAnchor="middle" fill="#dc2626" fontSize={9} fontWeight={800}>!</text>); }
        else if (ph.call === 'neither') { if (room >= 8) qMarks.push(<text key={`pq${s.pos}${s.kind}${s.alt}`} x={cx} y={midY + 4} textAnchor="middle" fill={INK.muted} fontSize={10} fontWeight={800}>?</text>); else greyD.push(`M${(cx - 1.5).toFixed(1)},${midY - 1.5}h3v3h-3z`); }
        else if (ph.call === 'thin') greyD.push(`M${(cx - 1.5).toFixed(1)},${midY - 1.5}h3v3h-3z`);
      }
      for (const [c, d] of shapes) phaseFront.push(<path key={`ps${c}`} d={d.join('')} fill={INK.bg} stroke={c} strokeWidth={1.8} />);
      if (checkD.length) phaseFront.push(<path key="pchk" d={checkD.join('')} fill={INK.bg} stroke="#dc2626" strokeWidth={1.5} strokeDasharray="2.5 1.5" />);
      if (greyD.length) phaseFront.push(<path key="pgrey" d={greyD.join('')} fill={INK.faint} />);
      phaseFront.push(...qMarks);
      phaseInfo = ` · haplotags: ${counts.h1} H1 · ${counts.h2} H2 · ${counts.both} both${counts.check ? ` · ${counts.check} to check` : ''}${counts.neither ? ` · ${counts.neither} neither` : ''}${counts.thin + counts.flagged + counts.none ? ` · ${counts.thin + counts.flagged + counts.none} not phased` : ''}`;
    }
    const minVaf = minVafOf(sid);
    const subRt = readsTracks.get(sid);
    const status = subRt?.subset ? { text: `${marks.length.toLocaleString('en-US')} site${marks.length === 1 ? '' : 's'} among the supporting reads (${readsSupport?.label ?? 'filtered reads'}), each with its fraction of them`, color: INK.muted }
      : span > VARIANTS_MAX_VIEW_BP && !(e && e.fetched.start <= viewStart && e.fetched.end >= viewEnd)
      ? { text: `zoom in to ≤ ${formatBp(VARIANTS_MAX_VIEW_BP)} for the variants`, color: INK.faint }
      : e?.error ? { text: `variants: ${e.error}`, color: UNIQUE_COLOR }
      : !e || (loading && !marks.length) ? { text: `scanning the reads… ${Math.round((dnaSitesProgress[sid] ?? 0) * 100)} %`, color: INK.faint }
      : { text: `${marks.length.toLocaleString('en-US')} site${marks.length === 1 ? '' : 's'} ≥ ${Math.round((long ? Math.max(minVaf, longReadMinVafPct / 100) : minVaf) * 100)} %`
          + (marks.length ? ` · ${verdicts.good} pass · ${verdicts.warn} check · ${verdicts.bad} flagged` : '')
          + `${e.rate && e.rate > 1 ? ` · sampled 1 in ${e.rate}` : ''}${loading ? ` · scanning ${Math.round((dnaSitesProgress[sid] ?? 0) * 100)} %` : ''}`, color: INK.muted };
    return (
      <g key="variants">
        <line x1={PLOT_LEFT} y1={top + 1} x2={plotRight} y2={top + 1} stroke={INK.grid} strokeWidth={0.8} strokeDasharray="2 3" />
        <text transform={`translate(${12}, ${(barTop + cellY + VAR_CELL_H) / 2}) rotate(-90)`} textAnchor="middle" fill={INK.faint} fontSize={8} letterSpacing={0.3}>VAF</text>
        {[1, 0.5].map(f => (
          <g key={f}>
            <line x1={PLOT_LEFT - 4} y1={barBottom - f * VAR_BAR_H} x2={PLOT_LEFT} y2={barBottom - f * VAR_BAR_H} stroke={INK.gridStrong} strokeWidth={1} />
            <text x={PLOT_LEFT - 7} y={barBottom - f * VAR_BAR_H + 3} textAnchor="end" fill={INK.muted} fontSize={8.5}>{f * 100} %</text>
          </g>
        ))}
        <text x={PLOT_LEFT - 7} y={cellY + VAR_CELL_H - 0.5} textAnchor="end" fill={INK.faint} fontSize={7.5}>
          <title>Quality cells under each site: base quality (SNV) or homopolymer (indel) · mapping quality · strand · read position; green pass, amber check, red likely artefact, grey not judged (too few reads). One cell in the colour of the worst where sites are close.</title>
          Q
        </text>
        {phased && [0, 1].map(h => (
          <text key={`hl${h}`} x={PLOT_LEFT - 7} y={phTop + VAR_PHASE_LANE[h] + 3} textAnchor="end" fill={h ? INK.muted : INK.text} fontSize={9} fontWeight={800}>
            <title>{`Haplotype ${h + 1}: the reads tagged HP ${h + 1} by the phasing tool, within each phase set (PS). Each phase set has its own hue (HP 1 the darker tone, HP 2 the lighter), the same as its reads and its methylation. A site sits on this lane when at least ${PHASE_HI * 100} % of the HP ${h + 1} reads carry it and at most ${PHASE_LO * 100} % of the HP ${2 - h} reads do (both lanes: homozygous). Dashed red circle: to check (in part of one haplotype's reads, or on both without being homozygous); ?: on neither haplotype; grey dot: fewer than ${PHASE_MIN_DEPTH} reads on a haplotype. ⫽: two phase sets, not linked to each other.`}</title>
            H{h + 1}
          </text>
        ))}
        <g clipPath={`url(#${clipId})`}>
          <line x1={PLOT_LEFT} y1={barBottom - VAR_BAR_H / 2} x2={plotRight} y2={barBottom - VAR_BAR_H / 2} stroke={INK.grid} strokeWidth={0.6} strokeDasharray="3 3" />
          <line x1={PLOT_LEFT} y1={barBottom} x2={plotRight} y2={barBottom} stroke={INK.gridStrong} strokeWidth={0.8} />
          {refs.length > 0 && <path d={refs.join('')} fill="#8796a8" opacity={0.3} />}
          {[...bars].map(([c, d]) => <path key={c} d={d.join('')} fill={c} />)}
          {[...cells].map(([lv, d]) => <path key={lv} d={d.join('')} fill={Q_COLORS[lv]} />)}
          {labels}
          {phaseBack}
          {phaseFront.filter(el => !String(el.key).startsWith('pk'))}
          {/* a click on a site opens its evidence from the reads */}
          <rect x={PLOT_LEFT} y={y0} width={plotWidth} height={L.variants - VAR_GAP} fill="transparent" style={{ cursor: marks.length ? (pairPanel && pairPicking ? 'crosshair' : 'pointer') : undefined }}
            onClick={ev => {
              ev.stopPropagation();
              if (panMoved.current) return;
              const p = svgPoint(ev);
              let best: (typeof marks)[number] | null = null;
              for (const m of marks) if (Math.abs(m.cx - p.x) <= Math.max(5, m.w / 2 + 2) && (!best || Math.abs(m.cx - p.x) < Math.abs(best.cx - p.x))) best = m;
              if (best) clickSite(sid, L.track.sampleName, best.s, ev);
            }} />
          {/* the breaks between phase sets keep their explanation on hover */}
          {phaseFront.filter(el => String(el.key).startsWith('pk'))}
        </g>
        <text x={plotRight - 6} y={y0 + VAR_HEAD_H - 3} textAnchor="end" fill={status.color} fontSize={8.5} stroke={INK.bg} strokeWidth={3} paintOrder="stroke">
          {status.text}{phaseInfo && status.color === INK.muted ? phaseInfo : ''}
          {phaseInfo && <title>{`Sites in view by haplotype (the file's HP / PS tags): H1, H2, both (homozygous); to check (in part of one haplotype's reads, or on both without being homozygous); neither (the allele in untagged reads or another phase set). Not phased: fewer than ${PHASE_MIN_DEPTH} reads on a haplotype, a site the quality cells flag red, or no tagged read over it.`}</title>}
        </text>
        {loading && <rect x={PLOT_LEFT} y={top} width={plotWidth * Math.max(0.02, Math.min(1, dnaSitesProgress[sid] ?? 0))} height={1.5} fill={SNP_INDEL_COLOR} opacity={0.6} />}
      </g>
    );
  };

  /**
   * The CpG methylation panel of a long-read DNA track, under its coverage: CpG islands and the status in a header,
   * then one heat lane per haplotype (or one for all reads) with, between them, the difference HP 1 − HP 2 as bars
   * and the stretches of allele-specific methylation framed across the lanes.
   */
  const renderMethylPanel = (L: TrackLayout, top: number, clipId: string) => {
    const sid = L.track.sampleId, e = methylData[sid], draw = methylDraws.get(sid) ?? null;
    const y0 = top + METHYL_GAP, span = viewEnd - viewStart;
    const pct = (f: number) => (Number.isFinite(f) ? `${Math.round(f * 100)} %` : '–');
    let status: { text: string; color: string; title?: string };
    if (span > METHYL_MAX_VIEW_BP && !(e && e.start <= viewStart && e.end >= viewEnd)) status = { text: `zoom in to ≤ ${formatBp(METHYL_MAX_VIEW_BP)} for CpG methylation`, color: INK.faint };
    else if (e?.error) status = { text: `methylation: ${e.error}`, color: UNIQUE_COLOR };
    else if (!e || (e.loading && !draw)) status = { text: `counting CpG calls… ${Math.round((e?.progress ?? 0) * 100)} %`, color: INK.faint };
    else if (e.w && !e.w.calls) status = { text: 'no base-modification calls here (the reads carry no MM / ML tags for 5mC)', color: INK.faint };
    else {
      const s = draw!.summary, w = e.w!;
      // HP 1 / HP 2 over the view only within one phase set: over several, the haplotypes are not the same copies
      const nSets = s.sets;
      const lanes = e.prefix?.tagged
        ? `${nSets <= 1 ? `HP1 ${pct(s.frac[1])} · HP2 ${pct(s.frac[2])}${s.calls[0] ? ` · untagged ${pct(s.frac[0])}` : ''}${nSets === 1 && s.ps >= 0 ? ` · PS ${s.ps.toLocaleString('en-US')}` : ''}` : `${nSets} phase sets · 5mC ${pct(s.frac[3])}`} · phased over ${Math.round(draw!.phasedShare * 100)} % of the view`
        : `5mC ${pct(s.frac[3])}`;
      status = {
        text: `${methylIslands ? 'CpG islands only · ' : ''}${lanes} · ${s.cpgs.toLocaleString('en-US')} CpG · ${Math.round(s.calls[3]).toLocaleString('en-US')} calls${w.note ? ' · ≈ see note' : ''}${e.loading ? ` · updating ${Math.round(e.progress * 100)} %` : ''}`,
        color: INK.muted,
        title: `${w.note ? `${w.note}\n\n` : ''}5mC at the reference's CpG sites, both strands combined (the − strand call counted at the C of the + strand).\nCalls below the confidence threshold ${methylThrText(w)} (the 10th percentile of the calls, as modkit does, estimated per ${formatBp(METHYL_BLOCK_BP)} block of the chromosome so that a CpG's value never depends on the zoom or on what was viewed before) are left out: ${w.filtered.toLocaleString('en-US')} of ${w.calls.toLocaleString('en-US')} calls (${pct(w.filtered / Math.max(1, w.calls))}).\n5hmC, when called, is not counted as 5mC (its probability is set aside and the rest renormalised, modkit's "traditional" preset).\nEach pixel is the pooled fraction of methylated calls of the CpGs under it, or of the ${METHYL_SMOOTH_CPGS} nearest CpGs (within ${formatBp(METHYL_SMOOTH_MAX_BP)}) when fewer lie under it, so the density follows the zoom; pale where under ${METHYL_MIN_CALLS} calls.\nThe ribbon splits into HP1 (top) and HP2 (bottom) where each haplotype is ${METHYL_PHASED_DEPTH} reads deep or more over the pixel's CpGs (${METHYL_PHASED_DEPTH} calls per CpG), the less covered one holding at least ${METHYL_PHASED_BALANCE * 100} % of the tagged calls, whatever the share of untagged reads, and joins into one band of all reads where the reads are not phased.\nHP 1 and HP 2 are those of one phase set (PS) at a time: each CpG takes the set holding most of its tagged calls, the reads of another set overlapping it count as untagged there, and a pixel or an allele-specific stretch never pools two sets. The thin strip over the ribbon gives the set (its hue, as on the reads and the variant lanes); ⫽ marks where one set ends and another begins: HP 1 on either side need not be the same chromosome copy.`,
      };
    }
    // the island tags: placed from the largest difference down, each where it does not cover one already placed
    const diffRows = L.methylDiff ? methylDiffs.get(sid) ?? [] : [];
    const firstDiff = layouts.find(x => x.methylDiff);
    const diffRef = firstDiff?.track.sampleId === sid, diffRefName = firstDiff?.track.sampleName ?? 'the primary';
    const diffPills: { d: MethylIslandDiff; cx: number; w: number; text: string; color: string; strong: boolean; title: string }[] = [];
    if (L.methylDiff) {
      const placed: [number, number][] = [];
      for (const d of [...diffRows].filter(r => r.end > viewStart && r.start < viewEnd).sort((p, q) => Math.abs(q.delta) - Math.abs(p.delta))) {
        const pts = Math.round(d.delta * 100), text = `${pts > 0 ? '+' : pts < 0 ? '−' : '±'}${Math.abs(pts)} %`, w = text.length * 4.9 + 9;
        const xa = scale.x(d.start), xb = scale.x(d.end), cx = Math.min(Math.max((xa + xb) / 2, PLOT_LEFT + w / 2), plotRight - w / 2);
        if (placed.some(([l, r]) => cx - w / 2 < r + 2 && cx + w / 2 > l - 2)) continue;
        placed.push([cx - w / 2, cx + w / 2]);
        const weak = Math.abs(d.delta) < METHYL_DIFF_WEAK, color = weak ? INK.faint : d.delta < 0 ? METHYL_COLORS[0] : METHYL_COLORS[METHYL_COLORS.length - 1];
        const where = `CpG island ${currentChrom}:${(d.start + 1).toLocaleString('en-US')}-${d.end.toLocaleString('en-US')} (${formatBp(d.end - d.start)})`;
        const title = diffRef
          ? `${where}\n${L.track.sampleName}: ${pct(d.mean)} mean 5mC, ${text} against the other samples:\n${d.vs.map(v => `  ${v.name}: ${pct(v.mean)} (${v.ref - v.mean >= 0 ? '+' : '−'}${Math.abs(Math.round((v.ref - v.mean) * 100))} points; ${v.cpgs} CpGs covered by ≥ ${METHYL_DIFF_MIN_CALLS} calls in both)`).join('\n')}`
          : `${where}\n${L.track.sampleName}: ${pct(d.mean)} mean 5mC against ${diffRefName}: ${pct(d.vs[0].mean)}, ${text} (${d.cpgs} CpGs covered by ≥ ${METHYL_DIFF_MIN_CALLS} calls in both)`;
        diffPills.push({ d, cx, w, text, color, strong: Math.abs(d.delta) >= METHYL_DIFF_STRONG, title: `${title}\nmean of the CpGs' 5mC fractions over the CpGs covered in both samples, all reads` });
      }
    }
    const laneLabel = (label: string) => label === 'HP1' ? HAP_COLORS[0] : label === 'HP2' ? HAP_COLORS[1] : INK.muted;
    // the row of the CpG-island differences (several samples) sits between the header and the ribbon
    const dH = L.methylDiff ? METHYL_DIFF_H : 0, ry = y0 + dH;
    const lanesTop = ry + METHYL_HEAD_H, lanesBottom = y0 + L.methyl - METHYL_GAP - 4;
    return (
      <g key="methyl">
        <line x1={PLOT_LEFT} y1={top + 1} x2={plotRight} y2={top + 1} stroke={INK.grid} strokeWidth={0.8} strokeDasharray="2 3" />
        <text transform={`translate(${12}, ${(lanesTop + lanesBottom) / 2}) rotate(-90)`} textAnchor="middle" fill={INK.faint} fontSize={8} letterSpacing={0.3}>CpG</text>
        {draw && (draw.phasedRuns.length ? (
          <>
            <text x={PLOT_LEFT - 6} y={ry + METHYL_HEAD_H + METHYL_LANE_H / 2 + 3} textAnchor="end" fill={INK.text} fontSize={8.5} fontWeight={700}>HP1</text>
            <text x={PLOT_LEFT - 6} y={ry + METHYL_HEAD_H + METHYL_LANE_H * 1.5 + 4} textAnchor="end" fill={INK.muted} fontSize={8.5} fontWeight={700}>HP2</text>
          </>
        ) : <text x={PLOT_LEFT - 6} y={ry + METHYL_HEAD_H + METHYL_RIBBON_H / 2 + 3} textAnchor="end" fill={INK.muted} fontSize={8.5} fontWeight={700}>5mC</text>)}
        {dH > 0 && <text x={PLOT_LEFT - 6} y={y0 + METHYL_HEAD_H + METHYL_DIFF_H / 2 + 3} textAnchor="end" fill={INK.faint} fontSize={8}>
          <title>{diffRef ? 'Mean CpG-island methylation of this sample minus the mean of the other samples' : `Mean CpG-island methylation of this sample minus ${diffRefName}'s (the primary)`}</title>
          {diffRef ? 'Δ others' : 'Δ prim.'}
        </text>}
        {draw?.delta && <text x={PLOT_LEFT - 6} y={ry + METHYL_HEAD_H + METHYL_RIBBON_H + METHYL_DELTA_H / 2 + 3} textAnchor="end" fill={INK.faint} fontSize={8.5}>Δ</text>}
        <g clipPath={`url(#${clipId})`}>
          {draw?.islands.map(r => (
            <rect key={`isl${r.start}`} x={r.x0} y={y0 + METHYL_HEAD_H - 4} width={Math.max(1, r.x1 - r.x0)} height={3} rx={1} fill="#16a34a" opacity={0.55}>
              <title>{`CpG island ${currentChrom}:${(r.start + 1).toLocaleString('en-US')}-${r.end.toLocaleString('en-US')} (${formatBp(r.end - r.start)}; GC ≥ 50 %, observed/expected CpG ≥ 0.6 over ≥ 200 bp, Gardiner-Garden & Frommer 1987)`}</title>
            </rect>
          ))}
          {dH > 0 && diffPills.map(p => (
            <g key={`dp${p.d.start}`}>
              <title>{p.title}</title>
              <line x1={p.cx} y1={y0 + METHYL_HEAD_H - 1} x2={p.cx} y2={y0 + METHYL_HEAD_H + 1.5} stroke={p.color} strokeWidth={1} />
              <rect x={p.cx - p.w / 2} y={y0 + METHYL_HEAD_H + 1.5} width={p.w} height={METHYL_DIFF_H - 2.5} rx={(METHYL_DIFF_H - 2.5) / 2}
                fill={diffRef && p.strong ? p.color : INK.bg} stroke={p.color} strokeWidth={p.strong ? 1.2 : 0.8} />
              <text x={p.cx} y={y0 + METHYL_HEAD_H + METHYL_DIFF_H / 2 + 3} textAnchor="middle" fontSize={8} fontWeight={p.strong ? 700 : 600}
                fill={diffRef && p.strong ? '#fff' : p.color}>{p.text}</text>
            </g>
          ))}
          {/* allele-specific methylation: a frame across the lanes */}
          {draw?.asm.map(r => (
            <rect key={`asm${r.start}`} x={r.x0} y={lanesTop - 1} width={Math.max(2, r.x1 - r.x0)} height={lanesBottom - lanesTop + 2} fill={METHYL_ASM_COLOR} fillOpacity={0.07} stroke={METHYL_ASM_COLOR} strokeWidth={1} strokeDasharray="3 2" rx={2}>
              <title>{`allele-specific methylation ${currentChrom}:${(r.start + 1).toLocaleString('en-US')}-${r.end.toLocaleString('en-US')}: HP1 − HP2 = ${r.delta > 0 ? '+' : '−'}${Math.round(Math.abs(r.delta) * 100)} points over ${r.cpgs} CpG\n(runs of ≥ ${METHYL_ASM_CPGS} CpGs covered on both haplotypes whose 5mC fractions differ by ≥ ${METHYL_ASM_DELTA * 100} points, ≥ ${METHYL_ASM_MIN_CALLS} calls each): imprinting, X inactivation, allele-specific promoters, or a cis-acting variant`}</title>
            </rect>
          ))}
          {draw && (
            <g transform={`translate(0, ${ry})`}>
              <line x1={PLOT_LEFT} y1={METHYL_HEAD_H + METHYL_RIBBON_H / 2} x2={plotRight} y2={METHYL_HEAD_H + METHYL_RIBBON_H / 2} stroke={INK.grid} strokeWidth={0.6} strokeDasharray="1 3" />
              {draw.ribbon.map((p, i) => <path key={i} d={p.d} fill={p.color} opacity={p.faint ? 0.35 : 1} />)}
              {/* the phase set of each split stretch, and the breaks between two sets */}
              {draw.setRuns.map((r, i) => (
                <g key={`sr${r.x0}`}>
                  <rect x={r.x0} y={METHYL_HEAD_H - 3} width={Math.max(1, r.x1 - r.x0)} height={2} fill={psTone(r.ps).hp[0]}>
                    <title>{r.ps >= 0 ? `phase set PS ${r.ps.toLocaleString('en-US')}: HP 1 and HP 2 here are this set's` : 'reads tagged without a phase set'}</title>
                  </rect>
                  {i > 0 && draw.setRuns[i - 1].x1 >= r.x0 - 1 && String(draw.setRuns[i - 1].ps) !== String(r.ps) && (
                    <text x={r.x0} y={METHYL_HEAD_H + METHYL_RIBBON_H / 2 + 4} textAnchor="middle" fill="#dc2626" fontSize={11} fontWeight={800} stroke={INK.bg} strokeWidth={3} paintOrder="stroke">⫽</text>
                  )}
                </g>
              ))}
              {/* where the ribbon splits into the two haplotypes and joins again */}
              {draw.phasedRuns.map(([a, b]) => (
                <path key={`pr${a}`} d={`M${a},${METHYL_HEAD_H - 0.5}v${METHYL_RIBBON_H + 1}M${b},${METHYL_HEAD_H - 0.5}v${METHYL_RIBBON_H + 1}`} stroke={INK.gridStrong} strokeWidth={0.8} opacity={a <= PLOT_LEFT || b >= plotRight ? 0 : 1} />
              ))}
            </g>
          )}
          {draw?.delta && (
            <g transform={`translate(0, ${ry + METHYL_HEAD_H + METHYL_RIBBON_H})`}>
              {draw.phasedRuns.map(([a, b]) => <rect key={`dr${a}`} x={a} y={1} width={b - a} height={METHYL_DELTA_H - 2} fill={INK.grid} opacity={0.35} />)}
              <line x1={PLOT_LEFT} y1={METHYL_DELTA_H / 2} x2={plotRight} y2={METHYL_DELTA_H / 2} stroke={INK.gridStrong} strokeWidth={0.6} strokeDasharray={draw.phasedRuns.length ? undefined : '1 3'} />
              {draw.delta.map(g => (
                <g key={`dd${g.ps}`}>
                  {g.up && <path d={g.up} fill={psTone(g.ps).ink} opacity={0.75} />}
                  {g.down && <path d={g.down} fill={psTone(g.ps).hp[0]} opacity={0.9} />}
                </g>
              ))}
            </g>
          )}
          {draw?.asm.filter(r => r.x1 - r.x0 > 70).map(r => {
            const text = `ASM ${r.delta > 0 ? '+' : '−'}${Math.round(Math.abs(r.delta) * 100)}`, w = text.length * 5 + 10, cx = Math.min(Math.max((r.x0 + r.x1) / 2, PLOT_LEFT + w / 2), plotRight - w / 2);
            return (
              <g key={`asml${r.start}`} pointerEvents="none">
                <rect x={cx - w / 2} y={y0 + 1} width={w} height={METHYL_HEAD_H - 5} rx={4} fill={INK.bg} stroke={METHYL_ASM_COLOR} strokeWidth={0.8} />
                <text x={cx} y={y0 + METHYL_HEAD_H - 6.5} textAnchor="middle" fill={METHYL_ASM_COLOR} fontSize={7.5} fontWeight={700}>{text}</text>
              </g>
            );
          })}
        </g>
        <text x={plotRight - 6} y={y0 + METHYL_HEAD_H - 5} textAnchor="end" fill={status.color} fontSize={8.5} stroke={INK.bg} strokeWidth={3} paintOrder="stroke">
          {status.title && <title>{status.title}</title>}
          {status.text}
        </text>
        {e?.loading && <rect x={PLOT_LEFT} y={top} width={plotWidth * Math.max(0.02, Math.min(1, e.progress))} height={1.5} fill={METHYL_ASM_COLOR} opacity={0.6} />}
      </g>
    );
  };

  const renderTrack = (L: TrackLayout) => {
    const { track, idx, color, yOff, juncH, yMax, paths, arcs, height } = L;
    const clipId = `${idPrefix}sashimi-clip-${track.sampleId}`;
    void L.strip;
    const baseline = yOff + juncH + L.covH, covOn = L.covH > 0;
    const depthToY = (d: number) => baseline - (Math.min(d, yMax) / yMax) * (COVERAGE_H - 12);
    const isPrimary = idx === 0 && tracks.length > 1;
    const gtexNote = track.gtex ? `  GTEx ${track.gtex.dataset.replace('gtex_', '')} · n=${track.gtex.tissue.samples}${track.gtex.tpm != null ? ` · median ${track.gtex.tpm < 10 ? track.gtex.tpm.toFixed(2) : track.gtex.tpm.toFixed(0)} TPM` : ''}${track.gtex.lowCoverage ? ' · LOW COVERAGE (TPM < 1)' : ' · exon usage from junction medians'}` : '';
    const gtexWarn = track.gtex ? (track.error || track.gtex.warning || '') : '';
    const relative = (depthAxis === 'relative' || !!track.group) && !track.gtex;
    const groupNote = track.group ? `  ·  ${track.group.loaded}/${track.group.n} sample${track.group.n === 1 ? '' : 's'} pooled` : '';
    const antiMax = track.anti ? maxDepthIn(track.anti.coverage, viewStart, viewEnd) : 0;
    const axisNote = relative ? (track.anti ? `  ·  max ${maxDepthIn(track.coverage, viewStart, viewEnd).toLocaleString('en-US')}× · opposite ${antiMax.toLocaleString('en-US')}×` : `  ·  max ${yMax.toLocaleString('en-US')}×`) : '';
    const dnaNote = isDnaTrack(track) ? '  ·  DNA' : '';
    const svDiag = isDnaTrack(track) && svHints && track.structural?.diagnostics ? svDiagnosticsText(track.structural, svMinReads(track.sampleId)) : '';
    const sampledNote = track.sampled ? `  ·  ≈ 1 read in ${track.sampled.rate}` : '';
    const sampledTitle = track.sampled
      ? `Deep window: ${track.sampled.decoded.toLocaleString('en-US')} of ${track.sampled.total.toLocaleString('en-US')} reads decoded (every ${track.sampled.rate === 2 ? 'other' : `${track.sampled.rate}th`} read${track.group ? ', in the deepest sample' : ''}); depths and counts are scaled back by ${track.sampled.rate} and are estimates. Zoom in for exact counts.`
      : '';
    // a long sample name is cut, whole on hover, so the track's status and chips keep their room
    // a linked sample: its condition's label, and the analysis it belongs to (the reference condition's name)
    const link = !track.gtex && !track.group ? linkOf(track.sampleId) : undefined;
    const label = link ? conditionLabel(track.sampleId, track.sampleName) : track.sampleName;
    const refTrack = link ? tracks.find(t => t.sampleId === link.sampleIds[0]) : undefined;
    const linkNote = !link ? '' : link.sampleIds[0] === track.sampleId ? `  ⛓ reference · ${link.sampleIds.length} conditions` : `  ⛓ condition of ${refTrack?.sampleName ?? 'its reference'}`;
    const linkTitle = !link ? '' : `${label === track.sampleName ? track.sampleName : `${label} (${track.sampleName})`}: ${link.sampleIds[0] === track.sampleId ? 'reference condition' : 'a condition'} of the analysis of ${refTrack?.sampleName ?? 'its reference'} (${link.sampleIds.length} linked samples). Its junctions are judged with the analysis's, against the samples outside it. Linked, renamed or unlinked in the header's sample list.`;
    const shownName = label.length > 40 ? `${label.slice(0, 39)}…` : label;
    const labelW = shownName.length * 6.4 + 24 + (isPrimary ? 44 : 0) + linkNote.length * 5.2 + gtexNote.length * 5.2 + groupNote.length * 5.2 + axisNote.length * 5.2 + sampledNote.length * 5.2 + dnaNote.length * 5.2 + (L.balance?.text.length ?? 0) * 5.2;
    /** a request still running: how much of the view it has counted, or that only the margins are left */
    const loadingText = (t: TrackData): string => {
      if (!t.partial || !t.fetched) return t.coverage.length ? 'updating…' : 'loading…';
      const done = Math.max(0, Math.min(viewEnd, t.fetched.end) - Math.max(viewStart, t.fetched.start)) / Math.max(1, viewEnd - viewStart);
      return done >= 1 ? 'reading the margins…' : `reading the view… ${Math.floor(done * 100)} %`;
    };
    const status = track.error && track.coverage.length === 0
      ? { text: track.error, color: UNIQUE_COLOR }
      : track.loading ? { text: loadingText(track), color: INK.faint } : null;

    return (
      <g key={track.sampleId} fontFamily={FONT}>
        <defs>
          <clipPath id={clipId}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={height} /></clipPath>
        </defs>
        {/* Track frame + subtle junction/coverage separator */}
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={height} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        {L.strip > 0 && <line x1={PLOT_LEFT} y1={yOff + labelBandH + L.strip} x2={plotRight} y2={yOff + labelBandH + L.strip} stroke={INK.grid} strokeWidth={0.8} strokeDasharray="2 3" />}
        {/* the coverage layer: baseline, depth axis and histogram (a DNA track with it switched off has none) */}
        {covOn && (<>
        <line x1={PLOT_LEFT} y1={baseline} x2={plotRight} y2={baseline} stroke={INK.gridStrong} strokeWidth={1} />

        {/* Depth axis */}
        {[0, yMax / 2, yMax].map(v => {
          const y = depthToY(v);
          return (
            <g key={v}>
              <line x1={PLOT_LEFT - 4} y1={y} x2={PLOT_LEFT} y2={y} stroke={INK.gridStrong} strokeWidth={1} />
              {v > 0 && <line x1={PLOT_LEFT} y1={y} x2={plotRight} y2={y} stroke={INK.grid} strokeWidth={0.6} strokeDasharray="2 4" />}
              {(v !== yMax / 2 || COVERAGE_H >= 46) && (v !== 0 || COVERAGE_H >= 30) && <text x={PLOT_LEFT - 7} y={y + 3} textAnchor="end" fill={INK.muted} fontSize={9}>{relative ? `${Math.round((v / yMax) * 100)} %` : v < 10 && v % 1 ? v.toFixed(v < 1 ? 2 : 1) : v.toLocaleString('en-US')}</text>}
            </g>
          );
        })}
        {COVERAGE_H >= COVERAGE_H_MIN && <text transform={`translate(${12}, ${baseline - (COVERAGE_H - 12) / 2}) rotate(-90)`} textAnchor="middle" fill={INK.faint} fontSize={8.5} letterSpacing={0.3}>{track.gtex ? 'exon usage' : relative ? 'depth · % of max' : 'depth'}</text>}
        </>)}
        {track.gtex?.lowCoverage && <text x={PLOT_LEFT + plotWidth / 2} y={baseline - COVERAGE_H / 2 + 4} textAnchor="middle" fill={INK.faint} fontSize={13} fontWeight={600}>low coverage · median {track.gtex.tpm?.toFixed(2)} TPM in {track.sampleName}</text>}

        <g clipPath={`url(#${clipId})`}>
          {/* stretches the source holds no data for: hatched, since they are not a depth of 0 */}
          {track.unavailable && (() => {
            const spans = track.unavailable.spans.filter(([a, b]) => b > viewStart && a < viewEnd);
            if (!spans.length) return null;
            return (
              <g data-unavailable="">
                <defs>
                  <pattern id={`${clipId}-na`} patternUnits="userSpaceOnUse" width={7} height={7} patternTransform="rotate(45)">
                    <line x1={0} y1={0} x2={0} y2={7} stroke={INK.gridStrong} strokeWidth={1.4} />
                  </pattern>
                </defs>
                {spans.map(([a, b]) => {
                  const xa = scale.x(Math.max(a, viewStart)), xb = scale.x(Math.min(b, viewEnd));
                  return (
                    <rect key={`na${a}`} x={Math.min(xa, xb)} y={yOff + labelBandH} width={Math.abs(xb - xa)} height={height - labelBandH} fill={`url(#${clipId}-na)`} opacity={0.85}>
                      <title>{`${track.unavailable!.note} (${currentChrom}:${(a + 1).toLocaleString('en-US')}-${b.toLocaleString('en-US')}). No data, which is not a depth of 0.`}</title>
                    </rect>
                  );
                })}
              </g>
            );
          })()}
          {/* a stretch the reads say is duplicated (split reads going back, mates facing away), shaded under the depth: its
              depth should stand about 1.5 times the flanks' (one extra copy of two) */}
          {covOn && svHints && isDnaTrack(track) && track.structural && (() => {
            const minSv = svMinReads(track.sampleId);
            const gains = [...(track.structural.duplications ?? []), ...track.structural.discordant.filter(j => (j as DiscordantArc).kind === 'duplication')]
              .filter(j => j.count >= minSv && j.end > viewStart && j.start < viewEnd);
            return gains.map(j => {
              const x1 = Math.max(PLOT_LEFT, scale.x(j.start)), x2 = Math.min(plotRight, scale.x(j.end));
              return <rect key={`gain${j.start}-${j.end}`} x={Math.min(x1, x2)} y={baseline - (COVERAGE_H - 12)} width={Math.abs(x2 - x1)} height={COVERAGE_H - 12} fill={PAIR_CLASS_LINE.duplication} opacity={0.07} pointerEvents="none" />;
            });
          })()}
          {/* one solid area per column (DNA: its mean depth; RNA: its highest), a dropout inside a DNA column as a tick */}
          {covOn && paths.mean && <path d={paths.mean} fill={withAlpha(color, COVERAGE_ALPHA)} stroke="none" />}
          {covOn && paths.dips && <path d={paths.dips} fill="none" stroke={color} strokeWidth={1} strokeOpacity={0.75} />}
          {covOn && paths.stroke && <path d={paths.stroke} fill="none" stroke={color} strokeWidth={isDnaTrack(track) ? 1 : 1.3} strokeLinejoin="round" />}
          {/* the opposite strand, mirrored under the baseline */}
          {L.antiPaths && (
            <g data-antisense="">
              <rect x={PLOT_LEFT} y={baseline} width={plotWidth} height={L.mirror} fill={withAlpha(ANTI_COLOR, 0.035)} />
              {L.antiPaths.mean && <path d={L.antiPaths.mean} fill={withAlpha(ANTI_COLOR, COVERAGE_ALPHA)} stroke="none" />}
              {L.antiPaths.stroke && <path d={L.antiPaths.stroke} fill="none" stroke={ANTI_COLOR} strokeWidth={1.1} strokeLinejoin="round" />}
              <text x={plotRight - 6} y={baseline + 10} textAnchor="end" fill={ANTI_COLOR} fontSize={9} fontWeight={600} opacity={0.85} pointerEvents="none">
                ▼ opposite strand{track.anti && !track.anti.coverage.some(r => r.depth > 0 && r.end > viewStart && r.start < viewEnd) ? ' · no reads' : ''}
              </text>
            </g>
          )}

          {/* Junction arcs */}
          {arcs.map(a => (
            <g key={a.key}
              style={{ cursor: pairPanel && pairPicking && !a.sv ? 'crosshair' : junctionDrag.current?.key === a.dragKey ? 'grabbing' : 'grab' }}
              onMouseEnter={() => setHoverArc(a.dragKey)} onMouseLeave={() => setHoverArc(h => (h === a.dragKey ? null : h))}
              onMouseDown={e => {
                e.stopPropagation();
                dragMoved.current = false;
                junctionDrag.current = { key: a.dragKey, startY: e.clientY, startOffset: a.offset };
              }}
              onClick={e => {
                e.stopPropagation();
                if (dragMoved.current) return;
                // picking for the phasing panel: a splice junction (not a structural arc) joins its list
                if (pairPanel && pairPicking && !a.sv) { setPairPicked(q => ({ n: (q?.n ?? 0) + 1, chrom: currentChrom, junction: { start: a.j.start, end: a.j.end } })); return; }
                // shift-click on a structural arc of a DNA track: picked for the SV cartoon (several arcs make one event)
                if (a.sv && !a.fusion && a.sampleId != null && e.shiftKey) { pickSvArc(a.sampleId, a.dragKey); return; }
                const p = svgPoint(e);
                setPopover(prev => (prev && prev.kind !== 'exon' && prev.key === a.key ? null : a.below ? { kind: 'anti', key: a.key, j: a.j, x: p.x, y: p.y } : a.sv ? { kind: 'structural', key: a.key, j: a.j, sv: a.sv, x: p.x, y: p.y, fusion: !!a.fusion, sampleId: a.sampleId } : { kind: 'junction', key: a.key, j: a.j, x: p.x, y: p.y }));
              }}>
              <title>{a.title}</title>
              {svPicked && svPicked.keys.includes(a.dragKey) && <path d={arcPathIn(a.geom, PLOT_LEFT - ARC_EDGE_PX, plotRight + ARC_EDGE_PX)} fill="none" stroke={a.color} strokeWidth={a.strokeW + 9} strokeLinecap="round" opacity={0.25} />}
              {isoformFocus && !a.sv && (['long', 'short'] as const).map(k => isoformFocus[k].start === a.j.start && isoformFocus[k].end === a.j.end
                ? <path key={k} data-isoform-arc={k} d={arcPathIn(a.geom, PLOT_LEFT - ARC_EDGE_PX, plotRight + ARC_EDGE_PX)} fill="none" stroke={ISOFORM_COLOR[k]} strokeWidth={a.strokeW + 8} strokeLinecap="round" opacity={0.3} pointerEvents="none" />
                : null)}
              <path d={arcPathIn(a.geom, PLOT_LEFT - ARC_EDGE_PX, plotRight + ARC_EDGE_PX)} fill="none" stroke="transparent" strokeWidth={Math.max(a.strokeW + 8, 12)} />
              <path d={arcPathIn(a.geom, PLOT_LEFT - ARC_EDGE_PX, plotRight + ARC_EDGE_PX)} fill="none" stroke={a.color} strokeWidth={a.strokeW} strokeLinecap="round"
                strokeDasharray={a.dashed ? '5 3.5' : undefined} opacity={0.92} />
            </g>
          ))}
          {/* Allele-fraction bars at the variant sites: alt allele in its base colour over the reference share. Placed as
              on a DNA track's variants (variantMarks): a deletion over its bases, an insertion thin between two, the
              alleles of one position stacked under one label, which grows with the zoom and shows where there is room */}
          {L.sites.length > 0 && !isDnaTrack(track) && (() => {
            const marks = variantMarks(L.sites);
            const heightOf = new Map<number, { top: number; full: number }>();
            for (const m of marks) if (m.lead && m.s.kind !== 'ins') {
              const top = depthToY(Math.max(depthAt(track.coverage, m.s.pos), ...m.group.map(o => o.depth)));
              heightOf.set(m.s.pos, { top, full: baseline - top });
            }
            const pctOf = (o: VariantSite) => `${(o.vaf * 100).toFixed(o.vaf < 0.1 ? 1 : 0)}%`;
            return marks.map(({ s: st, cx, w, bp, room, below, lead, group }) => {
              const { top, full } = st.kind === 'ins' ? (() => { const t = depthToY(Math.max(depthAt(track.coverage, st.pos), st.depth)); return { top: t, full: baseline - t }; })() : heightOf.get(st.pos)!;
              const left = cx - w / 2, altH = full * st.vaf, under = full * Math.min(1, below);
              const total = group.reduce((a, o) => a + o.vaf, 0);
              const colr = siteColor(st);
              const size = Math.min(12, Math.max(9, (st.kind === 'ins' ? bp : w) / 3));
              const { short, named } = siteLabel2(group, pctOf);
              const widthOf = (t: string) => t.length * size * 0.62 + 4;
              const text = !lead ? null : (st.kind === 'ins' ? bp : w) >= 36 && room >= widthOf(named) ? named : room >= widthOf(short) ? short : null;
              return (
                <g key={`vaf${st.pos}${st.kind}${st.alt}`} style={{ cursor: pairPanel && pairPicking ? 'crosshair' : 'pointer' }}
                  onClick={ev => { ev.stopPropagation(); if (!panMoved.current) clickSite(track.sampleId, track.sampleName, st, ev); }}>
                  <title>{`${siteLabel(st)}\nclick for its summary`}</title>
                  {lead && <rect x={left - 1} y={top - 1} width={w + 2} height={full + 2} fill={INK.bg} opacity={0.9} />}
                  {lead && <rect x={left} y={top} width={w} height={Math.max(0, full * (1 - Math.min(1, total)))} fill="#8796a8" />}
                  <rect x={left} y={baseline - under - altH} width={w} height={altH} fill={colr} />
                  {text && <text x={cx} y={top - 5} textAnchor="middle" fontSize={size} fontWeight={700} fill={colr} stroke={INK.bg} strokeWidth={3} paintOrder="stroke">{text}</text>}
                </g>
              );
            });
          })()}
          {/* Read-count pills, drawn after every arc so no stroke paints over a number */}
          {arcs.filter(a => a.label).map(a => {
            const sc = a.labelScale, w = pillWidth(a) * sc, h = LABEL_H * sc;
            const lx = a.label!.x, ly = a.label!.y;
            const glyph = a.frame && a.frame.frame !== 'unknown' ? a.frame : null;
            const hideX = lx + w / 2 + (glyph ? FRAME_GLYPH_R * 2 + 6 : 0) + 9;
            return (
              <g key={`l-${a.key}`} pointerEvents="none">
                <rect x={lx - w / 2} y={ly - h / 2} width={w} height={h} rx={h / 2} fill={INK.bg} stroke={a.color} strokeWidth={1} />
                <text x={lx} y={ly + 3.5 * sc} textAnchor="middle" fill={INK.text} fontSize={9.5 * sc} fontWeight={700}>
                  {a.text}
                  {a.deltas.map((d, i) => <tspan key={i} fill={d.color}>{` ${d.text}`}</tspan>)}
                </text>
                {glyph && renderFrameGlyph(lx + w / 2 + FRAME_GLYPH_R + 3, ly, glyph, `fg-${a.key}`)}
                {/* hide button, shown while the arc is under the pointer */}
                {hoverArc === a.dragKey && (
                  <g pointerEvents="all" style={{ cursor: 'pointer' }} onMouseEnter={() => setHoverArc(a.dragKey)}
                    onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); hideArc(a.j, !!a.below); }}>
                    <title>Hide this arc (it still counts in the percentages; "hidden arcs · show" in the toolbar brings it back)</title>
                    <circle cx={hideX} cy={ly} r={6.5} fill={INK.bg} stroke={a.color} strokeWidth={1} />
                    <text x={hideX} y={ly + 3.5} textAnchor="middle" fill={a.color} fontSize={10} fontWeight={700}>×</text>
                  </g>
                )}
              </g>
            );
          })}
          {/* Intron-retention pills on the baseline (usage mode) */}
          {L.retention.map((r, i) => {
            const w = pillWidth(r);
            return (
              <g key={`ir-${i}`} onClick={r.onClick ? e => { e.stopPropagation(); r.onClick!(e); } : undefined} style={r.onClick ? { cursor: 'pointer' } : undefined}>
                <title>{r.title}{r.onClick ? r.hint ?? '\nclick for the consensus of the clipped sequences' : ''}</title>
                <rect x={r.x - w / 2} y={r.y - LABEL_H / 2} width={w} height={LABEL_H} rx={LABEL_H / 2} fill={INK.bg} stroke={r.color ?? RETENTION_COLOR} strokeWidth={1} />
                <text x={r.x} y={r.y + 3.5} textAnchor="middle" fill={r.color ?? RETENTION_COLOR} fontSize={9.5} fontWeight={700}>
                  {r.text}
                  {r.deltas.map((d, k) => <tspan key={k} fill={d.color}>{` ${d.text}`}</tspan>)}
                </text>
              </g>
            );
          })}
          {/* Split reads continuing on another chromosome: a thin stem from the breakpoint, leaving by the top of the track,
              the partner and the reads at its end (labels of close stems stacked on up to three lanes) */}
          {(() => {
            const lanes: [number, number][][] = [[], [], []];
            return [...L.exits].sort((a, b) => a.x - b.x).map(ex => {
              const w = ex.label.length * 5.6 + 12, x2 = ex.x + ex.dir * 14;
              const box: [number, number] = ex.dir > 0 ? [x2 - 2, x2 + w] : [x2 - w, x2 + 2];
              let lane = lanes.findIndex(l => l.every(([a, b]) => box[1] < a - 3 || box[0] > b + 3));
              if (lane < 0) lane = lanes.length - 1;
              lanes[lane].push(box);
              const yTop = yOff + labelBandH + L.strip + 2 + lane * 13;   // under the sample label
              const d = `M${ex.x},${baseline} C${ex.x},${yTop + (baseline - yTop) * 0.45} ${x2},${yTop + 18} ${x2},${yTop + 4}`;
              const sw = 1.2 + Math.min(2.2, Math.log10(Math.max(1, ex.e.count)));
              const open = (e: React.MouseEvent) => {
                e.stopPropagation();
                const p = svgPoint(e);
                setPopover(prev => (prev?.kind === 'trans' && prev.key === ex.key ? null : { kind: 'trans', key: ex.key, e: ex.e, j: { start: ex.e.pos, end: ex.e.pos + 1, count: ex.e.count } as JunctionArc, x: p.x, y: p.y }));
              };
              return (
                <g key={ex.key} style={{ cursor: 'pointer' }} onClick={open} onMouseDown={e => e.stopPropagation()} className="group">
                  <title>{ex.title}</title>
                  <path d={d} fill="none" stroke="transparent" strokeWidth={12} />
                  <path d={d} fill="none" stroke={LONG_RANGE_COLOR} strokeWidth={sw} strokeLinecap="round" opacity={0.9} className="group-hover:opacity-100" />
                  <path d={`M${x2 - 3.5},${yTop + 7} L${x2},${yTop + 2.5} L${x2 + 3.5},${yTop + 7}`} fill="none" stroke={LONG_RANGE_COLOR} strokeWidth={1.4} strokeLinecap="round" strokeLinejoin="round" />
                  <circle cx={ex.x} cy={baseline} r={2.2} fill={LONG_RANGE_COLOR} />
                  <text x={ex.dir > 0 ? x2 + 6 : x2 - 6} y={yTop + 6.5} textAnchor={ex.dir > 0 ? 'start' : 'end'} fill={LONG_RANGE_COLOR} fontSize={9.5} fontWeight={700}
                    stroke={INK.bg} strokeWidth={3} paintOrder="stroke">{ex.label}</text>
                </g>
              );
            });
          })()}
        </g>

        {L.variants > 0 && renderVariantTrack(L, baseline, clipId)}
        {L.methyl > 0 && renderMethylPanel(L, baseline + L.variants, clipId)}

        {/* Edge chevrons for arcs continuing beyond the window (drawn outside the clip) */}
        {arcs.filter(a => a.edge).map(a => {
          const e = a.edge!;
          const y = e.y;
          const d = e.side === 'left'
            ? `M${PLOT_LEFT - 1},${y} l-6,-4 v8 z`
            : `M${plotRight + 1},${y} l6,-4 v8 z`;
          return (
            <g key={`e-${a.key}`}>
              <title>{`${a.j.count.toLocaleString('en-US')} reads · ${e.title}`}</title>
              <path d={d} fill={a.color} />
            </g>
          );
        })}

        {/* Compact (autoscale without room for the bands): the name alone, inside the track, over the plot */}
        {compactLabels && L.covH > 0 && (
          <g transform={`translate(${PLOT_LEFT + 6}, ${yOff + 1})`} pointerEvents="none">
            <rect x={-3} y={0} width={Math.min(plotWidth - 12, track.sampleName.length * 5.6 + 26)} height={13} rx={3} fill={INK.bg} opacity={0.82} />
            <rect x={0} y={2.5} width={8} height={8} rx={2} fill={color} />
            <text x={12} y={10} fontSize={9.5} fill={INK.text} fontWeight={600}><title>{linkTitle || track.sampleName}</title>{shownName}{isPrimary ? <tspan fill={INK.faint} fontWeight={400}>{' · primary'}</tspan> : null}{link ? <tspan fill={color} fontWeight={400}>{link.sampleIds[0] === track.sampleId ? ' ⛓ reference' : ' ⛓'}</tspan> : null}</text>
          </g>
        )}
        {/* Sample label, in the band reserved above the junctions so it never sits on arcs or coverage */}
        {!(compactLabels && L.covH > 0) && <g transform={`translate(${PLOT_LEFT + 8}, ${yOff + 2})`}>
          <rect x={-4} y={-2} width={labelW} height={18} rx={4} fill={INK.bg} opacity={0.96} />
          <rect x={0} y={2} width={10} height={10} rx={2} fill={color} />
          <text x={15} y={11.5} fontSize={10.5}>
            <tspan fill={INK.text} fontWeight={600} data-condition={link ? label : undefined}>{shownName}<title>{linkTitle || track.sampleName}</title></tspan>
            {isPrimary && <tspan fill={INK.faint} fontSize={9}>{'  primary'}</tspan>}
            {linkNote && <tspan fill={color} fontSize={9} fontWeight={600} data-link-note>{linkNote}<title>{linkTitle}</title></tspan>}
            {gtexNote && <tspan fill={INK.faint} fontSize={9}>{gtexNote}</tspan>}
            {groupNote && <tspan fill={INK.faint} fontSize={9}>{groupNote}</tspan>}
            {axisNote && <tspan fill={INK.faint} fontSize={9}>{axisNote}</tspan>}
            {dnaNote && <tspan fill={INK.muted} fontSize={9} fontWeight={600}>{dnaNote}<title>{`Genomic DNA library: depth and reads only, no splicing (junction arcs, usage and retention are not drawn)${svDiag ? `\n\n${svDiag}` : ''}`}</title></tspan>}
            {L.balance && <tspan fill={L.balance.warn ? SNP_INDEL_COLOR : INK.faint} fontSize={9} fontWeight={L.balance.warn ? 700 : 400}>{L.balance.text}<title>{L.balance.title}</title></tspan>}
            {sampledNote && <tspan fill={SNP_INDEL_COLOR} fontSize={9} fontWeight={600}>{sampledNote}<title>{sampledTitle}</title></tspan>}

          </text>
          {/* Make primary chip (standalone): promote this sample to the first track */}
          {allowPrimarySwitch && !track.gtex && !track.group && idx > 0 && (
            <g data-export="skip" transform={`translate(${labelW + 52}, 0)`} style={{ cursor: 'pointer' }}
              onClick={e => { e.stopPropagation(); setPrimary(track.sampleId); onPrimaryChange?.(track.sampleId); }} onMouseDown={e => e.stopPropagation()}>
              <title>{`Make ${track.sampleName} the primary sample (first track; "unique" junctions are judged against the others)`}</title>
              <rect x={0} y={0} width={76} height={14} rx={7} fill={INK.bg} stroke={INK.faint} strokeWidth={0.8} />
              <text x={38} y={10} textAnchor="middle" fill={INK.muted} fontSize={8.5} fontWeight={600}>★ make primary</text>
            </g>
          )}
          {/* Reads chip: show this sample's alignments right under its coverage */}
          {!track.gtex && !track.group && (() => {
            const active = readsSampleIds.includes(track.sampleId);
            return (
              <g data-export="skip" transform={`translate(${labelW + 4}, 0)`} style={{ cursor: 'pointer' }}
                onClick={e => { e.stopPropagation(); toggleReadsOf(track.sampleId); }}
                onMouseDown={e => e.stopPropagation()}>
                <title>{active ? (readsOf[kindOf(track.sampleId)].all ? `Show only ${track.sampleName} reads` : 'Hide the reads track') : `Show ${track.sampleName} reads under this track`}</title>
                <rect x={0} y={0} width={44} height={14} rx={7} fill={active ? color : INK.bg} stroke={active ? color : INK.faint} strokeWidth={0.8} />
                <text x={22} y={10} textAnchor="middle" fill={active ? '#fff' : INK.muted} fontSize={8.5} fontWeight={600}>{active ? 'reads ✓' : 'reads'}</text>
              </g>
            );
          })()}
        </g>}
        {status && !gtexWarn && (
          (() => { const room = Math.max(20, Math.floor((plotWidth - labelW - 150) / 5.3)); return (
            <text x={plotRight - 6} y={yOff + 14} textAnchor="end" fill={status.color} fontSize={9.5}><title>{status.text}</title>{status.text.length > room ? `${status.text.slice(0, room - 1)}…` : status.text}</text>); })()
        )}
        {gtexWarn && (
          <g transform={`translate(${PLOT_LEFT + 8}, ${baseline - COVERAGE_H + Math.min(30, Math.max(12, COVERAGE_H - 4))})`}>
            <title>{gtexWarn}</title>
            <rect x={-4} y={-11} width={Math.min(plotWidth - 12, gtexWarn.length * 5.3 + 24)} height={15} rx={3} fill={INK.bg} opacity={0.92} />
            {/* an error in red; a note on partial data (junctions only) in grey */}
            <text x={0} y={0} fill={track.error ? UNIQUE_COLOR : INK.muted} fontSize={9}>{track.error ? '⚠' : 'ⓘ'} {gtexWarn.length > Math.floor((plotWidth - 40) / 5.3) ? gtexWarn.slice(0, Math.floor((plotWidth - 40) / 5.3) - 1) + '…' : gtexWarn}</text>
          </g>
        )}

        {/* the coverage's baseline: drag it to make every coverage taller or shorter */}
        {covOn && (
          <g data-export="skip" className="group" style={{ cursor: 'ns-resize' }} onPointerDown={startCoverageResize}>
            <title>Drag up or down to change the height of the coverage ({coverageH} px; also in the Depth section)</title>
            <rect x={PLOT_LEFT} y={baseline + 1} width={plotWidth} height={7} fill="transparent" />
            <rect x={PLOT_LEFT + plotWidth / 2 - 18} y={baseline + 3} width={36} height={3} rx={1.5} fill={INK.faint} className="opacity-0 group-hover:opacity-100 transition-opacity" />
          </g>
        )}
        {/* Remove (group tracks are managed in the groups dialog) */}
        {!track.group && (
          <g data-export="skip" style={{ cursor: 'pointer' }} onClick={() => removeTrack(track.sampleId)}>
            <title>Remove {track.sampleName}</title>
            <circle cx={plotRight + 16} cy={yOff + 12} r={8} fill={INK.bg} stroke={INK.grid} />
            <text x={plotRight + 16} y={yOff + 15.5} textAnchor="middle" fill={INK.muted} fontSize={12}>×</text>
          </g>
        )}
      </g>
    );
  };

  /** The sequence strip under the gene model (sequenceRows), or one line saying what it waits for. */
  const renderSequence = (yOff: number) => {
    const rows = sequenceRows(stripRef, yOff, 2);
    const bars = Math.min(SEQ_MAX_BP, Math.floor(plotWidth));
    const note = rows.drawn ? '' : baseNoneShown ? `reference sequence · ${baseNoneShown}` : seqSpan > bars || rows.note
      ? `reference sequence · zoom in below ${formatBp(bars)}${axis.segments ? ' displayed' : ''} to see the bases${tx?.cdsStart != null ? `, below ${formatBp(Math.floor(plotWidth / 2))} the amino acids` : ''}`
      : seqMiss ? 'reference sequence unavailable: add the FASTA, or check that the UCSC / Ensembl APIs are reachable' : 'reference sequence · loading…';
    const label = (y: number, h: number, text: string, title?: string) => h > 0 && (
      <text x={PLOT_LEFT - 6} y={y + h / 2 + 3} textAnchor="end" fill={INK.faint} fontSize={8.5}>{title && <title>{title}</title>}{text}</text>
    );
    return (
      <g key="sequence" fontFamily={FONT} data-sequence="">
        <defs><clipPath id={`${idPrefix}sashimi-clip-seq`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={seqPanelH} /></clipPath></defs>
        {rows.drawn ? (
          <>
            {rows.aaModels.map((m, i) => <g key={`aal${i}`}>{label(yOff + i * AA_ROW_H, AA_ROW_H, rows.aaModels.length > 1 ? (m.geneName.length > 9 ? `${m.geneName.slice(0, 8)}…` : m.geneName) : 'aa',
              `amino acids of ${m.geneName}'s ${m === tx ? (tx?.isMane ? 'MANE' : 'shown') : 'representative'} transcript (${m.transcriptId}, ${m.strand > 0 ? '+' : '−'} strand), codon by codon`)}</g>)}
            {label(yOff + rows.aaRowH, rows.revRowH, 'ref −', 'transcript strand (−): complement of the genomic bases, 5′→3′ left to right')}
            {label(yOff + rows.aaRowH + rows.revRowH, rows.seqRowH, rows.revRowH ? 'ref +' : 'ref')}
            <g clipPath={`url(#${idPrefix}sashimi-clip-seq)`}>{rows.els}</g>
          </>
        ) : (
          <text x={PLOT_LEFT + 8} y={yOff + SEQ_NOTE_H - 3.5} fill={INK.faint} fontSize={9}>{note}</text>
        )}
      </g>
    );
  };

  const renderTranscript = (yOff: number) => {
    // merged with the model's annotation file: its header first, the model under it, the file's entities after
    const top = mergedFile ? yOff + ANN_HEAD_H : yOff;
    const mergedFi = mergedFile ? annFiles.indexOf(mergedFile) : -1;
    const mergedRows = () => renderAnnTrack(mergedFile!, yOff, mergedFi, { rowsTop: top + mergedModelH, height: transcriptPanelH });
    const midY = top + TRANSCRIPT_H / 2 + 8;
    const exonH = 18, utrH = 9;
    if (mergedFile && (!tx || dnaOnly)) {
      return (
        <g fontFamily={FONT}>
          <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
          {!tx && <text x={PLOT_LEFT + 8} y={top + 12} fill={INK.muted} fontSize={10}>{`No transcript model for ${currentGeneName}${transcriptMissing ? `: ${transcriptMissing}` : ''}`}</text>}
          {mergedRows()}
        </g>
      );
    }
    if (!tx && geneless) {
      // no gene model: a header line like the DNA one (why there is none, and how many genes the window shows), then the
      // window's genes, drawn and packed as neighbouring genes
      const shown = neighbourRows.reduce((n, r) => n + r.length, 0);
      const loaded = neighbours?.chrom === currentChrom;
      // a locus: none there, or the opening lookup failed (said until the window's genes come, or fail with their own error)
      const atLocus = !parseLocus(currentGeneName, ds.contigs?.()) ? `no transcript model for ${currentGeneName}: ${transcriptMissing} · `
        : /^no /.test(String(transcriptMissing)) ? `none at ${currentGeneName} · ` : loaded || neighbourError ? '' : `${transcriptMissing} · `;
      return (
        <g fontFamily={FONT}>
          <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
          <text x={PLOT_LEFT + 8} y={yOff + 14} fontSize={10} fill={INK.muted}>
            genes · {atLocus}{neighbourError
              ? <tspan fill={UNIQUE_COLOR}>the genes of the window are unavailable: {neighbourError}</tspan>
              : !loaded ? 'looking up the genes of the window…' : shown ? `${shown} gene${shown > 1 ? 's' : ''} in view` : 'no gene in view'}
          </text>
          <defs><clipPath id={`${idPrefix}sashimi-clip-tx`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} /></clipPath></defs>
          <g clipPath={`url(#${idPrefix}sashimi-clip-tx)`}>
            {neighbourRows.map((row, ri) => renderNeighbourRow(row, yOff + DNA_TX_HEAD_H + ri * NEIGHBOUR_ROW_H))}
          </g>
        </g>
      );
    }
    if (!tx) {
      return (
        <text x={PLOT_LEFT + 4} y={yOff + 20} fill={INK.muted} fontSize={11} fontFamily={FONT}>
          {transcriptMissing ? `No transcript model for ${currentGeneName}: ${transcriptMissing}` : 'Loading transcript…'}
        </text>
      );
    }
    if (dnaOnly) {
      return (
        <g fontFamily={FONT}>
          <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
          <text x={PLOT_LEFT + 8} y={yOff + 14} fontSize={10} fill={INK.muted}>
            genes · {tx.geneName} {tx.transcriptId} · {modelKindLabel(tx)} · {tx.strand > 0 ? '+' : '−'} strand · {tx.exons.length} exons{tx.cdsStart == null ? ' · non-coding' : ''}
          </text>
          {tx.strand < 0 && (
            <text x={plotRight - 6} y={yOff + 14} textAnchor="end" fill={INK.muted} fontSize={9.5}>
              <title>{`${tx.geneName} is transcribed from the minus strand. Every shown sample is genomic DNA, so the axis keeps the genomic orientation (positions increase to the right, as in IGV).`}</title>
              genomic orientation, positions increase to the right
            </text>
          )}
          {neighbourError && <text x={plotRight - 6} y={yOff + (tx.strand < 0 ? 26 : 14)} textAnchor="end" fill={UNIQUE_COLOR} fontSize={9}>neighbouring genes unavailable: {neighbourError}</text>}
          <defs><clipPath id={`${idPrefix}sashimi-clip-tx`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} /></clipPath></defs>
          <g clipPath={`url(#${idPrefix}sashimi-clip-tx)`}>
            {neighbourRows.map((row, ri) => renderNeighbourRow(row, yOff + DNA_TX_HEAD_H + ri * NEIGHBOUR_ROW_H))}
          </g>
        </g>
      );
    }
    const gA = scale.x(tx.start), gB = scale.x(tx.end);
    const gLeft = Math.max(PLOT_LEFT, Math.min(gA, gB)), gRight = Math.min(plotRight, Math.max(gA, gB));

    // Direction chevrons every 56 px along the intron line, pointing where the gene's 3′ end lies on screen: always
    // right after the flip of a minus-strand gene's axis, but left for one drawn on the genomic axis (DNA samples only)
    const arrows: JSX.Element[] = [];
    const toRight = (tx.strand > 0) !== reverse;
    for (let ax = gLeft + 28; ax < gRight - 8; ax += 56) {
      const d = toRight ? `M${ax - 2.5},${midY - 3.5} L${ax + 2.5},${midY} L${ax - 2.5},${midY + 3.5}` : `M${ax + 2.5},${midY - 3.5} L${ax - 2.5},${midY} L${ax + 2.5},${midY + 3.5}`;
      arrows.push(<path key={`arr${ax}`} d={d} fill="none" stroke={INK.intron} strokeWidth={1.2} />);
    }

    // Exon boxes: CDS at full height, UTR portions at half height
    const boxes: JSX.Element[] = [];
    const openExon = (ex: { start: number; end: number; rank: number }, e: React.MouseEvent) => {
      e.stopPropagation();
      const p = svgPoint(e);
      setPopover(prev => (prev?.kind === 'exon' && prev.exon.rank === ex.rank ? null : { kind: 'exon', exon: ex, x: p.x, y: p.y }));
    };
    const box = (ex: { start: number; end: number; rank: number }, s: number, e: number, h: number, fill: string, key: string) => {
      const a = scale.x(s), b = scale.x(e);
      const left = Math.min(a, b), w = Math.max(1, Math.abs(b - a));
      if (left > plotRight || left + w < PLOT_LEFT) return;
      boxes.push(<rect key={key} x={left} y={midY - h / 2} width={w} height={h} fill={fill} rx={1.5} style={{ cursor: 'pointer' }}
        onMouseDown={ev => ev.stopPropagation()} onClick={ev => openExon(ex, ev)} />);
    };
    const phases = new Map(exonPhases(tx).map(p => [p.rank, p]));
    for (const ex of tx.exons) {
      if (tx.cdsStart == null || tx.cdsEnd == null) { box(ex, ex.start, ex.end, exonH, INK.exon, `x${ex.rank}`); continue; }
      const cs = Math.max(ex.start, tx.cdsStart), ce = Math.min(ex.end, tx.cdsEnd);
      if (ce > cs) box(ex, cs, ce, exonH, INK.exon, `c${ex.rank}`);
      // a small frameshift sign above an exon whose skipping shifts the reading frame (first and last coding exons excepted: they hold the start or stop codon)
      const ph = phases.get(ex.rank);
      if (ce > cs && ph && !ph.symmetric && !ph.hasStart && !ph.hasStop) {
        const a = scale.x(cs), b = scale.x(ce);
        const cx = (a + b) / 2, cy = midY - exonH / 2 - 6, r = 4;
        if (cx >= PLOT_LEFT && cx <= plotRight) boxes.push(
          <g key={`fs${ex.rank}`} style={{ cursor: 'pointer' }} onMouseDown={ev => ev.stopPropagation()} onClick={ev => openExon(ex, ev)}>
            <title>{`Exon ${ex.rank} · ${phaseTitle(ph)}`}</title>
            <circle cx={cx} cy={cy} r={r} fill={FRAME_OUT_COLOR} stroke="#ffffff" strokeWidth={1} />
            <rect x={cx - r * 0.62} y={cy - 1} width={r * 1.24} height={2} rx={1} fill="#ffffff" />
          </g>);
      }
      if (ex.start < Math.min(ex.end, tx.cdsStart)) box(ex, ex.start, Math.min(ex.end, tx.cdsStart), utrH, INK.utr, `u5${ex.rank}`);
      if (Math.max(ex.start, tx.cdsEnd) < ex.end) box(ex, Math.max(ex.start, tx.cdsEnd), ex.end, utrH, INK.utr, `u3${ex.rank}`);
    }

    const introns = intronsOf(tx);
    const txLabel = `${tx.transcriptId}${plotWidth < 520 ? '' : ` · ${modelKindLabel(tx)} · ${tx.strand > 0 ? '+' : '−'} strand · ${tx.exons.length} exons${tx.cdsStart == null ? ' · non-coding' : ''}`}`;
    return (
      <g fontFamily={FONT}>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={top + 14} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>{tx.geneName}</tspan>
          <tspan fill={INK.muted}>{'  '}{txLabel}</tspan>
        </text>
        {reverse && (
          <text x={plotRight - 6} y={top + 14} textAnchor="end" fill={UNIQUE_COLOR} fontSize={9.5} fontWeight={700}>
            <title>{`${tx.geneName} is transcribed from the minus strand. The axis is reversed so that the transcript reads 5′→3′ from left to right: genomic positions decrease towards the right, which is the opposite of IGV and of the UCSC browser. Reference bases in the reads track are shown on both strands.`}</title>
            {/* a narrow plot (a phone, a side panel open): the short form, so that it does not run over the gene's name (~5.7 px a character, the sentence ~560 px) */}
            {plotWidth < 520 || `${tx.geneName}  ${txLabel}`.length * 5.7 + 575 > plotWidth ? '⚠ − strand, axis reversed' : '⚠ antisense gene (− strand): axis reversed, 5′→3′ left to right, genomic positions decrease to the right'}
          </text>
        )}
        {!reverse && tx.strand < 0 && (
          <text x={plotRight - 6} y={top + 14} textAnchor="end" fill={INK.muted} fontSize={9.5}>
            <title>{`${tx.geneName} is transcribed from the minus strand. Every shown sample is genomic DNA, so the axis keeps the genomic orientation (positions increase to the right, as in IGV): the transcript reads 3′→5′ from left to right.`}</title>
            − strand gene · genomic orientation, positions increase to the right
          </text>
        )}
        {neighbourError && !mergedFile && <text x={plotRight - 6} y={yOff + (tx.strand < 0 ? 26 : 14)} textAnchor="end" fill={UNIQUE_COLOR} fontSize={9}>neighbouring genes unavailable: {neighbourError}</text>}
        <defs><clipPath id={`${idPrefix}sashimi-clip-tx`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={transcriptPanelH} /></clipPath></defs>
        <g clipPath={`url(#${idPrefix}sashimi-clip-tx)`}>
        {gRight > gLeft && <line x1={gLeft} y1={midY} x2={gRight} y2={midY} stroke={INK.intron} strokeWidth={1.5} />}
        {mergedL?.query && annChildren(mergedL.query, midY, 'qch', 8)}
        {arrows}
        {/* Intron lengths (equal-intron mode only, where the axis no longer tells) */}
        {axis.kind === 'equal-intron' && introns.map(i => {
          const a = scale.x(i.start), b = scale.x(i.end);
          const w = Math.abs(b - a), mx = (a + b) / 2;
          if (w < 30 || mx < PLOT_LEFT || mx > plotRight) return null;
          return <text key={`il${i.start}`} x={mx} y={midY - 12} textAnchor="middle" fill={INK.faint} fontSize={8.5}>{formatBp(i.end - i.start)}</text>;
        })}
        {boxes}
        {/* the introns removed, neighbouring exons touch: a hairline tells them apart */}
        {noIntrons && introns.map(i => { const x = scale.x(i.start); return x > PLOT_LEFT && x < plotRight ? <line key={`jn${i.start}`} x1={x} y1={midY - exonH / 2} x2={x} y2={midY + exonH / 2} stroke={INK.bg} strokeWidth={1} pointerEvents="none" /> : null; })}
        {tx.exons.map(ex => {
          const inCds = tx.cdsStart != null && tx.cdsEnd != null && ex.end > tx.cdsStart && ex.start < tx.cdsEnd;
          // Centre the number on the coding part, so it never straddles the CDS/UTR step
          const s0 = inCds ? Math.max(ex.start, tx.cdsStart!) : ex.start;
          const e0 = inCds ? Math.min(ex.end, tx.cdsEnd!) : ex.end;
          const a = scale.x(s0), b = scale.x(e0);
          const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
          const w = right - left;
          const cx = left + w / 2;
          if (w < 14) return null;
          return (
            <g key={`n${ex.rank}`} style={{ cursor: 'pointer' }} onMouseDown={ev => ev.stopPropagation()} onClick={ev => openExon(ex, ev)}>
              <title>{`Exon ${ex.rank} · ${currentChrom}:${(ex.start + 1).toLocaleString('en-US')}-${ex.end.toLocaleString('en-US')} · ${ex.end - ex.start} bp${phases.get(ex.rank) ? ` · ${phaseTitle(phases.get(ex.rank)!)}` : ''} · click for ψ`}</title>
              <text x={cx} y={inCds ? midY + 3.5 : midY + 20} textAnchor="middle" fill={inCds ? '#ffffff' : INK.muted} fontSize={8.5} fontWeight={600}>{ex.rank}</text>
            </g>
          );
        })}
        {!mergedFile && neighbourRows.map((row, ri) => renderNeighbourRow(row, yOff + TRANSCRIPT_H + ri * NEIGHBOUR_ROW_H))}
        </g>
        {mergedFile && mergedRows()}
      </g>
    );
  };

  /** One row of neighbouring genes: exons (CDS tall, UTR short), a line with chevrons in the gene's own direction, and a name pill. */
  /** An entity's sub-entities (not its transcripts: a TF binding site, a promoter) as thin boxes on its line, with their tooltip. */
  const annChildren = (it: TrackItem, mid: number, key: string, hh = 6): JSX.Element[] => {
    const plotRight = PLOT_LEFT + plotWidth;
    return (it.children ?? []).map((c, k) => {
      const xa = scale.x(c.start), xb = scale.x(c.end);
      const l = Math.max(PLOT_LEFT, Math.min(xa, xb)), r = Math.min(plotRight, Math.max(xa, xb));
      if (r < l) return null;
      const color = c.color ?? annTypeColor(c.type);
      return (
        <g key={`${key}-${k}`}>
          <title>{`${c.type} · ${c.name}\n${currentChrom}:${(c.start + 1).toLocaleString('en-US')}-${c.end.toLocaleString('en-US')} · ${formatBp(c.end - c.start)} · ${c.strand > 0 ? '+ strand' : c.strand < 0 ? '− strand' : 'no strand'}\npart of ${it.name}${c.attrs ? `\n${c.attrs.replace(/;\s*/g, '; ')}` : ''}`}</title>
          <rect x={l} y={mid - hh / 2} width={Math.max(2, r - l)} height={hh} fill={color} rx={1} opacity={0.9} />
        </g>
      );
    }).filter((x): x is JSX.Element => !!x);
  };

  /** One annotation file's track: a header (file, count, fold / unfold, hide), then its entities, row by row. */
  const renderAnnTrack = (file: string, yOff: number, fi: number, merged?: { rowsTop: number; height: number }) => {
    const h = merged ? merged.height : annotH[`ann:${file}`];
    const rowsTop = merged ? merged.rowsTop : yOff + ANN_HEAD_H;
    const L = annLayout.get(file) ?? { rows: [], total: 0, dropped: 0 };
    const plotRight = PLOT_LEFT + plotWidth;
    const expanded = expandedAnnTracks.includes(file);
    const status = annStatus.tooWide ? `zoom in below ${formatBp(ANN_MAX_WINDOW)} to draw its entities`
      : annStatus.error ? annStatus.error
      : !(annData && annData.chrom === currentChrom && annData.start <= viewStart && annData.end >= viewEnd) ? 'loading…'
      : `${L.total.toLocaleString('en-US')} entit${L.total === 1 ? 'y' : 'ies'} in view${L.total ? ' · hover for details, click to zoom to one' : ''}`;
    const els: JSX.Element[] = [];
    L.rows.forEach((row, ri) => row.forEach((u, ui) => {
      const it = u.item, mid = rowsTop + ri * ANN_ROW_H + ANN_ROW_H / 2;
      const color = it.color ?? (GENE_LIKE.test(it.type) ? (tx && it.strand !== 0 && it.strand !== tx.strand ? ANTISENSE_COLOR : SAME_SENSE_COLOR) : annTypeColor(it.type));
      const parts: JSX.Element[] = [];
      const xa0 = scale.x(u.start), xb0 = scale.x(u.end);
      const left = Math.max(PLOT_LEFT, Math.min(xa0, xb0)), right = Math.min(plotRight, Math.max(xa0, xb0));
      if (u.blocks.length > 1 && right > left) parts.push(<line key="l" x1={left} y1={mid} x2={right} y2={mid} stroke={color} strokeWidth={1.2} opacity={0.8} />);
      const toRight = (it.strand > 0) !== reverse;
      const chevron = (ax: number, stroke: string, k: string) => parts.push(<path key={k} d={toRight ? `M${ax - 2.5},${mid - 3} L${ax + 2.5},${mid} L${ax - 2.5},${mid + 3}` : `M${ax + 2.5},${mid - 3} L${ax - 2.5},${mid} L${ax + 2.5},${mid + 3}`} fill="none" stroke={stroke} strokeWidth={1.2} />);
      if (it.strand !== 0 && u.blocks.length > 1) for (let ax = left + 22; ax < right - 6; ax += 48) chevron(ax, color, `a${ax}`);
      const box = (s0: number, e0: number, hh: number, k: string) => {
        const xa = scale.x(s0), xb = scale.x(e0);
        const l = Math.max(PLOT_LEFT, Math.min(xa, xb)), r = Math.min(plotRight, Math.max(xa, xb));
        if (r < l) return;
        parts.push(<rect key={k} x={l} y={mid - hh / 2} width={Math.max(1, r - l)} height={hh} fill={color} rx={1} />);
      };
      u.blocks.forEach(([bs, be], k) => {
        if (u.cdsStart == null || u.cdsEnd == null) { box(bs, be, 10, `x${k}`); return; }
        const cs = Math.max(bs, u.cdsStart), ce = Math.min(be, u.cdsEnd);
        if (ce > cs) box(cs, ce, 12, `c${k}`);
        if (bs < Math.min(be, u.cdsStart)) box(bs, Math.min(be, u.cdsStart), 6, `u5${k}`);
        if (Math.max(bs, u.cdsEnd) < be) box(Math.max(bs, u.cdsEnd), be, 6, `u3${k}`);
      });
      // one block with a strand (a BED line, a repeat): white chevrons on it
      if (it.strand !== 0 && u.blocks.length === 1) for (let ax = left + 10; ax < right - 6; ax += 30) chevron(ax, '#fff', `w${ax}`);
      // its sub-entities (a TF binding site), on its row
      if (u.tx == null || u.tx === 0) parts.push(...annChildren(it, mid, `ch${ui}`));
      const name = u.label.length > 40 ? `${u.label.slice(0, 39)}…` : u.label;
      const lw = name.length * 5.6 + 10;
      const lx = right + 4 + lw <= plotRight ? right + 4 : left - lw - 4 >= PLOT_LEFT ? left - lw - 4 : Math.max(PLOT_LEFT + 3, Math.min(left, plotRight - lw - 3));
      const t = u.tx != null ? it.txs[u.tx] : it.txs[it.shown];
      const nEx = u.blocks.length;
      const title = `${it.name}${u.tx != null ? ` · ${t.name}` : ''} · ${it.type}${t && t.biotype && t.biotype !== it.type && it.type !== 'bed' ? ` (${t.biotype})` : ''}\n` +
        `${currentChrom}:${(u.start + 1).toLocaleString('en-US')}-${u.end.toLocaleString('en-US')} · ${formatBp(u.end - u.start)} · ${it.strand > 0 ? '+ strand' : it.strand < 0 ? '− strand' : 'no strand'}${it.score != null ? ` · score ${it.score}` : ''}\n` +
        (it.txs.length > 1 ? (u.tx != null ? `${nEx} exon${nEx === 1 ? '' : 's'} · one of ${it.txs.length} transcripts` : `${it.txs.length} transcripts, their exons merged (unfold the track for each)`) : nEx > 1 ? `${nEx} exons${u.cdsStart != null ? ' · coding' : ''}` : '') +
        (it.attrs ? `\n${it.attrs.replace(/;\s*/g, '; ')}` : '') + `\n${file}`;
      els.push(
        <g key={`${ri}-${ui}-${it.key}-${u.tx ?? 'f'}`} style={{ cursor: 'zoom-in' }}
          onClick={e => { e.stopPropagation(); void goToLocus({ chrom: currentChrom, start: u.start + 1, end: u.end }, Math.round((u.end - u.start) * 0.1)); }}>
          <title>{title}</title>
          <rect x={Math.min(left, lx) - 2} y={mid - ANN_ROW_H / 2} width={Math.max(right, lx + lw) - Math.min(left, lx) + 4} height={ANN_ROW_H} fill="transparent" />
          {parts}
          <rect x={lx} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.92} stroke={color} strokeWidth={0.6} />
          <text x={lx + 5} y={mid + 3.5} fill={color} fontSize={9} fontWeight={700}>{name}</text>
        </g>,
      );
    }));
    return (
      <g key={`ann-${file}`} fontFamily={FONT}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-ann-${fi}`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} /></clipPath></defs>
        {!merged && <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />}
        <text x={PLOT_LEFT + 8} y={yOff + 13} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>{file}</tspan>
          <tspan fill={annStatus.error ? UNIQUE_COLOR : INK.muted}>{'  '}{status}</tspan>
          <tspan fill={INK.muted}>{'  ·  '}</tspan>
          <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setExpandedAnnTracks(p => (expanded ? p.filter(x => x !== file) : [...p, file])); }}>
            {expanded ? 'fold' : 'unfold'}<title>{expanded ? 'One row per gene, its transcripts merged' : 'One row per transcript'}</title>
          </tspan>
          <tspan fill={INK.muted}>{'  ·  '}</tspan>
          <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setHiddenAnnTracks(p => [...p, file]); }}>
            hide<title>Hide this track (the ⋯ menu shows it again; saved with the session)</title>
          </tspan>
        </text>
        <g clipPath={`url(#${idPrefix}sashimi-clip-ann-${fi})`}>{els}</g>
        {L.dropped > 0 && <text x={PLOT_LEFT + 8} y={yOff + h - 5} fontSize={9} fill={INK.muted}>{`+${L.dropped.toLocaleString('en-US')} more not drawn (${expanded ? ANN_MAX_ROWS_EXPANDED : ANN_MAX_ROWS} rows at most): zoom in${expanded ? ' or fold the track' : ''}`}</text>}
      </g>
    );
  };

  /**
   * A VCF track: the sample's alleles as lollipops, on the genome (at their position) or on the protein of the transcript
   * shown (at their residue; a non-coding allele at its exon join, UTR at the ends), its domains under them. Half disc:
   * heterozygous; full: homozygous or hemizygous (or a file without samples); dashed: FILTER not PASS; colour: the
   * consequence on the transcript shown. A click opens its panel on the right.
   */
  const renderVcfTrack = (key: string, yOff: number, ti: number, pl?: ProtPlace) => {
    const L = vcfLayout(key);
    const { file, sample, sIdx, d, placed, dense, status } = L;
    const h = annotH[key];
    const plotRight = PLOT_LEFT + plotWidth;
    // on the protein track (`pl`): the discs in the track's lanes, loss of function above the protein, missense and in-frame
    // below it, their stems reaching it, the other classes on it; else the lollipops stand on the track's floor
    const onBar = !!pl;
    const up0 = pl?.up ?? 0, dn0 = pl?.dn ?? 0, barMid = pl ? (pl.barTop + pl.barBot) / 2 : 0;
    const base = yOff + h - 9;
    let level = 0;
    const els: JSX.Element[] = [];
    /** on the protein: the stems, drawn under every track's marks */
    const stems: JSX.Element[] = [];
    // too many alleles for a disc each (`dense`, vcfLayout): a histogram of 4-px bins stacked by consequence class, on a
    // log scale, and nothing else (no disc, no name); a bin's tooltip counts it and names its high-impact alleles, a click zooms in to it
    if (dense) {
      const BIN = 4, top = yOff + 18, H = Math.max(8, pl ? Math.max(pl.upH, pl.dnH) - 6 : base - top - 9);
      const isHigh = (it: VcfItem) => it.cons.cat === 'stop' || it.cons.cat === 'frameshift' || it.cons.terms.some(t => t === 'splice_donor_variant' || t === 'splice_acceptor_variant');
      type Bin = { n: number; by: Partial<Record<ConsCat, number>>; het: number; hom: number; lo: number; hi: number; aaLo: number; aaHi: number; high: VcfItem[]; cls: number[] };
      const bins = new Map<number, Bin>();
      for (const { it, x } of placed) {
        const k = Math.floor((x - PLOT_LEFT) / BIN);
        let b = bins.get(k);
        if (!b) bins.set(k, b = { n: 0, by: {}, het: 0, hom: 0, lo: Infinity, hi: -Infinity, aaLo: Infinity, aaHi: -Infinity, high: [], cls: [0, 0, 0, 0, 0, 0] });
        b.n++; b.by[it.cons.cat] = (b.by[it.cons.cat] ?? 0) + 1;
        if (L.isDb) b.cls[Math.max(0, Math.min(5, dbClassOf(file, it.rec) ?? 0))]++;
        const z = sIdx >= 0 ? zygosityOf(it.rec, sIdx, it.a) : null;
        if (z === 'het') b.het++; else if (z) b.hom++;
        b.lo = Math.min(b.lo, it.span[0]); b.hi = Math.max(b.hi, it.span[1]);
        if (it.cons.aa != null) { b.aaLo = Math.min(b.aaLo, it.cons.aa); b.aaHi = Math.max(b.aaHi, it.cons.aa); }
        if (isHigh(it)) b.high.push(it);
      }
      // on the protein each side scaled by itself: loss of function above, missense and in-frame below
      const upOf = (b: Bin) => CONS_CATS.reduce((t, c) => t + (VCF_LOF.has(c.k) ? b.by[c.k] ?? 0 : 0), 0);
      const dnOf = (b: Bin) => (b.by.missense ?? 0) + (b.by.inframe ?? 0);
      let maxN = 1;
      for (const b of bins.values()) maxN = Math.max(maxN, onBar ? Math.max(upOf(b), dnOf(b)) : b.n);
      const select = (it: VcfItem) => setVcfSel({ file, header: (d as { header: VcfHeader }).header, rec: it.rec, a: it.a, sampleIdx: sIdx >= 0 ? sIdx : null });
      for (const [k, b] of bins) {
        const x0 = PLOT_LEFT + k * BIN, hOf = (n: number) => (n > 0 ? Math.max(2, (H * Math.log1p(n)) / Math.log1p(maxN)) : 0);
        const segs: JSX.Element[] = [];
        if (!onBar && L.isDb) {
          // a database: stacked by class, pathogenic at the foot
          let y = base;
          const hh = hOf(b.n);
          for (const c of [5, 4, 3, 2, 1, 0]) {
            const m = b.cls[c];
            if (!m) continue;
            const sh = (hh * m) / b.n;
            y -= sh;
            segs.push(<rect key={`c${c}`} x={x0} y={y} width={BIN - 0.6} height={sh} fill={VDB_CLASS[c].color} opacity={c ? 1 : 0.5} />);
          }
        } else if (!onBar) {
          let y = base;
          const hh = hOf(b.n);
          for (const c of CONS_CATS) {
            const m = b.by[c.k];
            if (!m) continue;
            const sh = (hh * m) / b.n;
            y -= sh;
            segs.push(<rect key={c.k} x={x0} y={y} width={BIN - 0.6} height={sh} fill={c.color} />);
          }
        } else {
          const nu = upOf(b), nd = dnOf(b), hu = hOf(nu), hd = hOf(nd);
          let yu = up0, yd = dn0;
          for (const c of CONS_CATS) {
            const m = b.by[c.k];
            if (!m) continue;
            if (VCF_LOF.has(c.k)) { const sh = (hu * m) / nu; yu -= sh; segs.push(<rect key={c.k} x={x0} y={yu} width={BIN - 0.6} height={sh} fill={c.color} />); }
            else if (c.k === 'missense' || c.k === 'inframe') { const sh = (hd * m) / nd; segs.push(<rect key={c.k} x={x0} y={yd} width={BIN - 0.6} height={sh} fill={c.color} />); yd += sh; }
          }
        }
        const where = `${b.aaLo <= b.aaHi && onProtein ? `residues ${b.aaLo}–${b.aaHi} · ` : ''}${currentChrom}:${(b.lo + 1).toLocaleString('en-US')}-${b.hi.toLocaleString('en-US')}`;
        const title = `${b.n.toLocaleString('en-US')} allele${b.n === 1 ? '' : 's'} · ${where}\n${CONS_CATS.filter(c => b.by[c.k]).map(c => `${c.label} ${b.by[c.k]}`).join(' · ')}${L.isDb ? `\nclasses: ${[5, 4, 3, 2, 1, 0].filter(c => b.cls[c]).map(c => `C${c || '–'} ${b.cls[c]}`).join(' · ')}` : ''}${
          sIdx >= 0 ? `\n${sample}: ${b.het} heterozygous, ${b.hom} homozygous / hemizygous` : ''}${b.high.length ? `\nhigh impact: ${b.high.slice(0, 6).map(it => it.cons.hgvsp?.replace(/^[^:]*:/, '') ?? it.cons.hgvsc ?? `${it.rec.pos} ${it.rec.ref}>${it.rec.alts[it.a - 1]}`).join(', ')}${b.high.length > 6 ? '…' : ''}` : ''}\n${
          'click: zoom in to it'}`;
        els.push(
          <g key={`b${k}`} data-vcf-bin style={{ cursor: 'zoom-in' }}
            onClick={e => { e.stopPropagation(); void goToLocus({ chrom: currentChrom, start: b.lo + 1, end: Math.max(b.lo + 1, b.hi) }, Math.max(50, Math.round((b.hi - b.lo) * 0.5))); }}>
            <title>{title}</title>
            {pl ? <>
              {pl.upH > 0 && <rect x={x0 - 0.5} y={pl.up - pl.upH} width={BIN} height={pl.upH} fill="transparent" />}
              {pl.dnH > 0 && <rect x={x0 - 0.5} y={pl.dn} width={BIN} height={pl.dnH} fill="transparent" />}
            </> : <rect x={x0 - 0.5} y={top} width={BIN} height={base - top} fill="transparent" />}
            {segs}
          </g>,
        );
      }
    }
    // each allele's name in the band beyond the discs (vcfLayout): its c. name on the genome, its p. name on the protein
    const levels = L.levels, labelAt = new Map(L.labels.map(l => [l.j, l]));
    const bandBottom = pl ? pl.up - pl.upH + L.band : yOff + 18 + L.band, bandTop = pl ? pl.dn + pl.dnH - L.bandDown : 0;
    // alleles wider than a few pixels (structural variants to their END): a bar over their span in view; on the genome
    // under the floor, overlapping ones in two lanes (the wider first in the upper one)
    const spanPx = new Map<number, { l: number; r: number; lane: number }>();
    if (!dense) {
      const ends: number[] = [];
      placed.map(({ it }, j) => {
        // a structural allele: the bases it changes (after its padding base), not its record's span
        const ev = svEvent(it.al, it.span), xa = scale.x(ev ? ev.start : it.span[0]), xb = scale.x(ev ? ev.end : it.span[1]);
        return { j, l: Math.max(PLOT_LEFT, Math.min(xa, xb)), r: Math.min(plotRight, Math.max(xa, xb)) };
      }).filter(b => b.r - b.l >= 4).sort((p, q) => (q.r - q.l) - (p.r - p.l)).forEach(b => {
        let lane = ends.findIndex(e => e <= b.l);
        if (lane < 0) { lane = Math.min(1, ends.length); }
        ends[lane] = Math.max(ends[lane] ?? 0, b.r);
        spanPx.set(b.j, { l: b.l, r: b.r, lane });
      });
    }
    if (!dense) placed.forEach(({ it, x }, j) => {
      level = levels[j];
      const c = CONS[it.cons.cat], z = sIdx >= 0 ? zygosityOf(it.rec, sIdx, it.a) : 'hom';
      const sel = L.isSel(it);
      const sd = L.sides[j], dn = onBar && sd === 'down', on = onBar && sd === 'on';
      const b0 = !onBar ? base : dn ? dn0 : on ? barMid : up0;
      const r = (sel ? L.r0 * 1.4 : L.r0) * (on ? 0.75 : 1), cy = on ? barMid : dn ? b0 + L.gap + level * L.step : b0 - L.gap - level * L.step, pass = filterPassed(it.rec);
      const dbv = ds.dbVariantOf?.(file, it.rec), dbCls = dbv ? latestClass(dbv) ?? 0 : null;
      // a database variant whose stored bases the genome contradicts (variantDb.ts: INFO DBREF): drawn on the genome's, ringed
      const dbRef = dbv ? it.rec.info.DBREF : undefined;
      const dbLine = dbv ? `\nvariant database: class ${dbCls || '–'} (${VDB_CLASS[dbCls ?? 0]?.name ?? dbCls}) · ${dbv.history.length} classification${dbv.history.length === 1 ? '' : 's'}${dbv.patients.length ? ` · ${dbv.patients.length} patient${dbv.patients.length === 1 ? '' : 's'}` : ''} · ${dbv.assembly} ${dbv.g}${dbRef ? `\n⚠ the database stores ${dbRef} there, the genome holds ${it.rec.info.GREF ?? '?'} (wrong build or entry?)` : ''}` : '';
      const title = `${it.cons.hgvsp?.replace(/^[^:]*:/, '') ?? ''}${it.cons.hgvsp ? '  ' : ''}${it.cons.hgvsc ?? svWhere(it.rec.chrom, it.al, it.span) ?? `${it.rec.chrom}:${it.rec.pos} ${it.rec.ref}>${it.rec.alts[it.a - 1]}`}\n${it.cons.terms.map(termText).join(', ')}${it.cons.where ? ` · ${it.cons.where}` : ''} (${it.cons.source === 'file' ? 'from the file' : 'computed'} on ${it.cons.transcript || 'no transcript'})${dbLine}\n` +
        `${sIdx >= 0 ? `${sample}: ${z === 'het' ? 'heterozygous' : z === 'hom' ? 'homozygous' : 'hemizygous'} · ` : ''}QUAL ${it.rec.qual ?? '.'} · ${it.rec.filter}${it.rec.id && it.rec.id !== '.' ? ` · ${it.rec.id}` : ''}${(() => { const f = freqOfItem(it), api = apiFreqOf(it); return f != null ? ` · gnomAD AF ${f < 0.001 && f > 0 ? f.toExponential(1) : f.toFixed(4)}${api ? ` (API ${api.version})` : ''}` : api === null ? ' · not in gnomAD' : ''; })()}${(() => { const c = caddOfItem(it); return c ? ` · CADD ${c.value.toFixed(1)}${c.source === 'api' ? ' (CADD 1.7, UCSC)' : ''}` : ''; })()}\nclick for its details and the NMD test`;
      if (pl && !on) stems.push(<line key={`${key}-${j}`} x1={x} y1={dn ? pl.barBot - 3 : pl.barTop + 3} x2={x} y2={dn ? cy - r : cy + r} stroke={c.color} strokeOpacity={0.45} strokeWidth={1.1} />);
      els.push(
        <g key={`${j}-${it.rec.pos}-${it.a}`} style={{ cursor: 'pointer' }} data-vcf-dot
          onClick={e => { e.stopPropagation(); setVcfSel({ file, header: (d as { header: VcfHeader }).header, rec: it.rec, a: it.a, sampleIdx: sIdx >= 0 ? sIdx : null }); }}>
          <title>{title}</title>
          {(() => {
            // its span (spanPx): on the genome under the floor; on the protein against the side it stands on
            const sp = spanPx.get(j);
            if (!sp) return null;
            const hh = onBar ? 5 : 3, by = !onBar ? base + 1.5 + sp.lane * 4 : dn ? dn0 : on ? barMid - 2.5 : up0 - 5;
            return <rect x={sp.l} y={by} width={sp.r - sp.l} height={hh} rx={1} fill={c.color} fillOpacity={pass && z !== 'het' ? 0.8 : 0.4} stroke={c.color} strokeWidth={0.6} data-vcf-span />;
          })()}
          {!onBar && <line x1={x} y1={b0} x2={x} y2={dn ? cy - r : cy + r} stroke="#94a3b8" strokeWidth={1.2} />}
          {sel && <circle cx={x} cy={cy} r={r + 4} fill={c.color} opacity={0.18} />}
          {dbCls != null ? (() => {
            // a database variant: its class's disc and number. 5 deep red and 4 orange filled (5 with a halo), 3 amber
            // filled, 2 and 1 green rings, not classified grey; its consequence in the c. name's colour and a tick under the disc
            // classes 3 to 5 a size larger than the others (5 the largest): what matters stands out
            const r = (sel ? L.r0 * 1.4 : L.r0) * (on ? 0.75 : 1) * (dbCls >= 5 ? 1.22 : dbCls >= 3 ? 1.1 : 0.92);
            const k = VDB_CLASS[dbCls] ?? VDB_CLASS[0], solid = dbCls >= 3, fill = dbCls === 3 ? '#fbbf24' : solid ? k.color : '#ffffff';
            const ink = dbCls === 3 ? '#78350f' : solid ? '#ffffff' : k.color, pats = dbv?.patients.length ?? 0;
            return <g data-vdb-class={dbCls} data-vdb-refbad={dbRef ? '' : undefined}>
              {dbCls === 5 && <circle cx={x} cy={cy} r={r + 3.2} fill={k.color} opacity={0.2} />}
              {dbRef && <circle cx={x} cy={cy} r={r + 2.6} fill="none" stroke="#dc2626" strokeWidth={1.3} strokeDasharray="2 1.6" />}
              <circle cx={x} cy={cy} r={r} fill={fill} stroke={dbCls === 3 ? '#b45309' : k.color} strokeWidth={solid ? 1.2 : 1.6} />
              <text x={x} y={cy + r * 0.42} textAnchor="middle" fontSize={r * 1.2} fontWeight={800} fill={ink} pointerEvents="none">{dbCls || '–'}</text>
              <rect x={x - r * 0.6} y={cy + r + 1.2} width={r * 1.2} height={2} rx={1} fill={c.color} />
              {pats > 0 && <g pointerEvents="none"><circle cx={x + r * 0.78} cy={cy - r * 0.78} r={r * 0.42} fill="#4c1d95" stroke="#ffffff" strokeWidth={0.8} />
                <text x={x + r * 0.78} y={cy - r * 0.78 + r * 0.16} textAnchor="middle" fontSize={r * 0.5} fontWeight={700} fill="#ffffff">{pats > 9 ? '+' : pats}</text></g>}
            </g>;
          })() : <>
            <circle cx={x} cy={cy} r={r} fill={!pass ? '#fff' : z === 'het' ? '#fff' : c.color} stroke={c.color} strokeWidth={1.6} strokeDasharray={pass ? undefined : '2 1.5'} />
            {pass && z === 'het' && <path d={`M${x},${cy - r} A${r},${r} 0 0 0 ${x},${cy + r} Z`} fill={c.color} />}
          </>}
          {(() => {
            const t = L.beside?.get(j);
            if (t?.text) return <text x={t.side > 0 ? Math.max(t.lx - 1, x + r + 3) : Math.min(t.lx + t.w + 1, x - r - 3)} y={cy + 3.6} textAnchor={t.side > 0 ? 'start' : 'end'} fontSize={10.5} fontWeight={sel ? 700 : 600} fill={sel ? INK.text : c.fg} {...NAME_HALO} data-vcf-name="p-beside">{t.text}</text>;
            const l = labelAt.get(j);
            if (!l) return null;
            const fill = sel ? INK.text : c.fg, weight = sel ? 700 : 600;
            const edge = dn ? cy + r : cy - r;
            if (!l.slant) {
              // horizontal, in its row (0 nearest the discs), centred on the allele where the edges let it
              const ly = dn ? bandTop + 10 + l.row * 13 : bandBottom - 4 - l.row * 13;
              return <>
                <line x1={x} y1={edge} x2={x} y2={dn ? ly - 9 : ly + 2} stroke="#cbd5e1" strokeWidth={0.8} strokeDasharray="1.5 1.5" />
                <text x={l.lx + l.w / 2} y={ly} textAnchor="middle" fontSize={10.5} fontWeight={weight} fill={fill} {...(pl ? NAME_HALO : {})} data-vcf-name={onBar ? 'p' : 'c'}>{l.text}</text>
              </>;
            }
            // slanted away from the discs: up (above) or down (below), backwards near the right edge
            const ly = dn ? bandTop + 9 : bandBottom - 2, ang = (dn ? 35 : -35) * (l.slant === 'back' ? -1 : 1);
            return <>
              <line x1={x} y1={edge} x2={x} y2={dn ? ly - 8 : ly + 1} stroke="#cbd5e1" strokeWidth={0.8} strokeDasharray="1.5 1.5" />
              <text x={x} y={ly} fontSize={10.5} fontWeight={weight} fill={fill} textAnchor={l.slant === 'back' ? 'end' : 'start'} transform={`rotate(${ang} ${x} ${ly})`} {...(pl ? NAME_HALO : {})} data-vcf-name={onBar ? 'p-slant' : 'c-slant'}>{l.text}</text>
            </>;
          })()}
          {/* what a click reaches: on the genome the stem too; on the protein the disc alone, a stacked one leaving its neighbour's free */}
          <rect x={x - Math.max(7, r + 2)} y={cy - r - (pl ? 0 : 4)} width={2 * Math.max(7, r + 2)} height={pl ? 2 * r : base - cy + r + 4} fill="transparent" />
        </g>,
      );
    });
    const title = (
      <text x={pl ? pl.headX : PLOT_LEFT + 8} y={pl ? pl.head + 10 : yOff + 12} fontSize={10}>
        <tspan fill="#5b21b6" fontWeight={700}>{sample || file}</tspan>
        {sample && <tspan fill={INK.muted}>{` · ${file}`}</tspan>}
        <tspan fill={d && 'error' in d ? UNIQUE_COLOR : INK.muted}>{'  '}{status}</tspan>
        {L.isDb && <>
          <tspan fill={INK.muted}>{'  ·  '}</tspan>
          {[5, 4, 3, 2, 1, 0].map(c => <tspan key={c} fill={c === 3 ? '#b45309' : VDB_CLASS[c].color} fontWeight={700}>{`● C${c || '–'} `}<title>{`class ${c}: ${VDB_CLASS[c].name}`}</title></tspan>)}
          <tspan fill="#4c1d95" fontWeight={700}>{'● '}</tspan><tspan fill={INK.muted}>patients</tspan>
        </>}
        <tspan fill={INK.muted}>{'  ·  '}</tspan>
        {protLink(key)}
      </text>
    );
    if (pl) return { stems, els: <g key={`vcf-${key}`} fontFamily={FONT} data-vcf-track={key} data-prot-part={key}>{title}<g clipPath={`url(#${idPrefix}sashimi-clip-prot)`}>{els}</g></g> };
    return { stems, els: (
      <g key={`vcf-${key}`} fontFamily={FONT} data-vcf-track={key}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-vcf-${ti}`}><rect x={PLOT_LEFT - 8} y={yOff} width={plotWidth + 16} height={h} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} fill="#fdfcff" stroke="#e9e3fb" strokeWidth={1} rx={4} />
        {title}
        <line x1={PLOT_LEFT} y1={base} x2={plotRight} y2={base} stroke={INK.grid} />
        <g clipPath={`url(#${idPrefix}sashimi-clip-vcf-${ti})`}>{els}</g>
      </g>
    ) };
  };

  const renderNeighbourRow = (row: NeighbourModel[], top: number) => {
    const mid = top + NEIGHBOUR_ROW_H / 2 + 1;
    return row.map(m => {
      const same = tx ? m.strand === tx.strand : true;
      const color = same ? SAME_SENSE_COLOR : ANTISENSE_COLOR;
      const a = scale.x(m.start), b = scale.x(m.end);
      let left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
      const parts: JSX.Element[] = [];
      // other transcripts of the gene reaching beyond this model: a faint dotted line, no exon of theirs drawn
      for (const [s0, e0] of [[m.geneStart, m.start], [m.end, m.geneEnd]] as [number, number][]) {
        if (e0 <= s0) continue;
        const xa = scale.x(s0), xb = scale.x(e0);
        const l = Math.max(PLOT_LEFT, Math.min(xa, xb)), r = Math.min(plotRight, Math.max(xa, xb));
        if (r > l) parts.push(
          <line key={`ext${s0}`} x1={l} y1={mid} x2={r} y2={mid} stroke={color} strokeWidth={1} strokeDasharray="1.5 3" opacity={0.55}>
            <title>{`other ${m.geneName} transcripts reach ${currentChrom}:${(s0 + 1).toLocaleString('en-US')}-${e0.toLocaleString('en-US')} (${formatBp(e0 - s0)}); the exons drawn are those of ${m.transcriptId}`}</title>
          </line>);
      }
      if (right > left) parts.push(<line key="l" x1={left} y1={mid} x2={right} y2={mid} stroke={color} strokeWidth={1.2} opacity={0.8} />);
      // Chevrons point where the gene's 3′ end lies on screen: its own strand, after the axis flip of the queried gene
      const toRight = (m.strand > 0) !== reverse;
      for (let ax = left + 22; ax < right - 6; ax += 48) {
        const d = toRight ? `M${ax - 2.5},${mid - 3} L${ax + 2.5},${mid} L${ax - 2.5},${mid + 3}` : `M${ax + 2.5},${mid - 3} L${ax - 2.5},${mid} L${ax + 2.5},${mid + 3}`;
        parts.push(<path key={`a${ax}`} d={d} fill="none" stroke={color} strokeWidth={1.2} />);
      }
      const box = (s0: number, e0: number, hh: number, key: string) => {
        const xa = scale.x(s0), xb = scale.x(e0);
        const l = Math.min(xa, xb), w = Math.max(1, Math.abs(xb - xa));
        if (l > plotRight || l + w < PLOT_LEFT) return;
        parts.push(<rect key={key} x={l} y={mid - hh / 2} width={w} height={hh} fill={color} rx={1} />);
      };
      // the exons of its other transcripts, lighter and thinner, under the model's
      m.otherExons.forEach((ex, k) => {
        const xa = scale.x(ex.start), xb = scale.x(ex.end);
        const l = Math.min(xa, xb), w = Math.max(1, Math.abs(xb - xa));
        if (l > plotRight || l + w < PLOT_LEFT) return;
        parts.push(<rect key={`o${k}`} x={l} y={mid - 4} width={w} height={8} fill={color} opacity={0.35} rx={1}>
          <title>{`exon of another ${m.geneName} transcript (not ${m.transcriptId}): ${currentChrom}:${(ex.start + 1).toLocaleString('en-US')}-${ex.end.toLocaleString('en-US')}`}</title>
        </rect>);
      });
      m.exons.forEach((ex, k) => {
        if (m.cdsStart == null || m.cdsEnd == null) { box(ex.start, ex.end, 12, `x${k}`); return; }
        const cs = Math.max(ex.start, m.cdsStart), ce = Math.min(ex.end, m.cdsEnd);
        if (ce > cs) box(cs, ce, 12, `c${k}`);
        if (ex.start < Math.min(ex.end, m.cdsStart)) box(ex.start, Math.min(ex.end, m.cdsStart), 6, `u5${k}`);
        if (Math.max(ex.start, m.cdsEnd) < ex.end) box(Math.max(ex.start, m.cdsEnd), ex.end, 6, `u3${k}`);
      });
      const label = `${m.geneName} ${toRight ? '→' : '←'}`;
      const lw = label.length * 5.6 + 10;
      // the model out of view (only its gene's other transcripts in it): the name goes on their visible part
      if (right <= left) {
        const ga = scale.x(m.geneStart), gb = scale.x(m.geneEnd);
        left = Math.max(PLOT_LEFT, Math.min(ga, gb)); right = Math.min(plotRight, Math.max(ga, gb));
      }
      // Name pill: beside a short gene (so its exons stay visible), inside the extent of a long one
      const inside = right - left > lw + 60;
      const lx = inside ? Math.max(PLOT_LEFT + 3, Math.min(left, plotRight - lw - 3))
        : right + 4 + lw <= plotRight ? right + 4 : Math.max(PLOT_LEFT + 3, left - lw - 4);
      const relation = m.geneId === QUERY_GENE_ID ? 'the gene searched' : tx ? (same ? `same strand as ${tx.geneName}` : `antisense to ${tx.geneName}`) : '';
      const title = `${m.geneName} · ${m.transcriptId}${m.isCanonical ? (isEnsemblId(m.transcriptId) ? ' (Ensembl canonical)' : ' (RefSeq Select)') : ''} · ${m.biotype}\n` +
        `${currentChrom}:${(m.start + 1).toLocaleString('en-US')}-${m.end.toLocaleString('en-US')} · ${m.strand > 0 ? '+' : '−'} strand${relation ? ` · ${relation}` : ''}\n` +
        `${m.exons.length} exon${m.exons.length > 1 ? 's' : ''}${m.cdsStart == null ? ' · non-coding' : ''}` +
        (m.geneStart < m.start || m.geneEnd > m.end ? `\nthe gene's other transcripts span ${currentChrom}:${(m.geneStart + 1).toLocaleString('en-US')}-${m.geneEnd.toLocaleString('en-US')} (dotted)` : '');
      return (
        <g key={m.geneId}>
          <title>{title}</title>
          {parts}
          <rect x={lx} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.92} stroke={color} strokeWidth={0.6} />
          <text x={lx + 5} y={mid + 3.5} fill={color} fontSize={9} fontWeight={700}>{label}</text>
        </g>
      );
    });
  };

  /** Common-SNP track: one lollipop per variant, stem height ∝ log allele frequency, SNVs blue, indels amber. */
  /** the common SNPs' marks on the anchored scale (the baseline at 0): kept through a pan, shifted (panXf); ticks, when dense, as a path a colour */
  const snpDense = visibleSnps.length > SNP_MAX_MARKS;
  const snpMarks = useMemo(() => {
    if (!showSnps || !snps) return null;
    const sc = panScale, base = 0;
    const stem = (af: number) => 6 + 18 * Math.min(1, Math.log10(Math.max(af, 0.001) / 0.001) / Math.log10(0.5 / 0.001));
    const marks: JSX.Element[] = [];
    let tSnv = '', tIndel = '';
    for (const v of snps.list) {
      if (v.maxAf < snpMinAf || v.end <= panRange[0] || v.start >= panRange[1]) continue;
      const xa = sc.x(v.start), xb = sc.x(v.end);
      const left = Math.min(xa, xb), w = Math.abs(xb - xa);
      const cx = left + w / 2;
      const isSnv = v.cls === 'snv';
      const color = isSnv ? SNP_SNV_COLOR : SNP_INDEL_COLOR;
      if (snpDense) { const t = `M${cx.toFixed(1)} -10v10`; if (isSnv) tSnv += t; else tIndel += t; continue; }
      const h = stem(v.maxAf);
      marks.push(
        <g key={v.id + v.start}>
          <title>{snpText(v)}</title>
          <line x1={cx} y1={base} x2={cx} y2={base - h} stroke={color} strokeWidth={1} opacity={0.7} />
          {isSnv
            ? <circle cx={cx} cy={base - h} r={2.6} fill={color} stroke={INK.bg} strokeWidth={0.6} />
            : <rect x={cx - Math.max(2, w / 2)} y={base - h - 2.5} width={Math.max(4, w)} height={5} rx={1} fill={color} stroke={INK.bg} strokeWidth={0.6} />}
        </g>,
      );
    }
    if (tSnv) marks.push(<path key="tsnv" d={tSnv} stroke={SNP_SNV_COLOR} strokeWidth={1} opacity={0.6} />);
    if (tIndel) marks.push(<path key="tindel" d={tIndel} stroke={SNP_INDEL_COLOR} strokeWidth={1} opacity={0.6} />);
    return marks;
  }, [showSnps, snps, snpMinAf, snpDense, panScale, panRange]); // eslint-disable-line react-hooks/exhaustive-deps
  const renderSnps = (yOff: number) => {
    const base = yOff + SNP_PANEL_H - 6;
    const list = visibleSnps, dense = snpDense;
    const status = snpStatus.error ? snpStatus.error : snpStatus.loading ? 'loading…' : !snps ? '' : `${list.length.toLocaleString('en-US')} variant${list.length === 1 ? '' : 's'} with AF ≥ ${(snpMinAf * 100).toFixed(snpMinAf < 0.01 ? 1 : 0)} %${dense ? ' (ticks only, zoom in)' : ''}`;
    return (
      <g fontFamily={FONT}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-snp`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={SNP_PANEL_H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={SNP_PANEL_H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 13} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>Common SNPs</tspan>
          <tspan fill={snpStatus.error ? UNIQUE_COLOR : INK.muted}>{'  '}{snpSourceLabel(snps?.list)} · {status}</tspan>
        </text>
        <line x1={PLOT_LEFT} y1={base} x2={plotRight} y2={base} stroke={INK.grid} strokeWidth={1} />
        <g clipPath={`url(#${idPrefix}sashimi-clip-snp)`}>{loadingBands(snps?.gaps, yOff + 17, SNP_PANEL_H - 19)}<g transform={panXf(base)}>{snpMarks}</g></g>
      </g>
    );
  };

  /**
   * The protein of the transcript shown, on the view's axis (the protein view): each residue at its codon, so the
   * protein is cut where the introns are; its domains in pieces, one per exon they span; residue numbers at the exons'
   * starts. A click on a domain zooms in to it.
   */
  /** a variant track's link to the protein: onto it (the protein view switched on), or off it */
  const protLink = (key: string) => {
    if (!tx || tx.cdsStart == null || tx.cdsEnd == null) return null;
    const on = onProtTrack(key);
    return (
      <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} data-prot-link={key}
        onClick={e => { e.stopPropagation(); setOnProtein(key, !on); }}>
        {on ? 'off the protein' : 'onto the protein'}
        <title>{on ? 'Draw this track by itself again, on the axis of the view' : "Draw these variants onto the protein track (Gene view › Protein, switched on if off): at their residues, their p. names; or drag the track's grip onto the protein track"}</title>
      </tspan>
    );
  };
  /** the middle of a known variant's row in its lanes on the protein */
  const knownRowY = (pl: ProtPlace, v: KnownVariant): number => {
    const off = 4 + ((knownProt?.row.get(v) ?? 0) + 0.5) * KNOWN_TAG_ROW;
    return knownProt?.sides.get(v) === 'down' ? pl.dn + off : pl.up - off;
  };
  /**
   * The protein track: one protein (the exons' coding parts, the domains) with every variant track on it (protPanel), a
   * lane each on both sides, named in the left margin: loss of function above, missense and in-frame below, the others on it.
   */
  const renderProteinTrack = (yOff: number) => {
    // nothing on it: the protein with its title, domains and residue numbers
    if (!protPanel) return <g data-protein-track>{renderProtein(yOff)}</g>;
    const at = (key: string): ProtPlace => { const p = protPanel.places.get(key)!; return { ...p, head: yOff + p.head, up: yOff + p.up, dn: yOff + p.dn, barTop: yOff + p.barTop, barBot: yOff + p.barBot }; };
    const H = protPanel.h, barTop = yOff + protPanel.barTop, barBot = yOff + protPanel.barBot;
    const vcfParts = protVcf.map(k => renderVcfTrack(k, yOff, vcfKeys.indexOf(k), at(k)));
    const keys = [...protPanel.places.keys()];
    // a lane's name in the left margin, cut to what it holds (whole in the tooltip)
    const laneName = (k: string) => (k === 'clinvar' ? 'ClinVar' : k === 'known' ? 'Known' : vcfKeyParts(k).sample || vcfKeyParts(k).file);
    const laneInk = (k: string) => (k === 'clinvar' ? INK.muted : k === 'known' ? KNOWN_RED : '#5b21b6');
    const lanes = keys.flatMap((k, i) => {
      const p = at(k);
      return ([[p.up - p.upH, p.upH, 'loss of function'], [p.dn, p.dnH, 'missense and in-frame']] as [number, number, string][]).filter(([, h]) => h > 0).map(([y, h, what], side) => (
        <g key={`${k}${what}`} data-prot-lane={k}>
          {i > 0 && <line x1={PLOT_LEFT} x2={plotRight} y1={side ? y : y + h} y2={side ? y : y + h} stroke={INK.grid} strokeWidth={0.8} strokeDasharray="2 4" />}
          {!compact && <text x={PLOT_LEFT - 5} y={y + h / 2 + 3} textAnchor="end" fontSize={8.5} fontWeight={600} fill={laneInk(k)}>{(n => (n.length > 9 ? `${n.slice(0, 8)}…` : n))(laneName(k))}<title>{`${laneName(k)}: ${what}`}</title></text>}
        </g>
      ));
    });
    // the known variants' lines, from their row to the protein, under every track's marks as the VCF tracks' stems
    const knownPl = protKnown && knownProt ? at('known') : null;
    const knownStems = !knownPl ? [] : knownLayout!.inView.filter(isPointVariant).map(v => {
      const x = knownLayout!.xOf(v), y = knownRowY(knownPl, v), side = knownProt!.sides.get(v);
      return <line key={`known-${v.id}`} x1={x} x2={x} y1={y} y2={side === 'on' ? (barTop + barBot) / 2 : side === 'down' ? barBot - 4 : barTop + 4} stroke={knownLayout!.color(v)} strokeWidth={1.3} opacity={0.6} />;
    });
    return (
      <g data-protein-track fontFamily={FONT}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-prot`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="#ffffff" stroke={INK.grid} strokeWidth={1} rx={4} />
        {proteinTitle(yOff + 2)}
        {lanes}
        <g clipPath={`url(#${idPrefix}sashimi-clip-prot)`}>
          {vcfParts.flatMap(p => p.stems)}{knownStems}
          <g data-prot-bar>{proteinBar((barTop + barBot) / 2 - 8.5, false)?.els}</g>
        </g>
        {protClinvar && <g data-prot-part="clinvar">{renderClinvar(yOff, at('clinvar'))}</g>}
        {vcfParts.map(p => p.els)}
        {protKnown && <g data-prot-part="known">{renderKnown(yOff, at('known'))}</g>}
      </g>
    );
  };
  /**
   * The protein's shapes with its domain band's top at y (17 px: the exons' coding parts as a thin bar, the domains over
   * it; the first residue of each exon under it when asked); null without a coding transcript.
   */
  const proteinBar = (y: number, numbers: boolean): { els: JSX.Element[]; protLen: number } | null => {
    if (!tx || tx.cdsStart == null || tx.cdsEnd == null) return null;
    const plus = tx.strand > 0, cs = tx.cdsStart, ce = tx.cdsEnd;
    // the coding parts of the exons in transcription order, with the coding offset of their first base
    const parts: { a: number; b: number; off: number }[] = [];
    let off = 0;
    for (const e of [...tx.exons].sort((x, y) => (plus ? x.start - y.start : y.start - x.start))) {
      const a = Math.max(e.start, cs), b = Math.min(e.end, ce);
      if (b > a) { parts.push({ a, b, off }); off += b - a; }
    }
    const protLen = Math.max(1, Math.round(off / 3) - 1);
    // the genomic stretches (0-based half-open) of the coding bases [c0, c1)
    const stretch = (c0: number, c1: number): [number, number][] => parts.flatMap(p => {
      const lo = Math.max(c0, p.off), hi = Math.min(c1, p.off + (p.b - p.a));
      if (hi <= lo) return [];
      return [plus ? [p.a + (lo - p.off), p.a + (hi - p.off)] : [p.b - (hi - p.off), p.b - (lo - p.off)]] as [number, number][];
    });
    const px = ([g0, g1]: [number, number]): [number, number] => { const xa = scale.x(g0), xb = scale.x(g1); return [Math.max(PLOT_LEFT, Math.min(xa, xb)), Math.min(plotRight, Math.max(xa, xb))]; };
    const doms = vcfDomains && vcfDomains.id === tx.transcriptId ? vcfDomains.list : [];
    const els: JSX.Element[] = [];
    parts.forEach((p, i) => {
      const [l, r] = px([p.a, p.b]);
      if (r <= l) return;
      els.push(<rect key={`p${i}`} x={l} y={y + 4} width={Math.max(1, r - l)} height={9} rx={Math.min(4.5, (r - l) / 2)} fill="#cbd5e1" />);
      // the residue the exon starts with (transcription order), where there is room
      const first = Math.floor(p.off / 3) + 1, xStart = plus ? l : r;
      if (numbers && r - l > 30) els.push(<text key={`n${i}`} x={plus !== reverse ? l + 1 : r - 1} y={y + 31} fontSize={9.5} fill={INK.muted} textAnchor={plus !== reverse ? 'start' : 'end'}>{first}</text>);
      void xStart;
    });
    doms.forEach((dm, k) => {
      const col = ['#5eead4', '#e879f9', '#facc15', '#a5b4fc', '#fdba74', '#86efac'][k % 6];
      const pieces = stretch((dm.start - 1) * 3, Math.min(protLen, dm.end) * 3), boxes = pieces.map(px).filter(([l, r]) => r > l);
      if (!boxes.length) return;
      const widest = boxes.reduce((a, b) => (b[1] - b[0] > a[1] - a[0] ? b : a));
      const g0 = Math.min(...pieces.map(x => x[0])), g1 = Math.max(...pieces.map(x => x[1]));
      els.push(
        <g key={`d${k}`} style={{ cursor: 'zoom-in' }} data-prot-domain onClick={e => { e.stopPropagation(); void goToLocus({ chrom: currentChrom, start: g0 + 1, end: g1 }, 30); }}>
          <title>{`${dm.description || dm.id} (${dm.type} ${dm.id}): residues ${dm.start}–${dm.end}${pieces.length > 1 ? ` · over ${pieces.length} exons` : ''}\nclick: zoom in to it`}</title>
          {boxes.map(([l, r], j) => <rect key={j} x={l} y={y} width={Math.max(1.5, r - l)} height={17} rx={Math.min(4, (r - l) / 2)} fill={col} opacity={0.9} />)}
          {widest[1] - widest[0] > 40 && <text x={(widest[0] + widest[1]) / 2} y={y + 12.5} fontSize={10.5} fontWeight={600} textAnchor="middle" fill="#1e293b" pointerEvents="none">{(dm.description || dm.id).slice(0, Math.floor((widest[1] - widest[0]) / 6.2))}</text>}
        </g>,
      );
    });
    return { els, protLen };
  };
  /** the protein track's title line: the transcript, its length, the axis, how to put variants on it */
  const proteinTitle = (yOff: number) => {
    if (!tx || tx.cdsStart == null || tx.cdsEnd == null) return null;
    const protLen = proteinBar(yOff, false)?.protLen ?? 0;
    return (
      <text x={PLOT_LEFT + 8} y={yOff + 11} fontSize={10} fontFamily={FONT}>
        <tspan fill={INK.text} fontWeight={700}>Protein</tspan>
          <tspan fill={INK.muted}>{`  ${tx.transcriptId} · ${protLen.toLocaleString('en-US')} aa · each residue at its codon${noIntronsAsked ? '; introns removed' : ''}${protPanel ? ' · on it: loss of function above, missense and in-frame below, the others on it' : ' · numbers: the first residue of each exon'}${vcfDomains?.id === tx.transcriptId ? '' : ' · reading the domains…'}`}</tspan>
          {!protPanel && (showClinvar || vcfKeys.length > 0 || knownPanelH > 0) && <tspan fill={INK.faint}>{"  ·  drag a ClinVar, Known variants or VCF track's grip here to draw it on the protein"}</tspan>}
      </text>
    );
  };
  const renderProtein = (yOff: number) => {
    const pb = proteinBar(yOff + 16, true);
    if (!tx || !pb) return null;
    const { els } = pb;
    return (
      <g fontFamily={FONT} data-protein-panel>
        <defs><clipPath id={`${idPrefix}sashimi-clip-prot`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={PROT_PANEL_H} /></clipPath></defs>
        {proteinTitle(yOff)}
        <g clipPath={`url(#${idPrefix}sashimi-clip-prot)`}>{els}</g>
      </g>
    );
  };

  /** Studies a variant with SpliceAI-lookup: its row in the Splicing predictions track, loading, then the answer. */
  const studySplice = useCallback((v: { chrom: string; pos: number; ref: string; alt: string; label: string }, opts: { distance: number; masked: boolean }) => {
    if (!ds.getSplicePredictions) return;
    const key = spliceKey(v);
    const row: SpliceStudy = { ...v, distance: opts.distance, masked: opts.masked, status: 'loading' };
    setSpliceStudies(prev => (prev.some(x => spliceKey(x) === key) ? prev.map(x => (spliceKey(x) === key ? row : x)) : [...prev, row]));
    ds.getSplicePredictions(v.chrom, v.pos, v.ref, v.alt, opts).then(result => {
      const both = result.spliceai.error && result.pangolin.error;
      setSpliceStudies(prev => prev.map(x => (spliceKey(x) === key ? (both ? { ...x, status: 'error', error: result.spliceai.error } : { ...x, status: 'done', result }) : x)));
    }).catch(e => setSpliceStudies(prev => prev.map(x => (spliceKey(x) === key ? { ...x, status: 'error', error: e?.message || String(e) } : x))));
  }, [ds]); // eslint-disable-line react-hooks/exhaustive-deps

  /**
   * The Splicing predictions track: a row per variant studied, its predicted changes along the gene on the view's
   * axis (each position's change in probability, ALT minus REF, of the transcript the server chose: MANE first).
   * SpliceAI acceptor (green) and donor (blue) as bars, Pangolin's splice gain / loss as thin dark ticks beside them;
   * gains above the row's line, losses below; the strongest changes named (AG, AL, DG, DL with their Δ score).
   */
  const renderSplice = (yOff: number) => {
    const els: JSX.Element[] = [];
    // SpliceAI: acceptor and donor; Pangolin: one splice-site probability (gain and loss)
    const ACC = SPLICE_ACC, DON = SPLICE_DON, PAN = SPLICE_PAN;
    const DCOL: Record<string, { bg: string; fg: string }> = { high: { bg: '#fee2e2', fg: '#991b1b' }, mid: { bg: '#ffedd5', fg: '#9a3412' }, low: { bg: '#fef3c7', fg: '#92400e' }, none: { bg: '#f1f5f9', fg: '#475569' } };
    const right = PLOT_LEFT + plotWidth;
    const inView = (x: number) => x >= PLOT_LEFT && x <= right;
    /** chips of a model's Δ scores (AG 0.97 …), coloured by the usual cut-offs, from x */
    const chips = (key: string, x0: number, y: number, items: { name: string; site: SpliceSite | undefined; hint: string }[]) => {
      let x = x0;
      return items.map(({ name, site, hint }) => {
        const ds = site?.ds ?? 0, c = DCOL[deltaClass(ds)], t = `${name} ${site ? ds.toFixed(2) : '·'}`, w = t.length * 6.3 + 10;
        const el = (
          <g key={`${key}${name}`}>
            <title>{site ? `${hint}: Δ ${ds.toFixed(2)} at ${site.rel > 0 ? '+' : ''}${site.rel} bp (${st0(site)})${site.ref != null && site.alt != null ? `; probability ${site.ref.toFixed(2)} with REF → ${site.alt.toFixed(2)} with ALT` : ''}` : `${hint}: not given`}</title>
            <rect x={x} y={y - 11} width={w} height={15} rx={3} fill={c.bg} />
            <text x={x + 5} y={y} fontSize={10.5} fontWeight={700} fill={c.fg} fontFamily="ui-monospace, SFMono-Regular, Menlo, monospace">{t}</text>
          </g>
        );
        x += w + 4;
        return el;
      });
    };
    const st0 = (site: SpliceSite) => `position ${site.pos.toLocaleString('en-US')}`;
    spliceStudies.forEach((st, i) => {
      const SR = spliceLayout.rows[i], top = yOff + SPLICE_HEAD_H + SR.top;
      const r = st.result, vx = scale.x(st.pos - 1 + 0.5);
      const txs = r ? mergedTranscripts(r, tx?.transcriptId ?? null) : [];
      const best = txs[0], mxAi = Math.max(0, ...[best?.ag, best?.al, best?.dg, best?.dl].map(x => x?.ds ?? 0)), mxPa = Math.max(0, ...[best?.sg, best?.sl].map(x => x?.ds ?? 0));
      const col = (m: number) => (m >= 0.5 ? '#b91c1c' : m >= 0.2 ? '#c2410c' : INK.muted);
      if (i > 0) els.push(<line key={`sep${i}`} x1={PLOT_LEFT} y1={top - 3} x2={right} y2={top - 3} stroke={INK.grid} strokeWidth={1.2} />);
      els.push(
        <g key={`row${i}`} data-splice-row={spliceKey(st)}>
          <text x={PLOT_LEFT + 8} y={top + 13} fontSize={11.5}>
            <tspan fill={INK.text} fontWeight={700}>{st.label}</tspan>
            <tspan fill={INK.muted}>{`  ${st.chrom}:${st.pos.toLocaleString('en-US')} ${st.ref}>${st.alt}  `}</tspan>
            {st.status === 'loading' && <tspan fill={INK.muted}>predicting…</tspan>}
            {st.status === 'error' && <tspan fill={UNIQUE_COLOR}>{(st.error ?? '').slice(0, 120)}</tspan>}
            {st.status === 'done' && <><tspan fill={INK.muted}>SpliceAI max Δ </tspan><tspan fill={col(mxAi)} fontWeight={700}>{mxAi.toFixed(2)}</tspan><tspan fill={INK.muted}>{' · Pangolin max Δ '}</tspan><tspan fill={col(mxPa)} fontWeight={700}>{mxPa.toFixed(2)}</tspan></>}
            {st.status === 'done' && best && <tspan fill={INK.muted}>{`  on ${best.gene} ${best.refseq[0] ?? best.transcriptId}${r!.masked ? ' · masked' : ' · raw'} · ±${r!.distance} bp`}</tspan>}
            {r && <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} data-splice-zoom onClick={e => {
              e.stopPropagation();
              // the variant and every site the models changed, with a margin
              const ps = [st.pos, ...r.spliceai.profile.map(q => q.pos), ...r.pangolin.profile.map(q => q.pos), ...(best ? [best.ag, best.al, best.dg, best.dl, best.sg, best.sl].filter((x): x is SpliceSite => !!x && x.ds >= 0.05).map(x => x.pos) : [])];
              void goToLocus({ chrom: currentChrom, start: Math.min(...ps), end: Math.max(...ps) }, 25);
            }}>{'  zoom'}<title>Zoom in to the variant and the sites the models change</title></tspan>}
            <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setSpliceStudies(prev => prev.filter((_, k) => k !== i)); }}>{'  remove'}</tspan>
          </text>
        </g>,
      );
      // one lane per model: each site's probability from 0 (bottom) to 1 (top), REF grey behind, ALT in front; guides at
      // the usual cut-offs 0.2, 0.5, 0.8
      const lanes: { model: 'spliceai' | 'pangolin'; name: string; cite: string; color: string }[] = [
        { model: 'spliceai', name: 'SpliceAI', cite: 'Jaganathan 2019', color: DON },
        { model: 'pangolin', name: 'Pangolin', cite: 'Zeng & Li 2022', color: PAN },
      ];
      // a lane's top, from the layout (each as tall as its band of names)
      const laneTop = (li: number) => top + SPLICE_TITLE_H + (li ? SR.lanes[0].h : 0);
      lanes.forEach((ln, li) => {
        // the name plate (26 px), the band of names, the bars (0 at the bottom, 1 at the top: 2 × SPLICE_HALF)
        const LL = SR.lanes[li], lt = laneTop(li), H = 2 * SPLICE_HALF, base = lt + 26 + LL.band + 4 + H;
        const y = (v: number) => base - Math.max(0, Math.min(1, v)) * H;
        els.push(
          <g key={`lane${i}${li}`} data-splice-lane={ln.model}>
            <rect x={PLOT_LEFT + 1} y={lt + 1} width={plotWidth - 2} height={LL.h - 2} fill={li === 0 ? '#f8fafc' : '#fffbf5'} />
            {[0.2, 0.5, 0.8].map(g => <line key={g} x1={PLOT_LEFT} y1={y(g)} x2={right} y2={y(g)} stroke={INK.grid} strokeDasharray="3 4" />)}
            <line x1={PLOT_LEFT} y1={base} x2={right} y2={base} stroke="#94a3b8" />
            {[[1, '1'], [0.8, '0.8'], [0.5, '0.5'], [0.2, '0.2'], [0, '0']].map(([g, t]) => <text key={t} x={right - 6} y={y(g as number) + 3} fontSize={9} textAnchor="end" fill={INK.muted}>{t}</text>)}
            {inView(vx) && <line x1={vx} x2={vx} y1={lt + 2} y2={lt + LL.h - 2} stroke="#7c3aed" strokeWidth={1} strokeDasharray="2 2" opacity={0.7} />}
          </g>,
        );
        if (!r) return;
        // as wide as most of a base at this zoom: the grey bar 10 px at least (seen at any zoom), the ALT bar under half as wide
        const bp = Math.abs(scale.x(1) - scale.x(0)), gw = Math.max(10, Math.min(22, bp * 0.9)), aw = Math.max(4, gw * 0.45);
        for (const t of LL.sites) {
          const x = t.x + t.off * (gw / 2 + 0.5), yr = y(t.ref), ya = y(t.alt), ch = Math.abs(t.d) >= 0.05, c = t.d > 0 ? SPLICE_GAIN : SPLICE_LOSS;
          els.push(
            <g key={t.k} data-splice-site={t.d >= 0.05 ? 'gain' : t.d <= -0.05 ? 'loss' : 'same'}>
              <title>{t.tip}</title>
              <rect x={x - gw / 2} y={yr} width={gw} height={Math.max(1, base - yr)} fill={SPLICE_REF_GREY} opacity={0.85} />
              <rect x={x - aw / 2} y={ya} width={aw} height={Math.max(1, base - ya)} fill={t.color} />
              {ch && (t.d > 0
                ? <path d={`M${x - 5},${ya + 2} L${x + 5},${ya + 2} L${x},${ya - 7} Z`} fill={c} />
                : <path d={`M${x - 5},${ya - 7} L${x + 5},${ya - 7} L${x},${ya + 2} Z`} fill={c} />)}
            </g>,
          );
          // its name and Δ in the band above, in a pill of its colour, joined to the site's top by a dotted line
          const l = LL.names.get(t);
          if (!l) continue;
          const topOf = Math.min(yr, ya) - (t.d > 0 ? 8 : 2);
          if (!l.slant) {
            const ly = base - H - 8 - l.row * 15;
            els.push(<g key={`n${t.k}`} pointerEvents="none">
              <line x1={x} x2={x} y1={topOf} y2={ly + 4} stroke={c} strokeWidth={0.8} strokeDasharray="1.5 1.5" opacity={0.7} />
              <rect x={l.lx - 3} y={ly - 10} width={l.w + 6} height={14} rx={7} fill={c} />
              <text x={l.lx + l.w / 2} y={ly + 0.5} fontSize={10.5} fontWeight={700} fill="#ffffff" textAnchor="middle" data-splice-name="h">{l.text}</text>
            </g>);
          } else {
            const ly = base - H - 6, ang = -35 * (l.slant === 'back' ? -1 : 1);
            els.push(<g key={`n${t.k}`} pointerEvents="none">
              <line x1={x} x2={x} y1={topOf} y2={ly + 1} stroke={c} strokeWidth={0.8} strokeDasharray="1.5 1.5" opacity={0.7} />
              <text x={x} y={ly} fontSize={10.5} fontWeight={700} fill={c} textAnchor={l.slant === 'back' ? 'end' : 'start'} transform={`rotate(${ang} ${x} ${ly})`} data-splice-name="slant">{l.text}</text>
            </g>);
          }
        }
      });
      // each lane's name and its Δ scores, over a white plate so the bars do not hide them
      lanes.forEach((ln, li) => {
        const lt = laneTop(li);
        const items = ln.model === 'spliceai'
          ? [{ name: 'AG', site: best?.ag, hint: 'acceptor gain' }, { name: 'AL', site: best?.al, hint: 'acceptor loss' }, { name: 'DG', site: best?.dg, hint: 'donor gain' }, { name: 'DL', site: best?.dl, hint: 'donor loss' }]
          : [{ name: 'gain', site: best?.sg, hint: 'splice gain' }, { name: 'loss', site: best?.sl, hint: 'splice loss' }];
        const err = r && (ln.model === 'spliceai' ? r.spliceai.error : r.pangolin.error);
        const nameW = ln.name.length * 7.4 + 12, plateW = nameW + (err ? Math.min(60, err.length) * 5.6 : items.reduce((w, it) => w + `${it.name} 0.00`.length * 6.3 + 14, 0)) + 8;
        els.push(
          <g key={`plate${i}${li}`} data-splice-lane-head={ln.model}>
            <rect x={PLOT_LEFT + 4} y={lt + 4} width={plateW} height={20} rx={4} fill="#ffffff" fillOpacity={0.92} stroke={ln.color} strokeOpacity={0.35} />
            <text x={PLOT_LEFT + 10} y={lt + 18} fontSize={12} fontWeight={800} fill={ln.color}>{ln.name}<title>{ln.model === 'spliceai'
              ? `SpliceAI (${ln.cite}): the probability that each base is a splice acceptor (teal) or donor (blue), 0 to 1: with the REF allele the grey bar behind, with the ALT allele the coloured bar in front. A lost site is a tall grey bar with a short one inside (red arrowhead down), a new site a bar rising out of a small grey one (green arrowhead up); Δ = ALT − REF in the pill above. AG/AL acceptor gain/loss, DG/DL donor gain/loss. Cut-offs 0.2 · 0.5 · 0.8.`
              : `Pangolin (${ln.cite}): the probability that each base is a splice site (acceptor or donor together), 0 to 1, in the tissue where it changes most: REF the grey bar behind, ALT the orange bar in front; green arrowhead a gain, red a loss, Δ in the pill above. Cut-offs as SpliceAI's.`}</title></text>
            {err ? <text x={PLOT_LEFT + 4 + nameW} y={lt + 18} fontSize={10.5} fill={UNIQUE_COLOR}>{err.slice(0, 60)}</text>
              : r ? chips(`c${i}${li}`, PLOT_LEFT + 4 + nameW, lt + 18, items) : null}
          </g>,
        );
      });
    });
    const n = spliceStudies.length, H = spliceLayout.h;
    return (
      <g fontFamily={FONT} data-splice-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-splice`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 14} fontSize={12}>
          <tspan fill={INK.text} fontWeight={700}>Splicing predictions</tspan>
          <tspan fill={INK.muted}>{`  ${n} variant${n === 1 ? '' : 's'} (SpliceAI-lookup, Broad Institute)`}</tspan>
          <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setSpliceStudies([]); }}>{'   clear'}</tspan>
        </text>
        <text x={PLOT_LEFT + 8} y={yOff + 28} fontSize={10.5}>
          <tspan fill={INK.muted}>each site's probability 0–1: </tspan><tspan fill="#94a3b8" fontWeight={700}>■ REF</tspan><tspan fill={INK.muted}> behind, ALT in front · </tspan><tspan fill={SPLICE_GAIN} fontWeight={700}>▲ gain</tspan><tspan fill={INK.muted}>{' '}</tspan><tspan fill={SPLICE_LOSS} fontWeight={700}>▼ loss</tspan><tspan fill={INK.muted}>{' ·  '}</tspan>
          <tspan fill={DON} fontWeight={700}>SpliceAI</tspan><tspan fill={INK.muted}> lane: </tspan><tspan fill={ACC} fontWeight={600}>■ acceptor</tspan><tspan fill={INK.muted}>{' '}</tspan><tspan fill={DON} fontWeight={600}>■ donor</tspan>
          <tspan fill={INK.muted}>{' ·  '}</tspan><tspan fill={PAN} fontWeight={700}>Pangolin</tspan><tspan fill={INK.muted}> lane: </tspan><tspan fill={PAN} fontWeight={600}>■ splice site</tspan>
          <tspan fill={INK.muted}>{' ·  Δ scores: '}</tspan>
          <tspan fill={DCOL.low.fg} fontWeight={700}>≥0.2</tspan><tspan fill={INK.muted}>{' '}</tspan><tspan fill={DCOL.mid.fg} fontWeight={700}>≥0.5</tspan><tspan fill={INK.muted}>{' '}</tspan><tspan fill={DCOL.high.fg} fontWeight={700}>≥0.8</tspan>
        </text>
        <g clipPath={`url(#${idPrefix}sashimi-clip-splice)`}>{els}</g>
      </g>
    );
  };

  /** a light band over each stretch of a tile track still on its way (not exported) */
  const loadingBands = (gaps: [number, number][] | undefined, y: number, h: number) => gaps?.map(([a, b]) => {
    const x0 = Math.max(PLOT_LEFT, Math.min(scale.x(a), scale.x(b))), x1 = Math.min(PLOT_LEFT + plotWidth, Math.max(scale.x(a), scale.x(b)));
    return x1 > x0 ? <rect key={a} x={x0} y={y} width={x1 - x0} height={h} fill={INK.grid} opacity={0.45} data-export="skip" data-loading-band /> : null;
  });
  /**
   * The Conservation track's shapes (consData: phyloP of each base, 100 vertebrates), relative to its baseline: zoomed in
   * to the bases (7 px a base or more, the reference read), each base its letter (the transcript's strand), as tall as
   * its score: conserved (> 0) above the line in its colour, accelerated (< 0) below it, faded; else a bar a base, or a
   * pixel's highest above and lowest below where bases are narrower than a pixel. Kept until the data or the axis change.
   */
  const CONS_UP = 46, CONS_DOWN = 16, CONS_MAX = 7.5, CONS_MIN = -4;
  const consTooWide = shownBp > CONS_MAX_BP;
  /** phyloP / phastCons over [s, e) drawn on a chunk's own scale (see `chunked`) */
  const drawCons = (sc: ChunkScale, s: number, e: number, d: { start: number; values: Float32Array }) => {
    const els: JSX.Element[] = [];
    const flip = (tx?.strand ?? 1) < 0;
    // bars as two paths (conserved, accelerated): a few thousand rectangles would be as many nodes
    let pUp = '', pDn = '';
    const bar = (x: number, y: number, w: number, h: number) => `M${x.toFixed(1)} ${y.toFixed(1)}h${w.toFixed(2)}v${h.toFixed(1)}h${(-w).toFixed(2)}z`;
    // phastCons (0–1) uses the whole height above the line; phyloP up to +7.5 above it, down to −4 below
    const top = consScore === 'phastcons' ? 1 : CONS_MAX;
    const up = (v: number) => Math.max(1.5, (Math.min(v, top) / top) * CONS_UP), dn = (v: number) => Math.max(1.5, (Math.min(-v, -CONS_MIN) / -CONS_MIN) * CONS_DOWN);
    const px = new Map<number, { hi: number; lo: number }>();
    for (let pos = s; pos < e; pos++) {
      const v = d.values[pos - d.start];
      if (!Number.isFinite(v)) continue;
      const a = sc.x(pos), b = sc.x(pos + 1), left = Math.min(a, b), w = Math.abs(b - a);
      if (left + w < sc.plotLeft || left > sc.plotRight) continue;
      // the reference base read only where its letter is drawn (zoomed out, a base is a bar or a pixel's part)
      const refBase = w >= 7 && sc.rich !== false && seqRef && seqRef.chrom === currentChrom ? seqRef.seq[pos - seqRef.start]?.toUpperCase() : undefined;
      if (refBase && /[ACGT]/.test(refBase)) {
        // the base's letter, scaled to its width and to its score (a 20-px glyph: cap height ~14.4, advance ~13)
        const letter = flip ? COMPLEMENT[refBase] : refBase, h = v >= 0 ? up(v) : dn(v), sx = (w * 0.86) / 13, sy = h / 14.4;
        els.push(
          <text key={`l${pos}`} transform={`translate(${left + w / 2},${v >= 0 ? 0 : h}) scale(${sx},${sy})`} textAnchor="middle" fontSize={20} fontWeight={800}
            fill={BASE_COLORS[letter] || BASE_COLORS.N} opacity={v >= 0 ? 1 : 0.45} data-cons-letter={letter}>
            <title>{`${currentChrom}:${(pos + 1).toLocaleString('en-US')} ${letter}${flip ? ` (${refBase} on the + strand)` : ''} · ${consScore === 'phastcons' ? `phastCons ${v.toFixed(2)} (probability of a conserved element)` : `phyloP ${v.toFixed(2)}${v >= 0 ? ' (conserved)' : ' (accelerated)'}`}`}</title>
            {letter}
          </text>,
        );
      } else if (w >= 1) {
        const bw = Math.max(0.6, w - (w > 3 ? 0.6 : 0));
        if (v >= 0) pUp += bar(left, -up(v), bw, up(v)); else pDn += bar(left, 0, bw, dn(v));
      } else {
        const k = Math.floor(left), m = px.get(k) ?? { hi: 0, lo: 0 };
        if (v > m.hi) m.hi = v; if (v < m.lo) m.lo = v;
        px.set(k, m);
      }
    }
    for (const [k, m] of px) {
      if (m.hi > 0) pUp += bar(k, -up(m.hi), 1, up(m.hi));
      if (m.lo < 0) pDn += bar(k, 0, 1, dn(m.lo));
    }
    if (pUp) els.push(<path key="up" d={pUp} fill="#334155" data-cons-bars="up" />);
    if (pDn) els.push(<path key="dn" d={pDn} fill="#94a3b8" data-cons-bars="down" />);
    return els.length ? <>{els}</> : null;
  };
  const consCache = useMemo(() => new Map<string, JSX.Element | null>(), [consTiles, consScore, currentChrom, seqRef, tx?.strand, axis, reverse]);
  const consShapes = showCons && consTiles && !consTooWide ? chunked(consCache, (a, b) => consTiles.collect(a, b, BASE_TILE, baseClip).items.map(r => r.start).join(), (sc, a, b) => {
    const run = baseRun(consTiles.collect(a, b, BASE_TILE, baseClip).items.map(r => ({ start: r.start, values: [r.values] })));
    return run.values ? drawCons(sc, Math.max(a, run.start), Math.min(b, run.end), { start: run.start, values: run.values[0] }) : null;
  }) : null;
  /**
   * The Multiz track: a logo of the 100-vertebrate alignment. In the coding sequence of the transcript shown a column is a
   * codon, its residues stacked (the commonest on top), the stack as tall as the column's information (log2 20 bits at
   * most: every species keeping one residue); elsewhere a column is a base (2 bits at most). Letters in ink, the human
   * one darker; a highlighter behind each column, as strong as the share of species keeping the human residue. Under
   * the logo the human residues (numbered); under them, when asked, every species, its differences only.
   */
  // each column's tooltip, written once (a zoom redraws the columns, not their words)
  const mzTipCache = useMemo(() => new WeakMap<LogoColumn, string>(), [mzClades, mzCells, mzRegion, currentChrom]);
  /** the Multiz logo's columns and the species' rows, drawn on the anchored scale (panScale) with the track's top at 0 */
  const mzBody = useMemo(() => {
    if (!mzCols) return null;
    const scale = panScale, PLOT_LEFT = panScale.plotLeft, plotRight = panScale.plotRight;
    const logoTop = MZ_HEAD, base = logoTop + MZ_LOGO, humanY = base + MZ_HUMAN - 3, rowsTop = base + MZ_HUMAN + 6;
    const MONO_F = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
    const span = (c: LogoColumn) => {
      // a codon split by an intron is drawn over its longer piece (found once a codon: kept with it)
      let piece = LONGER_PIECE.get(c);
      if (!piece) { piece = [...c.cells].sort((a, b) => (b[1] - b[0]) - (a[1] - a[0]))[0]; LONGER_PIECE.set(c, piece); }
      const x0 = scale.x(piece[0]), x1 = scale.x(piece[1]);
      return { x: Math.min(x0, x1), w: Math.abs(x1 - x0) };
    };
    const tip = (c: LogoColumn) => {
      const human = c.letters.find(l => l.ch === c.human)?.n ?? 0;
      const others = c.letters.filter(l => l.ch !== c.human).sort((a, b) => b.n - a.n).map(l => `${l.ch} ×${l.n}`).join(', ');
      const where = c.kind === 'codon' ? `p.${c.human === '*' ? 'Ter' : aa3(c.human)}${c.codon}` : `${currentChrom}:${(c.cells[0][0] + 1).toLocaleString('en-US')}`;
      return `${where}: the human ${c.kind === 'codon' ? 'residue' : 'base'} ${c.human} in ${human} of ${c.aligned} vertebrates aligned (${Math.round(c.keep * 100)} %), ${Math.round(c.share * 100)} % of all ${c.aligned + c.gaps + c.missing}` +
        `${c.major ? `\nmost vertebrates carry ${c.kind === 'codon' ? (c.major.ch === '*' ? 'a stop' : aa3(c.major.ch)) : c.major.ch} (${c.major.n} of the ${c.major.of} others aligned; ${c.human} in ${c.major.human}): human differs` : ''}` +
        `${others ? `\nothers: ${others}` : ''}${c.gaps ? `\n${c.gaps} with a deletion` : ''}${c.missing ? `\n${c.missing} not aligned here` : ''}\ninformation ${c.info.toFixed(2)} of ${c.maxInfo.toFixed(2)} bits${(() => {
        if (!mzClades.length) return '';
        const cc = mzCells?.get(c) ?? cladeCells(c, mzClades), d = keptDepth(cc);
        const rg = mzRegion?.get(c);
        return `${rg != null ? `\nregion (± 3 codons): ${rg.toFixed(2)} (own ${regionOwn(c).toFixed(2)}${c.gaps ? `, deletions counted against it` : ''})` : ''}\nkept down to: ${d ? mzClades[d - 1].name.toLowerCase() : 'not even the primates'}\n${mzClades.map((cl, i) => `${cl.name}: ${cc[i].aligned ? `${cc[i].kept} of ${cc[i].aligned}${cc[i].other ? ` (else ${cc[i].other})` : ''}${cc[i].gaps ? `, ${cc[i].gaps} deleted` : ''}` : 'not aligned'}`).join('\n')}`;
      })()}`;
    };
    // the coding sequence only: outside it (introns, UTRs) a base's conservation is the conservation track's (phyloP,
    // phastCons) and CADD's; the depth line joins each codon to the codon before it
    // every plain rectangle (bars, cells, the region) in one path a colour and opacity, the depth line one path: a few
    // nodes for thousands of codons; a column keeps its own elements only for what is read at its width (letters, tips)
    // parts pushed to arrays and joined once (no string rebuilt a rectangle), numbers rounded without toFixed
    const paths = new Map<string, string[]>(), r1 = (v: number) => Math.round(v * 10) / 10, r2 = (v: number) => Math.round(v * 100) / 100;
    const rect = (fill: string, op: number, x: number, y: number, w: number, h: number) => { const k = `${fill}|${op}`; let a = paths.get(k); if (!a) paths.set(k, a = []); a.push(`M${r1(x)} ${r1(y)}h${r2(w)}v${r1(h)}h${-r2(w)}z`); };
    // the boxes of the human residues most vertebrates lack: their ground under every mark, their outline over it
    let depth = '', derivedBg = '', derivedLine = '';
    const cols: JSX.Element[] = [], tips: JSX.Element[] = [], logo: JSX.Element[] = [];
    // the residues written on the species' cells: one <text> a row and size, a position a letter (each its own anchored
    // chunk, drawn as a <text> a letter would be), not thousands of nodes rebuilt at each zoom
    const cellText = new Map<string, { y: number; fs: number; xs: number[]; chs: string[] }>();
    let lastCodon: LogoColumn | null = null;
    // narrower than a pixel a codon (as CADD and phyloP do with their bases): one codon a pixel, the least conserved
    // there (the one a substitution shows in), so the drawing never holds more columns than the plot has pixels
    const onePx = new Map<number, LogoColumn>();
    for (const c of mzCols) { if (c.kind !== 'codon') continue; const { x, w } = span(c); if (w >= 1 || x + w < PLOT_LEFT || x > plotRight) continue; const p = Math.floor(x), o = onePx.get(p); if (!o || c.keep < o.keep) onePx.set(p, c); }
    const kept = new Set(onePx.values());
    mzCols.forEach((c, k) => {
      if (c.kind !== 'codon') return;
      const prevCodon = lastCodon; lastCodon = c;
      const sp0 = span(c), x = sp0.w < 1 ? Math.floor(sp0.x) : sp0.x, w = sp0.w < 1 ? 1 : sp0.w;
      if (x + w < PLOT_LEFT || x > plotRight || (sp0.w < 1 && !kept.has(c))) return;
      const H = (c.info / c.maxInfo) * c.weight * MZ_LOGO;
      const els: JSX.Element[] = [];
      const colorOf = (ch: string) => AA_COLORS[ch] ?? INK.faint;
      if (w < 3) {
        // too narrow for a letter: a bar half as tall as the information (an overview, lighter than the rows under it), in
        // its commonest residue's colour
        rect(colorOf(c.letters[c.letters.length - 1]?.ch ?? c.human), 1, x + w * 0.1, base - H / 2, Math.max(0.6, w * 0.8), H / 2);
      } else {
        let y = base;
        for (const l of c.letters) {
          const h = (l.n / c.aligned) * H;
          // a Q's tail goes below the baseline: the Q drawn a little lower in height and raised, its tail inside its own share
          const tail = l.ch === 'Q' ? 0.22 : 0;
          if (h >= (w < 4 ? 2.5 : 1.5)) logo.push(<text key={`${k}${l.ch}`} transform={`translate(${x + w * 0.06} ${y - h * tail}) scale(${(w * 0.88) / 12} ${(h * (1 - tail)) / 14.6})`} fontSize={20} fontWeight={700} fontFamily={MONO_F}
            fill={colorOf(l.ch)}>{l.ch}</text>);
          y -= h;
        }
      }
      // most vertebrates carry another residue: the human one boxed in orange, the vertebrates' one above it
      if (c.major && w >= 2) { const box = `M${(x + 0.5).toFixed(1)} ${humanY - 10}h${Math.max(1, w - 1).toFixed(2)}v13h${(-Math.max(1, w - 1)).toFixed(2)}z`; derivedBg += box; derivedLine += box; }
      if (w >= 6) els.push(<text key="h" x={x + w / 2} y={humanY} textAnchor="middle" fontSize={Math.min(11, w * 0.9)} fontWeight={600} fontFamily={MONO_F} fill={c.major ? MZ_DERIVED : INK.text}>{c.human}</text>);
      else if (w >= 2) rect(colorOf(c.human), 0.7, x, humanY - 6, w, 5);
      if (c.codon! % 10 === 0 && w * 10 >= 34) els.push(<text key="n" x={x + w / 2} y={logoTop + 7} textAnchor="middle" fontSize={8} fill={INK.faint}>{c.codon}</text>);
      const cc = mzRowList.length ? mzCells!.get(c)! : null;
      // one cell a codon, a hairline between neighbours where there is room
      const cw = w >= 4 ? w - 1 : Math.max(0.6, w);
      mzRowList.forEach((row, r) => {
        const yy = rowsTop + r * MZ_ROW;
        if (row.kind === 'pad' || row.kind === 'all') return;
        // the region (two rows high): the codon's conservation with its neighbours', as a bar, darker as it rises
        if (row.kind === 'region') {
          const v = mzRegion?.get(c); if (v == null) return;
          const H = 2 * MZ_ROW - 3, bh = Math.max(1, v * H);
          // the colour on the cube of the score: most scores lie above 0.6, and a linear scale left them all a like dark blue
          rect(MZ_REGION[Math.round(v ** 3 * (MZ_REGION.length - 1))], 1, x, yy + 1 + H - bh, cw, bh);
          return;
        }
        // a clade, or a species of an unfolded one, in one code: teal kept (a clade: as dark as most of its species keep
        // it), amber a conservative substitution, red a radical one (BLOSUM62), grey a deletion, the residue written on it
        let fill: string, op: number, ch: string | null = null;
        if (row.kind === 'clade') {
          const x0 = cc![row.i]; if (!x0.aligned) return;
          const share = x0.kept / x0.aligned, del = x0.gaps * 2 > x0.aligned;
          // the teal's opacity in tenths: a few paths, not one a codon
          fill = share > 0.5 ? MZ_KEPT : del ? INK.faint : x0.sim > 0 ? MZ_CONSERVATIVE : MZ_RADICAL; op = share > 0.5 ? Math.round((0.15 + 0.5 * share) * 10) / 10 : 0.85;
          if (share <= 0.5 && !del) ch = x0.other;
        } else {
          const cell = c.bySpecies[row.sp]; if (!cell) return;
          if (cell === 'gap') { fill = INK.faint; op = 0.7; ch = '–'; }
          else if (cell.ch === c.human) { fill = MZ_KEPT; op = 0.3; if (cell.synonymous && w >= 4) els.push(<circle key={`s${r}`} cx={x + cw / 2} cy={yy + MZ_ROW / 2} r={1.2} fill={MZ_KEPT} />); }
          else { const sim = similarity(c.human, cell.ch, c.kind); fill = sim > 0 ? MZ_CONSERVATIVE : MZ_RADICAL; op = 0.85; ch = cell.ch; }
        }
        rect(fill, op, x, yy + 1, cw, MZ_ROW - 2);
        if (ch && w >= 7) {
          const fs = Math.min(10, w * 0.8), y = yy + MZ_ROW - 3, key = `${y}|${fs}`;
          let t = cellText.get(key); if (!t) cellText.set(key, t = { y, fs, xs: [], chs: [] });
          t.xs.push(x + cw / 2); t.chs.push(ch);
        }
      });
      // the depth line: a step under the deepest clade keeping the human residue (its species too when unfolded), joined
      // to the previous codon's step (a pseudo-histogram: the lower, the deeper it is kept); over the primates when not even they keep it
      // left out under 2 px a codon: unreadable there, it would only blacken the clades
      if (w >= 2 && cc && mzDepth && mzCladeEnd.length && cc.some(z => z.aligned)) {
        const lvl = (col: LogoColumn) => { const d = mzDepth.get(col) ?? 0; return d > 0 ? rowsTop + (mzCladeEnd[d - 1] + 1) * MZ_ROW - 1 : rowsTop + mzCladeEnd.first * MZ_ROW + 1; };
        const y1 = lvl(c), prev = prevCodon;
        // the previous codon is on the left, or on the right when the axis runs 3' to 5' (a gene on the minus strand)
        const p = prev ? span(prev) : null, left = p && Math.abs(p.x + p.w - x) < 2, right = p && Math.abs(x + w - p.x) < 2;
        depth += prev && left ? `M${x.toFixed(1)} ${lvl(prev)}V${y1}H${(x + w).toFixed(1)}` : prev && right ? `M${x.toFixed(1)} ${y1}H${(x + w).toFixed(1)}V${lvl(prev)}` : `M${x.toFixed(1)} ${y1}H${(x + w).toFixed(1)}`;
      }
      if (els.length) cols.push(<g key={k} data-mz-col={`c${c.codon}`} data-mz-keep={c.keep.toFixed(3)}>{els}</g>);
      // a tooltip where a column can be pointed at
      if (w >= 2) { let t = mzTipCache.get(c); if (t == null) mzTipCache.set(c, t = tip(c)); tips.push(<rect key={`t${k}`} x={x} y={logoTop} width={w} height={MZ_LOGO + MZ_HUMAN} fill="transparent" data-export="skip"><title>{t}</title></rect>); }
    });
    return <>
      {derivedBg && <path d={derivedBg} fill={MZ_DERIVED_BG} />}
      {/* the letters cut at the logo's baseline: a Q's tail stays out of the human row */}
      <defs><clipPath id={`${idPrefix}mz-logo`}><rect x={-1e6} y={logoTop - 2} width={2e6} height={base - logoTop + 2} /></clipPath></defs>
      <g clipPath={`url(#${idPrefix}mz-logo)`}>{logo}</g>
      {[...paths].map(([key, d]) => { const [fill, op] = key.split('|'); return <path key={key} d={d.join('')} fill={fill} opacity={+op} />; })}
      {derivedLine && <path d={derivedLine} fill="none" stroke={MZ_DERIVED} strokeWidth={1} data-mz-derived />}
      {cols}
      {[...cellText].map(([key, t]) => <text key={`ct${key}`} x={t.xs.join(' ')} y={t.y} textAnchor="middle" fontSize={t.fs} fontWeight={700} fontFamily={MONO_F} fill="#fff">{t.chs.join('')}</text>)}
      {depth && <path d={depth} fill="none" stroke={INK.text} strokeWidth={2.2} strokeLinecap="square" data-mz-depth />}
      {tips}
    </>;
  }, [mzCols, mzWin, mzRowList, mzClades, mzCells, mzRegion, mzCladeEnd, mzDepth, panScale, currentChrom, mzTipCache]); // eslint-disable-line react-hooks/exhaustive-deps
  const renderMultiz = (yOff: number) => {
    const plotRight = PLOT_LEFT + plotWidth, tooWide = baseTooWide, logoTop = yOff + MZ_HEAD, base = logoTop + MZ_LOGO;
    const humanY = base + MZ_HUMAN - 3, rowsTop = base + MZ_HUMAN + 6;
    const inView = mzCols?.filter(c => c.cells.some(([a, b]) => b > viewStart && a < viewEnd));
    const nMajor = inView?.filter(c => c.major && c.kind === 'codon').length ?? 0;
    const status = tooWide ? (mzCols ? `${zoomInText(BASE_TRACKS_MAX_BP)} to read more: the stretch read stays drawn` : `${zoomInText(BASE_TRACKS_MAX_BP)} to read it`) : baseNoneShown && !inView?.some(c => c.kind === 'codon') ? baseNoneShown : mzGot?.error && !mzCols ? `not read: ${mzGot.error.slice(0, 90)}` : !mzCols ? (mzGot?.loading ? 'reading the alignment…' : 'no coding sequence in view: nothing read (the bases\' conservation is the conservation track\'s, phyloP / phastCons)')
      : !inView!.some(c => c.kind === 'codon') ? `${(mzWin?.species.length ?? 0) + 1} vertebrates · no coding sequence in view: the bases' conservation is the conservation track's (phyloP / phastCons)${mzGot?.loading ? ' · updating…' : ''}`
      : `${(mzWin?.species.length ?? 0) + 1} vertebrates · residues as tall as the codon's information${multizRows ? ' · region (± 3 codons) · clades: kept down to the dark line' : ''}${mzGot?.loading ? ' · updating…' : ''}`;
    const name = (sp: string) => { const n = MULTIZ_SPECIES[sp]?.[0] ?? sp; return n.length > 11 ? `${n.slice(0, 10)}…` : n; };
    return (
      <g fontFamily={FONT} data-multiz-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-mz`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={multizH} /></clipPath></defs>
        <text x={PLOT_LEFT + 4} y={yOff + 11} fontSize={10}>
          <tspan fill={INK.text} fontWeight={600}>Multiz vertebrates</tspan>
          <tspan fill={INK.muted}>{`  ${status}`}</tspan>
          {mzGot?.error && !tooWide && retryTiles(mzTiles, 'multiz')}
          {inView?.some(c => c.kind === 'codon') && <>
            <tspan fill={INK.muted}>{'  ·  '}</tspan>
            {AA_CLASSES.map(c => <tspan key={c.name} fill={c.color} fontWeight={600} data-aa-class={c.name}>{`${c.name} `}<title>{`${c.name}: ${[...c.aa].join(' ')}`}</title></tspan>)}
          </>}
          {nMajor > 0 && <tspan fill={MZ_DERIVED} fontWeight={600}>{`  ·  ▢ ${nMajor} human residue${nMajor > 1 ? 's' : ''} most vertebrates lack`}<title>A human residue (or base) boxed in orange: more than half of the other vertebrates aligned there carry another one (its tooltip names it).</title></tspan>}
        </text>
        <g clipPath={`url(#${idPrefix}sashimi-clip-mz)`}>
          {/* the region's frame: its full height (a score of 1) in a light ground, half of it dashed */}
          {mzCols && mzRowList[0]?.kind === 'region' && <><rect x={PLOT_LEFT} y={rowsTop + 1} width={plotWidth} height={2 * MZ_ROW - 3} fill="#f8fafc" /><line x1={PLOT_LEFT} x2={PLOT_LEFT + plotWidth} y1={rowsTop + MZ_ROW - 0.5} y2={rowsTop + MZ_ROW - 0.5} stroke={INK.grid} strokeDasharray="3 3" /></>}
          <g transform={panXf(yOff)}>{mzBody}</g>
          {mzCols && <line x1={PLOT_LEFT} y1={base + 0.5} x2={plotRight} y2={base + 0.5} stroke={INK.grid} />}
          {/* the clades' and species' code, on the empty row above them */}
          {mzCols && (r => r >= 0 && (() => { const y = rowsTop + r * MZ_ROW, items: [string, number, string, boolean?][] = [[MZ_KEPT, 0.5, 'human residue kept'], [MZ_CONSERVATIVE, 0.85, 'conservative substitution'], [MZ_RADICAL, 0.85, 'radical substitution'], [INK.faint, 0.7, 'deletion'], [MZ_KEPT, 0.3, 'same residue, another codon (synonymous)', true]];
            let x = PLOT_LEFT + 6; return <g data-mz-legend fontSize={9} fill={INK.muted}>{items.map(([c, op, w, dot]) => { const x0 = x; x += 16 + w.length * 4.7 + 12; return <g key={w}>
              <rect x={x0} y={y + 2} width={12} height={MZ_ROW - 4} fill={c} opacity={op} />{dot && <circle cx={x0 + 6} cy={y + MZ_ROW / 2} r={1.2} fill={MZ_KEPT} />}
              <text x={x0 + 16} y={y + MZ_ROW - 3}>{w}</text></g>; })}</g>; })())(mzRowList.findIndex(row => row.kind === 'all'))}
          {mzCols && mzRowList.map((row, r) => row.kind === 'species' && (
            <line key={`band${r}`} x1={PLOT_LEFT} y1={rowsTop + (r + 1) * MZ_ROW - 0.5} x2={PLOT_LEFT + plotWidth} y2={rowsTop + (r + 1) * MZ_ROW - 0.5} stroke="#94a3b8" strokeWidth={0.8} pointerEvents="none" />
          ))}
        </g>
        {mzCols && mzRowList.map((row, r) => {
          const y = rowsTop + r * MZ_ROW + MZ_ROW - 3;
          if (row.kind === 'region') return <text key="nregion" x={PLOT_LEFT - 4} y={y + 2} textAnchor="end" fontSize={9} fontWeight={600} fill={INK.text} data-mz-region-label>
            <tspan x={PLOT_LEFT - 4} dy={-3}>Region</tspan><tspan x={PLOT_LEFT - 4} dy={10} fontSize={8.5} fontWeight={400} fill={INK.muted}>± 3 codons</tspan>
            <title>{'Each codon\'s conservation mixed with its neighbours\': half its own share of vertebrates keeping the human residue (times the share of those read there without a deletion, Capra & Singh\'s gap penalty), half the mean of the codons within 3 on each side (after Capra & Singh, Bioinformatics 2007;23:1875-82). The bar rises and darkens with it: tall and dark, a residue inside a stretch conserved all along; short and pale, conserved alone or in a variable stretch.'}</title></text>;
          if (row.kind === 'pad') return null;
          // under the region: every clade unfolded to its species, or all folded, at once
          if (row.kind === 'all') { const all = mzClades.every(cl => mzOpen.includes(cl.name)); return (
            <g key="nall" style={{ cursor: 'pointer' }} data-export="skip" data-mz-all role="button" onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); setMzOpen(all ? [] : mzClades.map(cl => cl.name)); }}>
              <text x={PLOT_LEFT - 4} y={y} textAnchor="end" fontSize={9} fontWeight={600} fill={INK.select}>{all ? '▾ fold all' : '▸ all species'}</text>
              <title>{all ? 'Fold every clade back to its row' : 'Unfold every clade to its species, at once'}</title>
            </g>); }
          if (row.kind === 'clade') { const cl = mzClades[row.i], open = mzOpen.includes(cl.name); return (
            <g key={`n${cl.name}`} style={{ cursor: 'pointer' }} data-export="skip" data-mz-clade={cl.name} onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); setMzOpen(o => (open ? o.filter(x => x !== cl.name) : [...o, cl.name])); }}>
              <text x={PLOT_LEFT - 4} y={y} textAnchor="end" fontSize={9} fontWeight={600} fill={INK.select}>{`${open ? '▾' : '▸'} ${CLADE_SHORT[cl.name] ?? cl.name}`}</text>
              <title>{`${cl.name}: ${cl.species.map(sp => MULTIZ_SPECIES[sp]?.[0] ?? sp).join(', ')}\nteal: most keep the human residue (darker, more of them); amber: a conservative substitution (BLOSUM62 above 0); red: a radical one; grey: deletions\nthe dark line under a clade: the human residue is kept from the primates down to it (depth); red over the primates: not even they keep it\nclick: ${open ? 'fold its species' : 'a row per species'}`}</title>
            </g>); }
          const sp = row.sp;
          return <text key={`n${sp}`} x={PLOT_LEFT - 4} y={y} textAnchor="end" fontSize={8.5} fill={INK.muted}>
            {name(sp)}<title>{`${MULTIZ_SPECIES[sp]?.[0] ?? sp} (${sp}${MULTIZ_SPECIES[sp] ? `, ${MULTIZ_SPECIES[sp][1]}` : ''})`}</title>
          </text>;
        })}
        {/* the species' rows, switched from the track itself: drawn last, over the logo's tall letters */}
        {mzWin && <g data-export="skip" style={{ cursor: 'pointer' }} onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); setMultizRows(v => !v); }} data-mz-species-toggle role="button">
          <rect x={plotRight - 150} y={yOff + 1} width={146} height={14} rx={7} fill={multizRows ? INK.select : INK.bg} stroke={INK.select} strokeWidth={0.8} />
          <text x={plotRight - 77} y={yOff + 11} textAnchor="middle" fontSize={9} fontWeight={600} fill={multizRows ? '#fff' : INK.select}>{multizRows ? '▾ hide the clades' : `▸ depth and clades (${mzWin.species.length} species)`}</text>
          <title>{multizRows ? 'Hide the depth and clade rows' : 'Under the logo: how far down the tree the human residue is kept, then a row per clade (each unfolds to its species)'}</title>
        </g>}
        {mzCols && <text x={PLOT_LEFT - 4} y={humanY} textAnchor="end" fontSize={9} fontWeight={600} fill={INK.text}>{compact ? 'Hs' : 'Human'}<title>Human</title></text>}
      </g>
    );
  };
  const renderCons = (yOff: number) => {
    const H = CONS_PANEL_H, base = yOff + 18 + CONS_UP + 2, plotRight = PLOT_LEFT + plotWidth;
    const tooWide = consTooWide;
    const err = consData?.error;
    const status = tooWide ? `${zoomInText(CONS_MAX_BP)} to read it` : baseNoneShown ?? (err ? `not read: ${err.slice(0, 80)}` : !consShapes?.length || consData?.gaps.length ? 'reading…'
      : basePx(scale) < 7 ? 'zoom in to the bases to see each one as its letter' : 'each base as tall as its conservation');
    return (
      <g fontFamily={FONT} data-cons-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-cons`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 13} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>Conservation</tspan>
          <tspan fill={INK.muted}>{consScore === 'phastcons' ? '  phastCons, 100 vertebrates (UCSC) · the probability of a conserved element · ' : '  phyloP, 100 vertebrates (UCSC) · above the line conserved, below accelerated · '}</tspan>
          <tspan fill={err ? UNIQUE_COLOR : INK.muted}>{status}</tspan>
          {err && !tooWide && retryTiles(consTiles, 'conservation')}
          <title>{consScore === 'phastcons'
            ? 'phastCons (Siepel et al. 2005) across UCSC\'s alignment of 100 vertebrates: the probability (0 to 1) that a base lies in a conserved element, smoothed over its neighbours (a run of bases at much the same height).'
            : 'phyloP (Pollard et al. 2010) across UCSC\'s alignment of 100 vertebrates: each base\'s own score, positive where it changed less than neutral evolution would (conserved), negative where it changed more (accelerated). Drawn up to +7.5 above the line and down to −4 below it.'}</title>
        </text>
        <line x1={PLOT_LEFT} y1={base} x2={plotRight} y2={base} stroke={INK.grid} />
        {(consScore === 'phastcons' ? [[CONS_MAX, '1'], [CONS_MAX / 2, '0.5'], [0, '0']] : [[CONS_MAX, `+${CONS_MAX}`], [0, '0'], [CONS_MIN, `${CONS_MIN}`]]).map(([v, t]) => <text key={t as string} x={plotRight - 4} y={base - ((v as number) >= 0 ? ((v as number) / CONS_MAX) * CONS_UP : -((v as number) / CONS_MIN) * CONS_DOWN) + 3} fontSize={8.5} textAnchor="end" fill={INK.faint}>{t}</text>)}
        <g clipPath={`url(#${idPrefix}sashimi-clip-cons)`}>{!tooWide && loadingBands(consData?.gaps, yOff + 17, H - 19)}<g transform={`translate(0,${base})`}>{consShapes}</g></g>
      </g>
    );
  };
  /**
   * A signal track (bedGraph, bigWig): a pixel column a value from the zero line (bars), or the line of the means, or a
   * strip coloured by them (heatmap); where several of the file's values share a column, their range (min to max) is
   * drawn lighter behind the mean, so a peak or a dip narrower than a pixel stays seen. The scale: the kind's fixed range,
   * the view's own (0 to its highest; ± its largest for a signed kind), or shared with the shown tracks of the same kind.
   * A value past a fixed range is cut there with a dark tick. Hover a column for its position and values.
   */
  const renderSignal = (f: SignalInfo, yOff: number) => {
    const o = sigOpt(f), H = o.height, plotRight = PLOT_LEFT + plotWidth, key = `sig:${f.file}`;
    const d = sigData[f.file], c = sigCols.cols[f.file];
    const err = d && 'error' in d && d.chrom === currentChrom ? d.error : null;
    const prof = f.profile, asSample = isSigSample(f), own = signalColor.get(f.file);
    // a sample in its sample colour, unless its values are signed (gains and losses keep their two colours) or its track line sets one
    const colors = f.track.color ? { pos: f.track.color, neg: f.track.altColor ?? f.track.color } : asSample && own && !prof.diverging ? { pos: own, neg: own } : SIGNAL_COLORS[prof.kind];
    const ext = o.scale === 'shared' ? sigCols.kinds[prof.kind] ?? null : c ? columnsExtent(c) : null;
    const [lo, hi] = signalRange(prof, o.scale, ext);
    const top = yOff + 17, bottom = yOff + H - 3, h = Math.max(4, bottom - top);
    const y = (v: number) => top + ((hi - Math.min(hi, Math.max(lo, v))) / (hi - lo || 1)) * h;
    const y0 = y(Math.min(hi, Math.max(lo, 0)));
    // bars and ranges in whole pixels (x at the column's left, the half pixel added by the group's transform): integers
    // make short strings, a few thousand a frame; the line in tenths of a pixel
    const r1 = (v: number) => Math.round(v * 10) / 10, yi = (v: number) => Math.round(y(v)), y0s = Math.round(y0);
    let solidPos = '', solidNeg = '', light = '', line = '', capped = '';
    const heat: JSX.Element[] = [];
    if (c && o.graph !== 'heat') {
      let pen = false;
      for (let i = 0; i < c.has.length; i++) {
        if (!c.has[i]) { pen = false; continue; }
        const x = PLOT_LEFT + i, m = c.mean[i];
        if (c.max[i] > c.min[i]) light += `M${x} ${yi(c.max[i])}V${yi(c.min[i])}`;
        if (o.graph === 'bar') { if (m >= 0) solidPos += `M${x} ${y0s}V${yi(m)}`; else solidNeg += `M${x} ${y0s}V${yi(m)}`; }
        else { line += `${pen ? 'L' : 'M'}${x} ${r1(y(m))}`; pen = true; }
        if (c.max[i] > hi || c.min[i] < lo) capped += `M${x} ${Math.round(c.max[i] > hi ? top : bottom - 2)}v2`;
      }
    } else if (c) {
      // heatmap: white to the positive colour (to the negative one below 0), by the mean over the range
      for (let i = 0; i < c.has.length; i++) {
        if (!c.has[i]) continue;
        const m = c.mean[i], t = prof.diverging ? Math.min(1, Math.abs(m) / Math.max(Math.abs(lo), Math.abs(hi))) : Math.min(1, Math.max(0, (m - lo) / (hi - lo || 1)));
        heat.push(<rect key={i} x={PLOT_LEFT + i} y={top} width={1} height={h} fill={m < 0 ? colors.neg : colors.pos} opacity={0.08 + 0.92 * t} />);
      }
    }
    const name = f.track.name || f.file;
    const wrongBuild = signalBuildMismatch(f, build);
    const status = err ? `not read: ${err.slice(0, 90)}` : !d || (d.chrom !== currentChrom) ? 'reading…' : !c || !columnsExtent(c) ? 'no data in view' : null;
    const hov = sigHover?.file === f.file && c && sigHover.col >= 0 && sigHover.col < c.has.length ? sigHover.col : null;
    return (
      <g key={key} fontFamily={FONT} data-signal-track={f.file} data-signal-kind={prof.kind}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-${key.replace(/[^\w-]/g, '_')}`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        {asSample && own && <rect x={PLOT_LEFT + 8} y={yOff + 4} width={9} height={9} rx={2} fill={own} />}
        <text x={PLOT_LEFT + (asSample && own ? 22 : 8)} y={yOff + 12} fontSize={10} data-signal-title>
          <tspan fill={asSample && own ? own : INK.text} fontWeight={700}>{name}</tspan>
          <tspan fill={INK.muted}>{`  ${prof.label} · ${f.format === 'bigwig' ? 'bigWig' : 'bedGraph sample'} · scale ${fmtSignal(lo)} to ${fmtSignal(hi)} (${o.scale === 'fixed' ? 'fixed' : o.scale === 'shared' ? 'shared with its kind' : 'the view'})`}</tspan>
          {status && <tspan fill={err ? UNIQUE_COLOR : INK.muted}>{`  · ${status}`}</tspan>}
          {wrongBuild && <tspan fill={UNIQUE_COLOR} fontWeight={600} data-signal-build>{`  · ⚠ ${(f.asm?.build ?? f.asm?.other)}, not ${build}`}</tspan>}
          <title>{`${f.file}${wrongBuild ? `\n⚠ ${wrongBuild}` : ''}\n${prof.label}: told from its values (${prof.why})\nvalues in the file: ${fmtSignal(f.stats.min)} to ${fmtSignal(f.stats.max)}, median ${fmtSignal(f.stats.median)}\n${o.graph === 'heat' ? 'heatmap: each pixel coloured by the mean of the values under it' : 'each pixel: the mean of the values under it, their range (min to max) lighter behind it'}; a gap is a stretch with no data. Scale, graph and height: click the track's grip.`}</title>
        </text>
        {o.graph !== 'heat' && asSample && <>
          {/* a sample's axis: in the margin, as the depth axis of the alignments, with the kind written along it */}
          {[hi, ...(lo < 0 && hi > 0 ? [0] : []), lo].map(v => <text key={v} x={PLOT_LEFT - 7} y={y(v) + 3} textAnchor="end" fontSize={9} fill={INK.muted}>{fmtSignal(v)}</text>)}
          {h >= 30 && <text transform={`translate(12, ${top + h / 2}) rotate(-90)`} textAnchor="middle" fill={INK.faint} fontSize={8.5} letterSpacing={0.3}>{prof.kind === 'log2' ? 'log2 ratio' : prof.kind === 'counts' ? 'depth' : prof.kind === 'fraction' || prof.kind === 'percent' ? 'methylation' : 'signal'}</text>}
        </>}
        {o.graph !== 'heat' && <>
          {!asSample && <text x={plotRight - 4} y={top + 7} textAnchor="end" fontSize={8.5} fill={INK.faint}>{fmtSignal(hi)}</text>}
          {!asSample && <text x={plotRight - 4} y={bottom - 1} textAnchor="end" fontSize={8.5} fill={INK.faint}>{fmtSignal(lo)}</text>}
          {lo < 0 && hi > 0 && <line x1={PLOT_LEFT} y1={y0} x2={plotRight} y2={y0} stroke={INK.grid} />}
        </>}
        <g clipPath={`url(#${idPrefix}sashimi-clip-${key.replace(/[^\w-]/g, '_')})`}>
          {heat}
          <g transform="translate(0.5,0)">
            {light && <path d={light} stroke={colors.pos} strokeWidth={1} opacity={0.3} />}
            {solidPos && <path d={solidPos} stroke={colors.pos} strokeWidth={1} />}
            {solidNeg && <path d={solidNeg} stroke={colors.neg} strokeWidth={1} />}
            {line && <path d={line} fill="none" stroke={colors.pos} strokeWidth={1.4} />}
            {capped && <path d={capped} stroke="#111827" strokeWidth={1} />}
          </g>
          {hov != null && <line x1={PLOT_LEFT + hov + 0.5} y1={top} x2={PLOT_LEFT + hov + 0.5} y2={bottom} stroke="#111827" strokeWidth={0.8} opacity={0.6} pointerEvents="none" />}
        </g>
        <rect x={PLOT_LEFT} y={top} width={plotWidth} height={h} fill="transparent" data-export="skip"
          onMouseMove={e => { const col = Math.floor(svgPoint(e).x - PLOT_LEFT); setSigHover(p => (p?.file === f.file && p.col === col ? p : { file: f.file, col })); }}
          onMouseLeave={() => setSigHover(p => (p?.file === f.file ? null : p))} />
        {hov != null && c && (() => {
          const pos = Math.floor(scale.invert(PLOT_LEFT + hov + 0.5));
          const v = !c.has[hov] ? 'no data' : c.min[hov] === c.max[hov] ? fmtSignal(c.mean[hov]) : `${fmtSignal(c.mean[hov])} (range ${fmtSignal(c.min[hov])} to ${fmtSignal(c.max[hov])})`;
          const text = `${currentChrom}:${(pos + 1).toLocaleString('en-US')} · ${v}`, w = text.length * 5.6 + 12;
          const x = Math.min(plotRight - w, Math.max(PLOT_LEFT, PLOT_LEFT + hov + 8));
          return <g pointerEvents="none" data-export="skip" data-signal-hover><rect x={x} y={top} width={w} height={15} rx={3} fill="#111827" opacity={0.85} /><text x={x + 6} y={top + 10.5} fontSize={9.5} fill="#fff">{text}</text></g>;
        })()}
      </g>
    );
  };
  /**
   * The Regulatory track: ENCODE's cCREs in view as boxes in their class's colour (ENCODE's), the promoter-like ones
   * drawn last (on top), each box its class code inside when it has room; the title counts them by class, a swatch a
   * class. Past REG_MAX_BP it asks to zoom in.
   */
  const regLayout = useMemo(() => {
    const d = regData;
    // nothing in yet: "reading…" rather than "no candidate element in view"
    if (!showReg || !d || (!d.items.length && d.gaps.length) || viewEnd - viewStart > REG_MAX_BP) return null;
    const inView = d.items.filter(c => c.end > viewStart && c.start < viewEnd);
    const counts = new Map<CcreClass, number>();
    for (const c of inView) counts.set(c.cls, (counts.get(c.cls) ?? 0) + 1);
    return { inView, counts };
  }, [showReg, regData, currentChrom, viewStart, viewEnd]);
  /** the elements' boxes, on the anchored scale (top of the boxes at 0): kept through a pan, shifted (panXf) */
  const regBoxes = useMemo(() => {
    const d = regData;
    if (!showReg || !d || viewEnd - viewStart > REG_MAX_BP) return null;
    // the promoter-like last: drawn over the others where they touch at this zoom
    const order = new Map(CCRE_CLASSES.map((c, i) => [c.k, i])), sc = panScale, boxH = 15;
    const drawn = d.items.filter(c => c.end > panRange[0] && c.start < panRange[1]).sort((a, b) => (order.get(b.cls)! - order.get(a.cls)!) || a.start - b.start);
    return drawn.map(c => {
      const a = sc.x(c.start), b = sc.x(c.end), x = Math.min(a, b), w = Math.max(1.2, Math.abs(b - a));
      const k = CCRE_CLASS[c.cls], label = w > c.cls.length * 5.6 + 6;
      return (
        <g key={c.id} data-ccre={c.cls}>
          <title>{ccreTitle(c, currentChrom)}</title>
          <rect x={x} y={0} width={w} height={boxH} rx={w > 6 ? 2 : 0} fill={k.color} opacity={c.cls === 'PLS' || c.cls === 'pELS' || c.cls === 'dELS' ? 0.92 : 0.8} />
          {label && <text x={x + w / 2} y={10.5} textAnchor="middle" fontSize={9} fontWeight={700} fill={c.cls === 'PLS' || c.cls === 'CA-TF' ? '#ffffff' : '#1e293b'} pointerEvents="none">{c.cls}</text>}
        </g>
      );
    });
  }, [showReg, regData, currentChrom, viewEnd - viewStart > REG_MAX_BP, panScale, panRange]); // eslint-disable-line react-hooks/exhaustive-deps
  const renderReg = (yOff: number) => {
    const H = REG_PANEL_H, plotRight = PLOT_LEFT + plotWidth, boxY = yOff + 21, boxH = 15;
    const tooWide = viewEnd - viewStart > REG_MAX_BP;
    const err = regData?.error;
    const L = regLayout;
    return (
      <g fontFamily={FONT} data-reg-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-reg`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 13} fontSize={10} data-reg-title>
          <tspan fill={INK.text} fontWeight={700}>Regulatory</tspan>
          <tspan fill={INK.muted}>{'  ENCODE cCREs v4 (UCSC) · '}</tspan>
          {tooWide ? <tspan fill={INK.muted}>{`zoom in below ${formatBp(REG_MAX_BP)} to read them`}</tspan>
            : err ? <tspan fill={UNIQUE_COLOR}>{`not read: ${err.slice(0, 80)}`}</tspan>
            : !L ? <tspan fill={INK.muted}>reading…</tspan>
            : !L.inView.length ? <tspan fill={INK.muted}>no candidate element in view</tspan>
            : <>
              <tspan fill={INK.muted}>{`${L.inView.length.toLocaleString('en-US')} in view${regData?.gaps.length ? ' (reading…)' : ''}  `}</tspan>
              {CCRE_CLASSES.filter(c => L.counts.has(c.k)).map(c => (
                <React.Fragment key={c.k}><tspan fill={c.color} fontSize={11}>{'■'}</tspan><tspan fill={INK.text}>{` ${c.k} ${L.counts.get(c.k)}   `}</tspan></React.Fragment>
              ))}
            </>}
          <title>{'ENCODE registry of candidate cis-regulatory elements, v4 (ENCODE Project Consortium, Nature 2020; SCREEN): DNase hypersensitive sites classed by their H3K4me3, H3K27ac and CTCF signals and their distance to an annotated TSS. '
            + CCRE_CLASSES.map(c => `${c.k} (${c.name}): ${c.hint}`).join('; ')
            + '. Each element\'s signals are its maxima over the biosamples ENCODE assayed: a candidate in some cell type, not necessarily active in the tissue studied. Hover an element for its accession and Z-scores.'}</title>
        </text>
        <g clipPath={`url(#${idPrefix}sashimi-clip-reg)`}>
          {!tooWide && loadingBands(regData?.gaps, boxY - 2, boxH + 4)}
          {L && <g transform={panXf(boxY)}>{regBoxes}</g>}
        </g>
      </g>
    );
  };
  /**
   * The CADD track's shapes (caddBaseData: the PHRED of each base's three substitutions, CADD 1.7), up from its baseline,
   * PHRED 30 at the top (higher ones capped there, a dark tick on them): a bar a base as tall as its highest
   * substitution (the base's sensitivity to change), shared in the colours of the three new bases in proportion to their
   * scores (each cut at the cap; the highest at the bottom); zoomed in to the bases (7 px a base), the highest one's
   * letter under the line, each part's inside when it has room (the transcript's strand), the three scores in its
   * tooltip; past a base a pixel, a pixel's highest, grey.
   */
  const CADD_UP = 48, CADD_CAP = 30;
  const caddTooWide = shownBp > CADD_MAX_BP;
  /** CADD over [s, e) drawn on a chunk's own scale (see `chunked`) */
  const drawCadd = (sc: ChunkScale, s: number, e: number, d: { start: number; values: Record<'A' | 'C' | 'G' | 'T', Float32Array> }) => {
    const els: JSX.Element[] = [];
    const flip = (tx?.strand ?? 1) < 0;
    // narrower than 7 px a base: a path a colour, not a rectangle a part
    const paths = new Map<string, string>();
    const bar = (fill: string, x: number, y: number, w: number, h: number) => paths.set(fill, (paths.get(fill) ?? '') + `M${x.toFixed(1)} ${y.toFixed(1)}h${w.toFixed(2)}v${h.toFixed(1)}h${(-w).toFixed(2)}z`);
    const h = (v: number) => Math.max(1, (Math.min(v, CADD_CAP) / CADD_CAP) * CADD_UP);
    const shown = (b: string) => (flip ? COMPLEMENT[b] : b);
    const px = new Map<number, number>();
    for (let pos = s; pos < e; pos++) {
      const a = sc.x(pos), b = sc.x(pos + 1), left = Math.min(a, b), w = Math.abs(b - a);
      if (left + w < sc.plotLeft || left > sc.plotRight) continue;
      const refBase = seqRef && seqRef.chrom === currentChrom ? seqRef.seq[pos - seqRef.start]?.toUpperCase() : undefined;
      if (w < 1) {
        // narrower than a pixel a base: only the pixel's highest substitution counts, read without building the base's parts
        let mx = -1;
        for (const b of BASES) { if (b === refBase) continue; const v = d.values[b][pos - d.start]; if (Number.isFinite(v) && !(refBase == null && v === 0) && v > mx) mx = v; }
        const k = Math.floor(left);
        if (mx >= 0 && mx > (px.get(k) ?? -1)) px.set(k, mx);
        continue;
      }
      const alts = (['A', 'C', 'G', 'T'] as const).filter(x => x !== refBase).map(x => ({ b: x, v: d.values[x][pos - d.start] })).filter(x => Number.isFinite(x.v) && !(refBase == null && x.v === 0));
      if (!alts.length) continue;
      const top = alts.reduce((m, x) => (x.v > m.v ? x : m));
      // the bar as tall as the highest substitution, shared between the three in proportion to their scores (each cut at
      // the cap): three alike, three equal parts; one far below the others, a thin part. The highest at the bottom.
      const order = [...alts].sort((x, y) => y.v - x.v), H = h(top.v);
      const share = order.map(x => Math.max(0, Math.min(x.v, CADD_CAP))), sum = share.reduce((t, v) => t + v, 0) || 1;
      const segs: { b: string; y: number; hh: number }[] = [];
      let y0 = 0;
      order.forEach((x, k) => { const hh = (share[k] / sum) * H; if (hh > 0) segs.push({ b: shown(x.b), y: -(y0 + hh), hh }); y0 += hh; });
      if (w >= 7 && sc.rich !== false) {
        const gap = w >= 14 ? 1.5 : 0.5, bw = Math.max(0.6, w - 2 * gap), col = BASE_COLORS[shown(top.b)] || BASE_COLORS.N;
        const title = `${currentChrom}:${(pos + 1).toLocaleString('en-US')} ${refBase ? shown(refBase) : '?'}${flip && refBase ? ` (${refBase} on the + strand)` : ''} · CADD PHRED, highest first\n${order.map(x => `${shown(refBase ?? 'N')}>${shown(x.b)} ${x.v.toFixed(1)}`).join(' · ')}\nThe bar: the highest, shared between the three in proportion to their scores (each cut at ${CADD_CAP})`;
        els.push(
          <g key={`c${pos}`} data-cadd-base={pos} data-cadd-alt={shown(top.b)}>
            <title>{title}</title>
            <rect x={left} y={-CADD_UP} width={w} height={CADD_UP + 12} fill="transparent" />
            {segs.map(g => (
              <g key={g.b}>
                <rect x={left + gap} y={g.y} width={bw} height={g.hh} fill={BASE_COLORS[g.b] || BASE_COLORS.N} opacity={0.88} data-cadd-seg={g.b} />
                {g.hh >= 11 && bw >= 9 && <text x={left + w / 2} y={g.y + g.hh / 2 + 3.5} textAnchor="middle" fontSize={Math.min(10, bw * 0.75)} fontWeight={700} fill="#ffffff">{g.b}</text>}
              </g>
            ))}
            {top.v > CADD_CAP && <rect x={left + gap} y={-CADD_UP} width={bw} height={2} fill="#0f172a" />}
            <text x={left + w / 2} y={10} textAnchor="middle" fontSize={Math.min(10, w * 0.8)} fontWeight={700} fill={col}>{shown(top.b)}</text>
          </g>,
        );
      } else {
        const bw = Math.max(0.6, w - (w > 3 ? 0.6 : 0));
        segs.forEach(g => bar(BASE_COLORS[g.b] || '#475569', left, g.y, bw, g.hh));
      }
    }
    for (const [k, v] of px) bar('#475569', k, -h(v), 1, h(v));
    for (const [fill, d] of paths) els.push(<path key={`p${fill}`} d={d} fill={fill} opacity={fill === '#475569' ? 1 : 0.88} />);
    return els.length ? <>{els}</> : null;
  };
  const caddCache = useMemo(() => new Map<string, JSX.Element | null>(), [caddTiles, currentChrom, seqRef, tx?.strand, axis, reverse]);
  const caddShapes = showCadd && caddTiles && !caddTooWide ? chunked(caddCache, (a, b) => caddTiles.collect(a, b, BASE_TILE, baseClip).items.map(r => r.start).join(), (sc, a, b) => {
    const run = baseRun(caddTiles.collect(a, b, BASE_TILE, baseClip).items.map(r => ({ start: r.start, values: [r.values.A, r.values.C, r.values.G, r.values.T] })));
    return run.values ? drawCadd(sc, Math.max(a, run.start), Math.min(b, run.end), { start: run.start, values: { A: run.values[0], C: run.values[1], G: run.values[2], T: run.values[3] } }) : null;
  }) : null;
  const renderCadd = (yOff: number) => {
    const H = CADD_PANEL_H, base = yOff + 18 + CADD_UP + 2, plotRight = PLOT_LEFT + plotWidth;
    const tooWide = caddTooWide;
    const err = caddBaseData?.error;
    const status = tooWide ? `${zoomInText(CADD_MAX_BP)} to read it` : baseNoneShown ?? (err ? `not read: ${err.slice(0, 80)}` : !caddShapes?.length || caddBaseData?.gaps.length ? 'reading…'
      : basePx(scale) < 7 ? 'zoom in to the bases to see which substitution' : 'each bar as tall as the highest substitution, shared between the three in proportion to their scores; hover for them');
    return (
      <g fontFamily={FONT} data-cadd-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-cadd`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 13} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>CADD</tspan>
          <tspan fill={INK.muted}>{`  highest PHRED of each base's substitutions, v1.7 (UCSC) · capped at ${CADD_CAP} · `}</tspan>
          <tspan fill={err ? UNIQUE_COLOR : INK.muted}>{status}</tspan>
          {err && !tooWide && retryTiles(caddTiles, 'cadd')}
          <title>{`CADD 1.7 (Schubach et al. 2024): the PHRED-scaled deleteriousness of every possible substitution of each base (10: the top 10 % of all possible substitutions of the genome, 20: the top 1 %, 30: the top 0.1 %). Each base is drawn as its highest substitution: how sensitive it is to change (away from coding sequence its three substitutions score within a PHRED or so of each other; in a CDS a stop gain dominates). Drawn up to ${CADD_CAP}; higher scores are cut at ${CADD_CAP} and carry a dark tick. Each bar is shared between the colours of the three new bases in proportion to their scores (each cut at the cap): three alike, three equal parts; one far below the others, a thin part. Its tooltip gives the three scores.`}</title>
        </text>
        {[[CADD_CAP, `≥${CADD_CAP}`], [20, '20'], [10, '10']].map(([v, t]) => <g key={t as string}>
          <line x1={PLOT_LEFT} y1={base - ((v as number) / CADD_CAP) * CADD_UP} x2={plotRight} y2={base - ((v as number) / CADD_CAP) * CADD_UP} stroke={INK.grid} strokeDasharray="3 3" />
          <text x={plotRight - 4} y={base - ((v as number) / CADD_CAP) * CADD_UP - 2} fontSize={8.5} textAnchor="end" fill={INK.faint}>{t}</text>
        </g>)}
        <line x1={PLOT_LEFT} y1={base} x2={plotRight} y2={base} stroke={INK.grid} />
        <g clipPath={`url(#${idPrefix}sashimi-clip-cadd)`}>{!tooWide && loadingBands(caddBaseData?.gaps, yOff + 17, H - 19)}<g transform={`translate(0,${base})`}>{caddShapes}</g></g>
      </g>
    );
  };
  /** A ClinVar variant in the variant panel: ClinVar's allele as a record without samples (VcfVariantPanel). Without an
   *  exact allele (UCSC's "chr17:-1:na>na": an insertion given by its length, a CNV) the record holds its position, no ALT. */
  const openClinvar = (v: ClinvarVariant) => {
    const rec = parseVcfRecord(`${currentChrom}\t${v.vcf?.pos ?? v.start + 1}\t${v.rsid ?? v.id}\t${v.vcf?.ref ?? 'N'}\t${v.vcf?.alt ?? '.'}\t.\t.\t.`);
    if (rec) setVcfSel({ file: 'ClinVar', header: CLINVAR_HEADER, rec, a: 1, sampleIdx: null, clinvar: v });
  };
  /** A known variant in the variant panel: its allele as a record without samples, its names in place of the call. */
  const openKnown = (v: KnownVariant) => {
    if (!v.vcf) return;
    const rec = parseVcfRecord(`${v.chrom}\t${v.vcf.pos}\t.\t${v.vcf.ref}\t${v.vcf.alt}\t.\t.\t.`);
    if (rec) setVcfSel({ file: 'Known variants', header: CLINVAR_HEADER, rec, a: 1, sampleIdx: null, known: v });
  };
  // a variant created in the editor opens in the variant panel once the host hands it back
  useEffect(() => {
    if (!openAdded.current) return;
    const v = primaryKnown.find(x => !openAdded.current!.has(x.id) && x.vcf);
    if (v) { openAdded.current = null; openKnown(v); }
  }, [primaryKnown]); // eslint-disable-line react-hooks/exhaustive-deps
  const renderClinvar = (yOff: number, pl?: ProtPlace) => {
    const CL = clinvarLayout, H = clinvarH, half = CL.half;
    // the marks' area between the two bands of names: the line at its middle
    const mid = pl ? pl.up : yOff + 18 + CL.bandUp + half + 8, top = mid - half - 8;
    // on the protein track (`pl`): loss of function standing above the protein, missense hanging below it, the others on it
    const midDn = pl ? pl.dn : mid, midOn = pl ? (pl.barTop + pl.barBot) / 2 : mid;
    type Side = ReturnType<typeof CL.sideOf>;
    const stars = (n: number) => '★'.repeat(n) + '☆'.repeat(Math.max(0, 4 - n));
    const line = (v: ClinvarVariant) => `${v.sign} ${stars(v.stars)} · ${v.genes.join(', ') || '?'} · ${v.protein ?? ''}${v.protein && v.hgvs ? ' · ' : ''}${v.hgvs ?? `${currentChrom}:${(v.start + 1).toLocaleString('en-US')}`}${v.conseq ? ` · ${v.conseq}` : ''}`;
    const tip = (vs: ClinvarVariant[], side: Side) => `${vs.length === 1 ? '' : `${vs.length} ClinVar variants\n`}${vs.slice(0, 8).map(line).join('\n')}${vs.length > 8 ? `\n… and ${vs.length - 8} more` : ''}${
      vs.length === 1 ? `\n${vs[0].conditions || 'condition not given'}\n${vs[0].review}${vs[0].origin ? ` · ${vs[0].origin}` : ''}${(k => `${(t => (t ? `\n${t}` : ''))(classSourceText(k, onGene(vs[0], clinvarNmdTx) ? clinvarNmdTx.id : null))}${k.nmd && side === 'lofesc' ? `\npredicted to escape NMD: ${k.nmd.why}` : k.nmd?.borderline ? `\npredicted NMD, borderline: ${k.nmd.why}` : ''}`)(clinvarClassOf(vs[0]))}` : ''}\nclick: ${vs.length === 1 ? (vs[0].vcf ? 'its details (consequences, NMD test, splicing predictions)' : 'its ClinVar details (no exact allele)') : 'zoom in to them'}`;
    const act = (vs: ClinvarVariant[]) => (e: React.MouseEvent) => {
      e.stopPropagation();
      // one variant (or several at one place, the view already narrow): its details in the variant panel, the one with an allele first
      const one = vs.length === 1 || (viewEnd - viewStart <= 150 && new Set(vs.map(v => v.start)).size === 1) ? vs.find(v => v.vcf) ?? vs[0] : null;
      if (one) openClinvar(one);
      else { void goToLocus({ chrom: currentChrom, start: Math.min(...vs.map(v => v.start)) + 1, end: Math.max(...vs.map(v => v.end)) }, 30); }
    };
    // built once a layout and place: a pan or a zoom gesture only moves them
    const place = `${mid}:${midDn}`, cached = clinvarMarks.current?.CL === CL && clinvarMarks.current.at === place ? clinvarMarks.current.els : null;
    const marks: JSX.Element[] = cached ?? [];
    const { placed, sum } = CL;
    // too many variants for a mark each, or a window past 1 Mb (clinvarLayout): the histogram alone, no mark and no count
    if (cached) { /* kept */ } else if (sum) {
      // a mirrored histogram of 4-px bins: loss of function stacked above the line (NMD escape on top), missense below
      const BIN = 4, bins = new Map<number, { vs: ClinvarVariant[]; lof: number; esc: number; mis: number; other: number; vusLof: number; vusMis: number }>();
      for (const p of placed) {
        const k = Math.floor((p.x - CL.left) / BIN);
        let b = bins.get(k); if (!b) bins.set(k, b = { vs: [], lof: 0, esc: 0, mis: 0, other: 0, vusLof: 0, vusMis: 0 });
        b.vs.push(p.v);
        if (p.v.code === 'VUS') { if (p.side === 'lof' || p.side === 'lofesc') b.vusLof++; else if (p.side === 'missense') b.vusMis++; else b.other++; }
        else if (p.side === 'lof') b.lof++; else if (p.side === 'lofesc') b.esc++; else if (p.side === 'missense') b.mis++; else b.other++;
      }
      // log heights (a dense exon does not flatten the rest), each side's bar shared out among its classes
      let max = 1; for (const b of bins.values()) max = Math.max(max, b.lof + b.esc + b.vusLof, b.mis + b.vusMis);
      const hOf = (n: number) => (n > 0 ? Math.max(2, ((half + 4) * Math.log1p(n)) / Math.log1p(max)) : 0);
      for (const [k, b] of bins) {
        const x = CL.left + k * BIN, w = BIN - 0.8;
        const up = b.lof + b.esc + b.vusLof, dn = b.mis + b.vusMis, hu = hOf(up), hd = hOf(dn);
        const seg = (n: number, of: number, h: number) => (of ? (h * n) / of : 0);
        const hLof = seg(b.lof, up, hu), hEsc = seg(b.esc, up, hu), hVusL = seg(b.vusLof, up, hu), hMis = seg(b.mis, dn, hd), hVusM = seg(b.vusMis, dn, hd);
        marks.push(
          <g key={`b${k}`} style={{ cursor: 'zoom-in' }} onClick={act(b.vs.length === 1 ? [b.vs[0], b.vs[0]] : b.vs)} data-clinvar-bin>
            <title>{`${b.vs.length} ClinVar variant${b.vs.length === 1 ? '' : 's'}: ${b.lof + b.esc} loss of function${b.esc ? ` (${b.esc} predicted to escape NMD)` : ''}, ${b.mis} missense, ${b.other} other${b.vusLof + b.vusMis ? `; of uncertain significance: ${b.vusLof} loss of function, ${b.vusMis} missense` : ''}\nclick: zoom in`}</title>
            {pl ? <><rect x={x} y={top} width={BIN} height={half + 8} fill="transparent" /><rect x={x} y={midDn} width={BIN} height={half + 8} fill="transparent" /></>
              : <rect x={x} y={top} width={BIN} height={H - 20} fill="transparent" />}
            {hLof > 0 && <rect x={x} y={mid - hLof} width={w} height={hLof} fill={CLIN_COLOR.lof} />}
            {hEsc > 0 && <rect x={x} y={mid - hLof - hEsc} width={w} height={hEsc} fill={CLIN_COLOR.lofesc} />}
            {hVusL > 0 && <rect x={x} y={mid - hu} width={w} height={hVusL} fill={CLIN_VUS} />}
            {hMis > 0 && <rect x={x} y={midDn} width={w} height={hMis} fill={CLIN_COLOR.missense} />}
            {hVusM > 0 && <rect x={x} y={midDn + hMis} width={w} height={hVusM} fill={CLIN_VUS} />}
            {b.other > 0 && <rect x={x} y={pl ? pl.barBot - 8 : midOn - 1.5} width={w} height={3} fill={CLIN_COLOR.inframe} fillOpacity={0.5} />}
          </g>,
        );
      }
    } else {
      const bins = CL.marks;
      // zoomed in to the bases, larger marks: ×1 at one base a pixel or less, up to ×1.9 at 8 pixels a base and more
      const zf = clinvarZf;
      // uncertain first, then likely pathogenic, so that a pathogenic mark is drawn over its neighbours
      const rank = (b: { vus: boolean; vs: ClinvarVariant[] }) => (b.vus ? 0 : b.vs.some(v => v.code === 'PG') ? 2 : 1);
      const order = [...bins].sort((p, q) => rank(p) - rank(q));
      // the count of a mark gathering several variants, where its neighbours leave room (largest first)
      const counted = new Set<object>(), taken: Record<string, number[]> = {};
      for (const b of [...order].filter(o => o.vs.length > 1).sort((p, q) => q.vs.length - p.vs.length)) {
        const xs = taken[`${b.side}${b.vus ? 'u' : ''}`] ??= [];
        if (xs.every(x => Math.abs(x - b.x) >= 11)) { xs.push(b.x); counted.add(b); }
      }
      for (const bin of order) {
        const { x, side, vs, vus } = bin;
        const up = side === 'lof' || side === 'lofesc';
        // of uncertain significance: grey, a shorter stem (under the pathogenic ones), the same shape and side
        const col = vus ? CLIN_VUS : side === 'mid' ? CLIN_COLOR[vs.some(v => clinvarClassOf(v).effect === 'inframe') ? 'inframe' : 'other'] : CLIN_COLOR[side];
        const filled = !vus && vs.some(v => v.code === 'PG'), fill = vus ? '#e2e8f0' : filled ? col : '#ffffff', sw = filled ? 0.9 : vus ? 1 : 1.4, stroke = filled ? '#ffffff' : col;
        const stem = (vus ? Math.min(half - 12, (5 + 1.6 * Math.log2(vs.length)) * zf) : Math.min(half - 4 - 2 * zf, (12 + 2.4 * Math.log2(vs.length)) * zf)), r = (vus ? 2.8 : (vs.length > 1 ? 4.1 : 3.5) + (filled ? 0.3 : 0)) * zf;
        marks.push(
          <g key={`${side}:${vus ? 'u' : 'p'}:${vs[0].id}:${vs[0].start}`} style={{ cursor: 'pointer' }} onClick={act(vs)} data-clinvar-mark={vus ? 'vus' : side}>
            <title>{tip(vs, side)}</title>
            <rect x={x - 3 * zf} y={up ? top : side === 'missense' ? midDn : midOn - 5 * zf} width={6 * zf} height={side === 'mid' ? 10 * zf : half + 4} fill="transparent" />
            {side !== 'mid' && <line x1={x} x2={x} y1={up ? mid : midDn} y2={up ? mid - stem : midDn + stem} stroke={col} strokeOpacity={0.55} strokeWidth={1.1 * Math.min(zf, 1.5)} />}
            {up ? <circle cx={x} cy={mid - stem} r={r} fill={fill} stroke={stroke} strokeWidth={sw} />
              : side === 'missense' ? <path d={`M${x},${midDn + stem + r * 1.25}L${x + r * 1.15},${midDn + stem - r * 0.75}L${x - r * 1.15},${midDn + stem - r * 0.75}Z`} fill={fill} stroke={stroke} strokeWidth={sw} strokeLinejoin="round" />
                : <path d={`M${x},${midOn - r}L${x + r},${midOn}L${x},${midOn + r}L${x - r},${midOn}Z`} fill={fill} stroke={stroke} strokeWidth={sw} />}
            {vcfSel?.clinvar && vs.some(v => v.id === vcfSel.clinvar!.id) && <circle cx={x} cy={up ? mid - stem : side === 'missense' ? midDn + stem : midOn} r={r + 3.2} fill="none" stroke="#7c3aed" strokeWidth={1.6} data-clinvar-picked />}
            {counted.has(bin) && !vus && <text x={x} y={up ? mid - stem - r - 1.5 : side === 'missense' ? midDn + stem + r * 1.25 + 8 : midOn - r - 2} fontSize={7.5 * Math.min(zf, 1.4)} textAnchor="middle" fill={col} pointerEvents="none">{vs.length}</text>}
            {(() => {
              // its name in the band above (below for a missense), joined by a dotted line (clinvarLayout)
              const l = CL.names.get(bin);
              if (!l) return null;
              const below = side === 'missense', markEdge = up ? mid - stem - r : below ? midDn + stem + r * 1.25 : midOn - r;
              const fill = vus ? '#64748b' : col, weight = vcfSel?.clinvar?.id === vs[0].id ? 700 : 600;
              if (!l.slant) {
                const ly = below ? midDn + half + 10 + 10 + l.row * 13 : top - 4 - l.row * 13;
                return <>
                  <line x1={x} y1={markEdge} x2={x} y2={below ? ly - 9 : ly + 2} stroke="#cbd5e1" strokeWidth={0.8} strokeDasharray="1.5 1.5" />
                  <text x={l.lx + l.w / 2} y={ly} textAnchor="middle" fontSize={10.5} fontWeight={weight} fill={fill} {...(pl ? NAME_HALO : {})} data-clinvar-name="h">{l.text}</text>
                </>;
              }
              // slanted away from the marks: up (above) or down (below), backwards near the right edge
              const ly = below ? midDn + half + 10 + 9 : top - 2, ang = (below ? 35 : -35) * (l.slant === 'back' ? -1 : 1);
              return <>
                <line x1={x} y1={markEdge} x2={x} y2={below ? ly - 9 : ly + 1} stroke="#cbd5e1" strokeWidth={0.8} strokeDasharray="1.5 1.5" />
                <text x={x} y={ly} fontSize={10.5} fontWeight={weight} fill={fill} textAnchor={l.slant === 'back' ? 'end' : 'start'} transform={`rotate(${ang} ${x} ${ly})`} {...(pl ? NAME_HALO : {})} data-clinvar-name="slant">{l.text}</text>
              </>;
            })()}
          </g>,
        );
      }
    }
    if (!cached) clinvarMarks.current = { CL, at: place, els: marks };
    // counted in view (two views are laid out)
    const inView = placed.filter(p => p.v.end > viewStart && p.v.start < viewEnd), patho = inView.filter(p => p.v.code !== 'VUS'), nVus = inView.length - patho.length;
    const n = (side: Side) => patho.filter(p => p.side === side).length;
    const tooWide = viewEnd - viewStart > CLINVAR_MAX_WINDOW, { loading, total, failed, error } = clinvarView;
    // no tile read (offline, the API blocked): no count, which would read as "none"; some tiles not read: a lower bound
    const unread = !tooWide && !!error && failed > 0 && failed >= total, partial = !tooWide && failed > 0 && !unread;
    const status = tooWide ? `zoom in below ${formatBp(CLINVAR_MAX_WINDOW)} to load ClinVar`
      : unread ? 'ClinVar not read'
      : `${loading ? `loading… ${total - loading - failed}/${total} · ` : ''}${partial ? '≥ ' : ''}`
        + `${patho.length.toLocaleString('en-US')} pathogenic / likely pathogenic variant${patho.length === 1 ? '' : 's'} ${'in view'}${clinvarVus ? ` · ${nVus.toLocaleString('en-US')} of uncertain significance` : ''}${patho.length ? ` · ${n('lof') + n('lofesc')} loss of function${n('lofesc') ? ` (${n('lofesc')} NMD escape)` : ''} · ${n('missense')} missense · ${n('mid')} other` : ''}${sum ? ' · density (zoom in for each variant)' : ''}`;
    const title = (
      <text x={pl ? pl.headX : PLOT_LEFT + 8} y={pl ? pl.head + 10 : yOff + 13} fontSize={10}>
        <tspan fill={INK.text} fontWeight={700}>ClinVar</tspan>
        <tspan fill={INK.muted}>{clinvarVus ? '  P / LP / VUS short variants (UCSC)  ' : '  P / LP short variants (UCSC)  '}</tspan>
        <tspan fill={CLIN_COLOR.lof}>● LoF</tspan><tspan fill={INK.muted}>{' · '}</tspan><tspan fill={CLIN_COLOR.lofesc}>● NMD escape</tspan><tspan fill={INK.muted}>{' · '}</tspan><tspan fill={CLIN_COLOR.missense}>▼ missense</tspan><tspan fill={INK.muted}>{' · '}</tspan><tspan fill={CLIN_COLOR.inframe}>◆ other</tspan>{clinvarVus && <><tspan fill={INK.muted}>{' · '}</tspan><tspan fill={CLIN_VUS}>● VUS</tspan></>}
        <tspan fill={tooWide || unread ? UNIQUE_COLOR : INK.muted} data-clinvar-status>{'  ·  '}{status}</tspan>
        {error && !tooWide && <>
          <tspan fill={UNIQUE_COLOR} data-clinvar-unread={unread ? 'all' : `${failed}/${total}`}>{unread ? ` (${error.slice(0, 60)})  ·  ` : `  (${failed} of ${total} tile${total === 1 ? '' : 's'} not read: ${error.slice(0, 60)})  ·  `}</tspan>
          <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); retryClinvar(); }} data-clinvar-retry>retry</tspan>
        </>}
        <tspan fill={INK.muted}>{'  ·  '}</tspan>{protLink('clinvar')}
      </text>
    );
    if (pl) return (
      <g fontFamily={FONT} data-clinvar-track>
        {title}
        <g clipPath={`url(#${idPrefix}sashimi-clip-prot)`}>
          {!tooWide && loadingBands(clinvarView.gaps, pl.up - pl.upH + 2, pl.upH - 3)}{!tooWide && loadingBands(clinvarView.gaps, pl.dn + 1, pl.dnH - 3)}
          <g transform={panXf(0)}>{marks}</g>
        </g>
      </g>
    );
    return (
      <g fontFamily={FONT} data-clinvar-track>
        <defs><clipPath id={`${idPrefix}sashimi-clip-clinvar`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={H} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        {title}
        <line x1={PLOT_LEFT} y1={mid} x2={plotRight} y2={mid} stroke={INK.grid} strokeWidth={1} />
        <g clipPath={`url(#${idPrefix}sashimi-clip-clinvar)`}>{!tooWide && loadingBands(clinvarView.gaps, yOff + 17, H - 19)}<g transform={panXf(0)}>{marks}</g></g>
      </g>
    );
  };

  /** A known variant as a mark: a diamond for point variants, a band for CNVs / SVs; clamped to the plot edges. */
  const knownMark = (v: KnownVariant, mid: number, small: boolean, withLabel: boolean, name = v.label): JSX.Element | null => {
    const color = KNOWN_VARIANT_COLORS[v.kind];
    const xa = scale.x(v.start), xb = scale.x(v.end);
    const left = Math.min(xa, xb), right = Math.max(xa, xb);
    if (right < PLOT_LEFT - 1 && left < PLOT_LEFT - 1 && !withLabel) return null;
    if (left > plotRight + 1 && right > plotRight + 1 && !withLabel) return null;
    const point = isPointVariant(v);
    const cx = (left + right) / 2;
    const off = cx < PLOT_LEFT ? 'left' : cx > plotRight ? 'right' : null;
    const r = small ? 3.5 : 5;
    const stop = (e: React.MouseEvent) => e.stopPropagation();
    // a variant naming its bases: its details in the variant panel (and the view brought to it when it is off-screen);
    // else the view centred on it
    const picked = !!vcfSel?.known && vcfSel.known.id === v.id;
    const onClick = (e: React.MouseEvent) => { e.stopPropagation(); if (v.vcf) { openKnown(v); if (off) jumpToVariant(v); } else jumpToVariant(v); };
    if (off) {
      if (!withLabel) return null;
      const x = off === 'left' ? PLOT_LEFT + 6 : plotRight - 6;
      const dir = off === 'left' ? -1 : 1;
      // distance from the window edge, in genomic bp (reverse-strand genes flip which end is which)
      const edgePos = scale.invert(off === 'left' ? PLOT_LEFT : plotRight);
      const dist = off === 'left' ? Math.abs(Math.round(edgePos - (reverse ? v.start : v.end))) : Math.abs(Math.round((reverse ? v.end : v.start) - edgePos));
      const lab = `${name} · ${formatBp(dist)} ${(off === 'left') !== reverse ? 'upstream' : 'downstream'}`;
      return (
        <g key={v.id} style={{ cursor: 'pointer' }} onMouseDown={stop} onClick={onClick}>
          <path d={`M${x},${mid - 5} L${x + dir * 7},${mid} L${x},${mid + 5} Z`} fill={color} />
          <text x={x + (off === 'left' ? 11 : -11)} y={mid + 3.5} textAnchor={off === 'left' ? 'start' : 'end'} fill={color} fontSize={9} fontWeight={600}>{lab}</text>
        </g>
      );
    }
    const l = Math.max(PLOT_LEFT, left), rr = Math.min(plotRight, right);
    return (
      <g key={v.id} style={{ cursor: 'pointer' }} onMouseDown={stop} onClick={onClick}>
        {point
          ? <>{picked && <circle cx={cx} cy={mid} r={r + 3.5} fill="none" stroke="#7c3aed" strokeWidth={1.6} data-known-picked />}<path d={`M${cx},${mid - r} L${cx + r},${mid} L${cx},${mid + r} L${cx - r},${mid} Z`} fill={color} stroke={INK.bg} strokeWidth={0.8} /></>
          : <rect x={l} y={mid - (small ? 3 : 5)} width={Math.max(2, rr - l)} height={small ? 6 : 10} rx={1.5} fill={color} opacity={0.55} stroke={color} strokeWidth={0.8} />}
      </g>
    );
  };

  /**
   * A known variant's *predict splicing* link, after its name: a variant naming its bases (VCF-like, an HGVS substitution
   * or indel, a transcript name mapped to the genome) sent to SpliceAI-lookup on demand, as a VCF variant
   */
  const knownSpliceLink = (v: KnownVariant) => {
    const sv = v.vcf && ds.getSplicePredictions ? { chrom: v.chrom, ...v.vcf } : null;
    if (!sv) return null;
    const study = spliceStudies.find(x => spliceKey(x) === spliceKey(sv));
    return (
      <tspan fill={study?.status === 'error' ? UNIQUE_COLOR : '#0c625b'} fontWeight={600} textDecoration={study ? undefined : 'underline'} data-known-splice={v.id}
        onClick={e => { e.stopPropagation(); if (study?.status !== 'loading') studySplice({ ...sv, label: v.cdna ? v.cdna.replace(/^[^:]*:/, '') : v.label }, { distance: study?.distance ?? 500, masked: study?.masked ?? true }); }}>
        {'  '}{study?.status === 'loading' ? 'splicing…' : study?.status === 'done' ? 'splicing ✓' : study?.status === 'error' ? 'splicing: retry' : 'predict splicing'}
        <title>{study?.status === 'done' ? 'SpliceAI and Pangolin predictions are in the Splicing predictions track; click to compute them again' : `SpliceAI and Pangolin (SpliceAI-lookup, Broad Institute) for ${v.chrom}-${sv.pos}-${sv.ref}-${sv.alt}: ±500 bp, masked scores; the result opens in the Splicing predictions track`}</title>
      </tspan>
    );
  };

  /** Known-variant panel (knownLayout): each variant a red diamond and its c. name in a tag, on rows; the ones off-screen as edge arrows. */
  /** a known variant as typed, its label and its genomic name, for its name's tooltip */
  const knownTip = (v: KnownVariant) => [v.label, v.text !== v.label ? v.text : null, v.hgvsg && v.hgvsg !== v.text ? v.hgvsg : null].filter(Boolean).join('\n');
  const renderKnown = (yOff: number, pl?: ProtPlace) => {
    const K = knownLayout, P = pl ? knownProt : null;
    if (!K || (pl && !P)) return null;
    /** the middle of a mark's row */
    const rowMid = (v: KnownVariant) => (pl ? knownRowY(pl, v)
      : yOff + (isPointVariant(v) ? K.pointMid(K.pointRow.get(v) ?? 0) : K.spanMid(K.spanRow.get(v) ?? 0)));
    return (
      <g fontFamily={FONT} data-known-panel>
        {!pl && <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={knownPanelH} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />}
        <text x={pl ? pl.headX : PLOT_LEFT + 8} y={pl ? pl.head + 10 : yOff + K.titleMid + 3.5} fontSize={10}>
          <tspan fill={pl ? KNOWN_RED : INK.text} fontWeight={700}>Known variants</tspan>
          <tspan fill={INK.muted}>{'  '}{knownStatus}</tspan>
          {onProtein && <><tspan fill={INK.muted}>{'  ·  '}</tspan>{protLink('known')}</>}
        </text>
        {K.inView.map(v => {
          const t = (P ?? K).tags.get(v)!, sel = vcfSel?.known?.id === v.id, color = K.color(v), point = isPointVariant(v);
          const x = point ? K.xOf(v) : Math.min(plotRight, K.ext(v).r) + 2;
          // `cy`: its tag's row; `my`: its diamond's, beside the tag, or on the protein when neither loss of function nor missense
          const cy = rowMid(v), side = P?.sides.get(v), my = side === 'on' && pl ? (pl.barTop + pl.barBot) / 2 : cy;
          const click = (e: React.MouseEvent) => { e.stopPropagation(); if (v.vcf) openKnown(v); else jumpToVariant(v); };
          const tip = `${[...new Set([(P ?? K).nameOf(v), K.nameOf(v)])].join('  ')}\n${knownTip(v)}${(() => { const c = v.vcf ? caddApi.get(alleleKey(currentChrom, v.vcf.pos, v.vcf.ref, v.vcf.alt)) : undefined; return c != null ? `\nCADD ${c.toFixed(1)} (CADD 1.7, UCSC)` : ''; })()}${(() => {
            if (!v.vcf) return '';
            const g = gnomadApi.get(alleleKey(currentChrom, v.vcf.pos, v.vcf.ref, v.vcf.alt));
            return g === undefined ? '' : g ? `\ngnomAD ${g.version} AF ${g.af < 0.001 && g.af > 0 ? g.af.toExponential(1) : g.af.toFixed(4)} (${g.ac.toLocaleString('en-US')} / ${g.an.toLocaleString('en-US')}${g.hom ? `, ${g.hom} hom` : ''})` : `\nnot in gnomAD ${build === 'GRCh37' ? 'v2.1.1' : 'v4.1'}`;
          })()}\nclick: ${v.vcf ? 'its details (consequences, NMD test, splicing predictions)' : 'centre the view on it'}`;
          const r = sel ? K.D + 1.5 : K.D;
          const linkX = t.side > 0 ? t.lx + t.w + 6 : t.lx - 6;
          return (
            <g key={v.id} data-known-mark={v.id}>
              {/* the variant's place, down to the panel's bottom (the guide line continues through the tracks) */}
              {point && !pl && <line x1={x} y1={cy + r} x2={x} y2={yOff + knownPanelH} stroke={color} strokeWidth={0.9} strokeDasharray="3 3" opacity={0.55} pointerEvents="none" />}
              <g style={{ cursor: 'pointer' }} onMouseDown={e => e.stopPropagation()} onClick={click}>
                <title>{tip}</title>
                {point
                  ? <>{sel && <circle cx={x} cy={my} r={r + 4} fill={color} opacity={0.18} data-known-picked />}<path d={`M${x},${my - r} L${x + r},${my} L${x},${my + r} L${x - r},${my} Z`} fill={color} stroke={INK.bg} strokeWidth={0.8} /></>
                  : knownMark(v, cy, false, false)}
                <rect x={t.lx} y={cy - 8} width={t.w} height={16} rx={8} fill={sel ? color : '#fef2f2'} stroke={sel ? color : '#fca5a5'} strokeWidth={0.9} data-known-tag={t.text} />
                <text x={t.lx + t.w / 2} y={cy + 3.6} textAnchor="middle" fontSize={10.5} fontWeight={sel ? 700 : 600} fill={sel ? '#ffffff' : K.ink(v)} data-known-name="tag">{t.text}</text>
              </g>
              {!pl && !!(v.vcf && ds.getSplicePredictions) && <text x={linkX} y={cy + 3.5} textAnchor={t.side > 0 ? 'start' : 'end'} fontSize={10}>{knownSpliceLink(v)}</text>}
            </g>
          );
        })}
        {K.edgeRows.map((row, i) => row.map(v => knownMark(v, knownEdgeMid(i), false, true, (P ?? K).nameOf(v))))}
      </g>
    );
  };

  /** Guide lines / bands of the primary sample's known variants through every track, and small marks on the other samples' tracks. */
  const renderKnownOverlay = () => {
    if (!showKnown) return null;
    // through every sample, wherever the panels were dragged: from the known panel's bottom or the highest sample
    const top = Math.min(protKnown ? (annotY.prot ?? RULER_H) + annotH.prot : knownY + knownPanelH, ...layouts.map(L => L.yOff)), bottom = tracksBottom - TRACK_GAP;
    const guides = primaryKnownHere.map(v => {
      const xa = scale.x(v.start), xb = scale.x(v.end);
      const left = Math.max(PLOT_LEFT, Math.min(xa, xb)), right = Math.min(plotRight, Math.max(xa, xb));
      if (right < PLOT_LEFT || left > plotRight) return null;
      const color = KNOWN_VARIANT_COLORS[v.kind];
      if (isPointVariant(v)) {
        const cx = (Math.min(xa, xb) + Math.max(xa, xb)) / 2;
        if (cx < PLOT_LEFT || cx > plotRight) return null;
        return <line key={v.id} x1={cx} y1={top} x2={cx} y2={bottom} stroke={color} strokeWidth={1} strokeDasharray="3 3" opacity={0.7} />;
      }
      return (
        <g key={v.id}>
          <rect x={left} y={top} width={Math.max(1, right - left)} height={Math.max(0, bottom - top)} fill={color} opacity={0.07} />
          {Math.min(xa, xb) >= PLOT_LEFT && <line x1={left} y1={top} x2={left} y2={bottom} stroke={color} strokeWidth={1} strokeDasharray="4 3" opacity={0.6} />}
          {Math.max(xa, xb) <= plotRight && <line x1={right} y1={top} x2={right} y2={bottom} stroke={color} strokeWidth={1} strokeDasharray="4 3" opacity={0.6} />}
        </g>
      );
    });
    // a sample's own variants (not in the primary sample's list shown in the panel) get a small mark on its track; variants
    // shared by every sample (the variants of interest of the page) are in the panel and the guide lines only
    const inPanel = new Set(primaryKnown.map(v => `${v.chrom}\t${v.start}\t${v.end}\t${v.label}`));
    const marks = layouts.filter(L => L.track.sampleId >= 0 && !L.track.gtex).flatMap(L => knownOnChrom(L.track.sampleId)
      .filter(v => !inPanel.has(`${v.chrom}\t${v.start}\t${v.end}\t${v.label}`)).map(v => knownMark(v, L.yOff + L.juncH - 8, true, false)));
    return <g fontFamily={FONT}><g pointerEvents="none">{guides}</g>{marks}</g>;
  };

  const renderAltTranscripts = (yOff: number) => {
    const h = altPanelH;
    const src = altTx?.data.source === 'file' ? altTx.data.source_label ?? 'annotation file' : altTx?.data.source === 'refseq' ? 'RefSeq (UCSC)' : 'Ensembl';
    const models = altModels || [];
    const manes = new Set<string>();
    for (const ex of tx?.exons || []) { manes.add(`s${ex.start}`); manes.add(`e${ex.end}`); }
    const rows = models.map((m, i) => {
      const top = yOff + ALT_TX_HEADER_H + i * ALT_TX_ROW_H, mid = top + ALT_TX_ROW_H / 2;
      const a = scale.x(m.start), b = scale.x(m.end);
      const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
      const parts: JSX.Element[] = [];
      if (right > left) parts.push(<line key="l" x1={left} y1={mid} x2={right} y2={mid} stroke={INK.intron} strokeWidth={1} />);
      m.exons.forEach((ex, k) => {
        const novel = !manes.has(`s${ex.start}`) && !manes.has(`e${ex.end}`);
        const fill = novel ? '#b45309' : '#64748b';
        const box = (s0: number, e0: number, hh: number, key: string) => {
          const xa = scale.x(s0), xb = scale.x(e0);
          const l = Math.min(xa, xb), w = Math.max(1, Math.abs(xb - xa));
          if (l > plotRight || l + w < PLOT_LEFT) return;
          parts.push(<rect key={key} x={l} y={mid - hh / 2} width={w} height={hh} fill={fill} rx={1} />);
        };
        if (m.cdsStart == null || m.cdsEnd == null) { box(ex.start, ex.end, 12, `x${k}`); return; }
        const cs = Math.max(ex.start, m.cdsStart), ce = Math.min(ex.end, m.cdsEnd);
        if (ce > cs) box(cs, ce, 12, `c${k}`);
        if (ex.start < Math.min(ex.end, m.cdsStart)) box(ex.start, Math.min(ex.end, m.cdsStart), 6, `u5${k}`);
        if (Math.max(ex.start, m.cdsEnd) < ex.end) box(Math.max(ex.start, m.cdsEnd), ex.end, 6, `u3${k}`);
      });
      const shown = !!tx && m.id === tx.transcriptId;
      const label = `${m.id}${m.is_mane ? ' · MANE' : ''}${shown ? ' · shown' : ''}`;
      const lw = label.length * 5.4 + 8 + (shown ? 0 : 12);
      const nNovel = m.exons.filter(ex => !manes.has(`s${ex.start}`) && !manes.has(`e${ex.end}`)).length;
      const title = `${m.id}${m.name && m.name !== m.id ? ` · ${m.name}` : ''} · ${m.biotype}\n${currentChrom}:${(m.start + 1).toLocaleString('en-US')}-${m.end.toLocaleString('en-US')} · ${m.exons.length} exons` +
        (m.cdsStart == null ? ' · non-coding' : '') + (m.is_mane ? '\nsame exon structure as the MANE Select transcript' : shown ? '\nthe model displayed on the top track' : nNovel ? `\n${nNovel} exon${nNovel > 1 ? 's' : ''} absent from the displayed model (amber)` : '') +
        (shown ? '' : '\nclick to display this model as the reference (exon numbering, junction classes, HGVS, usage)');
      return (
        <g key={m.id} style={{ cursor: shown ? 'default' : 'pointer' }} onMouseDown={e => e.stopPropagation()}
          onClick={e => { e.stopPropagation(); if (!shown) chooseModel(m.id); }}>
          <title>{title}</title>
          <rect x={PLOT_LEFT} y={top} width={plotWidth} height={ALT_TX_ROW_H} fill={shown ? '#0f766e' : 'transparent'} opacity={shown ? 0.08 : 0} />
          {parts}
          <rect x={PLOT_LEFT + 3} y={mid - 7} width={lw} height={14} rx={3} fill={INK.bg} opacity={0.9} stroke={shown ? '#0f766e' : 'none'} strokeWidth={0.8} />
          <text x={PLOT_LEFT + 7} y={mid + 3.5} fill={shown ? '#0c625b' : m.is_mane ? INK.text : INK.muted} fontSize={9} fontWeight={m.is_mane || shown ? 700 : 500}>{label}</text>
          {!shown && (
            <g style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); hideTranscript(m.id); }}>
              <title>{`Remove ${m.id} from the list (undo and "show all" in the panel header; saved with the session)`}</title>
              <circle cx={PLOT_LEFT + 3 + lw - 7} cy={mid} r={5.5} fill={INK.bg} />
              <text x={PLOT_LEFT + 3 + lw - 7} y={mid + 3.3} textAnchor="middle" fill={INK.faint} fontSize={10} fontWeight={700}>×</text>
            </g>
          )}
        </g>
      );
    });
    const nHidden = hiddenHereTx.length;
    const status = altTxError ? altTxError : !altModels ? 'loading…' : models.length === 0 ? 'no other transcript models' : '';
    return (
      <g fontFamily={FONT}>
        <defs><clipPath id={`${idPrefix}sashimi-clip-alt`}><rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} /></clipPath></defs>
        <rect x={PLOT_LEFT} y={yOff} width={plotWidth} height={h} fill="none" stroke={INK.grid} strokeWidth={1} rx={4} />
        <text x={PLOT_LEFT + 8} y={yOff + 14} fontSize={10}>
          <tspan fill={INK.text} fontWeight={700}>All transcripts</tspan>
          <tspan fill={altTxError ? UNIQUE_COLOR : INK.muted}>{'  '}{altModels ? `${src} · ${altTx?.data.transcripts.length ?? 0} model${(altTx?.data.transcripts.length ?? 0) === 1 ? '' : 's'}${(altTx?.data.transcripts.length ?? 0) > ALT_TX_MAX_ROWS ? ` (first ${ALT_TX_MAX_ROWS})` : ''} · amber exon = absent from ${tx?.modelKind === 'mane' ? 'MANE Select' : 'the displayed model'} · click a model to make it the reference, × to remove it from the list` : status}</tspan>
          {nHidden > 0 && (
            <>
              <tspan fill={INK.muted}>{`  ·  ${nHidden} hidden  `}</tspan>
              <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); undoHideTranscript(); }}>
                undo<title>{`Bring back ${hiddenHereTx[nHidden - 1]}`}</title>
              </tspan>
              <tspan fill={INK.muted}>{'  ·  '}</tspan>
              <tspan fill="#0c625b" fontWeight={600} textDecoration="underline" style={{ cursor: 'pointer' }} onClick={e => { e.stopPropagation(); setHiddenTranscripts(prev => prev.filter(id => !hiddenHereTx.includes(id))); }}>
                show all<title>Bring back every removed model of this gene</title>
              </tspan>
            </>
          )}
        </text>
        <g clipPath={`url(#${idPrefix}sashimi-clip-alt)`}>{rows}</g>
      </g>
    );
  };

  // ---- Hover crosshair + tooltip ----
  const hoverInfo = useMemo(() => {
    if (!hover || dragging || regionSelect) return null;
    const pos = Math.floor(scale.invert(hover.px));
    // Over a row of the "All transcripts" panel: c./n. position on that transcript, not on the MANE model
    let alt: { id: string; label: string; kind: string; biotype: string } | null = null;
    if (showAllTx && altModels && hover.py >= altY + ALT_TX_HEADER_H) {
      const i = Math.floor((hover.py - altY - ALT_TX_HEADER_H) / ALT_TX_ROW_H);
      const m = altModels[i];
      if (m && pos >= m.start - 1 && pos < m.end) {
        const n = m.exons.length;
        const model: TxModel = {
          geneName: currentGeneName, transcriptId: m.id, isMane: m.is_mane, modelKind: m.is_mane ? 'mane' : m.is_canonical ? 'canonical' : 'longest', biotype: m.biotype,
          chrom: currentChrom, strand: m.strand < 0 ? -1 : 1, start: m.start, end: m.end,
          exons: m.exons.map((e, k) => ({ ...e, rank: m.strand < 0 ? n - k : k + 1 })), cdsStart: m.cdsStart, cdsEnd: m.cdsEnd,
        };
        const c = cdnaPosition(pos, model);
        alt = { id: m.id, label: c.label, kind: c.kind, biotype: m.biotype };
      }
    }
    const here = showSnps ? visibleSnps.filter(v => pos >= v.start && pos < v.end) : [];
    const known: { v: KnownVariant; sample: string | null; off: boolean }[] = [];
    if (showKnown) {
      const px = hover.px;
      const extent = (v: KnownVariant) => { const xa = scale.x(v.start), xb = scale.x(v.end); return { l: Math.min(xa, xb), r: Math.max(xa, xb) }; };
      const hit = (v: KnownVariant) => { const { l, r } = extent(v); return isPointVariant(v) ? Math.abs((l + r) / 2 - px) <= 6 : px >= l && px <= r; };
      for (const v of primaryKnownHere) if (hit(v)) known.push({ v, sample: null, off: false });
      // edge arrows of the off-screen variants, in their panel row
      knownLayout?.edgeRows.forEach((row, i) => {
        const y0 = knownEdgeMid(i) - KNOWN_ROW_H / 2;
        if (hover.py < y0 || hover.py > y0 + KNOWN_ROW_H) return;
        for (const v of row) {
          const { l, r } = extent(v); const cx = (l + r) / 2;
          if (cx >= PLOT_LEFT && cx <= plotRight) continue;
          const left = cx < PLOT_LEFT, x = left ? PLOT_LEFT + 6 : plotRight - 6, w = (v.label.length + 24) * 5.4;
          if ((left ? px >= x && px <= x + w : px <= x && px >= x - w) && !known.some(k => k.v === v)) known.push({ v, sample: null, off: true });
        }
      });
      for (const L of layouts) {
        if (L.idx === 0 || L.track.sampleId < 0 || L.track.gtex || hover.py < L.yOff || hover.py > L.yOff + L.height) continue;
        for (const v of knownOnChrom(L.track.sampleId)) if (hit(v)) known.push({ v, sample: L.track.sampleName, off: false });
      }
    }
    // over a variants track: the site under the pointer, with its checks
    let variant: { name: string; color: string; site: VariantSite; checks: QCheck[] } | null = null;
    for (const L of layouts) {
      if (!L.variants) continue;
      const top = L.yOff + L.juncH + L.covH;
      if (hover.py < top || hover.py > top + L.variants) continue;
      let best: { s: VariantSite; d: number } | null = null;
      for (const m of variantMarks(L.sites)) { const d = Math.abs(m.cx - hover.px); if (d <= Math.max(5, m.w / 2 + 2) && (!best || d < best.d)) best = { s: m.s, d }; }
      if (best) variant = { name: L.track.sampleName, color: siteColor(best.s), site: best.s, checks: cachedChecks(best.s, !!dnaSites[L.track.sampleId]?.long).checks };
    }
    return {
      x: hover.px, pos, alt, snps: here, known, variant,
      cdna: tx ? cdnaPosition(pos, tx) : null,
      rows: layouts.map(L => ({ name: L.track.sampleName, color: L.color, depth: depthAt(L.track.coverage, pos), methyl: L.methyl ? methylHover(methylData[L.track.sampleId], L.track.sampleId) : null })),
    };
    /** the 5mC fractions of the column under the pointer, as the panel draws it (split when phased, all reads when not) */
    function methylHover(e: MethylEntry | undefined, sid: number) {
      const S = e && e.chrom === currentChrom ? methylSource(e, methylIslands) : null;
      if (!S) return null;
      const P = S.P, x = Math.floor(hover!.px), c = methylCol(S, scale, x);
      if (!c) return null;
      const phased = !!methylDraws.get(sid)?.phasedRuns.some(([a, b]) => x >= a && x < b);
      const lanes = (phased ? [1, 2, ...(c.t[0] ? [0] : [])] : [3]).map(l => ({ label: l === 3 ? (P.tagged ? 'all (not phased)' : '5mC') : l === 0 ? 'other' : `HP${l}`, f: c.f[l], t: c.t[l] }));
      return { n: c.b - c.a, from: P.pos[c.a], to: P.pos[c.b - 1] + 2, lanes, ps: phased ? c.ps : NaN };
    }
  }, [hover, dragging, regionSelect, scale, layouts, methylData, methylDraws, methylIslands, dnaSites, tx, showAllTx, altModels, altY, currentGeneName, currentChrom, showSnps, visibleSnps, showKnown, primaryKnownHere, knownLayout, knownY, knownOnChrom, plotRight]);

  // ---- Popover content: junction (HGVS, frame, share vs canonical, usage of skipped exons) or exon (depth usage + junction ψ) ----
  interface PopTable { caption?: string; head: string[]; rows: string[][] }
  interface PopStrip { values: { value: number; name: string; color: string | null }[]; median: number | null }
  // the fused protein across a fusion junction whose popover is open, from the partners' reference bases (fusionFrame.ts)
  const [fusionPep, setFusionPep] = useState<{ key: string; pep?: FusionPeptide | null; error?: string } | null>(null);
  /** The partners of the fusion junction whose popover is open: a structural arc of an RNA track, or a long-range spliced one. */
  const popoverFusion = useMemo((): { five: FusionEnd; three: FusionEnd; frame: ReturnType<typeof fusionFrame> } | null => {
    if (popover?.kind === 'structural' && popover.fusion && popover.sv !== 'deletion' && popover.sv !== 'discordant') {
      const fz = fusionOf(popover.j as SvArc, popover.sv);
      return fz?.frame && fz.five && fz.three ? { five: fz.five, three: fz.three, frame: fz.frame } : null;
    }
    if (popover?.kind === 'junction') {
      const lr = longRangeOf(popover.j), ends = lr ? longRangeEnds(popover.j, lr) : null;
      return ends ? { ...ends, frame: fusionFrame(ends.five, ends.three) } : null;
    }
    if (popover?.kind === 'trans') {
      const tr = transOf(popover.e);
      return tr?.frame && tr.five && tr.three ? { five: tr.five, three: tr.three, frame: tr.frame } : null;
    }
    return null;
  }, [popover, fusionOf, longRangeOf, longRangeEnds, transOf]);
  useEffect(() => {
    const fz = popoverFusion;
    if (!popover || popover.kind === 'exon' || popover.kind === 'retention' || !fz || fz.frame.aBases == null) return;
    const key = popover.key;
    if (fusionPep?.key === key) return;
    setFusionPep({ key });
    fusionPeptide(fz.five, fz.three, fz.frame, (a, b, chrom) => ds.getReference(chrom, a, b))
      .then(pep => setFusionPep(prev => (prev?.key === key ? { key, pep } : prev)))
      .catch(e => setFusionPep(prev => (prev?.key === key ? { key, error: e?.message || String(e) } : prev)));
  }, [popover, popoverFusion, currentChrom]); // eslint-disable-line react-hooks/exhaustive-deps
  /** The frame and translation lines of a fusion junction's popover, and its cartoon when one can be drawn. */
  const fusionLines = (fz: NonNullable<typeof popoverFusion>, key: string): string[] => {
    const pep = fusionPep?.key === key ? fusionPep : null;
    const lines = [`fusion transcript: ${fusionHgvs(fz.five, fz.three)}`, `reading frame: ${fz.frame.text}`];
    if (pep?.pep) {
      const p = pep.pep;
      lines.push(`translation: …${p.before}${p.junction ? `[${p.junction}]` : ''}|${p.after}  (${fz.five.model.geneName} | ${fz.three.model.geneName}${p.junction ? '; [ ] the codon across the junction' : ''})`);
      lines.push(p.text);
    } else if (fz.frame.aBases != null) lines.push(pep?.error ? `translation: the partners' bases could not be read (${pep.error})` : pep && pep.pep === null ? 'translation: the partners\' bases are not available' : 'translation: reading the partners\' bases…');
    return lines;
  };
  const fusionCartoon = (fz: typeof popoverFusion, j: JunctionArc, label?: string, sampleId?: number) => (fz && fusionStoryPossible(fz.five, fz.three)
    ? { j, model: fz.five.model, label: label ?? `${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')}`, fusion: { five: fz.five, three: fz.three }, sampleId } : null);
  const popoverContent = useMemo((): { title: string; subtitle: string; hgvs: string[]; tables: PopTable[]; strip: PopStrip | null; note: string; status?: string; cartoon?: { j: JunctionArc; model: TxModel; label: string; fusion?: { five: FusionEnd; three: FusionEnd }; sampleId?: number } | null } | null => {
    if (!popover) return null;
    const pct = (v: number | null | undefined, d = 0) => (v == null || !Number.isFinite(v) ? '—' : `${(v * 100).toFixed(d)}%`);
    const num = (v: number | null | undefined, d = 1) => (v == null || !Number.isFinite(v) ? '—' : v.toFixed(d));
    const status = exonDepths?.key === usageKey ? (exonDepths?.error ? `exon depth unavailable: ${exonDepths.error}` : exonDepths?.data ? undefined : 'computing exon depth over the run…') : 'computing exon depth over the run…';
    const strandNote = (() => {
      const d = exonDepths?.data; if (!d || exonDepths?.key !== usageKey) return '';
      const calls = new Map<string, number>();
      for (const smp of d.samples) if (!smp.error) calls.set(smp.strandness, (calls.get(smp.strandness) || 0) + 1);
      const parts = [...calls.entries()].map(([k, n]) => `${n} ${k === 'firststrand' ? 'stranded (dUTP), sense reads only' : k === 'secondstrand' ? 'stranded (forward), sense reads only' : k === 'unstranded' ? 'unstranded, all reads' : 'strand unknown, all reads'}`);
      return parts.length ? ` Library: ${parts.join('; ')}.` : '';
    })();
    /** usage table rows for the exons `idxs`, loaded tracks in detail + cohort summary */
    const usageTable = (idx: number, caption?: string): PopTable => {
      const u = usageOf(idx);
      const rows: string[][] = [];
      if (!u) return { caption, head: ['sample', 'exon depth', 'gene depth', 'usage', 'vs controls', 'z'], rows: [[status || '—', '', '', '', '', '']] };
      for (const t of tracks) {
        const r = u.forSample(t.sampleId);
        if (!r.me) { rows.push([t.sampleName, 'no data', '', '', '', '']); continue; }
        const sd = r.me.u.sd != null ? ` ± ${pct(r.me.u.sd)}` : '';
        rows.push([t.sampleName, num(r.me.u.depth, 0), num(r.me.u.refDepth, 0), `${pct(r.me.u.usage)}${sd}`, pct(r.rel), r.z == null ? '—' : r.z.toFixed(1)]);
      }
      const c = usageCohort(u.values);
      rows.push([`run (n=${c.n}${u.failed ? `, ${u.failed} without BAM` : ''})`, '', '', `median ${pct(c.median)} · MAD ${pct(c.mad)}`, '', '']);
      return { caption, head: ['sample', 'exon depth', 'gene depth', 'usage', 'vs controls', 'z'], rows };
    };
    const stripFor = (idx: number): PopStrip | null => {
      const u = usageOf(idx); if (!u) return null;
      const colorOf = new Map(tracks.map(t => [t.sampleId, colorOfSample(t.sampleId)]));
      return { values: u.per.filter(p => p.u.usage != null).map(p => ({ value: p.u.usage!, name: p.sample.sample_name, color: colorOf.get(p.sample.sample_id) ?? null })), median: usageCohort(u.values).median };
    };
    const exonIdx = (rank: number) => tx ? tx.exons.findIndex(e => e.rank === rank) : -1;

    if (popover.kind === 'trans') {
      const { e, j } = popover;
      const tr = transOf(e);
      const near = (x: ElsewhereLink) => x.kind === 'split' && x.chrom === e.chrom && Math.abs(x.pos - e.pos) <= FUSION_SNAP_BP;
      const rows = displayTracks.filter(t => t.structural && !isDnaTrack(t)).map(t => {
        const mine = t.structural!.elsewhere.filter(near);
        const n = mine.reduce((a, x) => a + x.count, 0);
        const at = mine.filter(x => x.farPos != null && e.farPos != null && Math.abs(x.farPos - e.farPos) <= FUSION_SNAP_BP).reduce((a, x) => a + (x.farCount ?? 0), 0);
        return [t.sampleName, n ? `${t.sampled ? '≈' : ''}${n.toLocaleString('en-US')}` : '0', e.farPos != null ? at.toLocaleString('en-US') : '—'];
      });
      const lines = ['translocation-type junction: split reads (SA tag) whose other part aligns on another chromosome, a fusion transcript of two genes?'];
      if (tr && popoverFusion) lines.push(...fusionLines(popoverFusion, popover.key));
      else if (e.farPos == null) lines.push('the far position is not known (a page exported before it was kept): no partner, no reading frame');
      else if (tr && !tr.partner && !farGenes.has(`${e.chrom}:${e.farPos}`)) lines.push(`looking up the gene at ${e.chrom}:${(e.farPos + 1).toLocaleString('en-US')}…`);
      else lines.push(tr?.oriented ? 'reading frame: needs a donor of one gene joined to an acceptor of the other, both on exon boundaries' : 'reading frame: unknown, no end of the junction on a splice site');
      const sid = tracks.find(t => t.structural?.elsewhere.some(near))?.sampleId;
      return {
        title: `Fusion junction? ${tr?.label ?? `${currentChrom}:${(e.pos + 1).toLocaleString('en-US')} → ${e.chrom}`}`,
        subtitle: `${currentChrom}:${(e.pos + 1).toLocaleString('en-US')} ↔ ${e.farPos != null ? `${e.chrom}:${(e.farPos + 1).toLocaleString('en-US')}` : e.chrom} · between chromosomes`,
        cartoon: fusionCartoon(popoverFusion, j, `${currentChrom}:${(e.pos + 1).toLocaleString('en-US')} ↔ ${e.chrom}:${((e.farPos ?? 0) + 1).toLocaleString('en-US')}`, sid), hgvs: lines,
        tables: [{ head: ['sample', 'split reads here to ' + e.chrom, 'of which at the same far position'], rows }],
        strip: null,
        note: `Split reads: primary alignments here whose supplementary part (SA tag) lies on ${e.chrom}, counted where they leave or enter this chromosome; the far position is the one most of them reach. Each end is named after the exon boundary within ${FUSION_SNAP_BP} bp of the genes there (the far genes looked up from the UCSC / Ensembl APIs), and the partner whose end is a splice donor comes first (5′). Evidence, not a call: a translocation, or a chimera of the library preparation; check that both partners' ends are splice sites and that the comparison samples do not carry it.`,
      };
    }
    /**
     * The depth either side of each end of a structural arc, per DNA sample: the median over DEPTH_STEP_BP on each side
     * (the DEPTH_STEP_GAP_BP next to the end left out, where reads are clipped). A step at a breakpoint is copy-number
     * evidence of its own: a loss or a gain begins or ends there, whatever the split reads say.
     */
    const depthSteps = (j: { start: number; end: number }): PopTable[] => {
      const rows = displayTracks.filter(t => isDnaTrack(t) && t.coverage.length).map(t => {
        const at = (p: number) => { const l = medianDepthOf(t.coverage, p - DEPTH_STEP_GAP_BP - DEPTH_STEP_BP, p - DEPTH_STEP_GAP_BP), r = medianDepthOf(t.coverage, p + DEPTH_STEP_GAP_BP, p + DEPTH_STEP_GAP_BP + DEPTH_STEP_BP); return { l, r }; };
        const a = at(j.start), b = at(j.end);
        const txt = (x: { l: number | null; r: number | null }) => (x.l == null || x.r == null ? '—' : `${Math.round(x.l)}× → ${Math.round(x.r)}×`);
        const step = (x: { l: number | null; r: number | null }) => (x.l == null || x.r == null || !Math.max(x.l, x.r) ? '' : x.r < 0.75 * x.l ? 'drop' : x.r > 1.3 * x.l ? 'rise' : 'level');
        return [t.sampleName, txt(a), step(a) || '—', txt(b), step(b) || '—'];
      });
      return rows.length ? [{ caption: `Depth either side of each end (median of ${formatBp(DEPTH_STEP_BP)}, ${DEPTH_STEP_GAP_BP} bp next to it left out)`, head: ['sample', `at ${(j.start + 1).toLocaleString('en-US')}`, 'step', `at ${j.end.toLocaleString('en-US')}`, 'step'], rows }] : [];
    };
    if (popover.kind === 'structural') {
      const { j, sv } = popover;
      /** bases inserted at the junction, as each sample's rescued reads show them (alignments.ts rescueClipEnds) */
      const insertLines: string[] = [];
      const rows = displayTracks.filter(t => t.structural).map(t => {
        const list = sv === 'deletion' ? t.structural!.deletions : sv === 'split' ? deletionSplits(t.structural!) : sv === 'duplication' ? t.structural!.duplications ?? [] : sv === 'inversion' ? t.structural!.inversions ?? [] : t.structural!.discordant;
        // the same event in another sample: its breakpoints within the merge tolerance, not to the base
        const mine = sv === 'discordant' ? findPairEvent(list, j as DiscordantArc) : findSvEvent(list, j);
        const at = mine ?? j;
        const placedList = (t.structural!.realigned ?? []).filter(x => x.arc.kind === sv && x.arc.start === at.start && x.arc.end === at.end);
        const placed = placedList.reduce((n, x) => n + x.count, 0), guided = placedList.filter(x => x.guided).reduce((n, x) => n + x.count, 0);
        const resc = (t.structural!.rescued ?? []).filter(x => x.kind === sv && ((x.start === at.start && x.end === at.end) || (!x.own && findSvEvent([x], j))));
        const own = resc.filter(x => x.own).reduce((n, x) => n + x.count, 0), borrowed = resc.filter(x => !x.own).reduce((n, x) => n + x.count, 0);
        for (const x of resc) for (const ins of x.inserts ?? []) if (ins.seq.length >= 2)
          insertLines.push(`${displayTracks.length > 1 ? `${t.sampleName}: ` : ''}${ins.seq.length} bp inserted at the junction next to ${currentChrom}:${(ins.at + (ins.side === 'left' ? 1 : 0)).toLocaleString('en-US')} (${ins.side === 'left' ? 'before' : 'after'} it on the forward strand, ${ins.reads} read${ins.reads === 1 ? '' : 's'}): ${ins.seq}`);
        return [t.sampleName, mine ? mine.count.toLocaleString('en-US') : '0', placed ? `${placed.toLocaleString('en-US')}${guided ? ` (${guided.toLocaleString('en-US')} looked for near the pairs' other end)` : ''}` : '0', own ? own.toLocaleString('en-US') : borrowed ? `${borrowed.toLocaleString('en-US')} (no arc: no aligned read of this sample crosses it)` : '0', t.structural!.insertMedian != null ? `${t.structural!.insertMedian.toLocaleString('en-US')} bp` : '—'];
      });
      const size = j.end - j.start;
      // a fusion junction of an RNA track: its partners, the reading frame across it and the fused protein there
      const fz = popover.fusion && (sv === 'split' || sv === 'duplication' || sv === 'inversion') ? fusionOf(j as SvArc, sv) : null;
      if (fz) {
        const lines = [fz.what];
        if (fz.frame && popoverFusion) {
          lines.push(...fusionLines(popoverFusion, popover.key));
        } else {
          lines.push(fz.oriented ? 'reading frame: needs a donor of one gene joined to an acceptor of another, both with their model in the view (pan to load the partner gene)' : 'reading frame: unknown, no end of the junction on a splice site');
        }
        return {
          title: `Fusion junction? ${fz.label}`,
          subtitle: `${currentChrom}:${(fz.start + 1).toLocaleString('en-US')}-${fz.end.toLocaleString('en-US')} · ${formatBp(fz.end - fz.start)} apart${svEvidenceText(j as SvArc, '').replace(/\n/g, ' · ')}`,
          cartoon: fusionCartoon(popoverFusion, j), hgvs: lines,
          tables: [{ head: ['sample', 'supporting reads', 'of which placed by realignment', 'of which rescued at this breakpoint', 'median insert'], rows }],
          strip: null,
          note: `Split reads (SA tags) and reads clipped at the junction whose clipped bases align at the other end, on each RNA sample. The reading frame is that of the two partners' models in view: the coding bases the 5′ partner keeps from its start codon against the junction's place in the 3′ partner's coding sequence (in frame when they agree modulo 3); the translation reads the fused sequence from the reference in the 5′ partner's frame across the junction to its first stop, which tells whether the 3′ partner's protein is carried to its own stop codon. Evidence, not a call: the transcript models are the annotated ones, the junction is placed on their exon boundaries (within ${FUSION_SNAP_BP} bp of the reads).`,
        };
      }
      return {
        title: `${SV_LABEL[sv]} · ${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')}`,
        subtitle: sv === 'discordant' ? `${formatBp(size)} between the breakpoints the pairs point to` : `${formatBp(size)}${svEvidenceText(j as SvArc, '').replace(/\n/g, ' · ')}`,
        cartoon: null,
        hgvs: [...sv === 'deletion' || sv === 'split' ? [`${currentChrom}:g.${j.start + 1}_${j.end}del (from the read alignments; breakpoints to confirm)`] : sv === 'duplication' ? [`${currentChrom}:g.${j.start + 1}_${j.end}dup (tandem, from the read alignments; breakpoints to confirm)`] : sv === 'inversion' ? [`${currentChrom}:g.${j.start + 1}_${j.end}inv (from the read alignments; its two junctions merged when their breakpoints are within the tolerance)`] : [], ...insertLines],
        tables: [{ head: ['sample', 'supporting reads', 'of which placed by realignment', 'of which rescued at this breakpoint', 'median insert'], rows }, ...depthSteps(j)],
        strip: null,
        note: 'Evidence from the alignments, not a call: deletions come from CIGAR D runs of 50 bp or more and from deletion-type split reads; arcs of one kind whose breakpoints lie within 5 % of the event length (20–100 bp) are merged into one event, whose reads are counted once (samples are matched the same way); split reads from the chain of every part of a read (primary and supplementary alignments, SA tag) ordered along the read, each read counted once, the type from where the read continues; discordant pairs by orientation: mates facing each other more than five times the window median apart (at least 1 kb: deletion-type), facing away (← →, at least 300 bp and twice the median apart: duplication-type) or on one strand (inversion-type), each pair counted once, also when its other mate lies beyond the window; the pairs are grouped in 500 bp bins (neighbouring bins of one class joined) and the arc drawn where their reads place the breakpoints: the outermost reads of the pairs of a duplication, the innermost of a deletion, the median of an inversion (within an insert size of the true breakpoint). Counts on sampled windows are scaled estimates. Open the reads track to check the breakpoints.',
      };
    }
    if (popover.kind === 'anti') {
      const j = popover.j, key = junctionKey(j);
      const gene = tx?.geneName ?? 'the gene';
      // the genes of the other strand in the window whose exons the junction joins (the best match), else the one it lies in
      const score = (i: JunctionInfo) => i.cls === 'canonical' ? 3 : i.cls === 'exon_skipping' ? 2 : i.cls === 'novel' ? 0 : 1;
      let best: { m: NeighbourModel; info: JunctionInfo; sc: number } | null = null, inside: NeighbourModel | null = null;
      for (const m of neighbours?.models ?? []) {
        if (tx && m.strand === tx.strand) continue;
        if (m.geneEnd <= j.start || m.geneStart >= j.end) continue;
        if (!inside && m.geneStart <= j.start && m.geneEnd >= j.end) inside = m;
        const info = classifyJunction(j, m), sc = score(info);
        if (sc > 0 && (!best || sc > best.sc)) best = { m, info, sc };
      }
      // both ends on exon boundaries of other transcripts of that gene
      const otherTx = (m: NeighbourModel) => m.otherExons.some(e => e.end === j.start) && m.otherExons.some(e => e.start === j.end);
      const altOf = !best ? (neighbours?.models ?? []).find(m => (!tx || m.strand !== tx.strand) && otherTx(m)) : undefined;
      const where = best ? `${best.m.geneName} · ${best.info.label}`
        : altOf ? `${altOf.geneName} · annotated in another of its transcripts`
        : inside ? `inside ${inside.geneName}, not one of its annotated junctions`
        : 'no gene annotated on this strand here';
      const geneLine = best ? [`${best.m.geneName} (${best.m.strand > 0 ? '+' : '−'} strand, antisense to ${gene}) · ${best.m.transcriptId}${best.m.biotype ? ` · ${best.m.biotype.replace(/_/g, ' ')}` : ''}`, best.info.label]
        : altOf ? [`${altOf.geneName} (${altOf.strand > 0 ? '+' : '−'} strand, antisense to ${gene}) · both ends on exon boundaries of its other transcripts`]
        : inside ? [`inside ${inside.geneName} (${inside.strand > 0 ? '+' : '−'} strand, ${inside.biotype.replace(/_/g, ' ')}), off its annotated exon boundaries`]
        : [`no gene annotated on the ${tx ? (tx.strand > 0 ? '−' : '+') : 'other'} strand over this intron${neighbours ? '' : ' (the window\'s genes are not loaded yet)'}`];
      const lib = (sid: number) => { const k = sampleStrands?.[sid]; return k === 'reverse' ? 'stranded (dUTP)' : k === 'forward' ? 'stranded (forward)' : k === 'unstranded' ? 'unstranded' : 'strand unknown'; };
      let leaky = 0;
      const rows = displayTracks.filter(tr => !tr.gtex).map(tr => {
        if (!tr.anti) {
          const n = tr.junctions.find(k => junctionKey(k) === key)?.count ?? 0;
          return [tr.sampleName, '—', n ? `${n.toLocaleString('en-US')} (both strands)` : '0', '—', `${lib(tr.sampleId)}: strands not told apart`];
        }
        const opp = tr.anti.junctions.find(k => junctionKey(k) === key)?.count ?? 0;
        const sense = tr.junctions.find(k => junctionKey(k) === key)?.count ?? 0;
        const share = opp + sense > 0 ? opp / (opp + sense) : null;
        // the gene's own spliced reads read on the wrong strand: a few % of its reads at that intron (LEAK_SHARE)
        const leak = sense >= 20 && share != null && share < ANTI_LEAK_SHARE;
        if (leak) leaky++;
        return [tr.sampleName, opp.toLocaleString('en-US'), sense.toLocaleString('en-US'), pct(share, share != null && share < 0.1 ? 1 : 0), `${lib(tr.sampleId)}${leak ? ` · likely ${gene}'s reads on the wrong strand` : ''}`];
      });
      return {
        title: `Opposite-strand junction ${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')}`,
        subtitle: `intron ${formatBp(j.end - j.start)} · antisense to ${gene} · ${where}`,
        cartoon: null, hgvs: geneLine,
        tables: [{ head: ['sample', 'opposite strand', `${gene}'s strand`, 'opposite share', 'library'], rows }],
        strip: null,
        note: `Spliced reads of this intron on each strand, under each sample's library orientation (Strands). ${leaky ? `Where the opposite strand holds under ${Math.round(ANTI_LEAK_SHARE * 100)} % of the reads of the same intron on ${gene}'s strand, the arc is most likely ${gene}'s own reads read on the wrong strand: stranded protocols leave about 0.5–3 % there. ` : ''}` +
          `A transcript of the other strand (antisense gene, read-through) has introns of its own, usually with GT…AG read on its strand. No HGVS, reading frame or usage: they belong to ${gene}'s strand. "Supporting reads" lists the opposite strand's reads only.`,
      };
    }
    if (popover.kind === 'retention') {
      const { start, end, fromExon, toExon } = popover;
      const L = end - start, model = tx;
      const h = model ? retentionHgvs(start, end, model) : null;
      const seqHere = irSeq?.key === popover.key ? irSeq : null;
      const effect = h && model && seqHere?.seq ? retentionEffect(start, end, seqHere.seq, h, model) : null;
      const regionNote = !h ? null
        : h.region === 'cds' ? (effect ? `protein: ${effect.text}` : seqHere?.error ? `reading frame: the intron's bases could not be read (${seqHere.error})` : L > IR_SEQ_MAX_BP ? `reading frame: ${L % 3 === 0 ? 'in frame' : 'frameshift'} (${L.toLocaleString('en-US')} nt); the intron is too long to read for its stop codons` : 'reading frame: reading the intron\'s bases…')
        : h.region === 'utr5' ? 'in the 5′ UTR: the coding sequence itself is unchanged (an upstream ORF or the start codon\'s context may change)'
        : h.region === 'utr3' ? 'in the 3′ UTR: after the stop codon, the coding sequence is unchanged (the 3′ UTR and its exon junctions change: a junction more than 50–55 nt after the stop is lost or kept)'
        : h.region === 'noncoding' ? 'non-coding transcript: no reading frame'
        : 'across a boundary of the CDS: check the start or stop codon by hand';
      const hgvsLines = h ? [h.r, `intron ${h.index + 1} of ${h.count} (exon ${fromExon} → exon ${toExon}) · ${currentChrom}:g.${start + 1}_${end} · ${formatBp(L)}`, ...(regionNote ? [regionNote] : [])]
        : ['no MANE Select model with this intron loaded'];
      // per sample: the unspliced reads through each boundary (transcript order: 5′ the donor side), the canonical
      // junction, the share shown, the rMATS-style ratio, and the intron's depth against the junction (IRFinder-style)
      const plus = (model?.strand ?? 1) > 0;
      const lo = Math.max(start, viewStart), hi = Math.min(end, viewEnd);
      const medianDepth = (cov: CoverageRun[]) => {
        if (hi <= lo) return null;
        const n = Math.min(201, hi - lo), xs: number[] = [];
        for (let i = 0; i < n; i++) xs.push(depthAt(cov, lo + Math.floor(((i + 0.5) * (hi - lo)) / n)));
        xs.sort((a, b) => a - b);
        return xs[xs.length >> 1];
      };
      const fmt0 = (v: number) => (Number.isInteger(v) ? v.toLocaleString('en-US') : v.toFixed(1));
      const rows = displayTracks.filter(t => !t.gtex && !isDnaTrack(t)).map(t => {
        const agg = t.group ? t.group.agg : usageEvents.get(t.sampleId);
        const r = agg?.retention.find(x => x.start === start && x.end === end);
        if (!r) return [t.sampleName, '—', '—', '—', '—', '—', '—', '—'];
        const five = plus ? r.rStart : r.rEnd, three = plus ? r.rEnd : r.rStart, R = r.rStart + r.rEnd, C = r.canonical;
        const d = medianDepth(t.coverage);
        return [t.sampleName, fmt0(five), fmt0(three), fmt0(C), pctLabel(r.pct), R + 2 * C > 0 ? pctLabel(R / (R + 2 * C)) : '—',
          d == null ? '—' : fmt0(d), d == null || d + C <= 0 ? '—' : pctLabel(d / (d + C))];
      });
      return {
        title: `Intron retention · ${currentChrom}:${(start + 1).toLocaleString('en-US')}-${end.toLocaleString('en-US')}`,
        subtitle: `intron ${formatBp(L)} · exon ${fromExon} → exon ${toExon}${h ? ` · ${h.before} | ${h.after}` : ''}`,
        cartoon: null, hgvs: hgvsLines,
        tables: [{ head: ['sample', '5′ boundary', '3′ boundary', 'canonical junction', 'IR (shown)', 'IR vs canonical', `intron depth${hi - lo < L ? ' (in view)' : ''}`, 'IR ratio'], rows }],
        strip: null,
        note: `5′ / 3′ boundary: reads unspliced through the donor and the acceptor side of the intron, at least ${SPAN_EXON_ANCHOR} aligned bases on the exon side and ${SPAN_INTRON_ANCHOR} on the intron side. ` +
          'IR (shown) = the mean of the two / the reads competing at the intron (canonical junction, alternative sites, pseudo-exons, skipping), as on the pill. ' +
          'IR vs canonical = (5′ + 3′) / (5′ + 3′ + 2 × canonical), rMATS-style. ' +
          'IR ratio = median intron depth / (median intron depth + canonical junction reads), after IRFinder (Middleton et al. 2017, which takes the spliced reads at either end of the intron): depth inside the intron, not only at its ends, so a pre-mRNA or a cryptic exon inside it raises it too. ' +
          '"Supporting reads" opens the reads track on the reads through either boundary, with their mates. HGVS: the intron inserted between its two exon bases (r. numbering); the reading frame from the intron\'s own bases, not 3′-normalised.',
      };
    }
    if (popover.kind === 'junction') {
      const j = popover.j;
      const { model, info, foreign } = junctionContext(j);
      const allJunctions = tracks.flatMap(t => t.junctions);
      const hgvs = model ? junctionHgvs(j, model, allJunctions) : null;
      // a long-range junction: the frame is the fusion's, across the two partners (popoverFusion), not one model's
      const lr = longRangeOf(j);
      const frame = model && info.cls !== 'canonical' && !lr ? junctionFrame(j, model, allJunctions) : null;
      const key = junctionKey(j);
      const inAlt = altJunctionIndex.get(key);
      // a long-range junction with both partners known: the fusion's notation (fusionLines), not one gene's c. positions
      const hgvsLines = lr && popoverFusion ? [] : hgvs ? [`${model!.transcriptId}: donor ${hgvs.donor} → acceptor ${hgvs.acceptor}`, `${hgvs.effect} · ${hgvs.summary}`] : ['no MANE Select model loaded'];
      if (foreign && tx) hgvsLines.unshift(`${foreign.geneName} (${foreign.strand === tx.strand ? 'same strand as' : 'antisense to'} ${tx.geneName}) · ${foreign.transcriptId}`);
      if (frame) hgvsLines.push(`reading frame: ${frameLabel(frame)} · ${frame.text}`);
      if (lr) {
        hgvsLines.unshift(longRangeLabel(j, lr).split('\n')[0]);
        if (popoverFusion) hgvsLines.push(...fusionLines(popoverFusion, popover.key));
        else hgvsLines.push(lr.partner && lr.partner.strand !== tx?.strand ? 'reading frame: none, the partner gene is on the other strand' : 'reading frame: needs both ends on exon boundaries of two genes with their models loaded');
      }
      const alts = displayTracks.map(t => {
        const mine = t.junctions.find(k => junctionKey(k) === key);
        const alt = model ? junctionAlternative({ ...j, count: mine?.count ?? 0 }, t.junctions, model) : null;
        return { name: t.sampleName, count: mine?.count ?? 0, alt };
      });
      const altLabel = alts.find(a => a.alt)?.alt?.label ?? '';
      const tables: PopTable[] = [{
        head: ['sample', 'reads', 'canonical alternative', 'share'],
        rows: alts.map(a => [a.name, a.count.toLocaleString('en-US'), a.alt?.canonical == null ? '—' : num(a.alt.canonical, a.alt.canonical % 1 ? 1 : 0), pct(a.alt?.share)]),
      }];
      // skipped exons of the queried gene: their depth usage
      const strips: PopStrip[] = [];
      if (model && model === tx && info.leftExon != null && info.rightExon != null) {
        const li = exonIdx(info.leftExon), ri = exonIdx(info.rightExon);
        for (let i = Math.min(li, ri) + 1; i < Math.max(li, ri); i++) {
          tables.push(usageTable(i, `Exon ${tx!.exons[i].rank} · depth-based usage`));
          const st = stripFor(i); if (st) strips.push(st);
        }
      }
      const canCartoon = !lr && !!model && model.cdsStart != null && ['canonical', 'skip', 'cryptic_exon', 'exonic_site', 'intronic_site'].includes(spliceEvent(j, model, allJunctions).kind);
      return {
        title: `Junction ${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')}`,
        subtitle: `intron ${formatBp(j.end - j.start)} · ${info.label}${inAlt ? ` · annotated in ${inAlt.slice(0, 3).join(', ')}${inAlt.length > 3 ? '…' : ''}` : ''}`,
        cartoon: lr ? fusionCartoon(popoverFusion, j) : canCartoon ? { j, model: model!, label: info.label } : null,
        hgvs: hgvsLines, tables, strip: strips[0] ?? null,
        note: (altLabel ? `Share = reads of this junction / (reads + ${altLabel}), junction reads only (rMATS-style).` : 'A canonical junction has no single alternative; click an exon for its usage.') +
          (tables.length > 1 ? ' Usage of the skipped exon(s) below is depth-based (see exon panel).' : ''),
        status: tables.length > 1 ? status : undefined,
      };
    }
    if (popover.kind !== 'exon') return null;
    const ex = popover.exon;
    const cFirst = tx ? cdnaPosition(tx.strand > 0 ? ex.start : ex.end - 1, tx).label : null;
    const cLast = tx ? cdnaPosition(tx.strand > 0 ? ex.end - 1 : ex.start, tx).label : null;
    const idx = exonIdx(ex.rank);
    const u = idx >= 0 ? usageOf(idx) : null;
    const iv = u?.interval;
    const psiRows = displayTracks.map(t => ({ name: t.sampleName, ...exonPsi(ex, t.junctions, tx?.strand ?? 1) }));
    const tables: PopTable[] = [
      usageTable(idx, `Depth-based usage${iv ? ` · ${iv.coding ? 'coding part ' : ''}${currentChrom}:${(iv.start + 1).toLocaleString('en-US')}-${iv.end.toLocaleString('en-US')}` : ''}`),
      { caption: 'Junction reads', head: ['sample', 'inclusion 5′', 'inclusion 3′', 'skipping', 'ψ (inclusion)'],
        rows: psiRows.map(r => [r.name, r.inclusionUp.toLocaleString('en-US'), r.inclusionDown.toLocaleString('en-US'), r.exclusion.toLocaleString('en-US'), pct(r.psi)]) },
    ];
    const ph = tx ? exonPhases(tx).find(p => p.rank === ex.rank) : undefined;
    return {
      title: `Exon ${ex.rank} · ${currentChrom}:${(ex.start + 1).toLocaleString('en-US')}-${ex.end.toLocaleString('en-US')} · ${ex.end - ex.start} bp`,
      subtitle: (cFirst && cLast ? `${tx!.transcriptId}: ${cFirst}_${cLast.replace(/^[cn]\./, '')}` : '') + (ph ? ` · ${phaseTitle(ph)}` : ''),
      hgvs: [] as string[], tables, strip: idx >= 0 ? stripFor(idx) : null,
      note: `Usage = median depth of the exon / median depth of the gene's other coding exons (${u ? u.refIdx.length : '…'} exons); ± is a delta-method sd from the read counts. ` +
        'vs controls = usage / median usage of the other samples of the run; z = robust z-score (median/MAD, ≥ 5 controls).' + strandNote +
        ' ψ = mean inclusion junction reads / (mean inclusion + skipping reads).',
      status,
    };
  }, [popover, tx, tracks, displayTracks, altJunctionIndex, currentChrom, junctionContext, exonDepths, usageKey, usageOf, neighbours, sampleStrands, irSeq, usageEvents, viewStart, viewEnd, isDnaTrack, fusionOf, fusionPep, popoverFusion, longRangeOf, longRangeLabel]); // eslint-disable-line react-hooks/exhaustive-deps

  // a retention popover reads the intron's bases (with a few exon bases each side) for its reading frame
  useEffect(() => {
    if (popover?.kind !== 'retention') return;
    const { key, start, end } = popover;
    if (irSeq?.key === key || end - start > IR_SEQ_MAX_BP) return;
    let live = true;
    ds.getReference(currentChrom, start - RETENTION_FLANK, end + RETENTION_FLANK)
      .then(seq => { if (live) setIrSeq({ key, seq: seq ?? null, ...(seq ? {} : { error: 'no reference available' }) }); })
      .catch(err => { if (live) setIrSeq({ key, seq: null, error: err?.message ?? String(err) }); });
    return () => { live = false; };
  }, [popover, currentChrom, ds]); // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => {
    if (!popover) return;
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') { setPopover(null); setSeqPanel(null); } };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [popover]);
  // Escape closes the probed position too
  useEffect(() => {
    if (!hover) return;
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') setHover(null); };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [hover]);

  // ---- Picker samples: every sample loaded in the page, the ones shown as a track highlighted ----
  const filteredSamples = useMemo(() => {
    const q = pickerSearch.toLowerCase();
    return runSamples.filter(s => !q || s.name.toLowerCase().includes(q));
  }, [runSamples, pickerSearch]);
  /** the VCF samples matching the picker's search (by sample or file name) */
  const filteredVcfKeys = useMemo(() => {
    const q = pickerSearch.toLowerCase();
    return vcfAllKeys.filter(k => { const { file, sample } = vcfKeyParts(k); return !q || sample.toLowerCase().includes(q) || file.toLowerCase().includes(q); });
  }, [vcfAllKeys, pickerSearch]);
  /** Picker row click: show the sample as a track, or remove its track when it is already shown. */
  const toggleSample = useCallback((s: { id: number; name: string }) => {
    if (tracksRef.current.some(t => t.sampleId === s.id)) removeTrack(s.id); else loadCoverage(s.id, s.name);
  }, [removeTrack, loadCoverage]);
  /**
   * Every sample of `list` not shown yet as a track, in the list's order: the tracks appear at once (loading), and their
   * coverage is read SHOW_ALL_PARALLEL at a time, so that a run of dozens of files does not open them all together.
   */
  const showAllSamples = useCallback((list: { id: number; name: string }[]) => {
    const todo = list.filter(s => !tracksRef.current.some(t => t.sampleId === s.id));
    if (!todo.length) return;
    for (const s of todo) showAllPending.current.add(s.id);
    setTracks(prev => [...prev, ...todo.filter(s => !prev.some(t => t.sampleId === s.id)).map(s => ({ sampleId: s.id, sampleName: s.name, coverage: [], junctions: [], loading: true }))]);
    let next = 0;
    const worker = async () => {
      while (next < todo.length) {
        const s = todo[next++];
        // removed meanwhile (primary only, or its own click): not loaded
        if (!showAllPending.current.delete(s.id)) continue;
        try { await loadCoverage(s.id, s.name); } catch { /* the track shows its error */ }
      }
    };
    for (let k = 0; k < Math.min(SHOW_ALL_PARALLEL, todo.length); k++) void worker();
  }, [loadCoverage]);
  const displayTracksRef = useRef(displayTracks);
  displayTracksRef.current = displayTracks;
  /** Every sample of `list` shown as a track removed (the primary too): an empty plot, or one without the matching samples. */
  const hideAllSamples = useCallback((list: { id: number }[]) => {
    const ids = new Set(list.map(s => s.id));
    for (const tr of tracksRef.current) if (ids.has(tr.sampleId)) removeTrack(tr.sampleId);
  }, [removeTrack]);
  /**
   * "Supporting reads" of an arc's panel: the reads tracks switch to the reads that support it (arcSupport.ts), raw
   * reads (not collapsed), shown if they were not. Tolerances: long-read junctions counted within JUNCTION_SNAP_BP
   * (junctionSnap.ts); structural events merge breakpoints within 5 % of their length, 20–100 bp, after 5 bp rounding.
   */
  const showSupporting = useCallback((p: { kind: 'junction' | 'anti'; j: JunctionArc } | { kind: 'structural'; j: JunctionArc; sv: SvKind; sampleId?: number } | { kind: 'retention'; start: number; end: number; fromExon: number; toExon: number }) => {
    if (p.kind === 'retention') {
      const pos = `${currentChrom}:${(p.start + 1).toLocaleString('en-US')}-${p.end.toLocaleString('en-US')}`;
      setReadsSupport({ arc: { kind: 'retention', start: p.start, end: p.end, tol: 0 }, label: `the reads unspliced through the intron ${pos} (exon ${p.fromExon} → ${p.toExon})`, side: 'sense', only: 'rna' });
      setCollapseReads(false);
      setReads('rna', { on: true });
      return;
    }
    const { j } = p;
    const pos = `${currentChrom}:${(j.start + 1).toLocaleString('en-US')}-${j.end.toLocaleString('en-US')}`;
    let arc: ArcSupport, label: string, side: 'sense' | 'anti' | undefined;
    if (p.kind !== 'structural') {
      arc = { kind: 'junction', start: j.start, end: j.end, tol: j.snapped ? JUNCTION_SNAP_BP : 0 };
      // on the samples whose strands are shown, the reads of the strand the arc is drawn on (supportFor)
      side = p.kind === 'anti' ? 'anti' : 'sense';
      label = `the junction ${pos}${p.kind === 'anti' ? ' on the opposite strand' : ''}`;
    } else {
      const pairKind = p.sv === 'discordant' ? (j as DiscordantArc).kind : undefined;
      arc = { kind: p.sv, start: j.start, end: j.end, pairKind, tol: Math.min(100, Math.max(20, Math.round(0.05 * (j.end - j.start)))) + 5 };
      label = p.sv === 'discordant' ? `the ${pairKind ? `${pairKind}-type ` : ''}discordant pairs ${pos}` : `the ${p.sv === 'split' ? 'split-read' : p.sv} arc ${pos}`;
    }
    // a structural arc: the reads of the kind of track it was clicked on
    const kind = p.kind !== 'structural' ? 'rna' : p.sampleId != null && displayTracksRef.current.some(t => t.sampleId === p.sampleId && isDnaTrack(t)) ? 'dna' : 'rna';
    setReadsSupport({ arc, label, side, only: p.kind === 'structural' ? undefined : 'rna' });
    setCollapseReads(false);
    setReads(kind, { on: true });
  }, [currentChrom, isDnaTrack, setReads]);
  /** "Show supporting reads" of a variant's panel: the reads tracks hold only the reads carrying its alternate allele (readFilter.ts). */
  const showVariantSupport = useCallback((st: VariantSite, sid: number) => {
    const end = st.kind === 'del' ? st.pos + st.length : st.pos + 1;
    setReadsSupport({ arc: { kind: 'variant', start: st.pos, end, tol: 0, allele: { kind: st.kind, alt: st.alt, length: st.length } },
      label: `the variant ${currentChrom}:${(st.pos + 1).toLocaleString('en-US')} ${siteShort(st)}` });
    setCollapseReads(false);
    setReads(kindOf(sid), { on: true });
  }, [currentChrom, kindOf, setReads]);
  /** Back to the primary sample alone. */
  const showPrimaryOnly = useCallback(() => {
    for (const tr of tracksRef.current.slice(1)) removeTrack(tr.sampleId);
  }, [removeTrack]);

  // ======================== Main render (always light theme for readability) ========================

  /** the sample tracks shown, in order, as a key (reported to the host with the options) */
  const shownKey = tracks.filter(t => t.sampleId > 0).map(t => t.sampleId).join(',');
  // Report every option and the navigation to the host (session files, options kept across remounts)
  const onStateChangeRef = useRef(onStateChange);
  onStateChangeRef.current = onStateChange;
  useEffect(() => {
    onStateChangeRef.current?.({
      equalIntrons, intronWidth, allTranscripts: showAllTx, commonSnps: showSnps, clinvar: showClinvar || undefined, clinvarVus: clinvarVus || undefined, conservation: showCons || undefined, consScore: consScore === 'phastcons' ? 'phastcons' : undefined, multiz: showMultiz || undefined, multizRows: multizRows || undefined, caddTrack: showCadd || undefined, regulatory: showReg || undefined, snpMinAf, depthAxis, minMapq,
      reads: readsOf.rna.on, readsAll: readsOf.rna.all, readsSample: readsOf.rna.sample, collapseReads, minVafPct: minVafPct.rna,
      dna: { reads: readsOf.dna.on, readsAll: readsOf.dna.all, readsSample: readsOf.dna.sample, minVafPct: minVafPct.dna, minReads: dnaMinReads.n, minReadsSet: dnaMinReads.set },
      minJunctionReads: minJunctionCount, minUsagePct, arcLabels: arcLabel, intronRetention: includeRetention,
      viewMode, groups: groups.map(g => ({ name: g.name, sampleIds: [...g.sampleIds], color: g.color })), knownVariants: showKnown, hiddenJunctions: hiddenArcs, labelScales, hiddenTranscripts, hiddenAnnTracks: hiddenAnnTracks.length ? hiddenAnnTracks : undefined, hiddenSignals: hiddenSignals.length ? hiddenSignals : undefined, signalOpts: Object.keys(signalOpts).length ? signalOpts : undefined, expandedAnnTracks: expandedAnnTracks.length ? expandedAnnTracks : undefined, vcfProtein: vcfProtein || undefined, noIntrons: noIntronsAsked || undefined, proteinOff: protOff.length ? protOff : undefined, spliceStudies: spliceStudies.some(x => x.status === 'done') ? spliceStudies.filter(x => x.status === 'done') : undefined, vcfOff: vcfOff.length ? vcfOff : undefined, vcfMinVaf: vcfMinVaf || undefined, vcfMaxAf: vcfMaxAf ?? undefined, vcfMinCadd: vcfMinCadd ?? undefined, vcfGnomadApi: vcfGnomadApi ? undefined : false, vcfShown: vcfSeenList.length ? vcfShownKeys : undefined, vcfFiles: vcfSeenList.length ? vcfSeenList : undefined, consensusMode, longReadMinVafPct, coverageVariants, rnaVariants, methylation: showMethyl, methylIslands, coverage: showCoverage, pairs: showPairs, haplotypes, phaseSource, readsGroup, clippedBases: showClipped, insertedBases: showInserted, clipMarks: showClipMarks, coverageHeight: (coverageAuto ? manualCoverageH.current : coverageH) === COVERAGE_H_DEFAULT ? undefined : coverageAuto ? manualCoverageH.current : coverageH, coverageAuto: coverageAuto || undefined, readsWindow, secondary: showSecondary, strands: showStrands, readsColor: readsColor === 'none' ? undefined : readsColor, minReadLength: minReadLength ?? undefined, panelOrder: panelOrder.length ? panelOrder : undefined,
      transcriptId: transcript?.model_kind === 'chosen' ? transcript.transcript_id : undefined,
      shownSamples: shownKey ? shownKey.split(',').map(Number) : sampleId > 0 ? [] : undefined,   // none: no file yet
      gene: { name: currentGeneName, id: currentGeneId, chrom: currentChrom, start: currentGeneStart + 1, end: currentGeneEnd },
      view: { chrom: currentChrom, start: viewStart + 1, end: viewEnd },
      mark: locusMark ? { start: locusMark.start + 1, end: locusMark.end } : null,
    });
  }, [protOff, showMultiz, multizRows, consScore, equalIntrons, intronWidth, showAllTx, showSnps, showClinvar, clinvarVus, showCons, showCadd, showReg, snpMinAf, depthAxis, minMapq, readsOf, collapseReads, minVafPct, minJunctionCount, dnaMinReads, minUsagePct, arcLabel, includeRetention, viewMode, groups, showKnown, hiddenArcs, labelScales, hiddenTranscripts, hiddenAnnTracks, hiddenSignals, signalOpts, expandedAnnTracks, vcfProtein, noIntronsAsked, spliceStudies, vcfOff, vcfMinVaf, vcfMaxAf, vcfMinCadd, vcfGnomadApi, vcfShownKeys, vcfSeenList, consensusMode, minIndelBp, longReadMinVafPct, coverageVariants, rnaVariants, showMethyl, methylIslands, showCoverage, showPairs, haplotypes, phaseSource, readsGroup, showClipped, showInserted, showClipMarks, coverageH, coverageAuto, readsWindow, showSecondary, showStrands, readsColor, minReadLength, panelOrder, transcript, currentGeneName, currentGeneId, currentChrom, currentGeneStart, currentGeneEnd, viewStart, viewEnd, locusMark, shownKey, sampleId]);

  const t = {
    bg: 'bg-white', text: 'text-gray-900', muted: 'text-gray-500', border: 'border-gray-200',
    inp: 'bg-white text-gray-800 border-gray-300',
    btn: 'px-2 py-0.5 text-xs rounded border border-gray-200 hover:bg-accent-50 hover:border-accent-300 transition-colors',
  };
  /** The pickers of the title row (samples, GTEx tissues): one list under a search box. */
  const pickerList = 'max-h-56 overflow-y-auto';

  /** the kinds of track whose reads are shown */
  const readsKinds = (['rna', 'dna'] as const).filter(k => readsSampleIds.some(sid => kindOf(sid) === k));
  /** what each toolbar category has on, in a few words: the text of its chip */
  const catSummary = (() => {
    const list = (xs: (string | false | null | undefined)[]) => xs.filter(Boolean).join(', '); // nothing on: the chip says nothing (no 'none')
    const firstDna = displayTracks.find(isDnaTrack);
    const knownOn = showKnown && primaryKnown.length > 0;
    return {
      show: list([showAllTx && 'All transcripts', onProtein && 'Protein', equalIntrons && 'equal introns', noIntrons && 'no introns']),
      rna: list([readsOf.rna.on && 'Reads', showStrands && 'Strands', rnaVariants && !!ds.getVariantSites && `Variants ≥ ${minVafPct.rna} %`, `junctions ≥ ${showUsage ? `${minUsagePct} % usage${includeRetention ? ' + IR' : ''}` : `${minJunctionCount} reads`}`]),
      tracks: list([showClinvar && (clinvarVus ? 'ClinVar + VUS' : 'ClinVar LP/P'), showClinvar && !vcfFiles.length && vcfProtein && 'on the protein', showCons && 'phyloP', showMultiz && 'Multiz', showCadd && 'CADD', showReg && 'cCREs', shownSignals.some(f => !isSigSample(f)) && `${shownSignals.filter(f => !isSigSample(f)).length} signal${shownSignals.filter(f => !isSigSample(f)).length === 1 ? '' : 's'}`, gtexTracks.length > 0 && `GTEx ${gtexTracks.length}`, knownOn && 'Known variants', showSnps && 'dbSNP']),
      dna: list([showCoverage && 'Coverage', coverageVariants && `Variants ≥ ${minVafPct.dna} %`, showMethyl && !!ds.getMethylation && 'Methylation', readsOf.dna.on && 'Reads', `SV ≥ ${firstDna ? svMinReads(firstDna.sampleId) : dnaMinReads.n} reads`, showClipMarks && 'breakpoint marks']),
      vcf: list([protVcf.length > 0 && 'on the protein', vcfOff.length > 0 && `${CONS_CATS.length - vcfOff.length}/${CONS_CATS.length} classes`, vcfMinVaf > 0 && `VAF ≥ ${vcfMinVaf} %`, vcfMaxAf != null && `AF ≤ ${vcfMaxAf * 100} %`, vcfMinCadd != null && `CADD ≥ ${vcfMinCadd}`, vcfMinDbClass > 0 && `class ≥ ${vcfMinDbClass}`, vcfDbPatients && 'with patients']),
      depth: `${({ relative: '% of maximum', own: 'own scale', shared: 'same scale' })[depthAxis]}${coverageAuto ? ' · autoscale' : coverageH !== COVERAGE_H_DEFAULT ? ` · ${coverageH} px` : ''}`,
      filters: list([minMapq > 0 && `MAPQ ≥ ${mapqThreshold(minMapq)}`, showSecondary && 'secondary', !!minReadLength && `≥ ${minReadLength} bp`]),
    };
  })();

  /** the protein view (Gene view): the transcript's coding axis, the protein track under the sequence; its axis is the view's */
  const hasCds = !!tx && tx.cdsStart != null && tx.cdsEnd != null;
  const proteinControls = (
    <>
      <Pill on={vcfProtein} onChange={switchProtein} label="Protein" icon="tx" hint="under the DNA sequence, with its domains" disabled={!hasCds && !vcfProtein}
        title="The protein view: the protein of the transcript as a track right under the DNA sequence, on the view's axis (introns real, equal or none), each residue at its codon. Zoom and pan as on the genome. The ClinVar, VCF and Known variants tracks shown are drawn on it: loss of function above, missense below. A track is taken off, or put back, by the link in its title." />
    </>
  );
  /**
   * A track's menu (its grip clicked): what it is, its settings (the toolbar category that holds them), moving it among
   * the tracks shown, and hiding it (the gene model and the sequence stay).
   */
  const trackActions = (key: string) => {
    const L = !(key in annotH) ? layouts.find(l => panelKeyOf(l.track) === key) : undefined;
    const hide: (() => void) | null =
      key === 'snps' ? () => setShowSnps(false) : key === 'cons' ? () => setShowCons(false) : key === 'mz' ? () => setShowMultiz(false) : key === 'cadd' ? () => setShowCadd(false) : key === 'reg' ? () => setShowReg(false)
      : key === 'clinvar' ? () => setShowClinvar(false) : key === 'known' ? () => setShowKnown(false) : key === 'alt' ? () => setShowAllTx(false)
      : key === 'splice' ? () => setSpliceStudies([]) : key === 'prot' ? () => { setVcfProtein(false); setJunctionOffsets({}); }
      : key.startsWith('ann:') ? () => setHiddenAnnTracks(p => [...p, key.slice(4)])
      : key.startsWith('sig:') ? () => setHiddenSignals(p => [...p, key.slice(4)])
      : key.startsWith('vcf:') ? () => setVcfShownKeys(p => p.filter(k => k !== key))
      : L && !L.track.group ? () => removeTrack(L.track.sampleId) : null;
    const settings = ['snps', 'cons', 'mz', 'cadd', 'reg', 'clinvar', 'known', 'splice'].includes(key) || key.startsWith('gtex:') || key.startsWith('ann:') || (key.startsWith('sig:') && !signalFiles.some(f => isSigSample(f) && `sig:${f.file}` === key)) ? 'tracks'
      : key.startsWith('sig:') ? 'show'
      : key.startsWith('vcf:') ? (vcfFiles.length ? 'vcf' : 'tracks')
      : key === 'tx' || key === 'alt' || key === 'seq' || key === 'prot' ? 'show'
      : L ? (isDnaTrack(L.track) ? 'dna' : 'rna') : null;
    return { hide, settings, sample: L && !L.track.gtex && !L.track.group ? L.track : null };
  };
  const moveTrack = (key: string, to: 'up' | 'down' | 'top' | 'bottom') => {
    const vis = panelSpans.map(sp => sp.key), i = vis.indexOf(key);
    if (i < 0) return;
    const target = to === 'top' ? vis[0] : to === 'bottom' ? vis[vis.length - 1] : vis[i + (to === 'up' ? -1 : 1)];
    if (!target || target === key) return;
    const order = orderKeys.filter(k => k !== key), at = order.indexOf(target);
    order.splice(to === 'up' || to === 'top' ? at : at + 1, 0, key);
    setPanelOrder(order);
  };
  useEffect(() => {
    if (!trackMenu) return;
    const down = (e: MouseEvent) => { const t = e.target as Element; if (!t.closest?.('[data-track-menu]') && !t.closest?.('[data-grip]')) setTrackMenu(null); };
    const key = (e: KeyboardEvent) => { if (e.key === 'Escape') setTrackMenu(null); };
    document.addEventListener('mousedown', down); document.addEventListener('keydown', key);
    return () => { document.removeEventListener('mousedown', down); document.removeEventListener('keydown', key); };
  }, [trackMenu]);
  const trackMenuEl = trackMenu && (() => {
    const sp = panelSpans.find(x => x.key === trackMenu.key);
    if (!sp) return null;
    const { hide, settings, sample } = trackActions(sp.key);
    const vis = panelSpans.map(x => x.key), i = vis.indexOf(sp.key);
    const W = 236, left = Math.min(trackMenu.x + 10, window.innerWidth - W - 8), top = Math.min(trackMenu.y - 8, window.innerHeight - 330);
    const item = (label: string, icon: string, act: () => void, opts: { disabled?: boolean; danger?: boolean; hint?: string } = {}) => (
      <button type="button" disabled={opts.disabled} onClick={() => { act(); setTrackMenu(null); }} data-track-action={label}
        className={`w-full flex items-center gap-2.5 px-2.5 py-1.5 rounded-md text-left text-[12.5px] disabled:opacity-35 disabled:cursor-default ${opts.danger ? 'text-red-700 hover:bg-red-50' : 'text-slate-800 hover:bg-slate-50'}`}>
        <Icon name={icon} size={14} className={opts.danger ? 'text-red-500' : 'text-slate-500'} /><span className="flex-1">{label}</span>{opts.hint && <span className="text-[10.5px] text-slate-400">{opts.hint}</span>}
      </button>
    );
    const name = `${sp.name[0].toUpperCase()}${sp.name.slice(1)}`;
    return (
      <div data-track-menu role="menu" aria-label={`${name}: track menu`} className="pop-in fixed z-[96] bg-white border border-slate-200 rounded-[11px] p-1.5 shadow-[0_18px_40px_-12px_rgba(15,23,42,.28),0_2px_6px_rgba(15,23,42,.08)]" style={{ left, top: Math.max(8, top), width: W }}>
        <div className="px-2.5 pt-1 pb-1.5 text-[12px] font-bold text-slate-900 truncate" title={name}>{name}</div>
        {settings && item('Settings', 'filter', () => catApi.current?.(settings), { hint: { tracks: 'Annotations', vcf: 'VCF', dna: 'DNA', rna: 'RNA', show: 'Gene view' }[settings] })}
        {sample && (() => {
          const l = linkOf(sample.sampleId);
          if (!l) return null;
          const ref = l.sampleIds[0] === sample.sampleId, refName = tracks.find(t => t.sampleId === l.sampleIds[0])?.sampleName ?? '';
          return <div className="px-2.5 pb-1 text-[11px] leading-snug text-slate-500" data-link-info>⛓ {ref ? `Reference condition, ${l.sampleIds.length} linked samples` : `Condition of ${refName}'s analysis`} · linked, renamed or unlinked in the header's sample list</div>;
        })()}
        {sample && !isDnaTrack(sample) && item(readsSampleIds.includes(sample.sampleId) && !readsOf.rna.all ? 'Hide its reads' : 'Show its reads', 'reads', () => {
          toggleReadsOf(sample.sampleId);
        })}
        {sp.key === 'prot' && protClinvar && item('ClinVar off the protein', 'tx', () => setOnProtein('clinvar', false))}
        {sp.key === 'prot' && protKnown && item('Known variants off the protein', 'tx', () => setOnProtein('known', false))}
        {sp.key === 'prot' && protVcf.map(k => <React.Fragment key={k}>{item(`${vcfKeyParts(k).sample || vcfKeyParts(k).file} off the protein`, 'tx', () => setOnProtein(k, false))}</React.Fragment>)}
        {(sp.key === 'clinvar' || sp.key === 'known' || sp.key.startsWith('vcf:')) && hasCds && item('Draw on the protein', 'tx', () => setOnProtein(sp.key, true), { hint: 'or drag it there' })}
        {sp.key === 'mz' && item(multizRows ? 'Hide the depth and clades' : 'Show the depth and clades', 'tx', () => setMultizRows(v => !v), { hint: mzWin ? `${mzClades.length} clades, ${mzWin.species.length} species` : undefined })}
        {sp.key.startsWith('sig:') && (() => {
          const f = signalFiles.find(x => `sig:${x.file}` === sp.key);
          if (!f) return null;
          const o = sigOpt(f);
          const seg = <T extends string>(label: string, value: T, opts: [T, string, string][], set: (v: T) => void) => (
            <div className="flex items-center gap-2 px-2.5 py-1" data-signal-opt={label}>
              <span className="w-12 text-[11.5px] text-slate-500">{label}</span>
              <span className="inline-flex rounded-md border border-slate-200 overflow-hidden">{opts.map(([v, t, hint]) => (
                <button key={v} type="button" title={hint} aria-pressed={value === v} onClick={() => set(v)}
                  className={`px-2 py-0.5 text-[11.5px] ${value === v ? 'bg-accent-50 text-accent-700 font-semibold' : 'text-slate-600 hover:bg-slate-50'}`}>{t}</button>))}</span>
            </div>
          );
          return <>
            <div className="h-px bg-slate-100 my-1" />
            {seg('Scale', o.scale, [['auto', 'view', 'From the values in view: 0 to the highest (± the largest for a signed kind)'], ...(f.profile.fixed ? [['fixed', `${fmtSignal(f.profile.fixed[0])}–${fmtSignal(f.profile.fixed[1])}`, `The range of its kind (${f.profile.label})`] as [SignalScale, string, string]] : []), ['shared', 'shared', 'From the values in view of every shown track of the same kind: comparable heights']], v => setSigOpt(f.file, { scale: v }))}
            {seg('Graph', o.graph, [['bar', 'bars', 'A bar a pixel from the zero line'], ['line', 'line', 'The line of the means, the range lighter behind it'], ['heat', 'heatmap', 'A thin strip coloured by the values']], v => setSigOpt(f.file, { graph: v, height: undefined }))}
            {seg('Height', o.height <= 40 ? 's' : o.height <= 80 ? 'm' : 'l', [['s', 'S', '34 px'], ['m', 'M', '72 px'], ['l', 'L', '130 px']], v => setSigOpt(f.file, { height: v === 's' ? 34 : v === 'm' ? 72 : 130 }))}
          </>;
        })()}
        <div className="h-px bg-slate-100 my-1" />
        {item('Move up', 'chevUp', () => moveTrack(sp.key, 'up'), { disabled: i <= 0 })}
        {item('Move down', 'chev', () => moveTrack(sp.key, 'down'), { disabled: i >= vis.length - 1 })}
        {item('Move to the top', 'arrowUp', () => moveTrack(sp.key, 'top'), { disabled: i <= 0 })}
        {item('Default order', 'reset', () => setPanelOrder([]), { disabled: !panelOrder.length })}
        {hide && <><div className="h-px bg-slate-100 my-1" />{item(sample ? 'Remove the track' : 'Hide the track', 'eyeOff', hide, { danger: true })}</>}
      </div>
    );
  })();
  const content = (
    <div className={embedded ? `${t.bg} ${t.text} w-full` : `${t.bg} ${t.text} rounded-xl shadow-2xl w-full max-w-[95vw] border ${t.border}`} onCopy={plainCopy}>
      {/* Header: the title row (gene, locus, zoom, search; samples on the right), the sectioned toolbar, and the reads strip when the reads track is on */}
      <div className="border-b border-slate-200 bg-slate-50" style={bare ? { display: 'none' } : undefined}>
        <div className="flex flex-wrap items-center gap-x-3 gap-y-2 px-5 pt-3.5 pb-2.5">
          <div className="flex items-baseline gap-2.5 min-w-0">
            <h2 className="text-xl font-bold tracking-tight leading-tight text-slate-900">{currentGeneName}</h2>
            {tx && <span className="text-xs text-slate-500 truncate" title="The transcript model the plot is drawn on">{tx.transcriptId} · {modelKindLabel(tx)} · {tx.strand > 0 ? '+' : '−'} strand · {tx.exons.length} exons</span>}
          </div>
          <span className="font-mono text-[12.5px] text-slate-700 bg-slate-50 border border-slate-200 rounded-lg px-2 py-1 whitespace-nowrap" title={`The window in view${liftover ? ` (${liftover.from})` : ''}`}>{regionStr}</span>
          {liftover && (() => {
            const r = liftHere ? liftRange(liftHere, viewStart + 1, viewEnd) : null;
            const text = r ? `${r.chrom}:${r.start.toLocaleString('en-US')}-${r.end.toLocaleString('en-US')}` : liftStatus.error ? 'unavailable' : 'lifting…';
            return (
              <button type="button" disabled={!r} onClick={() => { if (r) navigator.clipboard?.writeText(`${r.chrom}:${r.start}-${r.end}`).then(() => { setLiftCopied(true); setTimeout(() => setLiftCopied(false), 1200); }).catch(() => {}); }}
                className="inline-flex items-center gap-1.5 font-mono text-[12.5px] rounded-lg px-2 py-1 whitespace-nowrap border border-teal-200 bg-teal-50 text-teal-800 hover:bg-teal-100 disabled:hover:bg-teal-50"
                title={r ? `The window in ${liftover.to}, lifted by Ensembl's assembly map${r.partial ? '; part of it has no counterpart there' : ''}${r.split ? '; some of it lands on another sequence' : ''}. Click to copy.` : liftStatus.error ? `${liftover.to} coordinates unavailable: ${liftStatus.error}` : `Lifting the window to ${liftover.to}`}>
                <span className="font-sans text-[10.5px] font-bold tracking-wide">{liftover.to}</span>{liftCopied ? 'copied' : text}{r?.partial ? ' ≈' : ''}
              </button>
            );
          })()}
          <span className="inline-flex border border-slate-200 rounded-[6px] overflow-hidden bg-white" role="group" aria-label="Zoom">
            <button onClick={() => zoomBy(1.4)} className="w-8 h-[30px] grid place-items-center text-slate-600 hover:bg-slate-50" title="Zoom out (Ctrl + scroll down)" aria-label="Zoom out"><Icon name="minus" /></button>
            <button onClick={() => zoomBy(1 / 1.4)} className="w-8 h-[30px] grid place-items-center text-slate-600 hover:bg-slate-50 border-l border-slate-200" title="Zoom in (Ctrl + scroll up)" aria-label="Zoom in"><Icon name="plus" /></button>
            <button onClick={resetZoom} className="w-8 h-[30px] grid place-items-center text-slate-600 hover:bg-slate-50 border-l border-slate-200" title="Reset to the whole gene (or double-click the plot)" aria-label="Reset the zoom"><Icon name="reset" size={15} /></button>
          </span>
          <form onSubmit={e => { e.preventDefault(); navigateToGene(); }} className="flex items-center gap-1.5">
            <span className={`inline-flex items-center gap-1.5 h-[30px] pl-2.5 pr-1 rounded-[6px] border bg-white text-slate-400 focus-within:border-accent-300 focus-within:ring-2 focus-within:ring-accent-100 ${searchError ? 'border-red-400' : 'border-slate-200'}`}>
              <Icon name="search" size={14} />
              <GeneSuggest value={geneSearch} onChange={v => { setGeneSearch(v); setSearchError(null); }} width={320}
                local={[...(neighbours?.models.map(m => m.geneName) ?? []), currentGeneName]} remote={human} files={suggestFromFiles}
                placeholder="Gene, chr:pos, c.234, exon 12…" ariaLabel="Go to" title={'A gene symbol or an ENSG id; genomic coordinates (chr17:43,094,464 for a 1 kb window, or chr17:43,000,000-43,100,000) — on another chromosome the gene at the locus is opened;\n'
                  + `on ${tx ? tx.transcriptId : 'the transcript in view'}, a c. or n. position (c.234, c.-12, c.*30, c.234+5, c.235-10), a range (c.234_267) or a whole variant (c.234A>G, c.123_125del: the view moves to it, the change is ignored);\n`
                  + `an exon by its number (12, exon 12, exons 3-5), numbered in transcription order as they are drawn${tx ? ` — ${tx.exons.length} in this model` : ''}.\n`
                  + 'Gene names are suggested from the third letter (HGNC), the genes of the view first.'}
                className="w-44 bg-transparent outline-none text-[12.5px] text-slate-800 placeholder:text-slate-400" />
              <button type="submit" disabled={geneSearchLoading} className="h-6 px-2 rounded-md text-[11.5px] font-medium text-accent-600 hover:bg-accent-50 disabled:opacity-50">{geneSearchLoading ? '…' : 'Go'}</button>
            </span>
            {searchError && <span className="text-[11px] text-red-600 max-w-[260px] truncate" title={searchError}>{searchError}</span>}
          </form>
          <div className="flex flex-wrap items-center gap-2 ml-auto">
            {!hideSamplePicker && anyRna && viewMode === 'groups' && (
              <button type="button" onClick={() => setViewMode('samples')} data-groups-on
                className="inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border border-accent-200 bg-accent-50 text-accent-700 text-[12.5px] font-medium hover:bg-accent-100"
                title="The pooled view: one track per sample group, arcs labelled with % usage. Click to go back to one track per sample (⋯ › Draw switches too).">
                <Icon name="grid" size={14} />Groups · {groups.length}<span className="text-accent-500">×</span>
              </button>
            )}
            {!hideSamplePicker && (
              <Popover width={288} open={showPicker} onOpenChange={setShowPicker} flush
                title="Samples loaded in the page: click one to show it as a track, click it again to remove the track"
                button={<>{runSamples.length + vcfAllKeys.length ? `${tracks.length + vcfKeys.length} / ${runSamples.length + vcfAllKeys.length} shown` : '+ Add sample'}<Icon name="chev" size={13} className="text-slate-400" /></>}>
                <input type="text" value={pickerSearch} onChange={e => setPickerSearch(e.target.value)}
                  placeholder="Search samples…" autoFocus className="border-b border-slate-200 w-full px-3 py-2 text-xs outline-none" />
                <div className="px-3 py-1 text-[10.5px] text-slate-500 border-b border-slate-100">click to show as a track · click again to remove</div>
                {runSamples.length + vcfAllKeys.length > 1 && (() => {
                  const vcfHidden = filteredVcfKeys.filter(k => !vcfKeys.includes(k));
                  const hidden = filteredSamples.filter(s => !tracks.some(x => x.sampleId === s.id)).length + vcfHidden.length;
                  const shownHere = filteredSamples.length + filteredVcfKeys.length - hidden;
                  const q = pickerSearch.trim();
                  return (
                    <div className="flex flex-wrap items-center gap-1 px-2 py-1.5 border-b border-slate-100">
                      <button onClick={() => { showAllSamples(filteredSamples); if (vcfHidden.length) setVcfShownKeys(p => [...p, ...vcfHidden]); }} disabled={!hidden}
                        title={q ? `Show every sample matching "${q}" as a track (${hidden} more), in the list's order` : `Show every loaded sample as a track (${hidden} more), in the list's order`}
                        className={`${t.btn} px-2 py-0.5 text-[11px] font-medium disabled:opacity-40`}>
                        {q ? `Show all matching (${hidden})` : `Show all (${hidden})`}
                      </button>
                      <button onClick={() => { hideAllSamples(filteredSamples); const out = new Set(filteredVcfKeys); setVcfShownKeys(p => p.filter(k => !out.has(k))); }} disabled={!shownHere}
                        title={q ? `Remove the track of every sample matching "${q}" (${shownHere})` : `Remove every sample track (${shownHere}), the primary too: click a sample, or Show all, to bring tracks back`}
                        className={`${t.btn} px-2 py-0.5 text-[11px] disabled:opacity-40`}>
                        {q ? `Hide all matching (${shownHere})` : `Hide all (${shownHere})`}
                      </button>
                      <button onClick={showPrimaryOnly} disabled={tracks.length <= 1}
                        title="Remove every track but the primary one (the first)"
                        className={`${t.btn} px-2 py-0.5 text-[11px] disabled:opacity-40`}>Primary only</button>
                    </div>
                  );
                })()}
                <div className={pickerList}>
                  {filteredSamples.length === 0 ? (
                    vcfAllKeys.length && runSamples.length === 0 ? null
                      : <div className="px-3 py-2 text-xs text-slate-500">{runSamples.length ? 'No sample matches' : 'No alignment loaded yet'}</div>
                  ) : filteredSamples.slice(0, 50).map(s => {
                    const idx = tracks.findIndex(x => x.sampleId === s.id);
                    const shown = idx >= 0;
                    return (
                      <button key={s.id} onClick={() => toggleSample(s)}
                        title={shown ? `Shown as track ${idx + 1}${idx === 0 ? ' (primary)' : ''} · click to remove it from the plot` : 'Click to show this sample as a track'}
                        className={`w-full text-left px-3 py-1.5 text-xs flex items-center gap-2 ${shown ? 'bg-accent-50 text-accent-900 font-semibold hover:bg-accent-100' : 'text-slate-800 hover:bg-slate-50'}`}>
                        <span className="inline-block w-2.5 h-2.5 rounded-full shrink-0" style={shown ? { background: colorOfSample(s.id) } : { border: '1px solid #cbd5e1' }} />
                        <span className="flex-1 truncate">{s.name}</span>
                        {shown && <span className="text-accent-600 text-[10px] font-medium">✓ shown</span>}
                      </button>
                    );
                  })}
                  {vcfAllKeys.length > 0 && (
                    <div data-vcf-picker>
                      <div className="px-3 pt-2 pb-1 text-[10px] uppercase tracking-wide text-slate-500 border-t border-slate-100">Variants (VCF)</div>
                      {filteredVcfKeys.length === 0 ? <div className="px-3 py-1.5 text-xs text-slate-500">No VCF sample matches</div>
                        : filteredVcfKeys.slice(0, 50).map(k => {
                          const { file, sample } = vcfKeyParts(k), at = vcfKeys.indexOf(k), shown = at >= 0;
                          return (
                            <button key={k} onClick={() => toggleVcfKey(k)} data-vcf-pick={k}
                              title={shown ? `${sample || file}: its variants are shown as a track · click to remove it` : `Show the variants of ${sample || 'the sites of ' + file} (${file}) as a track`}
                              className={`w-full text-left px-3 py-1.5 text-xs flex items-center gap-2 ${shown ? 'bg-violet-50 text-violet-900 font-semibold hover:bg-violet-100' : 'text-slate-800 hover:bg-slate-50'}`}>
                              <span className="inline-block w-2.5 h-2.5 rounded-full shrink-0" style={shown ? { background: '#7c3aed' } : { border: '1px solid #cbd5e1' }} />
                              <span className="flex-1 truncate">{sample || 'sites'} <span className="font-normal text-slate-500">· {file}</span></span>
                              {shown && <span className="text-violet-600 text-[10px] font-medium">✓ shown</span>}
                            </button>
                          );
                        })}
                      {filteredVcfKeys.length > 50 && <div className="px-3 py-1.5 text-[11px] text-slate-500">{(filteredVcfKeys.length - 50).toLocaleString('en-US')} more: type a sample's name</div>}
                    </div>
                  )}
                </div>
              </Popover>
            )}
            {toolbarExtra}
            {onSnapshot && (
              <button onClick={takeSnapshot} disabled={snapshotState === 'busy'}
                className={`inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border text-[12.5px] font-medium ${snapshotState === 'done' ? 'bg-green-50 border-green-300 text-green-700' : snapshotState === 'error' ? 'bg-red-50 border-red-300 text-red-700' : 'bg-white border-slate-200 text-slate-700 hover:bg-slate-50'}`}
                title="Add a screenshot of this plot to the basket, together with the region, the options in effect and the outlier effect it was opened from">
                <Icon name="camera" size={15} />{snapshotState === 'busy' ? '…' : snapshotState === 'done' ? 'Added to basket' : snapshotState === 'error' ? 'Screenshot failed' : 'Basket'}
              </button>
            )}
            <Popover width={300} title="More: samples or groups (RNA), sample groups, SVG of this view" label="More"
              buttonClass="w-[30px] h-[30px] grid place-items-center rounded-[6px] border border-slate-200 bg-white text-slate-600 hover:bg-slate-50"
              button={<Icon name="more" size={18} />}>
              {close => (
                <>
                  {!hideSamplePicker && anyRna && (
                    <div className="flex items-center gap-2 px-2.5 py-2 border-b border-slate-100 mb-1" data-groups-switch>
                      <span className="flex-1 text-[12.5px] font-semibold text-slate-900">Draw<span className="block text-[11px] font-normal text-slate-500">one track per sample, or pooled per group</span></span>
                      <Segmented value={viewMode} size="sm" label="Samples or groups" title="One track per sample, or one pooled track per sample group"
                        onChange={v => { if (v === 'groups' && !groups.some(g => g.sampleIds.length)) { close(); setShowGroupsDialog(true); } else setViewMode(v); }}
                        options={[
                          { value: 'samples', label: 'Samples', hint: 'One track per sample' },
                          { value: 'groups', label: groups.length ? `Groups · ${groups.length}` : 'Groups', hint: 'One pooled track per sample group, arcs labelled with % usage' },
                        ]} />
                    </div>
                  )}
                  {!hideSamplePicker && anyRna && <MenuItem icon="grid" label="Sample groups…" hint="Create and edit the groups of the pooled view" onClick={() => { close(); setShowGroupsDialog(true); }} />}
                  <MenuItem icon="image" label="Export this view as SVG" hint="Vector, publication-ready" onClick={() => { close(); exportSvg(); }} />
                  {annFiles.map(f => {
                    const hidden = hiddenAnnTracks.includes(f);
                    return <MenuItem key={f} icon="tx" label={`${hidden ? 'Show' : 'Hide'} the track of ${f}`} hint="Every entity of the annotation file in the window"
                      onClick={() => { close(); setHiddenAnnTracks(p => (hidden ? p.filter(x => x !== f) : [...p, f])); }} />;
                  })}
                </>
              )}
            </Popover>
            {(!embedded || closable) && <button onClick={onClose} data-close-view className="w-[30px] h-[30px] grid place-items-center rounded-[6px] border border-red-200 bg-red-50 text-red-600 hover:bg-red-100 hover:border-red-300 hover:text-red-700" title="Close this view (the files stay loaded; open a gene or a locus to start another)" aria-label="Close this view"><Icon name="x" /></button>}
          </div>
        </div>

        {/* The toolbar: Show and Tracks for any view, VCF with variant files, then what the alignments bring: RNA, DNA, Depth, Filters */}
        <div className="px-5 pb-3"><CategoryBar pinned={pinnedCats} onPinned={setPinnedCats} api={catApi}
          end={<>{svPickedChip()}{anyRna && alignView && hiddenHere > 0 && (
                <button onClick={() => setHiddenArcs(prev => prev.filter(k => !k.startsWith(`${currentChrom}:`)))}
                  className="inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border border-amber-200 bg-amber-50 text-amber-800 text-[12.5px] font-medium hover:bg-amber-100"
                  title="Arcs hidden by a click on their × (they still count in the percentages). Click to show them again.">
                  <Icon name="eyeOff" size={14} />{hiddenHere} hidden · show
                </button>
              )}</>}>
          <Category k="show" label="Gene view" tone="show" order={0} summary={catSummary.show} title="How the gene model and the axis are drawn, for every track">
            <Pill on={showAllTx} onChange={setShowAllTx} label="All transcripts" icon="tx" hint="every model of the gene under MANE"
              title="Show every transcript model of the gene under the MANE Select track: RefSeq models (NM_/NR_) from the UCSC API, Ensembl transcripts when the UCSC API is unreachable. Exons absent from the displayed model are amber." />
            {proteinControls}
            <Segmented value={noIntronsAsked ? 'none' : equalIntrons ? 'equal' : 'real'} onChange={setIntrons} disabled={!tx || intronsOf(tx).length === 0} label="Introns" prefix="Introns"
              title="How wide the introns are drawn, for every track. Real: the genome's scale. Equal: every intron at one width. None: the exons side by side."
              options={[
                { value: 'real', label: 'real', hint: "The genome's scale: the view for intron retention and cryptic exons" },
                { value: 'equal', label: 'equal', hint: 'Every intron at the same width, so that exons and junctions dominate the plot. Intronic signal (retention, cryptic exons) is compressed: go back to real to inspect it' },
                { value: 'none', label: 'none', hint: 'The introns removed: the exons side by side. A mark on the ruler shows each exon junction; what lies in an intron (a variant) stands at its junction' },
              ]} />
            {equalIntrons && tx && intronsOf(tx).length > 0 && (
              <Stepper label="width" unit="bp" value={intronWidth ?? defaultIntronV(tx)} onChange={v => setIntronWidth(Math.round(v))} min={10} max={20000} step={10} width={46} ariaLabel="Intron width"
                title={`Width given to every intron, in bp-equivalents (one exon base = one unit). Default ${defaultIntronV(tx)}: the median exon length of the model, kept between 80 and 300.`}
                after={intronWidth != null && <button type="button" onClick={() => setIntronWidth(null)} className="pr-1.5 text-[10.5px] text-accent-600 hover:underline" title="Back to the default width">auto</button>} />
            )}
            {/* what a bedGraph sample brings after the switches a view of annotations already shows */}
            {signalFiles.filter(isSigSample).map(f => <Pill key={f.file} on={!hiddenSignals.includes(f.file)} onChange={v => setHiddenSignals(p => (v ? p.filter(x => x !== f.file) : [...p, f.file]))}
              label={f.track.name || f.file} icon="depth" hint={`bedGraph sample · ${f.profile.label}`}
              title={`${f.file}: a bedGraph sample, ${f.profile.label} (told from its values: ${f.profile.why}). Off hides its track. Scale, graph and height: click its track's grip.`} />)}
          </Category>
          {(human || primaryKnown.length > 0 || signalFiles.length > 0) && (
            <Category k="tracks" label="Annotations" tone="tracks" order={1} width={320} summary={catSummary.tracks} title="Annotation tracks under the gene model: ClinVar, conservation, CADD, GTEx tissues, known variants, common variants">
            {human && !!ds.getClinvar && (
              <>
                <Segmented value={!showClinvar ? 'none' : clinvarVus ? 'all' : 'plp'} onChange={v => { setShowClinvar(v !== 'none'); if (v !== 'none') setClinvarVus(v === 'all'); }} label="ClinVar" prefix="ClinVar"
                  title="Track of ClinVar's pathogenic and likely pathogenic short variants (under 50 bp; UCSC's ClinVar track, via its API), drawn as in the SV browser: loss of function (nonsense, frameshift, splice donor / acceptor, start lost) above the line, in orange when predicted to escape NMD on the transcript shown (a stop within 50 nt of the last exon junction, PVS1; 51–55 nt: NMD, borderline), missense below it (triangles), the others on it; filled: pathogenic, hollow: likely pathogenic. A mark gathers the variants within 3 px (its tooltip lists them; a click opens the variant's details in the side panel, or zooms in to several). Too many for a mark each (or past 1 Mb): a histogram alone, loss of function above the line, missense below (log heights; a bin's tooltip counts it, a click zooms in). All adds the variants of uncertain significance: grey, smaller, on a shorter stem, at the same place as the pathogenic ones of their kind. Conflicting, benign and likely benign classifications are never shown."
                  options={[
                    { value: 'none', label: 'none', hint: 'No ClinVar track' },
                    { value: 'plp', label: 'LP/P', hint: 'Likely pathogenic and pathogenic short variants (under 50 bp)' },
                    { value: 'all', label: 'all', hint: 'LP/P, and the variants of uncertain significance (VUS) in grey. Conflicting and benign ones are not shown' },
                  ]} />
                <span className="w-full px-2 -mt-1 text-[11px] text-slate-500 leading-snug" data-row-hint>all: LP/P and VUS (in grey), under 50 bp</span>
              </>
            )}
            {human && !!ds.getConservation && <Pill on={showCons} onChange={setShowCons} label="phyloP 100 vert." icon="depth" hint="conservation of each base, 100 vertebrates"
              title="Track of each base's conservation: phyloP across 100 vertebrates (UCSC, via its API; views up to 100 kb). Zoomed in to the bases, each base is drawn as its letter, as tall as its conservation: conserved bases (phyloP > 0) stand above the line in their colour, accelerated ones (phyloP < 0) hang below it, faded; wider views draw a bar a pixel (the highest above, the lowest below)." />}
            {showCons && <Segmented value={consScore} onChange={v => setConsScore(v as 'phylop' | 'phastcons')} size="sm" label="Conservation score"
              title="phyloP: each base's own score (conserved above the line, accelerated below). phastCons: the probability that the base lies in a conserved element, smoothed over its neighbours."
              options={[{ value: 'phylop', label: 'phyloP', hint: 'Each base on its own' }, { value: 'phastcons', label: 'phastCons', hint: 'Probability of a conserved element' }]} />}
            {human && !!ds.getMultiz && <Pill on={showMultiz} onChange={setShowMultiz} label="Multiz 20 vert." icon="depth" hint="20 vertebrates' residues as a logo, a codon a column"
              title={`Track of the UCSC multiz 100-way vertebrate alignment, 20 of its best characterised species from the closest to human to the most distant (chimp to zebrafish; read from UCSC, views up to ${formatBp(MULTIZ_MAX_BP)}), drawn as a sequence logo: in the coding sequence of the transcript shown, a column a codon (its residues in the vertebrates, the commonest on top, as tall as the column's information), elsewhere a column a base. A highlighter behind each column, as strong as the share of vertebrates keeping the human residue.`} />}
            {human && !!ds.getCaddBases && <Pill on={showCadd} onChange={setShowCadd} label="CADD" icon="depth" hint="highest CADD 1.7 PHRED of each base"
              title="Track of CADD 1.7 PHRED scores (UCSC, via its API; views up to 50 kb): zoomed in to the bases, each base is drawn as tall as its highest-scoring substitution (its sensitivity to change: mostly relevant away from coding sequence, where the three substitutions score alike), the bar shared between the colours of the three new bases in proportion to their scores, capped at PHRED 30 (top 0.1 % of all substitutions; higher ones carry a dark tick); hover a base for its three scores. Wider views: a bar a base, or a pixel's highest." />}
            {build === 'GRCh38' && !!ds.getCcres && <Pill on={showReg} onChange={setShowReg} label="Regulatory" icon="tx" hint="ENCODE candidate regulatory elements (cCREs)"
              title="Track of ENCODE's candidate cis-regulatory elements (registry v4, UCSC, via its API; GRCh38; views up to 3 Mb): promoter-like (PLS), proximal and distal enhancer-like (pELS, dELS), CTCF-bound and other accessible elements, in ENCODE's colours, each with its maximum DNase, H3K4me3, H3K27ac and CTCF Z-scores over the biosamples ENCODE assayed. A candidate in some cell type, not necessarily active in the tissue studied." />}
            {signalFiles.filter(f => !isSigSample(f)).map(f => <Pill key={f.file} on={!hiddenSignals.includes(f.file)} onChange={v => setHiddenSignals(p => (v ? p.filter(x => x !== f.file) : [...p, f.file]))}
              label={f.track.name || f.file} icon="depth" hint={`${f.format === 'bigwig' ? 'bigWig' : 'bedGraph'} · ${f.profile.label}`}
              title={`${f.file}: ${f.profile.label}, told from its values (${f.profile.why}). Scale, graph and height: click its track's grip.`} />)}
            {human && (
            <div data-card-row className="w-full [&>span]:flex">
            <Popover width={288} open={showGtexPicker} onOpenChange={setShowGtexPicker} flush label="Add a GTEx tissue"
              title="Add a GTEx tissue as a track: median junction read counts (arcs) over all samples of the tissue, and the usage of each exon (0–1) from those junctions (GTEx v10, v8 when v10 fails; hg38)"
              buttonClass="w-full flex items-center gap-2.5 px-2 py-1.5 rounded-lg text-left hover:bg-slate-50"
              button={<>
                <span className={`w-6 h-6 rounded-md grid place-items-center shrink-0 ${gtexTracks.length ? 'bg-accent-50 text-accent-600' : 'bg-slate-100 text-slate-500'}`}><Icon name="globe" size={13} /></span>
                <span className="flex-1 min-w-0"><span className="flex items-center gap-1.5 text-[12.5px] font-semibold text-slate-900">GTEx tissues{gtexTracks.length > 0 && <span className="text-[10px] font-bold leading-4 px-1.5 rounded-full bg-accent-600 text-white">{gtexTracks.length}</span>}</span>
                  <span className="block text-[11px] text-slate-500 leading-snug" data-row-hint>{gtexTracks.length ? gtexTracks.map(g => g.gtex?.tissue.name).filter(Boolean).join(', ') : 'add a tissue as a track (junctions, exon usage)'}</span></span>
                <Icon name="chev" size={13} className="text-slate-400 -rotate-90" /></>}>
              {(() => {
                const q = gtexSearch.trim().toLowerCase();
                const all = gtexTissues || [];
                const match = (x: GtexTissue) => !q || x.name.toLowerCase().includes(q) || x.site.toLowerCase().includes(q) || x.id.toLowerCase().includes(q);
                const favs = gtexFavourites.map(id => all.find(x => x.id === id)).filter((x): x is GtexTissue => !!x && match(x));
                const rest = all.filter(x => match(x) && !gtexFavourites.includes(x.id));
                const loaded = new Set(gtexTracks.map(g => g.gtex?.tissue.id));
                const row = (x: GtexTissue) => (
                  <button key={x.id} onClick={() => addGtexTissue(x)} disabled={loaded.has(x.id)}
                    className="w-full text-left px-3 py-1.5 text-xs hover:bg-accent-50 flex items-center gap-2 text-slate-800 disabled:opacity-40">
                    <span className="inline-block w-2.5 h-2.5 rounded-full" style={{ background: x.color }} />
                    <span className="flex-1 truncate">{x.name}</span>
                    <span className="text-slate-500 text-[10px]">n={x.samples}</span>
                  </button>
                );
                return (
                  <>
                    <input type="text" value={gtexSearch} onChange={e => setGtexSearch(e.target.value)} placeholder="Search tissues…" autoFocus className="border-b border-slate-200 w-full px-3 py-2 text-xs outline-none" />
                    <div className="max-h-64 overflow-y-auto">
                      {gtexError ? <div className="px-3 py-2 text-xs text-red-600">{gtexError}</div>
                        : !gtexTissues ? <div className="px-3 py-2 text-xs text-slate-500">loading GTEx tissues…</div>
                        : <>
                          {favs.length > 0 && <div className="px-3 pt-1.5 text-[10px] uppercase tracking-wide text-slate-500">Favourites</div>}
                          {favs.map(row)}
                          {rest.length > 0 && <div className="px-3 pt-1.5 text-[10px] uppercase tracking-wide text-slate-500">All tissues</div>}
                          {rest.map(row)}
                          {favs.length + rest.length === 0 && <div className="px-3 py-2 text-xs text-slate-500">No tissue matches</div>}
                        </>}
                    </div>
                  </>
                );
              })()}
            </Popover>
            </div>
            )}
            {primaryKnown.length > 0 && (
              <>
                <Pill on={showKnown} onChange={setShowKnown} label="Known variants" icon="marker" hint="the sample's variants, guide lines through the tracks"
                  title="Variants previously identified in the primary sample (clinical indication, diagnostic conclusion, chromosome-map CNVs / SVs): a panel under the transcript, guide lines through every track, and small marks on the other samples' tracks for their own variants (those not already in the panel)." />
                {showKnown && (
                  <Select value="" onChange={id => { const v = primaryKnown.find(k => k.id === id); if (v) jumpToVariant(v); }} ariaLabel="Go to a known variant"
                    title="Centre the view on one of the known variants; a variant on another chromosome opens the gene at its position (the window alone, in genomic orientation, when no gene is there)">
                    <option value="">go to…</option>
                    {primaryKnownHere.map(v => <option key={v.id} value={v.id}>{v.label} · {KNOWN_VARIANT_KIND_NAMES[v.kind]} · {(v.start + 1).toLocaleString('en-US')}</option>)}
                    {primaryKnown.filter(v => !primaryKnownHere.includes(v) && v.chrom).map(v => <option key={v.id} value={v.id}>{v.label} · {v.chrom} · {(v.start + 1).toLocaleString('en-US')} (opens the gene there)</option>)}
                  </Select>
                )}
              </>
            )}
            {human && <Pill on={showSnps} onChange={setShowSnps} label="dbSNP" icon="snp" hint="common variants (dbSNP 155), by allele frequency"
              title="Track of common human variants under the transcript (dbSNP 155 common via the UCSC API, Ensembl variation as fallback): lollipop height follows the highest allele frequency across frequency projects, SNVs blue, indels amber. Variant sites called from the reads that match a common SNP get a blue ring." />}
            {showSnps && (
              <Segmented size="sm" prefix="AF ≥" label="SNP allele frequency" value={String(snpMinAf)} onChange={v => setSnpMinAf(parseFloat(v))}
                title="Minimum allele frequency of a common variant to be shown (the highest over the frequency projects: gnomAD, 1000 Genomes, TOPMed…)"
                options={[
                  { value: '0.001', label: '0.1 %', hint: 'Variants with an allele frequency of 0.1 % or more somewhere: the densest track' },
                  { value: '0.01', label: '1 %', hint: 'Polymorphisms in the usual sense (1 % or more)' },
                  { value: '0.05', label: '5 %', hint: 'Common variants only (5 % or more)' },
                ]} />
            )}
            </Category>
          )}
          {vcfFiles.length > 0 && (
            <Category k="vcf" label="VCF" tone="variants" order={2} width={340} summary={catSummary.vcf} title="The variant tracks (the VCF files' samples, ClinVar): where they are drawn; the VCF tracks' consequences and filters">
              {<>
              <Popover width={300} label="Consequences" title="Consequence classes drawn in the VCF tracks (on the transcript shown: from the file's VEP / SnpEff annotation when it has one, else computed)"
                button={<span className="inline-flex items-center gap-1.5">Consequences <span className="text-[11px] text-slate-500">{CONS_CATS.length - vcfOff.length}/{CONS_CATS.length}</span></span>}>
                <div className="flex flex-col gap-0.5" data-vcf-filters>
                  {CONS_CATS.map(c => {
                    const on = !vcfOff.includes(c.k);
                    return (
                      <button type="button" key={c.k} onClick={() => setVcfOff(p => (on ? [...p, c.k] : p.filter(x => x !== c.k)))} aria-pressed={on} title={c.hint}
                        className={`flex items-center gap-2 px-2 py-1.5 rounded-md text-left text-[12.5px] hover:bg-slate-50 ${on ? 'text-slate-800' : 'text-slate-400'}`}>
                        <span className="w-3 h-3 rounded-full box-border" style={{ background: on ? c.color : '#fff', border: `2px solid ${c.color}` }} />
                        <span className="flex-1">{c.label}</span>
                        <span className="text-[11px] tabular-nums text-slate-500">{vcfCounts[c.k] ?? 0}</span>
                      </button>
                    );
                  })}
                  <div className="flex gap-2 px-2 pt-1.5 text-[11.5px]">
                    <button type="button" className="underline text-accent-700" onClick={() => setVcfOff([])}>all</button>
                    <button type="button" className="underline text-accent-700" onClick={() => setVcfOff(['synonymous', 'utr', 'intron', 'other'])} title="Only what changes the protein or splicing">protein-changing and splice</button>
                  </div>
                </div>
              </Popover>
              {vcfFiles.some(f => f.samples.length > 0) && (
                <Stepper label="min VAF" unit="%" value={vcfMinVaf} onChange={v => setVcfMinVaf(Math.max(0, Math.min(100, Math.round(v))))} min={0} max={100} step={5} ariaLabel="VCF min VAF"
                  title="Sample tracks: an allele is drawn when it is carried by at least this fraction of the sample's reads (its AD count over the sum of AD, else its AF / VAF field; a call without them is kept). 0: all." />
              )}
              {(() => {
                const stop = Math.max(0, VCF_AF_STOPS.indexOf(vcfMaxAf));
                const known = [...vcfItems.values()].some(l => l.some(it => freqOfItem(it) != null));
                return (
                  <label className={`inline-flex items-center gap-1.5 text-[11.5px] ${known ? 'text-slate-600' : 'text-slate-400'}`} data-vcf-af
                    title={`Population frequency: an allele is drawn when its highest gnomAD frequency in the file (exomes, genomes, popmax: VEP's gnomADe_AF / gnomADg_AF / MAX_AF, or the INFO keys) is at most this; an allele without one (absent from gnomAD) is kept.${known ? '' : ' The alleles in view carry no gnomAD frequency: nothing is filtered (annotate the VCF with VEP --af_gnomade --af_gnomadg, or bcftools annotate).'}`}>
                    gnomAD AF
                    <input type="range" min={0} max={VCF_AF_STOPS.length - 1} step={1} value={stop} list="sv-vcf-af-stops" aria-label="gnomAD AF at most"
                      onChange={e => setVcfMaxAf(VCF_AF_STOPS[Number(e.target.value)])} className="w-[84px] accent-violet-600" />
                    <datalist id="sv-vcf-af-stops">{VCF_AF_STOPS.map((_, i) => <option key={i} value={i} />)}</datalist>
                    <span className="tabular-nums w-[46px] font-medium text-slate-700">{vcfMaxAf == null ? 'all' : `≤ ${vcfMaxAf * 100}%`}</span>
                  </label>
                );
              })()}
              {(() => {
                // CADD PHRED: the file's, else CADD 1.7's from UCSC (cadd.ts); alleles without a score kept
                const known = [...vcfItems.values()].some(l => l.some(it => caddOfItem(it) != null));
                return (
                  <label className={`inline-flex items-center gap-1.5 text-[11.5px] ${known ? 'text-slate-600' : 'text-slate-400'}`} data-vcf-cadd
                    title={`CADD PHRED (Kircher 2014, Schubach 2024): an allele is drawn when its CADD score is at least this. The file's score when it has one (VEP's CADD_PHRED, an INFO key CADD); else CADD 1.7's${caddAllowed ? ', read from the UCSC Genome Browser\'s CADD 1.7 tracks (the same scores as CADD\'s; only the windows\' coordinates are sent)' : ' (human builds only)'}. An allele without a score (an indel CADD did not pre-score, a symbolic allele) is kept. Usual cut-offs: 10 (top 10 % of possible substitutions), 20 (top 1 %), 30 (top 0.1 %).`}>
                    CADD ≥
                    <select value={vcfMinCadd ?? ''} onChange={e => setVcfMinCadd(e.target.value === '' ? null : Number(e.target.value))} aria-label="CADD PHRED at least"
                      className="border border-slate-200 rounded px-1 py-0.5 bg-white text-[11.5px] font-medium text-slate-700">
                      <option value="">all</option>
                      {[10, 15, 20, 25, 30].map(v => <option key={v} value={v}>{v}</option>)}
                    </select>
                  </label>
                );
              })()}
              {vcfFiles.some(f => ds.isVariantDb?.(f.file)) && (
                <label className="inline-flex items-center gap-1.5 text-[11.5px] text-slate-600" data-vdb-filter title="The variant database's track: its variants whose latest class is at least this (1 benign, 2 likely benign, 3 uncertain significance, 4 likely pathogenic, 5 pathogenic)">
                  class ≥
                  <select value={vcfMinDbClass} onChange={e => setVcfMinDbClass(Number(e.target.value))} aria-label="Variant database class at least"
                    className="border border-slate-200 rounded px-1 py-0.5 bg-white text-[11.5px] font-medium text-slate-700">
                    <option value={0}>all</option>
                    {[1, 2, 3, 4, 5].map(v => <option key={v} value={v}>{v} · {VDB_CLASS[v].name}</option>)}
                  </select>
                </label>
              )}
              {vcfFiles.some(f => ds.isVariantDb?.(f.file)) && (
                <Pill size="sm" on={vcfDbPatients} onChange={setVcfDbPatients} label="With patients" icon="filter"
                  title="The variant database's track: only its variants seen in a patient (a variant_patient row); the number on a disc's corner counts them" />
              )}
              {gnomadAllowed && (
                <Pill size="sm" on={vcfGnomadApi} onChange={setVcfGnomadApi} label={gnomadStatus && !gnomadStatus.error ? `gnomAD ${gnomadStatus.total ? `${gnomadStatus.done}/${gnomadStatus.total}` : '…'}` : 'gnomAD API'} icon="globe"
                  title={`Frequencies from the gnomAD API (${build === 'GRCh38' ? 'gnomAD v4.1: exomes and genomes joint' : 'gnomAD v2.1.1, the last release on GRCh37: exomes and genomes together'}) for the alleles in view whose file gives none: they are shown in the panel and used by the gnomAD AF filter. Only the coordinates of the stretches around the alleles are sent (at most 15 kb each, a few requests a minute: the API's limit), never the alleles or genotypes.${gnomadStatus?.error ? `\n\nLast attempt: ${gnomadStatus.error}` : ''}`} />
              )}
              {gnomadStatus?.error && vcfGnomadApi && <span className="text-[11px] text-red-700" title={gnomadStatus.error}>gnomAD: not reached</span>}
              </>}
            </Category>
          )}
          {anyRna && alignView && (
            <Category k="rna" label="RNA" tone="arcs" order={3} width={330} summary={catSummary.rna} title="The RNA-seq tracks: their reads, strands and variant sites, and the junction arcs (what their labels say, and which are drawn)">
              <Pill on={readsOf.rna.on} onChange={on => setReads('rna', { on })} label="Reads" icon="reads" hint="alignments under the coverage, IGV-style"
                title={`Show the alignments of the first RNA sample (or of the one picked in the reads strip, or of all) in a track below its coverage, IGV-style: base mismatches against the reference genome, insertions, deletions and splice gaps. Loads when the window is below ${formatBp(readsWindow)} (the reads window, set in the reads strip).`} />
            {(() => {
              const shownRna = tracks.filter(t => t.sampleId > 0 && !isDnaSample(t.sampleId));
              const name = (sid: number) => tracks.find(t => t.sampleId === sid)?.sampleName ?? `#${sid}`;
              const per = shownRna.map(t => `${name(t.sampleId)}: ${sampleStrands?.[t.sampleId] ?? 'orientation not known yet'}`).join('; ');
              const none = !shownRna.some(t => sampleStrands?.[t.sampleId] === 'reverse' || sampleStrands?.[t.sampleId] === 'forward');
              return (
                <Pill on={showStrands} onChange={setShowStrands} label="Strands" icon="strands" hint="the gene's strand above, the other mirrored"
                  title={`Split each stranded RNA sample by transcript strand: the reads of ${tx?.geneName ?? 'the gene'}'s strand above the baseline (coverage, arcs, usage, variant sites), the opposite strand mirrored under it on the same scale with its own arcs, and its reads tinted violet and grouped after the others. `
                    + `The strand of a read comes from the library's orientation: reverse (dUTP: read 2 on the transcript's strand, read 1 opposite) or forward (read 1 or the single read on it), detected from the spliced reads of the gene's introns or set on the sample chip. An unstranded sample stays whole.\n${per}${none ? '\nNo shown sample is known to be stranded yet.' : ''}`} />
              );
            })()}
            {!!ds.getVariantSites && (
              <>
                <Pill on={rnaVariants} onChange={setRnaVariants} label="Variants in reads" icon="star" hint="sites called from the alignments, not from a VCF"
                  title={`RNA tracks: the variant sites of the window, from a scan of every read (in the background, for views up to ${formatBp(VARIANTS_MAX_VIEW_BP)}; it follows the window), with the reads track open or not. Each site is a star above the track and an allele bar on the coverage (the alternate allele in its base colour over the reference share). Click one for its summary: supporting and reference reads by strand, allele fraction and allelic balance, qualities.`} />
                {rnaVariants && !readsOf.rna.on && (
                  <Stepper label="min VAF" unit="%" value={minVafPct.rna} onChange={v => setMinVaf('rna', v)} min={1} max={100} ariaLabel="Min VAF"
                    title="Minimum alternate-allele fraction for a variant site to be shown (a star and an allele bar on an RNA track). Sites also need at least 3 alternate reads." />
                )}
              </>
            )}
              <CardHead>Splice junctions</CardHead>
              <Segmented value={showUsage ? 'usage' : 'reads'} onChange={setArcLabel} disabled={viewMode === 'groups'} label="Arc labels" prefix="arc label"
                title={viewMode === 'groups' ? 'The Groups view always shows % usage.' : 'What the arc pills show.'}
                options={[
                  { value: 'reads', label: 'reads', hint: 'Spliced reads of each junction' },
                  { value: 'usage', label: '% usage', hint: 'Each arc labelled with its share of the reads competing at its intron, so the labels of one intron add up to 100 %: canonical C, alternative site n, pseudo-exon (A + B) / 2 on both arcs, exon skipping S, intron retention (R5 + R3) / 2 shown as IR pills on the baseline. A skipping arc shows 2·S over the totals of the two introns it spans (the rMATS value when nothing else competes). Tooltips also give each event against the canonical junction alone.' },
                ]} />
              {showUsage
                ? <Stepper label="hide below" unit="%" value={minUsagePct} onChange={setMinUsagePct} min={0} max={100} step={0.5} ariaLabel="Min %"
                    title="Hide events whose usage is below this percentage (junctions without a usage value, touching no annotated splice site, follow Min reads instead). Hidden events still count in the denominators." />
                : <Stepper label="hide below" unit="reads" value={minJunctionCount} onChange={v => setMinJunctionCount(Math.max(1, Math.round(v)))} min={1} ariaLabel="Min reads"
                  title="Hide junctions supported by fewer spliced reads" />}
              <Pill on={includeRetention} onChange={setIncludeRetention} label="Intron retention (IR)" disabled={!showUsage}
                hint={showUsage ? 'counted in the percentages, as IR pills' : 'with % usage only: choose it as the arc label'}
                    title="Count intron retention in the usage percentages: IR pills on the intron baselines, (R5 + R3) / (R5 + R3 + 2·C) from the reads running unspliced through both boundaries, and retention in the canonical arc's denominator. Off: junction-only percentages, no IR pill." />
            </Category>
          )}
          {anyDna && (() => {
            const first = displayTracks.find(isDnaTrack);
            const deep = displayTracks.filter(tr => isDnaTrack(tr) && (svDepth.get(tr.sampleId) ?? 0) > SV_DEEP_X);
            const autoNote = `Default ${MIN_READS_DEFAULT} reads, ${SV_DEEP_MIN_READS} on a track whose median depth over the covered coding exons is above ${SV_DEEP_X}× (measured once per gene)` +
              (deep.length ? `: ${deep.map(tr => `${tr.sampleName} ${Math.round(svDepth.get(tr.sampleId)!)}×`).join(', ')}.` : '; no track is that deep here.');
            return (
              <Category k="dna" label="DNA" tone="layers" order={4} width={480} summary={catSummary.dna} title="The DNA tracks: the layers drawn under each, in this order: C coverage, V variants, M methylation, R reads. Each applies to every DNA sample; off, nothing is read for it and what it held is released (the coverage is kept, only hidden). Then the structural hints over the coverage.">
                {/* the layers under each DNA track, in the order they are drawn: C coverage, V variants, M methylation, R reads */}
                <span role="group" aria-label="Layers" className="inline-flex items-center gap-0.5 rounded-[7px] bg-slate-50 border border-slate-200 p-[3px]">
                  {([
                    { key: 'C', name: 'Coverage', on: showCoverage, set: setShowCoverage, color: LAYER_COLORS.C, title: 'DNA tracks: the coverage histogram (and the structural arcs over it). On by default; off, a DNA track keeps its label band and the layers under it. RNA tracks always show their coverage (the sashimi plot is drawn on it).' },
                    { key: 'V', name: 'Variants in reads', on: coverageVariants, set: setCoverageVariants, color: LAYER_COLORS.V, title: `DNA tracks: a variants track under each coverage, from a scan of every read of the window (in the background, for views up to ${formatBp(VARIANTS_MAX_VIEW_BP)}; it follows the window). Each site is a bar as high as its alternate-allele fraction, with four quality cells under it: base quality (SNV) or homopolymer (indel), mapping quality, strand and read-position bias, green / amber / red. Hover a site for its values, click it for the distributions from the reads.` },
                    ...(ds.getMethylation ? [{ key: 'M', name: 'Methylation', on: showMethyl, set: setShowMethyl, color: LAYER_COLORS.M, title: `Long-read DNA tracks (ONT, PacBio): CpG methylation from the base-modification tags (MM / ML) of the reads, at the CpG sites of the reference only. A panel under the coverage shows the 5mC fraction per haplotype (HP tags) with their difference and the allele-specific stretches; with the reads track open on ≤ ${formatBp(METHYL_READS_MAX_BP)}, each read's CpGs are coloured too. Counted in the background for views up to ${formatBp(METHYL_MAX_VIEW_BP)}; needs the reference sequence.` }] : []),
                    { key: 'R', name: 'Reads', on: readsOf.dna.on, set: on => setReads('dna', { on }), color: LAYER_COLORS.R, title: `Show the alignments of the first DNA sample (or of the one picked in the reads strip, or of all) in a track below its coverage, IGV-style: base mismatches against the reference genome, insertions, deletions and splice gaps. Loads when the window is below ${formatBp(readsWindow)} (the reads window, set in the reads strip).` },
                  ] as { key: string; name: string; on: boolean; set: (v: boolean) => void; color: string; title: string }[]).map(l => (
                    <button key={l.key} type="button" data-layer={l.key} aria-pressed={l.on} aria-label={`${l.name} layer`} title={`${l.name} (${l.on ? 'on' : 'off'}): ${l.title}`}
                      onClick={() => l.set(!l.on)}
                      className="inline-flex items-center gap-1.5 h-[26px] px-2 rounded-[4px] text-[12px] font-medium whitespace-nowrap transition-all"
                      style={l.on ? { background: '#fff', color: '#0f172a', boxShadow: '0 1px 2px rgba(15,23,42,.12), 0 0 0 1px rgba(15,23,42,.04)' } : { color: '#64748b' }}>
                      <span className="w-[18px] h-[18px] rounded-[5px] grid place-items-center text-[10.5px] font-bold"
                        style={l.on ? { background: l.color, color: '#fff' } : { border: `1.5px solid ${l.color}`, color: l.color }}>{l.key}</span>
                      {l.name}
                    </button>
                  ))}
                </span>
                {!!ds.getMethylation && showMethyl && (
                  <Pill on={methylIslands} onChange={setMethylIslands} label="CpG islands only"
                    title="Methylation panel restricted to the CpG islands of the reference (≥ 200 bp, GC ≥ 50 %, observed/expected CpG ≥ 0.6; Gardiner-Garden & Frommer 1987): only their CpGs are counted in the ribbon, the haplotype difference, the allele-specific stretches and the figures of the header; the rest of the panel stays empty. (With several samples, the mean difference of each island with the primary sample is shown in either mode.)" />
                )}
                {!readsOf.dna.on && coverageVariants && (
                  <Stepper label="min VAF" unit="%" value={minVafPct.dna} onChange={v => setMinVaf('dna', v)} min={1} max={100} ariaLabel="Min VAF"
                    title="Minimum alternate-allele fraction for a variant site to be shown (bar in the variants track of a DNA sample). Sites also need at least 3 alternate reads (every alternate base counts, whatever its quality; the BQ cell tells the share under 20). On a DNA track without a reads track the sites come from the variants chip next to the sample name." />
                )}
                <CardHead>Structural variants</CardHead>
                <Stepper label="hide below" unit="reads" value={first ? svMinReads(first.sampleId) : dnaMinReads.n} onChange={v => setDnaMinReads({ n: Math.max(1, Math.round(v)), set: true })} min={1} ariaLabel="Min supporting reads"
                  title={`The number of reads a structural hint (deletion inside reads, split reads, soft-clip cluster, discordant pairs) needs to be drawn. ${autoNote} A number typed here applies to every DNA track; the junction arcs of the RNA tracks have their own.`}
                  after={!dnaMinReads.set
                    ? <span className="pr-1.5 text-[10.5px] text-slate-400" title={autoNote}>{deep.length ? `auto, >${SV_DEEP_X}×` : 'auto'}</span>
                    : <button type="button" className="pr-1.5 text-[10.5px] text-accent-600 hover:underline" title={`Back to the default: ${autoNote}`}
                        onClick={() => setDnaMinReads({ n: MIN_READS_DEFAULT, set: false })}>auto</button>} />
                <Pill on={showClipMarks} onChange={v => setShowClipMarks(v)} label="Breakpoint marks" size="sm" hint="soft clips, inserted parts, mates on other chromosomes"
                  title="Marks on the coverage baseline: soft-clip clusters (⇥ n: reads clipped by 20 bases or more at one place, a breakpoint candidate), insertions between two parts of a read (ins 1 kb n) and mates or split alignments on another chromosome (→ chr n). Off by default: they crowd the track; the arcs and the reads keep the evidence." />
              </Category>
            );
          })()}
          {alignView && (
          <Category k="depth" label="Coverage scale" tone="depth" order={5} width={340} summary={catSummary.depth} title="Coverage scale. % of maximum: each sample drawn as a percentage of its own maximum in view, axis 0–100 %, so profiles are comparable whatever their depth, but not the depths themselves. Own scale: each sample's depth in reads, up to its own maximum. Same scale: one depth axis for all samples, heights comparable.">
            <Segmented value={depthAxis} onChange={setDepthAxis} size="sm" label="Depth axis"
              title="Coverage scale. % of maximum: each sample drawn as a percentage of its own maximum in view, axis 0–100 %, so profiles are comparable whatever their depth, but not the depths themselves. Own scale: each sample's depth in reads, up to its own maximum. Same scale: one depth axis for all samples, heights comparable."
              options={[
                { value: 'relative', label: '% of maximum', hint: 'Each sample as a percentage of its own maximum in view: shapes comparable, not depths' },
                { value: 'own', label: 'own scale', hint: "Each sample's depth in reads, on its own axis" },
                { value: 'shared', label: 'same scale', hint: 'One depth axis for all samples: heights comparable' },
              ]} />
            <Stepper label="height" unit="px" value={coverageH} onChange={setCoverageByHand} min={COVERAGE_H_MIN} max={COVERAGE_H_MAX} step={30} width={38} ariaLabel="Coverage height"
              title={`Height of each track's coverage area (${COVERAGE_H_MIN}–${COVERAGE_H_MAX} px, ${COVERAGE_H_DEFAULT} by default): taller when the SV arcs take much of the track. Dragging a coverage's lower edge does the same.${coverageAuto ? ' Set by Autoscale now: a height set here turns it off.' : ''}`}
              after={!coverageAuto && coverageH !== COVERAGE_H_DEFAULT ? <button type="button" className="pr-1.5 text-[10.5px] text-accent-600 hover:underline" title={`Back to ${COVERAGE_H_DEFAULT} px`} onClick={() => setCoverageByHand(COVERAGE_H_DEFAULT)}>reset</button> : undefined} />
            <Pill on={coverageAuto} onChange={toggleCoverageAuto} label="Autoscale" size="sm" hint="the height that fits the tracks in the window"
              title={`Autoscale: the coverage height follows the window, so that the sample tracks (arcs, coverage and their strips) fit in it with a margin (a tenth of the window), never taller than the default ${COVERAGE_H_DEFAULT} px; the gene model and the other annotations stay above them, the reads tracks below. It follows the window's size, the samples shown and the arcs in view, a moment after the view stops moving. When the tracks do not fit over ${COVERAGE_H_MIN} px, each sample's name goes inside its track (its reads and make-primary chips are then left out: untick Autoscale to get them back), then the arcs are lowered with the coverage. Changing the height by hand turns it off; unticking it brings back the height from before (${coverageAuto ? manualCoverageH.current : coverageH} px).`} />
          </Category>
          )}
          {alignView && <>
          <Category k="filters" label="Read filters" tone="filters" order={6} width={340} summary={catSummary.filters} title="Which alignments are counted, in coverage, arcs and the reads track">
            <div className="px-2.5 py-2">
              <span className="block text-[12.5px] font-semibold text-slate-900" data-row-hint>Minimum MAPQ</span>
              <span className="block text-[11.5px] text-slate-500 leading-snug mt-px mb-1.5" data-row-hint>Alignments placed with a lower mapping quality are left out. ≥ 10 keeps the unique reads of STAR and HISAT2; bwa and minimap2 score 0–60.</span>
              <Segmented size="sm" prefix="MAPQ ≥" label="Minimum MAPQ" value={String(mapqThreshold(minMapq))} onChange={v => setMinMapq(Number(v))}
                title="Minimum mapping quality (MAPQ) of the alignments counted in coverage, junction arcs, variant sites and the reads track. The scale is the aligner's: STAR gives 255 to unique reads and 3, 1, 0 to reads placed at 2, 3–4, 5 or more loci; HISAT2 gives 60 and 1 or 0; bwa and minimap2 estimate it from 0 to 60 (0: an equally good placement elsewhere). Coverage and arcs are recounted from the window already read; the reads track is read again."
                options={[
                  { value: '0', label: 'all', hint: 'Every alignment, whatever its MAPQ' },
                  { value: '1', label: '1', hint: 'Leaves out MAPQ 0: reads placed at random among equally good hits (STAR: 5 or more loci)' },
                  { value: '10', label: '10', hint: 'Unique reads for STAR (255) and HISAT2 (60): their multi-mapped reads score 3 or less' },
                  { value: '20', label: '20', hint: 'bwa / minimap2: about 1 placement in 100 wrong or less' },
                  { value: '30', label: '30', hint: 'bwa / minimap2: about 1 placement in 1,000 wrong or less' },
                ]} />
            </div>
            <SwitchRow on={showSecondary} onChange={setShowSecondary} label="Secondary alignments"
              hint="The other placements of multi-mapped reads (flag 0x100), as IGV shows them. Most aligners give them a low MAPQ, so a threshold above leaves many out. The window is read again."
              title={`Count the secondary alignments too (flag 0x100: the other placements of a multi-mapped read, NH ≥ 2), in coverage, junction arcs, variant sites and the reads track, as IGV does by default. A variant in a paralogue or a pseudogene can then show at both copies. Off: primary and supplementary records only. The minimum MAPQ above applies to them as to the others: STAR gives them the read's multi-mapping MAPQ (3, 1 or 0), minimap2 and bwa 0, so any threshold of 1 or more leaves most out. Reads placed with MAPQ under ${LOW_MAPQ} are drawn hollow either way. The window is read again.`} />
            <div className="px-2.5 py-2 border-t border-slate-100">
              <span className="block text-[12.5px] font-semibold text-slate-900" data-row-hint>Minimum read length</span>
              <span className="block text-[11.5px] text-slate-500 leading-snug mt-px mb-1.5" data-row-hint>Only the reads at least this long, as sequenced (aligned, inserted and clipped bases), in coverage, junction and structural arcs, variant sites and the reads track. Empty: every read. The window is read again.</span>
              <MinLengthField value={minReadLength} onChange={setMinReadLength} />
            </div>
            <div className="flex items-center gap-2 mx-2.5 mt-1 pt-2 pb-1 border-t border-slate-100 text-[11.5px] text-slate-500" data-row-hint>
              <span className="w-[22px] h-[9px] rounded-sm border border-slate-400 bg-white shrink-0" aria-hidden="true" />
              <span className="flex-1">Reads placed with MAPQ under {LOW_MAPQ} are drawn hollow</span>
            </div>
          </Category>
          </>}
        </CategoryBar></div>

        {/* The reads strip: every option of the reads track, shown with it */}
        {showReads && (
          <div className="mx-4 mb-3 flex flex-wrap items-center gap-x-2 gap-y-2 rounded-xl border border-accent-100 bg-accent-50/60 px-3 py-2" role="group" aria-label="Reads track options">
            <span className="inline-flex items-center gap-1.5 pr-1 text-[12.5px] font-semibold text-accent-700"><Icon name="reads" size={15} />Reads</span>
            {readsKinds.map(kind => {
              // whose reads: a button a kind, its samples shown in their track colours, and all of them
              const list = tracks.filter(tr => kindOf(tr.sampleId) === kind), name = kind.toUpperCase();
              return list.length > 1 && (
                <PickButton key={kind} prefix={`${name} reads of`} label={`${name} reads of`} value={readsOf[kind].all ? 'all' : String(readsPick[kind] ?? '')}
                  onChange={v => setReads(kind, v === 'all' ? { all: true } : { all: false, sample: parseInt(v) })}
                  title={`Whose reads the ${name} reads track shows: one sample, in its track colour, or all of them`}
                  options={[
                    ...list.map(tr => ({ value: String(tr.sampleId), label: tr.sampleName, dot: colorOfSample(tr.sampleId) })),
                    { value: 'all', label: `all ${list.length} ${name} samples`, dot: list.map(tr => colorOfSample(tr.sampleId)), divider: true, hint: 'One reads track under each coverage track (each sample is decoded separately, so it takes longer)' },
                  ]} />
              );
            })}
            <PickButton prefix="window ≤" label="Reads window" value={String(readsWindow)} onChange={v => setReadsWindow(readsWindowOf(Number(v)))} width={300}
              title={`Reads window: the widest view whose reads are loaded (IGV's visibility window). Wider views read more of the file each time the view moves, and the track still draws at most ${READS_MAX.toLocaleString('en-US')} reads, sampled over the window: sparser the wider it is.`}
              options={READS_WINDOW_CHOICES_BP.map((bp, i) => ({ value: String(bp), label: formatBp(bp),
                hint: i === 0 ? 'the default, as IGV: reads drawn densely' : bp >= 1_000_000 ? 'a large structural variant, long reads: sparser, each move reads more of the file' : 'wider views, reads sampled sparser' }))} />
            <Segmented value={collapseReads ? 'collapsed' : 'raw'} onChange={v => setCollapseReads(v === 'collapsed')} size="sm" label="Raw or collapsed reads"
              title={`Raw: every read on its own row. Collapsed: the reads of the window folded into haplotypes. Haplotypes 2: the consensus of each of the two haplotypes (one row each per phase set), from the file's haplotags (HP, PS) when the reads carry them, else from the in-page read-based phasing (the heterozygous sites, ★ 25–75 % alternate allele, linked by the reads and their mates into phase blocks). Haplotypes any: consensus groups, one row per local haplotype × splice pattern with its number of supporting reads (groups below "Min reads" fold into a minor bucket). Variable sites need at least 3 alternate reads and the Min VAF fraction of the depth. Sites never co-covered by a fragment stay apart (no invented phase).`}
              options={[
                { value: 'raw', label: 'Raw', hint: 'Every read on its own row' },
                { value: 'collapsed', label: 'Collapsed', hint: 'The reads folded into haplotypes or consensus groups' },
              ]} />
            {!collapseReads && (
              <Segmented size="sm" prefix="group" label="Group" value={readsGroup} onChange={v => setReadsGroup(v)}
                title={`Group the reads by haplotype, mates and the parts of a split read kept together. Phased here: the collapsed mode's read-based phasing (two haplotypes per phase block, from the heterozygous sites the reads and their mates share), run on up to ${READS_PHASE_CAP.toLocaleString('en-US')} reads of the window; reads covering no phased site last.${anyHaplotagged ? ' HP tags: the haplotag a phasing tool wrote on them (HP 1, HP 2, …; untagged last), like IGV\'s Group alignments by tag HP.' : ''}`}
                options={[
                  { value: 'none' as const, label: 'none', hint: 'Reads packed by position only' },
                  { value: 'phase' as const, label: 'phased here', hint: 'By haplotype, from the read-based phasing of the window' },
                  ...(anyHaplotagged || readsGroup === 'hp' ? [{ value: 'hp' as const, label: 'HP tags', hint: 'By the haplotag a phasing tool wrote on the reads' }] : []),
                ]} />
            )}
            {!collapseReads && (
              <Segmented size="sm" prefix="colour" label="Colour the reads by" value={readsColor} onChange={setReadsColor}
                title="Colour the reads by strand, as IGV's Color alignments by: forward pink, reverse lavender. Strand: each read's own alignment strand (strand bias, the mates of a proper pair in the two colours). 1st-of-pair: the strand of read 1 of its pair, both mates alike, the fragment's orientation (on a stranded RNA library, the transcript's strand up to the library's rule). Discordant pairs and, with Strands, the opposite strand's reads keep their own colours."
                options={[
                  { value: 'none' as const, label: 'none', hint: 'Grey reads' },
                  { value: 'strand' as const, label: 'strand', hint: "Each read's alignment strand: forward pink, reverse lavender" },
                  { value: 'first' as const, label: '1st-of-pair', hint: 'The strand of read 1 of the pair, both mates alike (single reads: their own strand)' },
                ]} />
            )}
            {collapseReads && (
              <Segmented size="sm" prefix="haplotypes" label="Haplotypes" value={String(haplotypes)} onChange={v => setHaplotypes(v === 'any' ? 'any' : 2)}
                title="2: two haplotypes per phase block, assembled from the variant alleles seen together in the same reads and mates (at least 2 linking fragments, at most 20 % disagreeing). Any: consensus groups, as many as the reads support (haplotype × splice pattern)."
                options={[
                  { value: '2', label: '2 phased', hint: 'Two haplotypes per phase block' },
                  { value: 'any', label: 'any', hint: 'Consensus groups, as many as the reads support (haplotype × splice pattern)' },
                ]} />
            )}
            {collapseReads && haplotypes === 2 && (anyHaplotagged || phaseSource === 'reads') && (
              <Segmented size="sm" prefix="phase" label="Phase" value={phaseSource} onChange={v => setPhaseSource(v)}
                title="Where the two haplotypes come from. File tags: the HP (haplotype) and PS (phase set) tags a phasing tool wrote on the reads (WhatsHap or LongPhase haplotag, PacBio HiPhase, DRAGEN), phased from the whole genome's variants; used whenever the window has tagged reads. Reads: the in-page phasing of the window's own reads (blocks break where no read links two heterozygous sites)."
                options={[
                  { value: 'auto' as const, label: 'HP tags', hint: "The file's haplotags (HP, PS), phased from the whole genome" },
                  { value: 'reads' as const, label: 'reads', hint: "The in-page phasing of the window's own reads" },
                ]} />
            )}
            <Sep />
            {anyPairs && (
              <Pill size="sm" on={showPairs} onChange={setShowPairs} label="Pairs" icon="pair"
                title="Draw read pairs: the two mates of a pair share one row and are joined by a line; reads of a discordant pair are coloured by what the pair says, as IGV colours them: on genomic DNA, green when the mates face away from each other (← →, the junction of a tandem duplication), red when they face each other far apart (→ ←, more than 5 times the median insert: a deletion), blue when both are on one strand (an inversion); amber when the mate is on another chromosome or the pair is not proper. Off: every read on its own row." />
            )}
            {!collapseReads && anyClips && (
              <Pill size="sm" on={showClipped} onChange={setShowClipped} label="Clipped" icon="scissors"
                title="Draw the clipped bases beyond the ends of the reads: soft-clipped bases as letters (or base-coloured bars) dimmed where they match the reference, so a real breakpoint sequence stands out from a run of errors; the parts of a split read (SA tag) on one row joined by a dashed line, with the hard clips of each part as dashed stubs (their bases sit in the read's primary record: click the read to fetch them); a hard clip whose other part is outside the window is only in the tooltip. Off: the alignment only." />
            )}
            {!collapseReads && anyInserts && (
              <Pill size="sm" on={showInserted} onChange={setShowInserted} label="Inserted" icon="insert"
                title="Write the inserted bases inside the insertion marks when the zoom leaves room (they are always in the tooltip and in the read panel)." />
            )}
            <Pill size="sm" on={consensusMode} onChange={setConsensusMode} label="Consensus" icon="consensus"
              title="Draw mismatches and indels only where a variant site is called (at least 3 reads and Min VAF), so sequencing errors do not paint every read: RNA-seq, genomic DNA and long reads (ONT, PacBio) alike. A rarer change (an RNA-editing site edited in a few reads, a subclonal variant) then shows only with Min VAF lowered, or with Consensus off. Off: every mismatch and indel of every read." />
            <span className="flex flex-wrap items-center gap-2 ml-auto">
              {readsKinds.map(kind => <Stepper key={kind} label={anyRna && anyDna ? `${kind.toUpperCase()} min VAF` : 'min VAF'} unit="%" value={minVafPct[kind]} onChange={v => setMinVaf(kind, v)} min={1} max={100} ariaLabel={`Min VAF, ${kind.toUpperCase()}`}
                title="Minimum alternate-allele fraction for a variant site to be shown (★ in the reads, bar in the variants track of a DNA sample) and used to collapse reads. Sites also need at least 3 alternate reads (every alternate base counts, whatever its quality; the BQ cell tells the share under 20). On a DNA track without a reads track the sites come from the variants chip next to the sample name." />)}
              {anyLongReads && (
                <Stepper label="long reads" unit="%" value={longReadMinVafPct} onChange={v => setLongReadMinVafPct(Math.round(v))} min={1} max={100} ariaLabel="Min VAF (long)"
                  title="Long reads: a variant site needs at least this alternate-allele fraction (the short-read Min VAF is too low for their error rate; 20 % keeps random errors out at usual depths, a mosaic study may lower it)." />
              )}
            </span>
          </div>
        )}
      </div>

      {/* Plot */}
      <div className="flex items-start">
      <div ref={containerRef} className="relative overflow-x-auto px-2 pb-2 pt-1 flex-1 min-w-0"
        onMouseUp={handleMouseUp} onMouseLeave={handleMouseLeave}>
        <svg
          ref={svgRef}
          data-sashimi-plot=""
          data-loading={!tx || tracks.some(t => t.loading) || Object.values(readsLoading).some(Boolean) ? '1' : '0'}
          width={svgWidth}
          height={totalHeight}
          viewBox={`0 0 ${svgWidth} ${totalHeight}`}
          style={{ cursor: regionSelect ? 'col-resize' : dragging ? 'grabbing' : 'crosshair', userSelect: 'none', display: 'block', touchAction: 'pan-y' }}
          onMouseDown={handleMouseDown}
          onContextMenu={e => {
            // right click on the reference letters: the variant editor of the selected bases (that base when it lies outside)
            const p = svgPoint(e), onBase = seqBaseAt.current(p);
            if (onBase != null) {
              e.preventDefault();
              const sel = baseSel && onBase >= baseSel.start && onBase < baseSel.end ? baseSel
                : repeatSel && onBase >= repeatSel.start && onBase < repeatSel.end ? { start: repeatSel.start, end: repeatSel.end } : { start: onBase, end: onBase + 1 };
              setBaseSel(sel); setHover(null);
              setVarEdit({ ...sel, x: p.x, y: p.y });
              return;
            }
            // right click on the searched locus (its band or line, whatever track element lies on top) removes the highlight
            if (!locusMark || chromKey(locusMark.chrom) !== chromKey(currentChrom)) return;
            const { x } = svgPoint(e);
            const a = scale.x(locusMark.start), b = scale.x(locusMark.end);
            if (x >= Math.min(a, b) - 6 && x <= Math.max(a, b) + 6) { e.preventDefault(); setLocusMark(null); }
          }}
          onMouseMove={handleMouseMove}
          onClick={handlePlotClick}
          onDoubleClick={resetZoom}
          xmlns="http://www.w3.org/2000/svg"
          fontFamily={FONT}
        >
          <rect width={svgWidth} height={totalHeight} fill={INK.bg} />

          {/* Locus asked for by coordinates */}
          {locusMark && chromKey(locusMark.chrom) === chromKey(currentChrom) && (() => {
            const a = scale.x(locusMark.start), b = scale.x(locusMark.end);
            const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
            if (right < PLOT_LEFT || left > plotRight) return null;
            const point = locusMark.end - locusMark.start <= 1;
            const label = point ? `${locusMark.chrom}:${(locusMark.start + 1).toLocaleString('en-US')}` : `${locusMark.chrom}:${(locusMark.start + 1).toLocaleString('en-US')}-${locusMark.end.toLocaleString('en-US')}`;
            const w = label.length * 5.6 + 10;
            const lx = Math.min(plotRight - w - 2, Math.max(PLOT_LEFT + 2, (left + right) / 2 - w / 2));
            // left button and hover pass through to the plot (pan, positions); a right click removes the highlight
            return (
              <g fontFamily={FONT} onContextMenu={e => { e.preventDefault(); e.stopPropagation(); setLocusMark(null); }}>
                {point
                  ? <>
                      <line x1={(a + b) / 2} y1={RULER_H} x2={(a + b) / 2} y2={legendY} stroke="transparent" strokeWidth={8} />
                      <line x1={(a + b) / 2} y1={RULER_H} x2={(a + b) / 2} y2={legendY} stroke={INK.select} strokeWidth={1.2} strokeDasharray="5 3" opacity={0.8} pointerEvents="none" />
                    </>
                  : <rect x={left} y={RULER_H} width={Math.max(1, right - left)} height={legendY - RULER_H} fill={withAlpha(INK.select, 0.08)} stroke={INK.select} strokeWidth={0.8} strokeDasharray="5 3" opacity={0.9} />}
                {!compact && <g style={{ cursor: 'context-menu' }}>
                  <title>{`Locus you searched for · right-click to remove the highlight`}</title>
                  <rect x={lx} y={2} width={w} height={14} rx={3} fill={INK.select} opacity={0.9} />
                  <text x={lx + w / 2} y={12.5} textAnchor="middle" fill="#fff" fontSize={9} fontWeight={600}>{label}</text>
                </g>}
              </g>
            );
          })()}

          {/* An A5SS event drawn out (a splicing signature's): the alternative stretch, the two donors, their labels */}
          {isoformFocus && chromKey(isoformFocus.chrom) === chromKey(currentChrom) && (() => {
            const f = isoformFocus, plus = f.strand === '+';
            const a = scale.x(f.alt.start), b = scale.x(f.alt.end);
            if (Math.max(a, b) < PLOT_LEFT - 200 || Math.min(a, b) > plotRight + 200) return null;
            const left = Math.max(PLOT_LEFT, Math.min(a, b)), right = Math.min(plotRight, Math.max(a, b));
            // the donors: the 3′ end of each form's exon (+ strand: the intron's start; − strand: its end)
            const donor = (k: 'long' | 'short') => scale.x(plus ? f[k].start : f[k].end);
            // the two labels on the top row, side by side (each at its donor when they do not meet); the note in their tooltip
            const text = { long: 'long form · IJC', short: 'short form · SJC' } as const;
            const wOf = (k: 'long' | 'short') => text[k].length * 5.6 + 12;
            const xl = donor('long'), xs = donor('short');
            let ll = xl - wOf('long') / 2, sl = xs - wOf('short') / 2;
            if (Math.max(ll, sl) < Math.min(ll + wOf('long'), sl + wOf('short')) + 4) {
              if (xs <= xl) { sl = ll - wOf('short') - 4; } else { sl = ll + wOf('long') + 4; }
            }
            const clampX = (x: number, w: number) => Math.min(plotRight - w, Math.max(PLOT_LEFT, x));
            const chip = (k: 'long' | 'short', x: number) => {
              const w = wOf(k), lx = clampX(x, w);
              return (
                <g key={`c${k}`}>
                  <title>{`${f.gene}: the ${k} form's donor and its junction to the flanking exon (${k === 'long' ? 'inclusion, IJC' : 'skipping, SJC'})${f.note ? `\n${f.note}` : ''}`}</title>
                  <rect x={lx} y={2} width={w} height={14} rx={7} fill={ISOFORM_COLOR[k]} />
                  <text x={lx + w / 2} y={12.5} textAnchor="middle" fill="#fff" fontSize={9} fontWeight={700}>{text[k]}</text>
                </g>
              );
            };
            return (
              <g data-isoform-focus="" data-export="skip" fontFamily={FONT}>
                {right > left && <rect x={left} y={RULER_H} width={right - left} height={legendY - RULER_H} fill={withAlpha(ISOFORM_COLOR.long, 0.08)} pointerEvents="none" />}
                {(['long', 'short'] as const).map(k => { const x = donor(k); return x >= PLOT_LEFT && x <= plotRight ? <line key={k} x1={x} y1={RULER_H} x2={x} y2={legendY} stroke={ISOFORM_COLOR[k]} strokeWidth={1.3} strokeDasharray="5 3" opacity={0.85} pointerEvents="none" /> : null; })}
                {chip('long', ll)}
                {chip('short', sl)}
              </g>
            );
          })()}

          {renderRuler()}
          {renderTranscript(transcriptYAt)}
          {seqPanelH > 0 && renderSequence(seqY)}
          {knownPanelH > 0 && !protKnown && renderKnown(knownY)}
          {showSnps && renderSnps(snpY)}
          {showClinvar && !protClinvar && renderClinvar(clinvarY)}
          {showCons && renderCons(consY)}
          {showMultiz && annotH.mz > 0 && renderMultiz(annotY.mz ?? RULER_H)}
          {showCadd && renderCadd(caddY)}
          {showReg && renderReg(annotY.reg ?? RULER_H)}
          {proteinShown && renderProteinTrack(annotY.prot ?? RULER_H)}
          {spliceStudies.length > 0 && renderSplice(annotY.splice ?? RULER_H)}
          {showAllTx && renderAltTranscripts(altY)}
          {annFiles.map((f, fi) => (annotH[`ann:${f}`] ? renderAnnTrack(f, annotY[`ann:${f}`] ?? RULER_H, fi) : null))}
          {shownSignals.map(f => (annotH[`sig:${f.file}`] ? renderSignal(f, annotY[`sig:${f.file}`] ?? RULER_H) : null))}
          {vcfKeys.map((k, ti) => (annotH[k] ? renderVcfTrack(k, annotY[k] ?? RULER_H, ti).els : null))}
          {layouts.map(renderTrack)}
          {readsPlacements.map(p => <g key={`reads-${p.sid}`} transform={`translate(0, ${p.y})`}>{typeof p.rt.el === 'function' ? p.rt.el(readsShift(p.rt.shift!)) : p.rt.el}</g>)}

          {/* Variant sites: stars in the strip above each sample's sashimi, guide lines through coverage and reads */}
          {layouts.filter(l => l.strip > 0).map(L => {
            const p = readsPlacements.find(x => x.sid === L.track.sampleId);
            const cy = L.yOff + labelBandH + L.strip / 2;
            const bottom = p ? p.y + p.rt.height : L.yOff + L.height;
            return (
              <g key={`sites-${L.track.sampleId}`} fontFamily={FONT}>
                <text x={PLOT_LEFT + 8} y={cy + 3.5} fill={INK.faint} fontSize={8.5} letterSpacing={0.3}>VARIANT SITES</text>
                {L.sites.map(st => {
                  // on the site's bar: an insertion's boundary, the middle of a deletion's bases, an SNV's base
                  const cx = scale.x(st.kind === 'ins' ? st.pos : st.kind === 'del' ? st.pos + st.length / 2 : st.pos + 0.5);
                  if (cx < PLOT_LEFT || cx > plotRight) return null;
                  return (
                    <g key={`site${st.pos}${st.kind}${st.alt}`} style={{ cursor: pairPanel && pairPicking ? 'crosshair' : 'pointer' }}
                      onClick={ev => { ev.stopPropagation(); if (!panMoved.current) clickSite(L.track.sampleId, L.track.sampleName, st, ev); }}>
                      <title>{`${siteLabel(st)}\nclick for its summary`}</title>
                      <line x1={cx} y1={cy + 7} x2={cx} y2={bottom} stroke={STAR_COLOR} strokeWidth={1} strokeDasharray="2 3" opacity={0.75} />
                      {knownSnp(st) && <circle cx={cx} cy={cy} r={9.5} fill="none" stroke={SNP_KNOWN_RING} strokeWidth={1.6} />}
                      <path d={starPath(cx, cy, 7)} fill={STAR_COLOR} stroke="#92400e" strokeWidth={0.8} />
                    </g>
                  );
                })}
              </g>
            );
          })}
          {renderKnownOverlay()}
          {renderLinkBrackets()}
          {renderPanelGrips()}
          {!compact && renderLegend(legendY)}

          {tracks.length === 0 && !compact && (
            <text x={PLOT_LEFT + 8} y={annotBottom + 12} fill={INK.muted} fontSize={11}>{sampleId > 0 ? 'Loading coverage…' : 'No alignment yet: add BAM or CRAM files (with their index) to see coverage, junctions and reads here.'}</text>
          )}

          {/* Hover crosshair */}
          {hoverInfo && (
            <g data-export="skip" pointerEvents="none">
              <line x1={hoverInfo.x} y1={RULER_H} x2={hoverInfo.x} y2={tracksBottom - TRACK_GAP} stroke={INK.select} strokeWidth={1} strokeDasharray="3 3" opacity={0.7} />
              {(() => {
                const lifted = liftover ? liftedText(hoverInfo.pos, true) : null;
                const txt = `${currentChrom}:${(hoverInfo.pos + 1).toLocaleString('en-US')}${liftover ? ` · ${liftover.to.replace(/^GRCh/, '')}: ${lifted ?? '–'}` : ''}`;
                const w = txt.length * 6.2 + 12;
                const x = Math.min(plotRight - w / 2, Math.max(PLOT_LEFT + w / 2, hoverInfo.x));
                return (
                  <g>
                    <rect x={x - w / 2} y={2} width={w} height={16} rx={3} fill={INK.select} />
                    <text x={x} y={13.5} textAnchor="middle" fill="#fff" fontSize={9.5} fontWeight={600}>{txt}</text>
                  </g>
                );
              })()}
            </g>
          )}

          {/* Region selection overlay (Ctrl+drag) */}
          {regionSelect && (() => {
            const x1 = Math.min(regionSelect.startX, regionSelect.currentX);
            const x2 = Math.max(regionSelect.startX, regionSelect.currentX);
            // the stretch's length as the drag goes, and whether it keeps the frame (Shift+drag: the bases selected)
            const a = Math.floor(scale.invert(x1)), b = Math.ceil(scale.invert(x2)), f = frameOf(Math.min(a, b), Math.max(a, b));
            const pr = regionSelect.repeat ? selProtein(Math.min(a, b), Math.max(a, b)) : null;
            const aaSpan = pr ? ` · ${aa3(pr.residues[0])}${pr.first}${pr.last > pr.first ? `_${aa3(pr.residues[pr.residues.length - 1])}${pr.last}` : ''}${pr.hgvsp ? ` → ${pr.hgvsp}` : ''}` : '';
            const t = `${f.n.toLocaleString('en-US')} bp · ${f.n % 3 === 0 ? '×3 ✓' : `not ×3 (+${f.n % 3})`}${f.coding != null && f.coding !== f.n ? ` · coding ${f.coding.toLocaleString('en-US')} bp ${f.coding % 3 === 0 ? '×3 ✓' : `(+${f.coding % 3})`}` : ''}${aaSpan}`;
            const w = t.length * 6.3 + 12, lx = Math.min(plotRight - w, Math.max(PLOT_LEFT, (x1 + x2) / 2 - w / 2));
            return (
              <g data-export="skip" pointerEvents="none">
                <rect x={x1} y={0} width={x2 - x1} height={totalHeight} fill={withAlpha(regionSelect.repeat ? REPEAT_COLOR : INK.select, 0.12)} stroke={regionSelect.repeat ? REPEAT_COLOR : INK.select} strokeWidth={1} strokeDasharray="4 2" />
                {regionSelect.repeat && x2 - x1 > 5 && <g data-sel-frame>
                  <rect x={lx} y={RULER_H + 4} width={w} height={18} rx={4} fill="#ffffff" stroke={f.n % 3 === 0 ? '#15803d' : '#b45309'} />
                  <text x={lx + w / 2} y={RULER_H + 17} textAnchor="middle" fontSize={11} fontWeight={700} fill={f.n % 3 === 0 ? '#15803d' : '#b45309'}>{t}</text>
                </g>}
              </g>
            );
          })()}
          {/* Reference bases selected on the sequence row (click, Shift+click), the stretch of the variant editor */}
          {baseSel && seqPanelH > 0 && (() => {
            const xa = scale.x(baseSel.start), xb = scale.x(baseSel.end), l = Math.max(PLOT_LEFT, Math.min(xa, xb)), r = Math.min(plotRight, Math.max(xa, xb));
            if (r <= l) return null;
            return (
              <g data-export="skip" data-base-sel="" pointerEvents="none">
                <rect x={l} y={RULER_H} width={r - l} height={legendY - RULER_H} fill={withAlpha('#7c3aed', 0.07)} />
                <rect x={l} y={seqY + seqRows.aaRowH} width={r - l} height={seqRows.revRowH + seqRows.seqRowH} fill="none" stroke="#7c3aed" strokeWidth={1.6} rx={2} />
              </g>
            );
          })()}
          {/* A stretch picked for the repeat inspector (Shift+drag) */}
          {repeatSel && (() => {
            const xa = scale.x(repeatSel.start), xb = scale.x(repeatSel.end), l = Math.max(PLOT_LEFT, Math.min(xa, xb)), r = Math.min(plotRight, Math.max(xa, xb));
            return r > l ? <rect data-export="skip" x={l} y={RULER_H} width={r - l} height={legendY - RULER_H} fill={withAlpha(REPEAT_COLOR, 0.08)} stroke={REPEAT_COLOR} strokeWidth={1} strokeDasharray="4 2" pointerEvents="none" /> : null;
          })()}
          {/* Known repeat loci in view: a pill on the ruler opens the inspector */}
          {strHere.map(({ entry, start, end }) => {
            const xa = scale.x(start), xb = scale.x(end), cx = (Math.max(PLOT_LEFT, Math.min(xa, xb)) + Math.min(plotRight, Math.max(xa, xb))) / 2;
            if (cx < PLOT_LEFT || cx > plotRight) return null;
            const motif = entry.path[0] ?? entry.ref[0] ?? '';
            const text = `${entry.gene} ${entry.strand === '-' ? revCompSeq(motif) : motif} repeat · inspect ▸`, w = text.length * 5.7 + 14;
            const lx = Math.min(plotRight - w, Math.max(PLOT_LEFT, cx - w / 2));
            return (
              <g key={entry.id} data-export="skip" style={{ cursor: 'pointer' }} onMouseDown={e => e.stopPropagation()} onClick={e => { e.stopPropagation(); void openRepeat({ start, end }, entry); }}>
                <title>{`${entry.disease} (${entry.inh}) · ${entry.where}\n${currentChrom}:${(start + 1).toLocaleString('en-US')}-${end.toLocaleString('en-US')} · STRchive ${entry.id}\nClick to size the repeat in the reads (repeat inspector)`}</title>
                <line x1={Math.min(xa, xb)} y1={RULER_H - 2} x2={Math.max(xa, xb)} y2={RULER_H - 2} stroke={REPEAT_COLOR} strokeWidth={3} />
                <rect x={lx} y={2} width={w} height={15} rx={7.5} fill="#fff7ed" stroke={REPEAT_COLOR} />
                <text x={lx + w / 2} y={13} textAnchor="middle" fontSize={9.5} fontWeight={700} fill="#9a3412">{text}</text>
              </g>
            );
          })}
        </svg>
        {repeatSel && (() => {
          const xa = scale.x(repeatSel.start), xb = scale.x(repeatSel.end), l = Math.max(PLOT_LEFT, Math.min(xa, xb));
          return (
            <div className="absolute z-20 flex flex-wrap items-center gap-x-2 gap-y-1 max-w-[680px] rounded-lg border border-orange-300 bg-white px-2 py-1 text-[11.5px] shadow-lg" style={{ left: Math.max(0, Math.min(l, svgWidth - 690)), top: RULER_H + 6 }} onMouseDown={e => e.stopPropagation()}>
              <span className="font-mono text-slate-600">{currentChrom}:{(repeatSel.start + 1).toLocaleString('en-US')}-{repeatSel.end.toLocaleString('en-US')}</span>
              {(() => {
                const f = frameOf(repeatSel.start, repeatSel.end), ok = f.n % 3 === 0;
                return (
                  <span data-sel-frame className={`rounded px-1.5 py-0.5 font-semibold ${ok ? 'bg-emerald-50 text-emerald-800' : 'bg-amber-50 text-amber-800'}`}
                    title={`${f.n} bp selected: ${ok ? `${f.n / 3} codons, a multiple of 3 (its loss or gain keeps the reading frame)` : `not a multiple of 3 (${f.n} = 3 × ${Math.floor(f.n / 3)} + ${f.n % 3}): its loss or gain shifts the reading frame`}${f.coding != null ? `\non ${tx?.transcriptId}: ${f.coding} coding bases in the selection (exons within the CDS), ${f.coding % 3 === 0 ? 'a multiple of 3' : `not a multiple of 3 (+${f.coding % 3})`}` : ''}`}>
                    {f.n.toLocaleString('en-US')} bp · {ok ? `×3 ✓ (${(f.n / 3).toLocaleString('en-US')} codon${f.n === 3 ? '' : 's'})` : `not ×3 (+${f.n % 3})`}
                    {f.coding != null && f.coding !== f.n && <> · coding {f.coding.toLocaleString('en-US')} bp {f.coding % 3 === 0 ? '×3 ✓' : `(+${f.coding % 3})`}</>}
                  </span>
                );
              })()}
              {(() => {
                const pr = selProtein(repeatSel.start, repeatSel.end);
                if (!pr) return tx?.cdsStart != null && !vcfTxSeq && frameOf(repeatSel.start, repeatSel.end).coding ? <span className="text-slate-500">translating…</span> : null;
                const name = (k: number) => `${aa3(pr.residues[k - pr.first])}${k}`;
                const span = pr.first === pr.last ? name(pr.first) : `${name(pr.first)}_${name(pr.last)}`;
                const shown = pr.residues.length > 24 ? `${pr.residues.slice(0, 10)}…${pr.residues.slice(-10)}` : pr.residues;
                return (
                  <span data-sel-protein className="font-mono text-[11px] text-slate-700"
                    title={`On ${tx?.transcriptId}: the selection's coding bases encode residues ${pr.first}–${pr.last} (${pr.last - pr.first + 1} aa${pr.partial ? '; the codons at its ends are cut by the selection' : ''}):\n${pr.residues}${pr.hgvsp ? `\n\nIf the stretch were deleted: ${pr.hgvsc} ${pr.hgvsp}${pr.term ? ` (${pr.term.replace(/_/g, ' ')})` : ''}, computed from the reference as for a VCF deletion (HGVS 3′ rule)` : ''}`}>
                    <b className="text-violet-800">{span}</b> {shown}{pr.partial ? ' (partial codons)' : ''}
                    {pr.hgvsp && <> · <span className="text-slate-500">deleted:</span> <b className="text-rose-800">{pr.hgvsp}</b></>}
                  </span>
                );
              })()}
              <button disabled={repeatSel.busy} onClick={() => void openRepeat({ start: repeatSel.start, end: repeatSel.end })} className="rounded-md bg-orange-600 px-2 py-0.5 font-semibold text-white hover:bg-orange-700 disabled:opacity-50"
                title="Find the tandem repeat in the selection (its motif from the reference) and size it in every sample's reads">{repeatSel.busy ? 'Looking…' : '⟲ Inspect repeat'}</button>
              {stripRef && Math.abs(scale.x(repeatSel.start + 1) - scale.x(repeatSel.start)) >= 7 && (
                <button onClick={e => { const sel = { start: repeatSel.start, end: repeatSel.end }; setBaseSel(sel); setVarEdit({ ...sel, x: l, y: RULER_H + 30 }); e.stopPropagation(); }}
                  className="rounded-md border border-violet-400 px-2 py-0.5 font-semibold text-violet-800 hover:bg-violet-50"
                  title="Create a variant on the selection (a deletion, a duplication, an insertion after it, a deletion-insertion) and add it to the known variants">✎ Variant…</button>
              )}
              {repeatSel.error && <span className="text-red-700 max-w-[260px]">{repeatSel.error}</span>}
              <button onClick={() => setRepeatSel(null)} className="text-slate-400 hover:text-slate-700" title="Clear the selection">×</button>
            </div>
          );
        })()}
        {varEdit && (
          <VariantEditor chrom={currentChrom} start={varEdit.start} end={varEdit.end} x={varEdit.x} y={varEdit.y} maxX={svgWidth}
            refAt={editRefAt} minus={!!tx && tx.strand < 0} reverse={reverse} describe={describeEdit} onAdd={onAddKnown ? addEdited : undefined}
            onClose={() => setVarEdit(null)} />
        )}
        {inspect && (
          <RepeatInspector locus={inspect} ds={ds} onClose={() => setInspect(null)}
            samples={tracks.filter(t => t.sampleId > 0 && !t.gtex).map(t => ({ id: t.sampleId, name: t.sampleName, color: colorOfSample(t.sampleId) }))} />
        )}

        {/* HTML tooltip (crisper text than SVG, never exported) */}
        {hoverInfo && !popover && (
          <div className="absolute z-20 min-w-[190px] rounded-md border border-gray-200 bg-white/95 pl-2.5 pr-7 py-1.5 text-xs shadow-lg select-text"
            style={{ left: Math.min(hover!.px + 14, svgWidth - 200), top: Math.max(RULER_H + 4, hover!.py - 10) }}
            data-probe="">
            {/* the panel takes clicks (its text can be selected and copied); × closes it, as Escape or a click on the same spot */}
            <button type="button" onClick={() => setHover(null)} title="Close (Esc)" aria-label="Close the position panel"
              className="absolute top-1 right-1 w-5 h-5 grid place-items-center rounded text-gray-400 hover:text-gray-800 hover:bg-gray-100 text-[14px] leading-none">×</button>
            <div className="font-mono text-[11px] text-gray-900 leading-5">
              {currentChrom}:{(hoverInfo.pos + 1).toLocaleString('en-US')}
              {liftover && <span className="ml-2" style={{ color: LIFT_COLOR }}>{liftover.to} {liftedText(hoverInfo.pos, true) ?? (liftHere ? 'no counterpart' : '…')}</span>}
              {hoverInfo.alt ? <span className="ml-2 font-semibold text-amber-700">{hoverInfo.alt.label}</span> : hoverInfo.cdna && <span className="ml-2 font-semibold text-accent-700">{hoverInfo.cdna.label}</span>}
            </div>
            {hoverInfo.known.map(k => (
              <div key={k.v.id + (k.sample || '')} className="text-[10px] leading-4 mb-1 whitespace-pre-line border-l-2 pl-1.5" style={{ borderColor: KNOWN_VARIANT_COLORS[k.v.kind] }}>
                <span className="font-semibold text-gray-900">{k.sample ? `${k.sample} · ` : ''}{k.v.label}</span>
                {'\n'}{knownVariantTitle(k.v, build)}
                <span className="text-gray-400">{'\n'}{k.off ? 'click the arrow to go there' : 'click the mark to centre the view on it'}</span>
              </div>
            ))}
            {hoverInfo.variant && (
              <div className="text-[10px] leading-4 mb-1 border-l-2 pl-1.5" style={{ borderColor: hoverInfo.variant.color }}>
                <span className="font-semibold" style={{ color: hoverInfo.variant.color }}>{siteShort(hoverInfo.variant.site)}</span>
                <span className="text-gray-600"> · {hoverInfo.variant.name} · VAF {Math.round(hoverInfo.variant.site.vaf * 100)} % ({hoverInfo.variant.site.alt_count}/{hoverInfo.variant.site.depth})</span>
                {hoverInfo.variant.checks.map(c => (
                  <div key={c.key} className="flex items-center gap-1">
                    <span className="inline-block h-2 w-2 rounded-sm" style={{ background: Q_COLORS[c.level] }} />
                    <span className="font-semibold text-gray-700 w-7">{c.key}</span><span className="text-gray-600">{c.value}</span>
                  </div>
                ))}
                {(() => {
                  const ph = sitePhase(hoverInfo.variant.site);
                  if (!ph) return null;
                  const color = ph.call === 'h1' || ph.call === 'h2' ? psTone(ph.ps).ink : ph.call === 'check' ? '#dc2626' : '#374151';
                  return (
                    <div className="text-gray-600">
                      <span className="font-semibold" style={{ color }}>{ph.call === 'h1' ? 'H1' : ph.call === 'h2' ? 'H2' : ph.call === 'both' ? 'H1 + H2' : ph.call === 'check' ? 'phase: check' : ph.call === 'neither' ? 'phase: neither' : 'phase: not judged'}</span>
                      {ph.ps != null && <span className="text-gray-400"> · PS {ph.ps.toLocaleString('en-US')}</span>}
                      <div>{ph.note.replace(/^[^·]*· /, '')}</div>
                    </div>
                  );
                })()}
                <div className="text-gray-400">click for the reads' distributions</div>
              </div>
            )}
            {hoverInfo.snps.map(v => <div key={v.id + v.start} className="text-[10px] text-blue-700 leading-4 mb-0.5 whitespace-pre-line">{snpText(v)}</div>)}
            {hoverInfo.alt && <div className="text-[10px] text-amber-700 leading-4 mb-0.5">{hoverInfo.alt.id} ({hoverInfo.alt.biotype}) · {hoverInfo.alt.kind === 'cds' ? 'coding' : hoverInfo.alt.kind === 'intron' ? 'intronic' : hoverInfo.alt.kind.replace('utr', "UTR ")}</div>}
            {hoverInfo.cdna && tx && <div className="text-[10px] text-gray-500 leading-4 mb-0.5">{hoverInfo.alt ? `${hoverInfo.cdna.label} on ` : ''}{tx.transcriptId} ({modelKindLabel(tx)}) · {hoverInfo.cdna.kind === 'cds' ? 'coding' : hoverInfo.cdna.kind === 'intron' ? 'intronic' : hoverInfo.cdna.kind.replace('utr', "UTR ")}</div>}
            {hoverInfo.rows.map(r => (
              <div key={r.name} className="flex items-center gap-3 leading-5">
                <span className="inline-block h-2.5 w-2.5 rounded-sm" style={{ background: r.color }} />
                <span className="text-gray-700">{r.name}</span>
                <span className="ml-auto font-mono font-semibold text-gray-900">{r.depth.toLocaleString('en-US')}</span>
                {r.methyl && (
                  <span className="font-mono text-[10px] text-gray-600" title={`5mC pooled over ${r.methyl.n} CpG${r.methyl.n === 1 ? '' : 's'} (${formatBp(r.methyl.to - r.methyl.from)}) under the pointer${r.methyl.ps >= 0 ? `; HP 1 and HP 2 of phase set PS ${r.methyl.ps.toLocaleString('en-US')}, other: untagged reads and reads of another set` : ''}`}>
                    {r.methyl.ps >= 0 && <span className="ml-1.5 text-gray-400">PS {r.methyl.ps.toLocaleString('en-US')}</span>}
                    {r.methyl.lanes.map(l => (
                      <span key={l.label} className="ml-1.5"><span style={{ color: l.label === 'HP1' || l.label === 'HP2' ? psTone(r.methyl!.ps).ink : undefined }}>{l.label}</span> {Number.isFinite(l.f) ? `${Math.round(l.f * 100)}%` : '–'}<span className="text-gray-400">/{Math.round(l.t)}</span></span>
                    ))}
                  </span>
                )}
              </div>
            ))}
          </div>
        )}
        {svCartoon && (() => {
          const track = tracks.find(t => t.sampleId === svCartoon.sampleId);
          if (!track?.structural) return null;
          // the chromosome is drawn over the stretch the sample's coverage covers (the fetched window, clipped to its reads: the
          // depth of the flanks is the reference level, and a margin without any read would drag it to zero)
          const fetched = track.fetched ? { start: track.fetched.start, end: track.fetched.end } : { start: viewStart, end: viewEnd };
          const covered = track.coverage.filter(r => r.depth > 0);
          const win = { start: Math.max(fetched.start, covered.length ? covered[0].start : fetched.start), end: Math.min(fetched.end, covered.length ? covered[covered.length - 1].end : fetched.end) };
          const hidden = (j: { start: number; end: number }) => hiddenArcs.includes(`${currentChrom}:${junctionKey(j)}`);
          const candidates = junctionsOfEvidence(track.structural, currentChrom, svMinReads(track.sampleId), hidden).filter(j => Math.min(j.a.pos, j.b.pos) > win.start && Math.max(j.a.pos, j.b.pos) < win.end);
          const initial = candidates.filter(j => svCartoon.keys.includes(`${track.sampleId}:${j.key}`)).map(j => j.id);
          const idx = tracks.indexOf(track);
          const controls = tracks.filter(t => t !== track && isDnaTrack(t) && !t.group && !t.gtex && t.coverage.length > 0).map(t => ({ name: t.sampleName, coverage: t.coverage }));
          const models: TxModel[] = [...(tx ? [tx] : []), ...(altModels ?? []).filter(m => !tx || m.name !== tx.transcriptId).map(m => ({
            geneName: currentGeneName, transcriptId: m.name, isMane: m.is_mane, modelKind: 'chosen' as const, chrom: currentChrom, strand: (m.strand < 0 ? -1 : 1) as 1 | -1, start: m.start, end: m.end,
            exons: m.exons.map((e, i) => ({ start: e.start, end: e.end, rank: m.strand < 0 ? m.exons.length - i : i + 1 })), cdsStart: m.cdsStart, cdsEnd: m.cdsEnd }))];
          // the joint of a junction from its split reads: the reads around both breakends, with the reference to rebuild
          // their bases and, around each breakend, the stretch a templated insertion is looked for in (svJoint.ts)
          const sid = track.sampleId;
          const loadJoint = async (j: SvJunction): Promise<SvJoint | null> => {
            if (!/\bsplit\b/.test(j.evidence)) return null;
            const ends = [j.a, j.b];
            const [wins, refs] = await Promise.all([
              Promise.all(ends.map(e => ds.getReads(sid, e.chrom, Math.max(0, e.pos - JOINT_READS_BP), e.pos + JOINT_READS_BP, minMapq, JOINT_READS_MAX, 'reads', 1, 1))),
              Promise.all(ends.map(e => ds.getReference(e.chrom, Math.max(0, e.pos - TEMPLATE_SPAN - 50), e.pos + TEMPLATE_SPAN + 50).then(seq => ({ chrom: e.chrom, start: Math.max(0, e.pos - TEMPLATE_SPAN - 50), seq })).catch(() => null))),
            ]);
            const stretches = [...refs.filter((r): r is { chrom: string; start: number; seq: string } => !!r?.seq), ...wins.flatMap((w, k) => (w.reference ? [{ chrom: ends[k].chrom, ...w.reference }] : []))];
            const refAt = (c: string, a: number, b: number) => {
              const st = stretches.find(x => x.chrom === c && x.start <= a && x.start + x.seq.length >= b);
              return st ? st.seq.slice(a - st.start, b - st.start).toUpperCase() : null;
            };
            const reads = wins.flatMap((w, k) => jointReads(w.reads, ends[k].chrom, w.reference ? { start: w.reference.start, seq: w.reference.seq.toUpperCase() } : null));
            return jointOf(j.a, j.b, reads, refAt);
          };
          return <SvCartoon chrom={currentChrom} window={win} candidates={candidates} initialSelected={initial} models={models} build={build} geneLoaders={svGeneLoaders} loadJoint={loadJoint}
            sample={{ name: track.sampleName, color: colorOfSample(track.sampleId), coverage: track.coverage, sampled: !!track.sampled }} controls={controls}
            onClose={() => setSvCartoon(null)} />;
        })()}
        {vcfCartoon && <SpliceCartoon story={vcfCartoon.story} loading={null} tx={vcfCartoon.tx} sampleName={vcfSel?.sampleIdx != null ? vcfSel.header.samples[vcfSel.sampleIdx] : 'the VCF'} sampleColor="#7c3aed"
          junctionLabel={vcfCartoon.label} onClose={() => setVcfCartoon(null)} />}
        {cartoon && (
          <SpliceCartoon story={cartoonState.story} loading={cartoonState.loading} error={cartoonState.error} tx={cartoon.model}
            sampleName={cartoon.sample} sampleColor={cartoon.color} junctionLabel={cartoon.label} onClose={() => setCartoon(null)} />
        )}
        {variantPanel && (() => {
          const { site: s, ev } = variantPanel, color = siteColor(s);
          const { checks } = cachedChecks(s, variantPanel.long);
          const rna = !isDnaSample(variantPanel.sid);
          const mqEdges = [0, 10, 20, 30, 40, 50, 60], mqBins = ['0–9', '10–19', '20–29', '30–39', '40–49', '50–59', '60+'];
          const endEdges = [0, 10, 25, 50, 100, 500, 2000], endBins = ['<10', '10–24', '25–49', '50–99', '100–499', '500–1,999', '2,000+'];
          const bqEdges = [0, 10, 20, 30, 40], bqBins = ['<10', '10–19', '20–29', '30–39', '40+'];
          const fw = (l: { fwd: boolean }[]) => l.filter(o => o.fwd).length;
          // kept on screen: it scrolls inside when taller than the room under its top
          const panelTop = variantPanelAt ? Math.max(0, Math.min(variantPanelAt.top, window.innerHeight - 40)) : Math.max(8, Math.min(variantPanel.y + 12, window.innerHeight - 470));
          const panelLeft = variantPanelAt ? Math.max(-300, Math.min(variantPanelAt.left, window.innerWidth - 60)) : Math.max(8, Math.min(variantPanel.x + 12, window.innerWidth - 384));
          return (
            // pinned to the window at the click (the plot's container scrolls and would clip it), kept on screen
            <div className="fixed z-50 w-[372px] max-w-[95vw] overflow-y-auto rounded-lg border border-gray-300 bg-white shadow-2xl text-xs" data-variant-panel
              style={{ left: panelLeft, top: panelTop, maxHeight: window.innerHeight - panelTop - 8 }}
              // moved by a press anywhere on it but its controls; it keeps that place for the next sites
              onPointerDown={e => startPanelDrag(e, { left: panelLeft, top: panelTop }, setVariantPanelAt)}
              onMouseDown={e => e.stopPropagation()}>
              <div className="flex items-start justify-between gap-2 px-3 pt-2 cursor-move" title="Drag the panel to move it">
                <div className="min-w-0">
                  <div className="font-semibold text-gray-900 font-mono truncate">{currentChrom}:{(s.pos + 1).toLocaleString('en-US')} <span style={{ color }}>{siteShort(s)}</span></div>
                  <div className="text-gray-500">{variantPanel.name} · VAF {Math.round(s.vaf * 100)} % · {s.alt_count.toLocaleString('en-US')} of {s.depth.toLocaleString('en-US')} reads ({s.q ? 'variant scan' : 'reads shown'})</div>
                </div>
                <button onClick={() => setVariantPanel(null)} className="text-gray-400 hover:text-gray-700 text-base leading-none" title="Close">×</button>
              </div>
              <div className="flex flex-wrap items-center gap-1.5 px-3 pt-1.5">
                <button type="button" data-variant-support
                  className="rounded border border-accent-300 bg-accent-50 px-2 py-0.5 font-semibold text-accent-700 hover:bg-accent-100"
                  title={`The reads tracks show only the reads carrying this ${s.kind === 'snv' ? 'base (quality ≥ 20, as the site counts them)' : s.kind === 'ins' ? 'insertion (same position and length)' : 'deletion (same position and length)'}, in every sample shown; "✕ all reads" in the track brings every read back`}
                  onClick={() => { showVariantSupport(s, variantPanel.sid); setVariantPanel(null); }}>Show supporting reads</button>
                <span className="text-gray-500">{s.alt_count.toLocaleString('en-US')} read{s.alt_count === 1 ? '' : 's'} carry it here</span>
              </div>
              {(() => {
                const forms = variantCoordinates(s, currentChrom, variantPanel.ref ?? null, variantPanel.insSeq, tx);
                return (
                  <div className="flex flex-wrap items-center gap-1 px-3 pt-1.5">
                    <span className="font-semibold text-gray-700 mr-0.5">Copy</span>
                    {forms.map(f => (
                      <button key={f.label} type="button" title={`${f.title}: click to copy\n${f.text}`}
                        onClick={() => { copyText(f.text); setVariantCopied(f.text); window.setTimeout(() => setVariantCopied(c => (c === f.text ? null : c)), 1500); }}
                        className={`max-w-full truncate rounded border px-1.5 py-0.5 font-mono text-[10.5px] ${variantCopied === f.text ? 'border-green-500 bg-green-50 text-green-700' : 'border-gray-300 text-gray-700 hover:bg-gray-50'}`}>
                        {variantCopied === f.text ? '✓ copied' : f.text}
                      </button>
                    ))}
                  </div>
                );
              })()}
              <form className="flex items-center gap-1.5 px-3 pt-1.5"
                onSubmit={e => {
                  e.preventDefault();
                  if (!phaseWith.trim()) return;
                  setPairPanel({ origin: { sid: variantPanel.sid, chrom: currentChrom, site: s }, text: phaseWith, x: variantPanel.x, y: variantPanel.y });
                  setVariantPanel(null);
                }}>
                <span className="font-semibold text-gray-700 shrink-0">Phase with</span>
                <input value={phaseWith} onChange={e => setPhaseWith(e.target.value)} placeholder={rna ? "chr:pos; chr:first-last (junction); …" : "chr:pos; chr:pos:A>G; …"} spellCheck={false}
                  className="min-w-0 flex-1 border border-gray-300 rounded px-1.5 py-0.5 font-mono text-xs outline-none focus:border-blue-400"
                  title="Whether this variant and others are on the same haplotype (in cis) or not (in trans), from the reads holding both: positions separated by ; as chr:pos (1-based), pos alone on this chromosome, with an allele chr:pos:A>G (VCF style, indels too) or chr:pos:+2 / -3. A splice junction as chr:first-last (the intron's first and last bases): which copy uses it" />
                <button type="button" className="rounded border border-gray-300 px-2 py-0.5 hover:bg-gray-50 shrink-0" title={rna ? "Pick the other variants, or junction arcs and IR labels, by clicking them in the tracks" : "Pick the other variants by clicking them in the variants track"}
                  onClick={() => {
                    setPairPanel({ origin: { sid: variantPanel.sid, chrom: currentChrom, site: s }, text: phaseWith, x: variantPanel.x, y: variantPanel.y });
                    setPairPicking(true);
                    setVariantPanel(null);
                  }}>⌖ Pick</button>
                <button type="submit" className="rounded border border-gray-300 px-2 py-0.5 hover:bg-gray-50 shrink-0">Phase</button>
              </form>
              {rna ? (
                // an RNA site: a short summary from the reads over it (supporting reads, strands, qualities, the allelic
                // balance, which expression can tilt), the quality cells in one line
                <div className="px-3 pb-2 pt-1.5">
                  {variantPanel.busy && <div className="text-gray-400">reading the reads over the site…</div>}
                  {variantPanel.error && <div className="text-red-600">{variantPanel.error}</div>}
                  {ev && (() => {
                    const nAlt = ev.alt.length, nRef = ev.ref.length, n = nAlt + nRef;
                    const med = (xs: number[]) => { if (!xs.length) return null; const o = [...xs].sort((p, q) => p - q); return o[o.length >> 1]; };
                    const frac = n ? nAlt / n : 0, p = binomialHalf(nAlt, n);
                    const balance = !n ? '–' : p >= 0.01 ? 'balanced (both alleles expressed alike)'
                      : frac >= 0.9 ? 'nearly the alternate allele alone: monoallelic expression, the reference allele lost or not transcribed?'
                      : frac <= 0.1 ? 'the alternate allele barely expressed: nonsense-mediated decay, allelic silencing, or a low-level change?'
                      : `tilted towards the ${frac > 0.5 ? 'alternate' : 'reference'} allele (allelic imbalance)`;
                    const mq = (l: SiteObs[]) => med(l.map(o => o.mq)), end = (l: SiteObs[]) => med(l.map(o => o.end));
                    const row = (label: string, value: React.ReactNode, note?: string) => (
                      <tr><td className="pr-3 py-[1px] text-gray-500 align-top whitespace-nowrap">{label}</td><td className="py-[1px] text-gray-800">{value}{note && <span className="text-gray-400"> {note}</span>}</td></tr>
                    );
                    return (
                      <>
                        <table className="text-[11px]">
                          <tbody>
                            {row('Supporting reads', <b style={{ color }}>{nAlt.toLocaleString('en-US')}</b>, `(${fw(ev.alt)} + strand, ${nAlt - fw(ev.alt)} − strand)`)}
                            {row('Reference reads', nRef.toLocaleString('en-US'), `(${fw(ev.ref)} +, ${nRef - fw(ev.ref)} −)`)}
                            {ev.other > 0 && row('Other allele', ev.other.toLocaleString('en-US'))}
                            {row('Allele fraction', n ? `${(frac * 100).toFixed(frac < 0.1 ? 1 : 0)} %` : '–', `of ${n.toLocaleString('en-US')} reads over the site`)}
                            {row('Allelic balance', balance, n ? `binomial test against 50 %: p = ${p < 1e-4 ? p.toExponential(1) : p.toFixed(p < 0.01 ? 4 : 2)}` : undefined)}
                            {row('Mapping quality', `${mq(ev.alt) ?? '–'} / ${mq(ev.ref) ?? '–'}`, '(median, alternate / reference reads)')}
                            {s.kind === 'snv' && row('Base quality', `${med(ev.alt.map(o => o.bq ?? 0)) ?? '–'}`, '(median of the alternate bases)')}
                            {row('From a read end', `${end(ev.alt) ?? '–'} / ${end(ev.ref) ?? '–'} bp`, '(median, alternate / reference)')}
                            {knownSnp(s) && row('Known', 'a common SNP (dbSNP)')}
                          </tbody>
                        </table>
                        {checks.length > 0 && (
                          <div className="mt-1 flex flex-wrap gap-x-2 gap-y-0.5 text-[10px] text-gray-600">
                            {checks.map(c => (
                              <span key={c.key} className="inline-flex items-center gap-1" title={c.detail}>
                                <span className="inline-block h-2 w-2 rounded-sm" style={{ background: Q_COLORS[c.level] }} />{c.key}
                              </span>
                            ))}
                          </div>
                        )}
                        <div className="mt-1 text-[10px] text-gray-400">The reads decoded at the site (up to 5,000): a spliced read whose intron spans it is not over it. In RNA the allele fraction follows expression as well as the genotype.</div>
                      </>
                    );
                  })()}
                </div>
              ) : (
                <>
              <div className="px-3 pt-1.5">
                {checks.map(c => (
                  <div key={c.key} className="flex items-start gap-1.5 leading-4 mb-0.5">
                    <span className="mt-[3px] inline-block h-2 w-2 shrink-0 rounded-sm" style={{ background: Q_COLORS[c.level] }} />
                    <span className="w-8 shrink-0 font-semibold text-gray-700">{c.key}</span>
                    <span className="text-gray-600">{c.detail}</span>
                  </div>
                ))}
              </div>
              {(() => {
                const ph = sitePhase(s), h = s.hap;
                if (!ph || !h) return null;
                const untagged = Math.max(0, s.alt_count - h.alt[0] - h.alt[1] - h.otherAlt);
                const row = (label: string, color: string | undefined, a: number, d: number) => (
                  <tr><td className="pr-3 font-semibold" style={{ color }}>{label}</td><td className="pr-3 text-right">{a}</td><td className="pr-3 text-right">{d}</td><td className="text-right">{d ? `${Math.round((100 * a) / d)} %` : '–'}</td></tr>
                );
                return (
                  <div className="px-3 pt-1.5 mt-1 border-t border-gray-100">
                    <div className="text-gray-700"><b>Haplotypes</b> <span className="text-gray-500">(the file's haplotags{h.ps != null ? `, phase set PS ${h.ps.toLocaleString('en-US')}` : ', no PS'})</span></div>
                    <div className="leading-4" style={{ color: ph.call === 'check' ? '#b91c1c' : undefined }}>{ph.note.split(' · ')[0]}</div>
                    <table className="mt-1 text-[10px] text-gray-600">
                      <tbody>
                        <tr><td className="pr-3" /><td className="pr-3 font-semibold">with allele</td><td className="pr-3 font-semibold">over site</td><td className="font-semibold">share</td></tr>
                        {row('HP 1', psTone(h.ps).ink, h.alt[0], h.depth[0])}
                        {row('HP 2', psTone(h.ps).ink, h.alt[1], h.depth[1])}
                        {h.otherDepth > 0 && row('other set / HP', undefined, h.otherAlt, h.otherDepth)}
                        <tr><td className="pr-3">untagged</td><td className="pr-3 text-right">{untagged}</td><td className="pr-3 text-right" colSpan={2}><span className="text-gray-400">(with the allele)</span></td></tr>
                      </tbody>
                    </table>
                    <div className="mt-0.5 text-[10px] text-gray-500">HP 1 vs HP 2, Fisher exact test: p = {ph.p < 1e-4 ? ph.p.toExponential(1) : ph.p.toFixed(4)} · on a lane at ≥ {PHASE_HI * 100} % of its reads and ≤ {PHASE_LO * 100} % of the other's; reads spanning the site, the allele whatever its base quality</div>
                  </div>
                );
              })()}
              <div className="px-3 pb-2 pt-1.5 mt-1 border-t border-gray-100">
                {variantPanel.busy && <div className="text-gray-400">reading the reads over the site…</div>}
                {variantPanel.error && <div className="text-red-600">{variantPanel.error}</div>}
                {ev && (
                  <>
                    <div className="text-gray-700">From the reads over the site: <b style={{ color }}>{ev.alt.length} alternate</b> · {ev.ref.length} reference{ev.other ? ` · ${ev.other} other allele` : ''}</div>
                    <table className="mt-1 text-[10px] text-gray-600">
                      <tbody>
                        <tr><td className="pr-3" /><td className="pr-3 font-semibold">+ strand</td><td className="font-semibold">− strand</td></tr>
                        <tr><td className="pr-3" style={{ color }}>alternate</td><td>{fw(ev.alt)}</td><td>{ev.alt.length - fw(ev.alt)}</td></tr>
                        <tr><td className="pr-3">reference</td><td>{fw(ev.ref)}</td><td>{ev.ref.length - fw(ev.ref)}</td></tr>
                      </tbody>
                    </table>
                    <MiniHist title="Mapping quality (alternate vs reference reads)" bins={mqBins} alt={histOf(mqEdges, ev.alt.map(o => o.mq))} other={histOf(mqEdges, ev.ref.map(o => o.mq))} color={color} />
                    {s.kind === 'snv' && <MiniHist title="Base quality of the alternate bases (all counted in the allele fraction; under 20 flagged by BQ)" bins={bqBins} alt={histOf(bqEdges, ev.alt.map(o => o.bq ?? 0))} color={color} />}
                    <MiniHist title="Distance to the nearer alignment end, bp (alternate vs reference reads)" bins={endBins} alt={histOf(endEdges, ev.alt.map(o => o.end))} other={histOf(endEdges, ev.ref.map(o => o.end))} color={color} />
                    <div className="mt-1 text-[10px] text-gray-400">Cells: shares over the whole scan of the window. Here: the reads decoded at the site (up to 5,000), alternate bases of every quality, as in the scan's allele fraction.</div>
                  </>
                )}
              </div>
                </>
              )}
            </div>
          );
        })()}
        {pairPanel && (
          <PairPhasePanel key={`${pairPanel.origin.sid}:${pairPanel.origin.site.pos}:${pairPanel.origin.site.alt}:${pairPanel.text}`} ds={ds} origin={pairPanel.origin} text={pairPanel.text}
            samples={tracks.map(t => ({ id: t.sampleId, name: t.sampleName }))}
            knownSites={(sid, chrom) => (dnaSites[sid]?.fetched.chrom === chrom ? dnaSites[sid].sites : [])}
            minMapq={minMapq} x={pairPanel.x} y={pairPanel.y} siteColor={siteColor} siteShort={siteShort} hpColor={(ps, hp) => psTone(ps).hp[hp === 2 ? 1 : 0]}
            gene={transcript && transcript.chrom === pairPanel.origin.chrom ? { name: transcript.gene_name, strand: transcript.strand, exons: transcript.exons.map(e => [e.start - 1, e.end] as [number, number]) } : null}
            reverse={reverse} picking={pairPicking} onPicking={setPairPicking} picked={pairPicked}
            onClose={() => { setPairPanel(null); setPairPicking(false); }} />
        )}
        {seqPanel && (
          <div className="absolute z-30 w-[560px] max-w-[95%] rounded-lg border border-gray-300 bg-white shadow-2xl text-xs" data-seq-panel
            style={{ left: Math.min(seqPanel.x + 12, Math.max(8, svgWidth - 572)), top: Math.max(RULER_H, seqPanel.y + 12) }}
            onMouseDown={e => e.stopPropagation()}>
            <div className="flex items-start justify-between gap-2 px-3 pt-2">
              <div className="min-w-0">
                <div className="font-semibold text-gray-900 font-mono truncate">{seqPanel.title}</div>
                {seqPanel.subtitle && <div className="text-gray-500">{seqPanel.subtitle}</div>}
              </div>
              <button onClick={() => setSeqPanel(null)} className="text-gray-400 hover:text-gray-700 text-base leading-none" title="Close (Esc)">×</button>
            </div>
            {seqPanel.busy && <div className="px-3 py-1.5 text-accent-700 flex items-center gap-1.5"><span className="inline-block w-3 h-3 rounded-full border-2 border-accent-500 border-t-transparent animate-spin" />{seqPanel.busy}</div>}
            {seqPanel.error && <div className="px-3 py-1.5 text-red-700">{seqPanel.error}</div>}
            <div className="px-3 pb-2 pt-1 space-y-1.5">
              {seqPanel.items.map((it, i) => (
                <div key={i}>
                  <div className="flex items-center gap-2 flex-wrap">
                    <span className="font-semibold text-gray-800">{it.label}</span>
                    {it.note && <span className="text-gray-500">{it.note}</span>}
                    {it.seq && <button onClick={() => copyText(it.seq!)} className={`${t.btn} px-1.5 py-0 text-[10px]`} title="Copy the sequence to the clipboard">copy</button>}
                    {it.action && <button onClick={it.action.run} className={`${t.btn} px-1.5 py-0 text-[10px]`}>{it.action.label}</button>}
                  </div>
                  {it.seq && (
                    <div className="font-mono text-[11px] break-all leading-4 bg-gray-50 rounded px-1.5 py-1 max-h-28 overflow-auto select-all">
                      {it.seq.match(/(.)\1*/g)?.map((run, k) => <span key={k} style={{ color: BASE_COLORS[run[0]] || BASE_COLORS.N }}>{run}</span>)}
                    </div>
                  )}
                </div>
              ))}
              {!seqPanel.items.length && !seqPanel.busy && !seqPanel.error && <div className="text-gray-500">nothing clipped, inserted or split in this read</div>}
            </div>
          </div>
        )}
        {popover && popoverContent && (
          <div className="fixed z-[45] rounded-lg border border-gray-300 bg-white shadow-2xl text-xs overflow-y-auto"
            style={popoverPlace(popover)}
            onMouseDown={e => e.stopPropagation()}>
            <div className="flex items-start justify-between gap-2 px-3 pt-2">
              <div>
                <div className="font-semibold text-gray-900">{popoverContent.title}</div>
                {popoverContent.subtitle && <div className="text-gray-500">{popoverContent.subtitle}</div>}
              </div>
              <div className="flex items-center gap-2">
                {popover.kind === 'structural' && !popover.fusion && popover.sampleId != null && (
                  <button onClick={() => { const sid = popover.sampleId!; setSvCartoon({ sampleId: sid, keys: [...new Set([...(svPicked?.sampleId === sid ? svPicked.keys : []), `${sid}:${popover.key}`])] }); setPopover(null); }}
                    className="px-2 py-0.5 rounded-full bg-accent-600 text-white text-[11px] font-semibold hover:bg-accent-700" title="Animated cartoon: the chromosome rebuilt from this junction (and the arcs picked with Shift + click), the segments lost or copied, and the copy number of each against the read depth (experimental)">🎬 Rebuild the SV</button>
                )}
                {popoverContent.cartoon && (
                  <button onClick={() => { const c = popoverContent.cartoon!; const idx = tracks.findIndex(t => t.junctions.some(k => junctionKey(k) === junctionKey(c.j))); const si = c.sampleId != null ? tracks.findIndex(t => t.sampleId === c.sampleId) : idx; setCartoon({ j: c.j, model: c.model, label: c.label, fusion: c.fusion, color: tracks[Math.max(0, si)] ? colorOfSample(tracks[Math.max(0, si)].sampleId) : TRACK_COLORS[0], sample: tracks[Math.max(0, si)]?.sampleName ?? '' }); }}
                    className="px-2 py-0.5 rounded-full bg-accent-600 text-white text-[11px] font-semibold hover:bg-accent-700" title={popoverContent.cartoon.fusion ? 'Animated cartoon of the fusion transcript: the fused mRNA, its translation across the junction, NMD or the fusion protein and its domains (experimental)' : 'Animated cartoon: splicing, translation, NMD or protein consequence (experimental)'}>🎬 Cartoon</button>
                )}
                {popover.kind !== 'exon' && popover.kind !== 'retention' && popover.kind !== 'trans' && (() => {
                  const k = hideKey(popover.j, popover.kind === 'anti'), sc = labelScales[k] ?? 1;
                  return (
                    <span className="flex items-center gap-1" title="Size of this junction's label, on every track (saved with the session)">
                      <button onClick={() => setLabelScale(k, sc / LABEL_SCALE_STEP)} disabled={sc <= LABEL_SCALE_MIN + 0.01} className={`${t.btn} px-1.5 py-0.5 text-[11px] disabled:opacity-40`} title="Smaller label">A−</button>
                      <span className="text-[10px] text-gray-500 w-9 text-center tabular-nums">{Math.round(sc * 100)} %</span>
                      <button onClick={() => setLabelScale(k, sc * LABEL_SCALE_STEP)} disabled={sc >= LABEL_SCALE_MAX - 0.01} className={`${t.btn} px-1.5 py-0.5 text-[11px] disabled:opacity-40`} title="Larger label">A+</button>
                      {Math.abs(sc - 1) >= 0.01 && <button onClick={() => setLabelScale(k, 1)} className="text-[10px] text-gray-400 hover:text-gray-700" title="Back to the normal size">reset</button>}
                    </span>
                  );
                })()}
                {popover.kind !== 'exon' && popover.kind !== 'trans' && (
                  <button onClick={() => { showSupporting(popover); setPopover(null); }} className={`${t.btn} px-2 py-0.5 text-[11px] font-medium`}
                    title={popover.kind === 'retention' ? `Reads track: only the reads unspliced through either boundary of this intron (at least ${SPAN_EXON_ANCHOR} exon and ${SPAN_INTRON_ANCHOR} intron bases), with their mates, on every sample shown; ${READS_SUPPORT_MAX} at most (every k-th kept past that). The header's ✕ brings every read back.` : `Reads track: only the reads supporting this arc${popover.kind === 'structural' && popover.sv === 'discordant' ? ' (the discordant pairs of its class, both mates)' : popover.kind === 'anti' ? ' (on a sample whose strands are shown, its reads of the opposite strand only)' : ''}, with their mates, on every sample shown; ${READS_SUPPORT_MAX} at most (every k-th kept past that). The header's ✕ brings every read back.`}>Supporting reads</button>
                )}
                {popover.kind !== 'exon' && popover.kind !== 'retention' && popover.kind !== 'trans' && (
                  <button onClick={() => { hideArc(popover.j, popover.kind === 'anti'); setPopover(null); }} className={`${t.btn} px-2 py-0.5 text-[11px]`}
                    title="Hide this arc on every track (it still counts in the percentages; the toolbar's hidden-arcs chip brings it back)">Hide arc</button>
                )}
                <button onClick={() => setPopover(null)} className="text-gray-400 hover:text-gray-700 text-base leading-none" title="Close (Esc)">×</button>
              </div>
            </div>
            {popoverContent.hgvs.length > 0 && (
              <div className="mx-3 mt-2 rounded bg-accent-50 px-2 py-1.5 font-mono text-[11px] text-accent-900">
                {popoverContent.hgvs.map((l, i) => <div key={i}>{l}</div>)}
              </div>
            )}
            {popoverContent.tables.map((tb, ti) => (
              <table key={ti} className="mx-3 my-2 w-[calc(100%-1.5rem)] border-collapse">
                {tb.caption && <caption className="text-left text-[10.5px] font-semibold text-gray-700 pb-0.5">{tb.caption}</caption>}
                <thead><tr>{tb.head.map(h => <th key={h} className="text-left text-[10px] font-semibold uppercase tracking-wide text-gray-500 py-1 pr-2">{h}</th>)}</tr></thead>
                <tbody>{tb.rows.map((r, i) => (
                  <tr key={i} className="border-t border-gray-100">{r.map((c, k) => <td key={k} className={`py-1 pr-2 ${k === 0 ? 'text-gray-800' : 'font-mono text-gray-900'}`}>{c}</td>)}</tr>
                ))}</tbody>
              </table>
            ))}
            {popoverContent.strip && popoverContent.strip.values.length > 1 && (() => {
              const st = popoverContent.strip!;
              const W = 400, H = 30, L = 8, R = 8;
              const max = Math.max(1.2, ...st.values.map(v => v.value));
              const x = (v: number) => L + (Math.min(v, max) / max) * (W - L - R);
              return (
                <div className="mx-3 mb-1">
                  <div className="text-[10px] text-gray-500">usage of every sample of the run (grey = controls, coloured = loaded tracks, bar = median)</div>
                  <svg width="100%" viewBox={`0 0 ${W} ${H}`} className="block">
                    <line x1={x(0)} y1={16} x2={x(max)} y2={16} stroke="#d1d5db" strokeWidth={1} />
                    {[0, 0.5, 1].map(t => <g key={t}><line x1={x(t)} y1={13} x2={x(t)} y2={19} stroke="#8796a8" strokeWidth={1} /><text x={x(t)} y={28} textAnchor="middle" fontSize={8} fill="#5b6b7e">{t * 100}%</text></g>)}
                    {st.median != null && <line x1={x(st.median)} y1={6} x2={x(st.median)} y2={26} stroke="#374151" strokeWidth={1.5} />}
                    {st.values.filter(v => !v.color).map((v, i) => <circle key={`c${i}`} cx={x(v.value)} cy={16} r={3} fill="#8796a8" opacity={0.55}><title>{`${v.name}: ${(v.value * 100).toFixed(0)} %`}</title></circle>)}
                    {st.values.filter(v => v.color).map((v, i) => <circle key={`t${i}`} cx={x(v.value)} cy={16} r={4.5} fill={v.color!} stroke="#fff" strokeWidth={1}><title>{`${v.name}: ${(v.value * 100).toFixed(0)} %`}</title></circle>)}
                  </svg>
                </div>
              );
            })()}
            {popoverContent.status && <div className="px-3 pb-1 text-[10px] text-accent-600">{popoverContent.status}</div>}
            <div className="px-3 pb-2 text-[10px] text-gray-500">{popoverContent.note}</div>
          </div>
        )}
      </div>
      {vcfSel && <VcfVariantPanel key={`${vcfSel.file}:${vcfSel.rec.chrom}:${vcfSel.rec.pos}:${vcfSel.a}:${vcfSel.sampleIdx}`} sel={vcfSel} ds={ds} tx={tx} ts={vcfTxSeq} chrom={currentChrom} build={build} apiFreq={(() => {
            // as gnomAD names it (an indel left-aligned); a known variant asked as placed: a frequency found that way too
            const f = gnomadOfKey(vcfSelGnomad!);
            return f !== undefined ? f : gnomadApi.get(alleleKey(currentChrom, vcfSel.rec.pos, vcfSel.rec.ref, vcfSel.rec.alts[vcfSel.a - 1] ?? '')) ?? undefined;
          })()} gnomad={vcfSelGnomad ?? undefined}
          apiCadd={caddApi.get(alleleKey(currentChrom, vcfSel.rec.pos, vcfSel.rec.ref, vcfSel.rec.alts[vcfSel.a - 1] ?? ''))}
          splice={(() => { const x = spliceStudies.find(y => spliceKey(y) === spliceKey({ chrom: vcfSel.rec.chrom, pos: vcfSel.rec.pos, ref: vcfSel.rec.ref, alt: vcfSel.rec.alts[vcfSel.a - 1] ?? '' })); return !x ? undefined : x.status === 'done' && x.result ? { status: 'done' as const, result: x.result } : x.status === 'error' ? { status: 'error' as const, error: x.error ?? 'failed' } : { status: 'loading' as const }; })()}
          onSplice={ds.getSplicePredictions && (build === 'GRCh38' || build === 'GRCh37') ? opts => {
            const it = (vcfItems.get(vcfSel.file) ?? []).find(x => x.rec === vcfSel.rec && x.a === vcfSel.a);
            const alt = vcfSel.rec.alts[vcfSel.a - 1] ?? '';
            studySplice({ chrom: vcfSel.rec.chrom, pos: vcfSel.rec.pos, ref: vcfSel.rec.ref, alt, label: it?.cons.hgvsc?.replace(/^[^:]*:/, '') ?? vcfSel.clinvar?.hgvs?.replace(/^[^:]*:/, '') ?? vcfSel.known?.cdna?.replace(/^[^:]*:/, '') ?? vcfSel.known?.label ?? `g.${vcfSel.rec.pos}${vcfSel.rec.ref}>${alt}` }, opts);
          } : undefined}
          geneTranscripts={geneTranscripts} onClose={() => setVcfSel(null)} onCartoon={(story, t, label) => setVcfCartoon({ story, tx: t, label })} onGo={l => { void goToLocus(l); }} />}
      </div>
      {showGroupsDialog && (
        <div className="fixed inset-0 z-50 bg-black/40 flex items-start justify-center p-6 overflow-y-auto" onMouseDown={() => setShowGroupsDialog(false)}>
          <div className="bg-white rounded-xl shadow-2xl border border-gray-200 w-full max-w-2xl text-gray-900 outline-none" onMouseDown={e => e.stopPropagation()} role="dialog" aria-modal="true" aria-label="Sample groups"
            tabIndex={-1} ref={el => { if (el && !el.contains(document.activeElement)) el.focus(); }}
            onKeyDown={e => { if (e.key === 'Escape') { e.stopPropagation(); setShowGroupsDialog(false); } }}>
            <div className="flex items-start justify-between gap-4 px-4 py-3 border-b border-gray-200">
              <div>
                <div className="font-bold text-sm">Sample groups</div>
                <details className="text-[11px] text-gray-500 group"><summary className="cursor-pointer list-none hover:text-gray-700">Each group becomes one pooled track in the Groups view: coverage and junction reads summed over its samples, every arc labelled with a percentage instead of a read count. <span className="text-accent-700 group-open:hidden">▸ how the percentages are made</span></summary><div className="mt-0.5">At each intron of the reference model the events using its donor or acceptor compete, and every arc shows its share of their reads, so the labels of one intron add up to 100 %: canonical C, alternative site n, pseudo-exon (A + B) / 2 on both arcs, exon skipping S, intron retention (R5 + R3) / 2 from the unspliced reads through both boundaries. A skipping arc shows 2·S over the totals of the two introns it spans, the rMATS value 2·S / (I₁ + I₂ + 2·S) when nothing else competes there. Tooltips also give each event against the canonical junction alone.</div></details>
              </div>
              <button onClick={() => setShowGroupsDialog(false)} className="text-gray-400 hover:text-gray-700 text-lg leading-none px-1" title="Close (Esc)">×</button>
            </div>
            <div className="px-4 py-3 space-y-3 max-h-[60vh] overflow-y-auto">
              {groups.length === 0 && <div className="text-xs text-gray-500">No group yet. Create one and add samples to it; a sample belongs to one group at a time.</div>}
              {groups.map((g, gi) => {
                const color = g.color || TRACK_COLORS[gi % TRACK_COLORS.length];
                const nameOf = (sid: number) => runSamples.find(x => x.id === sid)?.name ?? tracks.find(x => x.sampleId === sid)?.sampleName ?? `#${sid}`;
                const free = runSamples.filter(x => !g.sampleIds.includes(x.id));
                return (
                  <div key={g.id} className="border border-gray-200 rounded-lg p-3">
                    <div className="flex items-center gap-2">
                      <input type="color" value={color} onChange={e => setGroupColor(g.id, e.target.value)} title="Colour of the group's track (click to change)"
                        className="w-5 h-5 p-0 border border-gray-300 rounded shrink-0 cursor-pointer bg-transparent" />
                      {g.color && <button onClick={() => setGroupColor(g.id, undefined)} className="text-[10px] text-gray-400 hover:text-gray-700" title="Back to the palette colour">default</button>}
                      <input value={g.name} onChange={e => renameGroup(g.id, e.target.value)} placeholder="Group name"
                        className={`${t.inp} border rounded px-2 py-1 text-sm font-semibold flex-1 min-w-0`} />
                      <span className="text-[11px] text-gray-500 whitespace-nowrap">{g.sampleIds.length} sample{g.sampleIds.length === 1 ? '' : 's'}</span>
                      <button onClick={() => deleteGroup(g.id)} className="text-xs text-red-600 hover:underline">delete</button>
                    </div>
                    <div className="flex flex-wrap items-center gap-1.5 mt-2">
                      {g.sampleIds.map(sid => (
                        <span key={sid} className="flex items-center gap-1 px-2 py-0.5 rounded-full text-xs border bg-gray-50 border-gray-300">
                          {nameOf(sid)}
                          <button onClick={() => removeFromGroup(g.id, sid)} className="text-gray-400 hover:text-red-500" title="Remove from the group">×</button>
                        </span>
                      ))}
                      <select value="" onChange={e => { const id = parseInt(e.target.value); if (id) addToGroup(g.id, id); }}
                        className={`${t.inp} border rounded px-1 py-0.5 text-xs`} title="Add a sample loaded in the page to this group">
                        <option value="">+ add sample…</option>
                        {free.map(x => {
                          const other = groups.find(o => o.id !== g.id && o.sampleIds.includes(x.id));
                          const gType = g.sampleIds.map(sid => sampleTypes?.[sid]).find(ty => ty === 'rna' || ty === 'dna');
                          const xType = sampleTypes?.[x.id];
                          const mixed = !!gType && (xType === 'rna' || xType === 'dna') && xType !== gType;
                          return <option key={x.id} value={x.id} disabled={mixed}>{x.name}{xType === 'dna' ? ' (DNA)' : ''}{mixed ? ' · cannot mix RNA and DNA in one group' : other ? ` (moves from ${other.name})` : ''}</option>;
                        })}
                      </select>
                    </div>
                  </div>
                );
              })}
            </div>
            <div className="flex flex-wrap items-center gap-2 px-4 py-3 border-t border-gray-200">
              <button onClick={addGroup} className={`${t.btn} px-3 py-1 font-medium`}>+ New group</button>
              <span className="text-[11px] text-gray-500">{runSamples.length} sample{runSamples.length === 1 ? '' : 's'} loaded in the page</span>
              <span className="ml-auto flex gap-2">
                <button onClick={() => setShowGroupsDialog(false)} className={`${t.btn} px-3 py-1`}>Close</button>
                <button onClick={() => { setShowGroupsDialog(false); setViewMode('groups'); }} disabled={!groups.some(g => g.sampleIds.length)}
                  className="px-3 py-1 text-xs rounded bg-accent-600 text-white disabled:opacity-40 hover:bg-accent-700 font-medium">Show groups</button>
              </span>
            </div>
          </div>
        </div>
      )}
      {trackMenuEl}
      {!compact && <div className="px-5 pb-3 flex flex-wrap items-center gap-2" data-track-foot>
        <button type="button" onClick={() => catApi.current?.('tracks')} data-add-track
          className="inline-flex items-center gap-1.5 h-[28px] px-2.5 rounded-[7px] border border-dashed border-slate-300 text-[12px] font-medium text-slate-600 hover:border-accent-300 hover:text-accent-700 hover:bg-accent-50"
          title="Add an annotation track (ClinVar, phyloP, CADD, GTEx, dbSNP…): opens the Annotations card">
          <Icon name="plus" size={13} />Add a track
        </button>
        <span className={`text-[11px] ${t.muted}`}>Click a track's <b className="font-semibold">⠿</b> grip for its menu, drag it to move the track · drag to pan · Ctrl + scroll to zoom</span>
        <button type="button" onClick={() => setShowHelp(v => !v)} aria-expanded={showHelp} data-help-toggle
          className="ml-auto inline-flex items-center gap-1 h-[24px] px-2 rounded-md text-[11.5px] font-medium text-accent-700 hover:bg-accent-50">
          {showHelp ? 'Hide' : 'All'} mouse gestures<Icon name="chev" size={12} className={showHelp ? 'rotate-180' : ''} />
        </button>
        {showHelp && (
          <dl className="w-full grid grid-cols-[max-content_1fr] max-[700px]:grid-cols-1 gap-x-4 gap-y-1 mt-1 px-3 py-2.5 rounded-lg bg-slate-50 border border-slate-200 text-[11.5px] text-slate-700" data-help>
            {([
              ['Drag', 'pan'],
              ['Ctrl + drag', 'zoom into a region'],
              ['Ctrl + scroll', 'zoom around the cursor'],
              ['Double-click', 'back to the whole gene'],
              ['Shift + drag', 'select a stretch: its length, whether it is a multiple of 3, the repeat inspector'],
              ['Click', 'the position, c. position and depths (again or Esc to close)'],
              ['Click an arc or an exon', 'its details: HGVS, frame, share against the canonical junction; depth-based exon usage'],
              ['Drag an arc up or down', 'change its height (its ends stay)'],
              ['Click a track\'s ⠿ grip', 'its menu: settings, move up or down, hide'],
              ['Drag a track\'s ⠿ grip', 'move the track; double-click a grip for the default order'],
              ['Zoomed in to the letters', 'click a base or drag over several to select them (Shift + click extends); right-click to create a variant and add it to the known variants'],
              ['Right-click a searched locus', 'remove its highlight'],
            ] as const).map(([k, v]) => <React.Fragment key={k}><dt className="font-semibold text-slate-900 whitespace-nowrap">{k}</dt><dd className="m-0">{v}</dd></React.Fragment>)}
          </dl>
        )}
      </div>}
    </div>
  );

  if (embedded) return content;
  return (
    <div className="fixed inset-0 bg-black/75 flex items-start justify-center p-4 z-50 overflow-y-auto">
      {content}
    </div>
  );
}
