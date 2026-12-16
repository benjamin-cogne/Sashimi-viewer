import type { TrackData } from '../../standalone/annotation';
import type { ClinvarVariant } from './clinvar';
import type { SvTranscript, DosageScore, Constraint } from './svGenes';
import type { MethylWindow } from '../../standalone/methylation';
import type { SignalInfo, SignalWindow } from '../../standalone/signal';
import type { PopulationSv } from './svPopulation';
import type { ArcSupport } from '../../standalone/arcSupport';
/**
 * Data source used by the Sashimi viewer. The web application implements it with the
 * FastAPI backend (see apiDataSource.ts); the standalone HTML viewer implements it in the
 * browser on top of local BAM/CRAM files and the UCSC / Ensembl REST APIs (src/standalone).
 */
import type { Breakpoint, RescuedClips, TranscriptData, SampleCoverage, BoundaryHint, ReadsResponse, AllTranscripts, GeneModel, ExonUsageResponse, ProteinDomain, CommonSnp, GtexTissue, GtexProfile, RegionHint, ProteinModelRef, KnownVariant, LibraryEvidence, VariantSite } from './types';

export interface SampleRef { id: number; name: string }

/**
 * Widest views whose reads the reads track loads (IGV's "visibility window"), chosen in the viewer; the default first.
 * The track draws at most a fixed number of reads, sampled over the window, so a wider window shows them sparser.
 */
export const READS_WINDOW_CHOICES_BP = [100_000, 250_000, 500_000, 1_000_000, 2_000_000] as const;
export const READS_WINDOW_DEFAULT_BP = READS_WINDOW_CHOICES_BP[0];
/** Widest region a reads request may cover: the widest view plus the pan margins the viewer adds (a quarter of it each side). */
export const READS_REGION_MAX_BP = READS_WINDOW_CHOICES_BP[READS_WINDOW_CHOICES_BP.length - 1] * 3 / 2;
/** A saved reads window, when it is one of the choices; otherwise the default. */
export const readsWindowOf = (bp: number | undefined): number =>
  (READS_WINDOW_CHOICES_BP as readonly number[]).includes(bp ?? 0) ? bp! : READS_WINDOW_DEFAULT_BP;

/** Noise handling of a reads request. */
export interface ReadsOptions {
  /** for long reads (median aligned length above 1 kb): indels shorter than this are neither called nor collapsed on */
  longReadMinIndel?: number;
  /** for long reads: floor of the alternate-allele fraction a site needs (their error rate makes the short-read threshold too low) */
  longReadMinVaf?: number;
  /** collapsed mode: two haplotypes per block by read-based phasing (default), or any number of consensus groups */
  haplotypes?: 2 | 'any';
  /** two haplotypes: from the file's haplotags (HP/PS) when the window has tagged reads ('auto', default), or always from the reads' own phasing */
  phaseSource?: 'auto' | 'reads';
  /** reads mode: each read's CpG calls from its MM / ML tags (`me`), for the methylation colours */
  methylation?: boolean;
  /**
   * reads mode: each read assigned to a haplotype by read-based phasing (`ph`, `pb`), as the collapsed mode phases them;
   * the source phases more reads than it returns (READS_PHASE_CAP) and returns `maxReads` of them, whole fragments
   */
  phase?: boolean;
  /** secondary alignments (0x100) among the reads too */
  secondary?: boolean;
  /** only the reads at least this long, as sequenced (readFilter.ts readLength), raw or collapsed; absent or 0: every read */
  minReadLength?: number;
  /**
   * collapsed mode: the reads split by transcript strand, `strands` naming the gene's under the reverse (dUTP) rule (read
   * 2 of a pair mapped on +, or read 1 or a single read mapped on −, is +). The answer is the gene's strand, phased or
   * grouped on its own reads; `anti` the opposite strand's, phased or grouped on its own.
   */
  strands?: 'plus' | 'minus';
  /**
   * reads mode: only the reads supporting this arc (arcSupport.ts), with their mates in the window; `maxReads` then caps
   * the supporting reads (every k-th kept) and `total` counts them all
   */
  support?: ArcSupport;
  /** drops the decoding and the fetch in flight when the caller no longer wants the answer (a pan that moved on); the promise then rejects with an AbortError */
  signal?: AbortSignal;
}
/** A full variant scan of a window (every read, tile by tile). */
export interface VariantScanOptions extends ReadsOptions {
  /** called after each tile with the fraction of the window scanned (0–1) */
  onProgress?: (fraction: number) => void;
}
/** Result of a full variant scan. */
export interface VariantScan {
  sites: VariantSite[];
  /** reads scanned (each counted once), scaled back up when the scan sampled */
  total: number;
  long_reads: boolean;
  /** set when a tile was deeper than the scan's budget: one read in `rate` was read, the counts scaled back */
  sampled?: { rate: number };
  /** reads over the window carrying a haplotag (HP): the file is phased, the sites have their counts by haplotype (`hap`) */
  haplotagged?: number;
}
/** Budget of a coverage request. */
export interface CoverageOptions {
  /** the part of the window that must be read whatever its depth (the visible view); the rest is margin the source may shrink */
  core?: { start: number; end: number };
  /**
   * What the margins may cost, in reads by the source's estimate: past it they shrink and `window` says how far they
   * went. The core is read in full whatever its depth. (A source that samples instead says so in `sampled`.)
   */
  maxReads?: number;
  /**
   * also collect the structural evidence: of a genomic library (true: deletions, split reads, soft clips, discordant
   * pairs), or of an RNA library ('rna': split reads and clipped reads placed by realignment only, its fusion junctions;
   * introns make its pairs look discordant and its CIGARs carry no structural deletion)
   */
  structural?: boolean | 'rna';
  /** count secondary alignments (0x100) too, in coverage, junctions and the structural evidence (IGV counts them); default primary and supplementary records only */
  secondary?: boolean;
  /** count only the reads at least this long, as sequenced (readFilter.ts), in coverage, junctions and the structural evidence; absent or 0: every read */
  minReadLength?: number;
  /** also split the window by transcript strand (`SampleCoverage.strands`), for a stranded RNA library */
  strands?: boolean;
  /** drops the decoding and the fetch in flight when the caller no longer wants the answer (a pan that moved on); the promise then rejects with an AbortError */
  signal?: AbortSignal;
  /**
   * Called with exact partial results while a deep window fills: coverage, junctions and spanning counts of the part
   * counted so far (`window`), the core first. The promise still resolves with the whole answer.
   */
  onProgress?: (partial: SampleCoverage) => void;
}

/** A gene lookup's options: `onLocus` hears where the gene is as soon as the lookup knows it, before its models arrive. */
export interface TranscriptLookupOptions { onLocus?: (locus: { chrom: string; start: number; end: number }) => void }

export interface SashimiDataSource {
  /** Displayed model of a gene (MANE Select / RefSeq Select). `hint` is the gene span when already known (skips the symbol lookup). */
  getTranscript(geneName: string, geneId?: string, hint?: RegionHint, opts?: TranscriptLookupOptions): Promise<TranscriptData>;
  getAllTranscripts(geneName: string, geneId?: string, hint?: RegionHint): Promise<AllTranscripts>;
  /** Coverage runs and junctions for a 0-based half-open window; `boundaries` asks for unspliced reads through those exon–intron boundaries too (junction ends are always counted). */
  getCoverage(sampleId: number, chrom: string, start: number, end: number, minMapq: number, boundaries?: BoundaryHint, opts?: CoverageOptions): Promise<SampleCoverage>;
  getReads(sampleId: number, chrom: string, start: number, end: number, minMapq: number, maxReads: number,
    mode: 'reads' | 'collapsed', minSupport: number, minVaf: number, opts?: ReadsOptions): Promise<ReadsResponse>;
  /** All samples that can be added as tracks. */
  getRunSamples(runId: number): Promise<SampleRef[]>;
  /** One comparison sample to load next to the primary one; may reject when none exists. */
  getRandomSample(runId: number, excludeId: number): Promise<SampleRef>;
  /** A custom genome's contigs (the locus box reads their names); null on a human build, or before they are read. */
  contigs?(): { name: string; length: number }[] | null;
  /** The user's annotation files, by name: one track each under the ruler (absent: none). */
  annotationTrackFiles?(): string[];
  /** The user's VCF files: each one's name, samples (a track each; none: one track of its sites) and annotation found. */
  vcfTrackFiles?(): { file: string; samples: string[]; annotation: string | null }[];
  /** A VCF file's header and its records overlapping a 0-based half-open window (`capped`: more were left unread). */
  /**
   * SpliceAI and Pangolin predictions of a variant from SpliceAI-lookup (1-based position; masked: scores for
   * interpretation, raw otherwise). A human build only.
   */
  getSplicePredictions?(chrom: string, pos: number, ref: string, alt: string, opts?: { distance?: number; masked?: boolean }): Promise<import('./spliceLookup').SplicePrediction>;
  getVcfRecords?(file: string, chrom: string, start: number, end: number): Promise<{ header: import('./vcfModel').VcfHeader; records: import('./vcfModel').VcfRecord[]; capped: boolean }>;
  /**
   * gnomAD frequencies of alleles (1-based VCF positions) from the gnomAD API, keyed by alleleKey(); null for an allele
   * gnomAD does not have. A human build only; onPartial reports the stretches read so far.
   */
  /**
   * Every mapped alignment record overlapping [start, end) (0-based half-open), none filtered (duplicates, QC-failed,
   * secondary and supplementary records included), in its light form: start, CIGAR, flags, NH tag. For tools that apply
   * their own read rules (the splicing signatures count as rMATS-turbo does). Null when the sample's file kind cannot
   * give records. The CIGAR is packed as BAM stores it (length << 4 | op).
   */
  getAlignmentRecords?(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }): Promise<{ start: number; ops: ArrayLike<number>; flags: number; nh: number | null }[] | null>;
  /**
   * The same records handed one at a time, read straight from a BAM's bytes (no record object built): start, flags, NH,
   * packed CIGAR (its first `n` entries; the array is reused). False when the sample is not a plain BAM.
   */
  visitBamRecords?(sampleId: number, chrom: string, start: number, end: number, visit: (start: number, flags: number, nh: number | null, ops: Uint32Array, n: number) => void, opts?: { signal?: AbortSignal }): Promise<boolean>;
  /** base-wise conservation (phyloP, 100 vertebrates) of [start, end), a value a base (NaN: none); the track read */
  /** The UCSC multiz 100-way vertebrate alignment over a window (at most a few kb): a base of each species under each human base (multiz.ts) */
  /** a variant database's variant behind one of its records (the database is one of vcfTrackFiles: variantDb.ts); null for any other */
  /** the VCF file that is a variant database (variantDb.ts) */
  isVariantDb?(file: string): boolean;
  dbVariantOf?(file: string, rec: import('./vcfModel').VcfRecord): import('../../standalone/variantDb').DbVariant | null;
  getMultiz?(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }): Promise<import('./multizLogo').MultizLike>;
  getConservation?(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; /** phyloP (default) or phastCons */ score?: 'phylop' | 'phastcons' }): Promise<{ start: number; values: Float32Array; track: string }>;
  /** the signal files (bedGraph, bigWig) of the page: each a track under the gene model */
  signalTrackFiles?(): SignalInfo[];
  /** a signal file's values over a window, at `resolution` bases (merged into bins of it past ~200,000 intervals) */
  getSignal?(file: string, chrom: string, start: number, end: number, resolution: number, opts?: { signal?: AbortSignal }): Promise<SignalWindow | null>;
  /** reads a sample's alignments over a window ahead of the coverage request that will ask for them (a gene being opened) */
  warmCoverage?(sampleId: number, chrom: string, start: number, end: number, opts?: { structural?: boolean | 'rna'; secondary?: boolean; strands?: boolean; minReadLength?: number }): Promise<void>;
  /** ENCODE's candidate cis-regulatory elements (registry v4, UCSC) over a window; GRCh38 only */
  getCcres?(chrom: string, start: number, end: number): Promise<import('./ccre').Ccre[]>;
  /** the CADD track: PHRED (v1.7) of every substitution of every base of [start, end), an array an alternate base (NaN: none) */
  getCaddBases?(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }): Promise<{ start: number; values: Record<'A' | 'C' | 'G' | 'T', Float32Array> }>;
  /** CADD PHRED scores (v1.7) of alleles, by alleleKey (null: CADD has none for it), for those a VCF does not score */
  getCaddScores?(chrom: string, alleles: { pos: number; ref: string; alt: string }[], opts?: { signal?: AbortSignal }): Promise<Map<string, number | null>>;
  getGnomadFrequencies?(chrom: string, alleles: { pos: number; ref: string; alt: string }[], opts?: { signal?: AbortSignal; onPartial?: (done: number, total: number, found: Map<string, import('./vcfModel').GnomadFreq | null>) => void }): Promise<Map<string, import('./vcfModel').GnomadFreq | null>>;
  /** Every entity of each annotation file overlapping a 0-based half-open window, file by file. */
  getAnnotationTracks?(chrom: string, start: number, end: number): Promise<TrackData[]>;
  /** Gene names of the user's annotation files starting with a typed prefix (the gene box). */
  suggestGenes?(prefix: string, n?: number): string[];
  /** Genes overlapping a 1-based inclusive region with their canonical transcript, `exclude` (name or id) left out. */
  getRegionGenes(chrom: string, start: number, end: number, exclude?: string): Promise<GeneModel[]>;
  /**
   * Median depth and read count of each exon (0-based half-open) for every sample of the run,
   * the cohort that normalises exon usage. `strand` is the gene strand (sense reads only when the
   * library is detected as stranded).
   */
  getExonUsage(runId: number, chrom: string, strand: number, exons: [number, number][], minMapq: number): Promise<ExonUsageResponse>;
  /** Reference sequence (+ strand, upper case) of a 0-based half-open window; null when no reference is available. */
  getReference(chrom: string, start: number, end: number): Promise<string | null>;
  /** Protein domains (UniProt / Pfam) of a coding model, amino-acid coordinates. */
  getProteinDomains(model: ProteinModelRef): Promise<ProteinDomain[]>;
  /**
   * Every variant site above `minVaf` in a 0-based half-open window, from the reads of the window: scanned tile
   * by tile so the window can be as wide as the coverage window. A tile deeper than the source's budget is
   * sampled systematically (VAFs are unchanged, counts scaled back) and `sampled` says so. Absent when the
   * source cannot scan (no alignment file behind the sample).
   */
  getVariantSites?(sampleId: number, chrom: string, start: number, end: number, minMapq: number, minVaf: number, opts?: VariantScanOptions): Promise<VariantScan>;
  /** CpG methylation of a window from the reads' MM / ML tags (long reads), per haplotag; counted once and kept (methylation.ts) */
  getMethylation?(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; onProgress?: (fraction: number) => void }): Promise<MethylWindow>;
  /** the viewer no longer shows these: what was counted and kept for them (every sample) can be dropped */
  release?(what: 'methylation' | 'variants' | 'records'): void;
  /**
   * Clipped reads of a sample rescued at breakpoints seen in other samples (their clipped bases matching the reference
   * at the other end): scanned around the breakpoint ends only. Absent when the source has no alignment file.
   */
  rescueClips?(sampleId: number, chrom: string, breakpoints: Breakpoint[], minMapq: number): Promise<RescuedClips[]>;
  /**
   * The primary record of a read (the one carrying the whole sequence, soft-clipped) at a known 0-based start, for
   * the bases a supplementary record hard-clipped; null when not found. Absent when the source has no alignment file.
   */
  getPrimaryRecord?(sampleId: number, chrom: string, start: number, name: string): Promise<{ seq: string; flags: number; cigar: string } | null>;
  /** Library type of a sample from what the source knows before any read is decoded (the aligner named in the header); absent when it cannot tell. */
  getLibraryType?(sampleId: number): Promise<LibraryEvidence>;
  /** Variants previously identified in a sample (clinical indication, diagnostic, chromosome map); absent when the source has no such record. */
  getKnownVariants?(sampleId: number): Promise<KnownVariant[]>;
  /** Every RefSeq NM_ model overlapping a 0-based half-open window, with its MANE / RefSeq Select status (the SV cartoon's genes). */
  getRegionTranscripts?(chrom: string, start: number, end: number): Promise<SvTranscript[]>;
  /**
   * ClinGen dosage scores and gnomAD LoF constraint of genes of a window; `notes` says where each came from and what
   * could not be had. Each part fails on its own: a missing one leaves its map empty.
   */
  getGeneAnnotations?(chrom: string, start: number, end: number, symbols: string[]): Promise<{ dosage: Map<string, DosageScore>; constraint: Map<string, Constraint>; notes: string[] }>;
  /** The cytogenetic bands of a chromosome (ISCN of a rebuilt SV); absent when the source has none. */
  getCytobands?(chrom: string): Promise<{ start: number; end: number; name: string; stain: string }[]>;
  /** CNV regions of the general population (DGV Gold Standard) overlapping a 0-based half-open window. */
  getPopulationSvs?(chrom: string, start: number, end: number): Promise<PopulationSv[]>;
  /** ClinVar variants classified pathogenic / likely pathogenic overlapping a 0-based half-open window (SVs ≥ 50 bp, or the shorter ones). */
  getClinvar?(which: 'sv' | 'snv', chrom: string, start: number, end: number, opts?: { /** variants of uncertain significance too */ vus?: boolean }): Promise<ClinvarVariant[]>;
  /** Common variants (dbSNP 155 common via UCSC, Ensembl fallback) overlapping a 0-based half-open window. */
  getCommonSnps(chrom: string, start: number, end: number): Promise<CommonSnp[]>;
  /** GTEx tissues available for tissue tracks (rejects when GTEx cannot be used, e.g. GRCh37). */
  getGtexTissues(): Promise<GtexTissue[]>;
  /** Median junction / exon profile of the gene in one tissue. */
  getGtexProfile(geneName: string, geneId: string | undefined, tissue: GtexTissue): Promise<GtexProfile>;
}
