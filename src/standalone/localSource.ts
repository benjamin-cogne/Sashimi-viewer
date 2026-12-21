/**
 * SashimiDataSource over local BAM/CRAM files, decoded in the browser with the GMOD
 * libraries. Nothing from the alignment files leaves the machine; only gene lookups and
 * reference-sequence requests go to the UCSC API (Ensembl REST as fallback), unless a local
 * FASTA is given.
 */
import { VariantDbVcf, type VariantDb, type DbVariant } from './variantDb';
import type { VcfRecord } from '../components/sashimi/vcfModel';
import { multizWindow } from './multiz';
import { SharedBudget } from '@gmod/shared-read-cache';
import { BamFile } from '@gmod/bam';
import { IndexedCramFile, CraiIndex } from '@gmod/cram';
import { IndexedFasta, BgzipIndexedFasta } from '@gmod/indexedfasta';
import { forgetRemote, handleOf, readBytes, sameSource, type SampleFile } from './remote';
import { unzip, unzipChunkSlice } from '@gmod/bgzf-filehandle';
import type { AlignedRead, AllTranscripts, BoundarySpanning, ExonUsageResponse, GeneModel, GtexProfile, GtexTissue, KnownVariant, LibraryEvidence, ProteinDomain, ProteinModelRef, ReadsResponse, RegionHint, SampleCoverage, BoundaryHint, SampleExonDepths, TranscriptData, VariantSite } from '../components/sashimi/types';
import { type TranscriptLookupOptions, READS_REGION_MAX_BP, type CoverageOptions, type ReadsOptions, type SashimiDataSource, type SampleRef, type VariantScan, type VariantScanOptions } from '../components/sashimi/datasource';
import type { Breakpoint, RescuedClips } from '../components/sashimi/types';
import { OUTWARD_MIN_BP, RESCUE_MIN_CLIP, RESCUE_TOLERANCE_BP, SV_MIN_DELETION, clipEnds, cramCigar, cramMismatches, detectStrandness, encodeRead, exonDepth, hasRealignableClips, hasRescuableClips, keepFlags, keepFlagsWith, longestPlaceableInsertion, rescueClipEnds, strandKeeper, structuralEvidence, type RawRead, type StrandnessCall } from './alignments';
import { CoverageState, Layer, mapqThreshold, packCigar, readSlice, strandSlices, type CoverageSlice } from './coverage';
import { AlleleLayer, AlleleState, refWindow, sitesFromCounts, type RefWindow } from './alleles';
import { MethylCounts, MethylState, countRead, cpgSites, methylBlocks, methylWindow, newModScratch, visitReadCalls, type MethylWindow } from './methylation';
import { addsMates, minLengthOf, opsReadLength, rawReadLength, supportsRaw } from './readFilter';
import { nameHash } from './mates';
import { READS_PHASE_CAP, answerReads, isLongRead } from './readsWindow';
import { fileKind, type ProviderHost, type SampleKind, type SampleProvider } from './fileKinds';
import type { GenomeBuild, Assembly } from './ensembl';
import { humanBuild } from './ensembl';
import type { Annotation, TrackData } from './annotation';
import { canonicalContig, resolveContig } from '../components/sashimi/geometry';
import type { VcfFile } from './vcf';
import { assemblyOfHeader, chromLength, type AssemblyCall } from './assembly';
import { getAllTranscripts, getProteinDomains, getReference, getRegionGenes, getTranscript, getRegionTranscripts, getDosageScores, getCytobands, getDgvGold, getClinvar, getDifficultRegions, getCcres } from './ucsc';
import { parseDgvItem, type PopulationSv } from '../components/sashimi/svPopulation';
import { getConstraint } from './gnomad';
import { gnomadFrequencies } from './gnomadFreq';
import { splicePredictions } from './spliceLookupApi';
import type { GnomadFreq } from '../components/sashimi/vcfModel';
import type { SvTranscript, DosageScore, Constraint } from '../components/sashimi/svGenes';
import { getCommonSnps } from './snps';
import { getGtexProfile, getGtexTissues } from './gtex';
import { caddBases, caddScores } from './cadd';
import { conservation } from './conservation';
import type { SignalFile, SignalInfo, SignalWindow } from './signal';

export interface LocalSample { id: number; name: string; /** 'bam', 'cram', or a registered file kind (fileKinds.ts) */ kind: SampleKind; /** a file of this computer, or a file at a URL (remote.ts) */ file: SampleFile; index: SampleFile; /** paths relative to the run folder, when the files came from one */ path?: string; indexPath?: string; /** a sample of an exported page: no file, its regions are embedded in the page */ embedded?: boolean; /** RNA-seq or genomic DNA, and how that was decided */ lib?: LibraryEvidence; /** the file is being opened (header and index read) */ pending?: boolean; /** the build it was aligned on, from its header (assembly.ts); null: not told */ asm?: AssemblyCall | null }
export interface ReferenceChoice { build: Assembly; fasta?: { fa: SampleFile; fai: SampleFile; gzi?: SampleFile } }

/** a sample's read depth from its index (LocalDataSource.indexDepth): per primary chromosome (chr1…chrY), bytes per bp of bins of `bin` bp from 0 */
export interface IndexDepth {
  bin: number; source: 'BAI' | 'CRAI'; chroms: { chrom: string; v: Float64Array }[];
  /** the bytes a read of a few kb costs, by the index: a BAI's 16 kb tile at the median bytes per bp plus a BGZF block; a CRAM's median slice (the read check's estimate) */
  windowBytes: number;
  /** the compressed bytes of each chromosome's reads, by the index (what reading them all costs: the shallow-sequencing scan) */
  bytes: Map<string, number>;
  /** what `v` counts per bp: reads (a BAI with each chromosome's mapped reads), else compressed bytes; slices for a CRAM */
  unit?: 'reads' | 'bytes' | 'slices';
  /** a BAI's tiles measured to the byte inside their BGZF blocks (not rounded to whole blocks) */
  subBlock?: boolean;
}

type Opened =
  | { kind: 'bam'; bam: BamFile; refNames: string[]; header: string }
  | { kind: 'cram'; cram: IndexedCramFile; refNames: string[]; header: string };

/**
 * Library type from the SAM header: the aligner named in the @PG lines (program name and command line).
 * Spliced aligners mean RNA-seq, genome aligners mean DNA; DRAGEN does both and says which on its command line.
 */
export function classifyHeader(header: string): LibraryEvidence {
  const lines = header.split('\n');
  // a DRAGEN hash-table build is how the reference index was made, not how this file was aligned: its options name the
  // RNA, HLA and methylation tables it builds whatever the run (--ht-build-rna-hashtable=true on a genome alignment)
  const pg = lines.filter(l => l.startsWith('@PG') && !/\tID:\s*Hash Table Build|--build-hash-table|--ht-reference/i.test(l));
  // one line per program call, so a pattern stays within its line: a merged long-read BAM can carry tens of thousands of
  // @PG lines (one per chunk), and a pattern free to run across all of them (minimap2 … splice) took minutes
  const text = [...new Set(pg.map(l => l.replace(/\t(?:ID|PP|VN):[^\t]*/g, '')))].join('\n').toLowerCase();
  const name = (re: RegExp) => re.test(text);
  if (name(/\bstar\b|starsolo|hisat2|hisat|tophat|\bsubjunc\b|gsnap|olego|mapsplice|crac\b/) || name(/minimap2[^\n]*(-ax? ?splice|-x ?splice)/) || name(/dragen[^\n]*--enable-rna(?:\s+|=)(?:true|1)\b/))
    return { type: 'rna', source: 'header', note: `spliced aligner in the header: ${pgName(pg)}` };
  if (name(/\bbwa\b|bwa-mem2|bwa mem|bowtie2|bowtie|minimap2|isaac|novoalign|ngmlr|winnowmap|pbmm2|dragen/))
    return { type: 'dna', source: 'header', note: `genome aligner in the header: ${pgName(pg)}` };
  // Oxford Nanopore: the basecalling model (dorado writes it in the read group, DS:basecall_model=…, and on its command
  // line): rna002 / rna004 are direct RNA, dna_r9 / dna_r10 DNA (a cDNA library is basecalled as DNA, and is told by a
  // spliced aligner above, or by its reads)
  const rg = lines.filter(l => l.startsWith('@RG')).join('\n').toLowerCase();
  const model = /basecall_model=([^\s\t]+)/.exec(rg)?.[1] ?? /\b((?:rna00\d|dna_r\d+(?:\.\d+)*)[\w.@-]*)/.exec(text)?.[1];
  if (model && /^rna00\d/.test(model)) return { type: 'rna', source: 'header', note: `direct RNA basecalling model in the header: ${model}` };
  if (model && /^dna_r/.test(model)) return { type: 'dna', source: 'header', note: `DNA basecalling model in the header: ${model}` };
  // aligned by MinKNOW without naming its aligner or model: MinKNOW aligns genomic runs; the reads correct it otherwise
  if (name(/\bminknow\b|\bdorado\b|\bguppy\b/)) return { type: 'dna', source: 'header', note: `Oxford Nanopore run aligned by ${pgName(pg)}, no spliced aligner named: taken as DNA until the reads say otherwise` };
  if (!pg.length) return { type: 'unknown', source: 'none', note: 'no @PG line in the header' };
  return { type: 'unknown', source: 'none', note: `aligner not recognised: ${pgName(pg)}` };
}
const pgName = (pg: string[]): string => {
  const names = pg.map(l => (/\tPN:([^\t]+)/.exec(l)?.[1] ?? /\tID:([^\t]+)/.exec(l)?.[1] ?? '').trim()).filter(Boolean);
  return [...new Set(names)].slice(0, 3).join(', ') || 'unnamed program';
};

const MAX_REGION_BP = 5_000_000;
/** a CRAM read without a FASTA: the reference of a stretch up to this long is asked at once before its slices (warmCramReference), with this margin on each side */
const CRAM_REF_WARM_BP = 6_000_000, CRAM_REF_WARM_MARGIN = 64_000;
const MAX_READS_REGION_BP = READS_REGION_MAX_BP;

// ---------------- Deep regions ----------------
// A very deep library (targeted RNA-seq, a highly expressed gene) can hold millions of records over one gene,
// and decoding them all froze the page. Requests are therefore budgeted: the window is sized from the index
// before anything is decoded and records are scanned tile by tile with only the fields the filter needs. Coverage,
// junctions, variant sites and methylation count every read; the reads track and the exon-usage scans keep, past a
// cap, every k-th read (k = 2, 4, 8…).
/** Reads decoded per exon for the exon-usage statistics (fractions and medians only need a sample). */
const EXON_USAGE_MAX_READS = 100_000;
/** widest window whose reference is fetched from the web APIs to place clipped sequences (a local FASTA has no limit) */
const REALIGN_MAX_BP = 500_000;
/**
 * How far on each side of the window an RNA library's clipped bases are looked for (its fusion partners, a gene the
 * junction reaches across a deletion, a duplication or an inversion) with a FASTA; through the web APIs the window and
 * both sides stay within REALIGN_MAX_BP. Beyond STAR's default longest intron (589,824 bp).
 */
const RNA_REALIGN_FLANK_BP = 1_000_000;
/** bases read on each side of a breakpoint end when rescuing another sample's clipped reads (longer than a short read, shorter than most long-read clips matter) */
const RESCUE_SPAN_BP = 400;
/**
 * A window is scanned in tiles so that one tile's decoded records can be released before the next is read.
 * The tile is sized from the index (see tileSize) so that about TILE_RECORDS records are decoded at a time
 * whatever the depth: the read cap bounds what a scan *keeps*, never what the library decodes, so a fixed
 * 250 kb tile over a capture panel at a few thousand × materialises millions of records at once.
 * A tile is also decoded in one go on the page's thread, so its size is the longest the page freezes while
 * a window is read: 20 000 records is ~60 ms of decoding (50 000 left 100–380 ms frames when zooming out
 * on 120× genome-like data) at the same throughput (1.9 s against 2.0 s for 1.4 Mb). Deep data sit at the
 * MIN_TILE_BP floor anyway, where this changes nothing.
 */
const TILE_RECORDS = 20_000;
/**
 * The floor is the BAI linear-index interval, 16 kb. A query cannot start reading later than the first
 * record that may overlap its 16 kb bin, so a narrower tile re-inflates (and copies out of the inflater)
 * up to 16 kb of data it has no use for, once per tile. Measured on a 1.5 M-read RNA gene at ~100 000×:
 * 2 kb tiles took 19.6 s against 3.2 s for 16 kb ones — the extra time all in BGZF chunk inflation
 * and buffer copies, not in the records.
 */
const MAX_TILE_BP = 250_000, MIN_TILE_BP = 16_384;
/** Compressed bytes per record assumed before a file has been scanned once (a scan then calibrates it). */
const BYTES_PER_READ: Record<'bam' | 'cram', number> = { bam: 60, cram: 30 };
/** Margins are halved while the window looks too deep; below this they are dropped altogether. */
const MIN_MARGIN_BP = 2_000;
/**
 * Reads the margins of a coverage request may cost, by the index's estimate, unless the caller says
 * otherwise. The view itself is always read in full and exactly; margins only make panning free, so
 * past this they shrink (about 5–10 s of decoding on one thread, measured at 200–400 k reads/s).
 */
const DEFAULT_MARGIN_READS = 2_000_000;
/** Longest stretch of one chromosome whose counts a sample keeps; a request further away starts over. */
const COVERAGE_MAX_SPAN = 8_000_000;
/** Counts kept across all samples; the least recently used samples' are dropped past it. */
const COVERAGE_CACHE_BYTES = 256 * 1024 * 1024;
/** A request this close to what a sample has counted extends it (the gap is decoded) rather than starting over. */
const COVERAGE_MIN_GAP = 100_000;
/** Longest stretch of one chromosome whose allele counts a sample keeps (they weigh ~9× the coverage counts per base). */
const ALLELE_MAX_SPAN = 4_000_000;
/** Widest window whose methylation is asked at once, longest stretch a sample keeps, and the counts kept across samples. */
export const METHYL_MAX_BP = 2_000_000;
const METHYL_MAX_SPAN = 6_000_000, METHYL_CACHE_BYTES = 256 * 1024 * 1024;
/** Allele counts kept across all samples; the least recently used samples' are dropped past it. */
const ALLELE_CACHE_BYTES = 384 * 1024 * 1024;
/** Partial coverage is handed to the caller at most this often while a deep view fills. */
const PROGRESS_MS = 200;
/**
 * Decoded records the alignment libraries keep, all files of this data source together (the page and the variant
 * worker each have one). The libraries default to 1 GB per file, sized for a genome browser that decodes the same
 * chunks again at every pan; here coverage, variants and methylation are counted once into states of their own, and
 * only the reads track reads a window again, so the cache mostly held chunks nothing would reuse: 210 MB on a
 * 1 000× gene before any read was shown, times two (page and worker), times every sample. One budget across files
 * (SharedBudget: the least recently used chunk of any file goes first), and a chunk not looked at for
 * RECORD_CACHE_IDLE_MS dropped, so a parked tab gives it back.
 */
const RECORD_CACHE_BYTES = 128 * 1024 * 1024, RECORD_CACHE_IDLE_MS = 45_000;

/**
 * Uniform access to one decoded record of either library. Nothing heavy (name, sequence, qualities) is touched
 * unless `raw` is asked for a full record: BAM records decode their fields on demand, so a scan that reads only
 * flags and MAPQ stays cheap even over millions of records.
 */
interface RecordView<R> {
  start(r: R): number;
  flags(r: R): number;
  /** the read name (QNAME) */
  name(r: R): string;
  mapq(r: R): number;
  nh(r: R): number | null;
  /** the CIGAR packed as BAM stores it (length << 4 | op) */
  ops(r: R): ArrayLike<number>;
  /** reference id of the mate, −1 when none */
  mateRef(r: R): number;
  /** 0-based start of the mate */
  matePos(r: R): number;
  tlen(r: R): number;
  sa(r: R): unknown;
  /** the read's bases as character codes into `buf.a` (grown when too short); returns their number, 0 without a sequence */
  seqCodes(r: R, buf: { a: Uint8Array }): number;
  /** base qualities, null when the record has none */
  quals(r: R): ArrayLike<number> | null;
  /** the base-modification tags (MM / ML, or the legacy Mm / Ml), null when the record has none */
  mods(r: R): { mm: string; ml: ArrayLike<number> | null; mn: number | null } | null;
  /** the haplotag of a record of a phased file (HP, PS), nothing when untagged */
  hap(r: R): { hp?: number; ps?: number };
  /** `light` leaves out name, sequence and qualities (coverage only needs the alignment blocks); `structural` adds the pair and SA fields. */
  raw(r: R, light: boolean, structural: boolean, refNames: string[]): RawRead;
}
/** The MM / ML tags of a record (the legacy Mm / Ml names too), with MN (the SEQ length they describe) when present. */
const modTags = (get: (tag: string) => unknown): { mm: string; ml: ArrayLike<number> | null; mn: number | null } | null => {
  const mm = get('MM') ?? get('Mm');
  if (typeof mm !== 'string' || !mm) return null;
  const ml = get('ML') ?? get('Ml');
  return { mm, ml: ml != null && typeof ml === 'object' && 'length' in (ml as object) ? ml as ArrayLike<number> : null, mn: tagNumber(get('MN')) };
};
/** The haplotag of a record of a phased file: HP (haplotype), PS (phase set), PC (confidence); nothing when untagged. */
const haplotag = (get: (tag: string) => unknown): { hp?: number; ps?: number; pc?: number } => {
  const hp = tagNumber(get('HP'));
  if (hp == null || hp <= 0) return {};
  const ps = tagNumber(get('PS')), pc = tagNumber(get('PC'));
  return { hp, ...(ps != null ? { ps } : {}), ...(pc != null ? { pc } : {}) };
};
const mateFields = (chromOf: (id: number) => string, mateId: number, matePos: number, tlen: number, sa: unknown) => ({
  tlen, mateChrom: mateId >= 0 ? canonicalContig(chromOf(mateId)) : '', matePos: mateId >= 0 ? matePos : undefined, sa: typeof sa === 'string' ? canonicalSa(sa) : null,
});
/** an SA tag's sequence names as the viewer names them (NC_000005.10,… → chr5,…) */
const canonicalSa = (sa: string) => (sa.includes('NC_') ? sa.split(';').map(e => { const k = e.indexOf(','); return k > 0 ? canonicalContig(e.slice(0, k)) + e.slice(k) : e; }).join(';') : sa);
/** A CIGAR with a soft clip of RESCUE_MIN_CLIP bases or more: the light structural scan decodes this record's sequence (split reads' too) so the clip can be placed by realignment or rescued at a known breakpoint. */
const CLIP_RE = new RegExp(`(?:^|[A-Z=])(\\d+)S`, 'g');
const bigClip = (cigar: string) => { CLIP_RE.lastIndex = 0; let m: RegExpExecArray | null; while ((m = CLIP_RE.exec(cigar))) if (parseInt(m[1]) >= RESCUE_MIN_CLIP) return true; return false; };
/** Widest insertion checked as a tandem copy (the reference read around the window grows by as much). */
const TANDEM_MAX_BP = 50_000;
/** A CIGAR insertion of SV_MIN_DELETION or more: its bases are kept too, to tell a tandem copy (alignments.ts). */
const INS_RE = /(\d+)I/g;
const bigInsertion = (cigar: string) => { INS_RE.lastIndex = 0; let m: RegExpExecArray | null; while ((m = INS_RE.exec(cigar))) if (parseInt(m[1]) >= SV_MIN_DELETION) return true; return false; };
/** BAM 4-bit base codes (SAM spec: =ACMGRSVTWYHKDBN) as character codes. */
const NIBBLE_CODES = Uint8Array.from('=ACMGRSVTWYHKDBN', c => c.charCodeAt(0));
const BAM_VIEW: RecordView<any> = {
  start: r => r.start, flags: r => r.flags, name: r => r.name ?? '', mapq: r => r.mq ?? 255, nh: r => tagNumber(r.getTag('NH')),
  ops: r => r.NUMERIC_CIGAR, mateRef: r => r.next_refid, matePos: r => r.next_pos, tlen: r => r.template_length, sa: r => r.getTag('SA'),
  seqCodes: (r, buf) => {
    const n = r.seq_length ?? 0;
    if (!n) return 0;
    if (buf.a.length < n) buf.a = new Uint8Array(n * 2);
    const packed: Uint8Array = r.NUMERIC_SEQ, a = buf.a;
    for (let i = 0; i < n; i++) { const b = packed[i >> 1]; a[i] = NIBBLE_CODES[i & 1 ? b & 15 : b >> 4]; }
    return n;
  },
  quals: r => r.qual ?? null,
  mods: r => modTags(t => r.getTag(t)),
  hap: r => haplotag(t => r.getTag(t)),
  raw: (r, light, structural, refNames) => {
    const sa = structural ? r.getTag('SA') : undefined;
    // split reads (SA tag) too: their bases are the signature of the junction they cross, and a read whose clipped part
    // was aligned elsewhere at MAPQ 0 is rescued as a clipped read (alignments.ts rescueClipEnds)
    const withSeq = !light || (structural && (bigClip(r.CIGAR) || bigInsertion(r.CIGAR)));
    // the name ties the parts of a split read, and the two mates of a pair, together: kept in the light structural scan
    return { name: light && !structural ? '' : r.name, start: r.start, cigar: r.CIGAR, seq: withSeq ? r.seq : '', qual: light ? null : r.qual, flags: r.flags, mapq: r.mq ?? 255, nh: tagNumber(r.getTag('NH')),
      ...(light ? {} : { ...haplotag(tag => r.getTag(tag)), mods: modTags(t => r.getTag(t)) }),
      ...(structural ? mateFields(id => refNames[id] ?? '', r.next_refid, r.next_pos, r.template_length, sa) : {}) };
  },
};
/**
 * A CRAM record's bases. @gmod/cram stores only the differences from the reference and rebuilds the read in
 * getReadBases(); its `readBases` property stays undefined until that has been called.
 */
const cramBases = (r: any): string => (typeof r.getReadBases === 'function' ? r.getReadBases() : r.readBases) ?? '';
const CRAM_VIEW: RecordView<any> = {
  start: r => r.start, flags: r => r.flags, name: r => r.readName ?? '', mapq: r => r.mappingQuality ?? 255, nh: r => tagNumber(r.getTag('NH')),
  ops: r => packCigar(cramCigar(r.readFeatures, r.readLength, r.lengthOnRef ?? 0)),
  mateRef: r => r.nextSequenceId ?? -1, matePos: r => r.nextStart ?? 0, tlen: r => r.templateLength ?? r.templateSize ?? 0, sa: r => r.getTag('SA'),
  seqCodes: (r, buf) => {
    const seq = cramBases(r);
    if (buf.a.length < seq.length) buf.a = new Uint8Array(seq.length * 2);
    for (let i = 0; i < seq.length; i++) buf.a[i] = seq.charCodeAt(i);
    return seq.length;
  },
  quals: r => r.qualityScores ?? null,
  mods: r => modTags(t => r.getTag(t)),
  hap: r => haplotag(t => r.getTag(t)),
  raw: (r, light, structural, refNames) => {
    const feats = r.readFeatures as any;
    const qual = r.qualityScores ?? null;
    const cigar = cramCigar(feats, r.readLength, r.lengthOnRef ?? 0);
    const sa = structural ? r.getTag('SA') : undefined;
    const withSeq = !light || (structural && (bigClip(cigar) || bigInsertion(cigar)));
    return { name: light && !structural ? '' : (r.readName ?? ''), start: r.start, cigar, seq: withSeq ? cramBases(r) : '', qual: light ? null : qual, flags: r.flags, mapq: r.mappingQuality ?? 255, nh: tagNumber(r.getTag('NH')),
      mismatches: light ? undefined : cramMismatches(feats, qual),
      ...(light ? {} : { ...haplotag(tag => r.getTag(tag)), mods: modTags(t => r.getTag(t)) }),
      ...(structural ? mateFields(id => refNames[id] ?? '', r.nextSequenceId ?? -1, r.nextStart ?? 0, r.templateLength ?? r.templateSize ?? 0, sa) : {}) };
  },
};

/** Result of a budgeted scan: `kept` holds every `rate`-th of the `total` reads that passed the filters. */
interface Scan { total: number; rate: number; kept: RawRead[] }
/** What a scan needs beyond its window: the structural fields of each record, and the caller's abort signal. */
interface ScanOptions {
  structural?: boolean; signal?: AbortSignal;
  /** secondary alignments (0x100) kept too */
  secondary?: boolean;
  /**
   * only the records it accepts, tested on their light form (no sequence decoded for the others) before the sampling;
   * `full` decodes the record whole (bases, qualities, CRAM substitutions) for a test that needs them
   */
  filter?: (light: RawRead, full: () => RawRead) => boolean;
  /** sample fragments rather than reads: the two mates of a pair are kept or dropped together (see `scan`) */
  pairs?: boolean;
  /** every mapped record, whatever its flags (duplicates, QC-failed, secondary, supplementary) and MAPQ */
  allMapped?: boolean;
  /** only start, flags, NH and the packed CIGAR of each record kept (`ops`), nothing else decoded */
  bare?: boolean;
}

/** BGZF blocks inflated at a time when a splicing signature reads its windows (visitBamRecords): a batch past the window is the most inflated for nothing */
const SIGNATURE_INFLATE_BLOCKS = 4;
/** Rejects with the standard AbortError once the caller has given up on the request. */
function throwIfAborted(signal?: AbortSignal): void {
  if (signal?.aborted) throw new DOMException('Request aborted', 'AbortError');
}
/** An error that only says the request was given up (ours, or a library's on the same signal). */
const isAbortError = (e: unknown) => (e as { name?: string } | null)?.name === 'AbortError';
/**
 * Hands the thread back to the browser between tiles, so a deep window keeps painting and the buttons
 * stay clickable while it is read. scheduler.yield() is Chromium-only (Chrome / Edge 129+), hence the fallback.
 */
const yieldToUi = (): Promise<void> => {
  const s = (globalThis as { scheduler?: { yield?: () => Promise<void> } }).scheduler;
  return s?.yield ? s.yield() : new Promise<void>(resolve => { setTimeout(resolve, 0); });
};

/** The name a file gives `chrom` among its `names`: as asked, or with the "chr" prefix added or dropped; null when absent. */
/** A sequence name matched to a file's (FASTA, BAM, CRAM): exact, `chr` added or dropped, M / MT, then ignoring case (resolveContig). */
export function resolveName(names: string[], chrom: string): string | null {
  return resolveContig(names, chrom);
}

function tagNumber(v: unknown): number | null {
  return typeof v === 'number' && Number.isFinite(v) ? v : null;
}
/** Long reads (ONT, PacBio): the median aligned length of the window's reads is above 1 kb. */
/** Adds the pair fields of a paired, mate-mapped record to its encoded read: mate start, template length, mate chromosome when it differs. */
/**
 * The CpG calls of each read (`me`: position, P(5mC), flat), for the methylation colours of the reads track; the
 * same rules as the counting (reference CpGs only, both strands on the C of the + strand, MN / hard-clip check).
 */
function readMethylation(reads: AlignedRead[], raw: RawRead[], cpgs: Int32Array): void {
  const sc = newModScratch();
  let codes = new Uint8Array(4096);
  raw.forEach((r, i) => {
    const m = r.mods, n = r.seq.length;
    if (!m || !n || !keepFlags(r.flags)) return;
    const ops = packCigar(r.cigar);
    if (m.mn != null ? m.mn !== n : ops.some(v => (v & 15) === 5)) return;
    if (codes.length < n) codes = new Uint8Array(n * 2);
    for (let k = 0; k < n; k++) codes[k] = r.seq.charCodeAt(k);
    const me: number[] = [];
    visitReadCalls(r.start, ops, codes, n, (r.flags & 16) !== 0, m.mm, m.ml, cpgs, sc, (cpg, mod, conf) => { me.push(cpg, mod ? conf : 1 - conf); });
    if (me.length) reads[i].me = me;
  });
}

function withMate(a: AlignedRead, r: RawRead, own: string): AlignedRead {
  if (!(r.flags & 1) || r.flags & 8 || r.matePos == null || r.matePos < 0) return a;
  a.mp = r.matePos; a.tl = r.tlen ?? 0;
  if (r.mateChrom && r.mateChrom !== own) a.mc = r.mateChrom;
  return a;
}

export { isLongRead };

/** Runs full variant scans away from the page's thread (see variantClient.ts); the data source hands them over. */
export interface VariantScanner {
  scan(sampleId: number, chrom: string, start: number, end: number, minMapq: number, minVaf: number, opts?: VariantScanOptions): Promise<VariantScan>;
  /** the sample's files changed or it was removed: what was counted for it no longer holds */
  forget(sampleId: number): void;
  /** the reference changed: mismatches are read against it */
  reference(reference: ReferenceChoice): void;
  /** CpG methylation counted in the worker (absent from scanners that do not do it) */
  methyl?(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; onProgress?: (fraction: number) => void }): Promise<MethylWindow>;
  /** drop the counts kept for these */
  release?(what: 'methylation' | 'variants'): void;
  /** a collapsed reads window (consensus groups or haplotypes) decoded and computed in the worker */
  collapse?(sampleId: number, chrom: string, start: number, end: number, minMapq: number, maxReads: number, minSupport: number, minVaf: number, opts?: ReadsOptions): Promise<ReadsResponse>;
}

/** The error of a count that needs the reference and could not get it (no FASTA, and the UCSC / Ensembl APIs failed). */
const referenceMissing = (chrom: string, lo: number, hi: number) =>
  `no reference sequence for ${chrom}:${(lo + 1).toLocaleString('en-US')}-${hi.toLocaleString('en-US')} (add an indexed FASTA, or retry once the Ensembl API answers)`;

export class LocalDataSource implements SashimiDataSource {
  private samples = new Map<number, LocalSample>();
  private opened = new Map<number, Promise<Opened>>();
  private fasta: Promise<{ fa: IndexedFasta | BgzipIndexedFasta; names: string[] }> | null = null;
  reference: ReferenceChoice;
  /** Set by the shell to know which reference source actually answered. */
  lastReferenceSource: 'fasta' | 'ensembl' | null = null;

  constructor(reference: ReferenceChoice) {
    this.reference = reference;
  }

  setReference(reference: ReferenceChoice) {
    this.reference = reference;
    this.fasta = null;
    this.contigList = null;
    for (const p of this.providers.values()) p.setReference?.(reference);
    // CRAM decoding depends on the reference: reopen files, and forget what was counted from them
    for (const [id, s] of this.samples) if (s.kind === 'cram') { this.opened.delete(id); this.coverage.delete(id); }
    // mismatches are read against the reference: every sample's allele counts depend on it
    this.alleleStates.clear();
    this.variantScanner?.reference(reference);
  }

  // ---- custom genome: annotation files and contigs ----
  /** gene models from the user's annotation files (annotation.ts): the only ones on a custom genome, first on a human build */
  annotation: Annotation | null = null;
  setAnnotation(a: Annotation | null): void { this.annotation = a; this.syncAnnotationNames(); }
  private contigList: { name: string; length: number }[] | null = null;
  /** a custom genome's contigs as last read (getContigs), for synchronous locus parsing; null on a human build or until read */
  contigs(): { name: string; length: number }[] | null { return this.reference.build === 'custom' ? this.contigList : null; }
  /** sets the contigs known (a source that reads them elsewhere: an exported page's views) */
  protected setContigList(list: { name: string; length: number }[]): void { this.contigList = list; this.syncAnnotationNames(); }
  private contigNames(): string[] | null { return this.contigList ? this.contigList.map(c => c.name) : null; }
  /** the reference's contigs: from the FASTA index, else the samples' headers (@SQ), in their order */
  async getContigs(): Promise<{ name: string; length: number }[]> {
    const out: { name: string; length: number }[] = [], seen = new Set<string>();
    const add = (name: string, length: number) => { if (name && !seen.has(name)) { seen.add(name); out.push({ name, length }); } };
    if (this.reference.fasta) {
      try {
        const fai = this.reference.fasta.fai;
        // a .fai of this computer, or at a URL (read whole: a few kB)
        const text = new TextDecoder().decode(await readBytes(fai, 0, Number.isFinite(fai.size) ? fai.size : 16 * 1024 * 1024));
        for (const line of text.split('\n')) { const c = line.split('\t'); if (c.length >= 2) add(c[0], +c[1]); }
      } catch { /* unreadable index: the samples' headers */ }
    }
    if (!out.length) for (const [name, seq] of this.annotation?.embeddedSequences ?? []) add(name, seq.length);
    if (!out.length) for (const s of this.samples.values()) {
      if (s.embedded || this.providers.has(s.id)) continue;
      try {
        const text = await this.headerText(s.id);
        for (const m of text.matchAll(/^@SQ\t(.*)$/gm)) {
          const sn = /(?:^|\t)SN:([^\t]+)/.exec(m[1])?.[1], ln = /(?:^|\t)LN:(\d+)/.exec(m[1])?.[1];
          if (sn) add(sn, ln ? +ln : 0);
        }
      } catch { /* a file that cannot be read gives none */ }
    }
    this.contigList = out;
    this.syncAnnotationNames();
    return out;
  }
  private syncAnnotationNames(): void {
    if (!this.annotation) return;
    const human = this.reference.build !== 'custom';
    // a human build shows its chromosomes chr-prefixed whatever the files say (other sequences as written); a custom
    // genome the reference's own spelling
    this.annotation.setReferenceNames(human ? null : this.contigNames(), human ? (c => (/^(chr)?([1-9]|1\d|2[0-2]|X|Y|M|MT)$/i.test(c) && !/^chr/i.test(c) ? `chr${c}` : c)) : undefined);
  }
  annotationTrackFiles(): string[] { return this.annotation?.trackFiles ?? []; }
  /** the signal files of the page (signal.ts: bedGraph, bigWig), in the order added */
  private signals: SignalFile[] = [];
  setSignalFiles(files: SignalFile[]) { this.signals = files; }
  signalTrackFiles(): SignalInfo[] { return this.signals.map(s => s.info); }
  async getSignal(file: string, chrom: string, start: number, end: number, resolution: number, opts?: { signal?: AbortSignal }): Promise<SignalWindow | null> {
    const s = this.signals.find(x => x.info.file === file);
    if (!s) throw new Error(`${file}: not loaded`);
    return s.window(chrom, Math.max(0, Math.floor(start)), Math.ceil(end), Math.max(1, resolution), opts?.signal);
  }
  /** the VCF files of the page (vcf.ts), in the order added */
  private vcfs: VcfFile[] = [];
  setVcfFiles(files: VcfFile[]) { this.vcfs = files; }
  vcfTrackFiles() {
    const out = this.vcfs.map(v => ({ file: v.info.name, samples: v.info.samples, annotation: v.info.annotation }));
    if (this.dbVcf && !out.some(f => f.file === this.dbVcf!.info.name)) out.push({ file: this.dbVcf.info.name, samples: [], annotation: null });
    return out;
  }
  async getSplicePredictions(chrom: string, pos: number, ref: string, alt: string, opts?: { distance?: number; masked?: boolean }) {
    return splicePredictions(this.human('Splicing predictions'), chrom, pos, ref, alt, opts?.distance ?? 500, opts?.masked ?? true);
  }
  async getMultiz(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }) {
    return multizWindow(this.human('Multiz alignment'), chrom, start, end, opts?.signal);
  }
  async getConservation(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; score?: 'phylop' | 'phastcons' }) {
    return conservation(this.human('Conservation'), chrom, start, end, opts?.signal, opts?.score);
  }
  async getCcres(chrom: string, start: number, end: number) {
    return getCcres(this.human('ENCODE cCREs'), chrom, start, end);
  }
  async getCaddBases(chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }) {
    return caddBases(this.human('CADD track'), chrom, start, end, opts?.signal);
  }
  async getCaddScores(chrom: string, alleles: { pos: number; ref: string; alt: string }[], opts?: { signal?: AbortSignal }) {
    return caddScores(this.human('CADD scores'), chrom, alleles, { signal: opts?.signal, refAt: (c, s, e) => this.getReference(c, s, e).catch(() => null) });
  }
  async getGnomadFrequencies(chrom: string, alleles: { pos: number; ref: string; alt: string }[], opts?: { signal?: AbortSignal; onPartial?: (done: number, total: number, found: Map<string, GnomadFreq | null>) => void }) {
    return gnomadFrequencies(this.human('gnomAD frequencies'), chrom, alleles, opts);
  }
  async getVcfRecords(file: string, chrom: string, start: number, end: number) {
    if (this.dbVcf && this.dbVcf.info.name === file && !this.vcfs.some(x => x.info.name === file)) {
      const { records, capped } = await this.dbVcf.records(this.human('A variant database'), chrom, start, end);
      return { header: this.dbVcf.header, records, capped };
    }
    const v = this.vcfs.find(x => x.info.name === file);
    if (!v) throw new Error(`${file}: not loaded`);
    const { records, capped } = await v.records(chrom, start, end);
    return { header: v.header, records, capped };
  }
  async getAnnotationTracks(chrom: string, start: number, end: number): Promise<TrackData[]> { return this.annotation ? this.annotation.trackItems(chrom, start, end) : []; }
  /** gene names of the annotation files matching a typed prefix */
  suggestGenes(prefix: string, n?: number): string[] { return this.annotation?.suggest(prefix, n) ?? []; }
  /** the build when it is a human one; else the error of a feature only human builds have */
  private human(what: string): GenomeBuild {
    const b = humanBuild(this.reference.build);
    if (!b) throw new Error(`${what} is not available for a custom genome`);
    return b;
  }
  private noModel(geneName: string): Error {
    // an indexed file finds genes by name once its names are read (a pass over the file, in the background)
    const reading = this.annotation?.infos.filter(i => i.indexed && !i.indexed.namesReady && !i.indexed.error) ?? [];
    const wait = reading.length ? ` (the names of ${reading.map(i => `${i.file} are still being read, ${Math.round(100 * i.indexed!.namesRead)} %`).join('; ')}: retry in a moment, or type its coordinates)` : '';
    return new Error(`No gene model for ${geneName} in ${this.annotation?.files.length ? this.annotation.label : 'the annotation: add a GFF3, GTF or BED file'}${wait}`);
  }

  /** a variant database dropped on the page (variantDb.ts), read as one more VCF file without samples */
  private dbVcf: VariantDbVcf | null = null;
  /** `onRefMismatch`: told how many of its variants the genome contradicts so far (their stored bases are not the genome's) */
  setVariantDb(db: VariantDb | null, onRefMismatch?: (n: number) => void): void {
    this.dbVcf = db ? new VariantDbVcf(db, (c, s, e) => this.getReference(c, s, e).catch(() => null)) : null;
    if (this.dbVcf && onRefMismatch) this.dbVcf.onRefMismatch = onRefMismatch;
  }
  isVariantDb(file: string): boolean { return !!this.dbVcf && this.dbVcf.info.name === file && !this.vcfs.some(x => x.info.name === file); }
  /** the database's variant behind one of its records (the panel shows its history and patients) */
  dbVariantOf(file: string, rec: VcfRecord): DbVariant | null { return this.dbVcf && this.dbVcf.info.name === file ? this.dbVcf.variantOf(rec) : null; }

  /** Variants handed over by the page URL (deep link), drawn on every sample. */
  knownVariants: KnownVariant[] = [];
  async getKnownVariants(_sampleId: number): Promise<KnownVariant[]> { return this.knownVariants; }

  // ---- samples of a registered file kind (fileKinds.ts): every request goes to the kind's provider ----
  private providers = new Map<number, SampleProvider>();
  private readonly host: ProviderHost = (() => {
    const self = this;
    return {
      getReferenceSeq: (chrom: string, start: number, end: number) => self.getReferenceSeq(chrom, start, end),
      get referenceSource() { return self.lastReferenceSource; },
      get reference() { return self.reference; },
    };
  })();
  /** the provider of a sample of a registered kind, or undefined for BAM, CRAM and exported samples */
  private providerOf(id: number): { p: SampleProvider; s: LocalSample } | undefined {
    const p = this.providers.get(id), s = this.samples.get(id);
    return p && s ? { p, s } : undefined;
  }

  addSample(s: LocalSample) {
    this.providers.get(s.id)?.dispose?.(); this.providers.delete(s.id);
    if (!s.embedded && s.kind !== 'bam' && s.kind !== 'cram') {
      const k = fileKind(s.kind);
      if (k) this.providers.set(s.id, k.open(s, this.host));
    }
    this.samples.set(s.id, s); this.coverage.delete(s.id); this.alleleStates.delete(s.id); this.methylStates.delete(s.id); this.variantScanner?.forget(s.id); }
  renameSample(id: number, name: string) { const s = this.samples.get(id); if (s) this.samples.set(id, { ...s, name }); }
  removeSample(id: number) {
    // the cached blocks of a URL go with the last sample reading it
    const gone = this.samples.get(id);
    if (gone) for (const f of [gone.file, gone.index]) if (![...this.samples.values()].some(o => o.id !== id && (sameSource(o.file, f) || sameSource(o.index, f)))) forgetRemote(f);
    this.providers.get(id)?.dispose?.(); this.providers.delete(id); this.samples.delete(id); this.opened.delete(id); this.headers.delete(id); this.coverage.delete(id); this.alleleStates.delete(id); this.methylStates.delete(id); this.variantScanner?.forget(id);
    for (const m of [this.coverageLocks, this.alleleLocks, this.methylLocks, this.bytesPerRead, this.strandCalls]) m.delete(id); }
  /** one byte budget for the decoded records of every alignment file of this source (see RECORD_CACHE_BYTES) */
  private recordBudget = new SharedBudget(RECORD_CACHE_BYTES);
  /**
   * Drops what was kept for an overlay the viewer switched off (it is read or counted again when it comes back): the
   * methylation or allele counts (here and in the worker), or the decoded records of every file (`records`: the
   * reads track was closed, or the coverage they were decoded for is counted).
   */
  release(what: 'methylation' | 'variants' | 'records') {
    for (const p of this.providers.values()) p.release?.(what);
    if (what === 'records') { this.clearRecordCaches(); return; }
    if (what === 'methylation') this.methylStates.clear(); else this.alleleStates.clear();
    this.variantScanner?.release?.(what);
  }
  /** Empties the alignment libraries' record caches (every opened file). */
  clearRecordCaches(): void {
    for (const o of this.opened.values()) o.then(f => (f.kind === 'bam' ? f.bam.clearFeatureCache() : f.cram.clearFeatureCache())).catch(() => { /* a file that failed to open holds nothing */ });
  }
  /** The files behind a sample, for a variant scanner that reads them elsewhere (a worker). */
  sampleFiles(id: number): LocalSample | undefined { return this.samples.get(id); }
  list(): SampleRef[] { return [...this.samples.values()].map(s => ({ id: s.id, name: s.name })); }

  // ---- reference ----
  private async openFasta() {
    if (!this.fasta) {
      const f = this.reference.fasta!;
      this.fasta = (async () => {
        const fa = f.gzi
          ? new BgzipIndexedFasta({ fasta: handleOf(f.fa), fai: handleOf(f.fai), gzi: handleOf(f.gzi) })
          : new IndexedFasta({ fasta: handleOf(f.fa), fai: handleOf(f.fai) });
        const names = await fa.getSequenceNames();
        return { fa, names };
      })();
    }
    return this.fasta;
  }

  async getReferenceSeq(chrom: string, start: number, end: number): Promise<string | null> {
    if (end <= start) return '';
    if (this.reference.fasta) {
      try {
        const { fa, names } = await this.openFasta();
        const name = resolveName(names, chrom);
        if (name) {
          const s = await fa.getSequence(name, Math.max(0, start), end);
          if (s != null) { this.lastReferenceSource = 'fasta'; return s.toUpperCase(); }
        }
      } catch (e) { console.warn('FASTA read failed, falling back to the UCSC / Ensembl APIs:', e); }
    }
    // the bases a GFF3 carries after ##FASTA, when no FASTA is given (a plasmid, a bacterium, a virus)
    const own = !this.reference.fasta ? this.annotation?.embeddedSequences : null;
    if (own) {
      const name = resolveContig([...own.keys()], chrom);
      if (name) { this.lastReferenceSource = 'fasta'; return own.get(name)!.slice(Math.max(0, start), end); }
    }
    const build = humanBuild(this.reference.build);
    if (!build) { this.lastReferenceSource = null; return null; }
    // a CRAM of a file named the NCBI way asks for NC_000001.11: the APIs know chr1
    const s = await getReference(build, canonicalContig(chrom), Math.max(0, start), end);
    this.lastReferenceSource = s == null ? null : 'ensembl';
    return s;
  }

  // ---- files ----
  /** SAM header text of each sample, read without its index (memoised). */
  private headers = new Map<number, Promise<string>>();

  /**
   * The SAM header of a BAM from the start of the file alone: the header sits before the first record, so a few bgzf
   * blocks give it. The library's own header read first parses the whole index to size the header (5–10 MB for a
   * genome), which is what made adding a file on a slow disk or share wait; the index is parsed later, at the first
   * region request. A CRAM's header is in its first container, read the same way by the CRAM library.
   */
  /**
   * A sample's header for its details (the sample chip): the SAM header text of a BAM / CRAM, and the reference names
   * of the binary header (a BAM whose text lists no @SQ); null for a file kind read by a plugin.
   */
  async sampleHeader(id: number): Promise<{ text: string; refs: { name: string; length: number }[] } | null> {
    const s = this.samples.get(id);
    if (!s || (s.kind !== 'bam' && s.kind !== 'cram') || this.providerOf(id)) return null;
    const text = await this.headerText(id);
    let refs: { name: string; length: number }[] = [];
    if (!/^@SQ/m.test(text) && s.kind === 'bam') {
      const o = await this.open(id);
      if (o.kind === 'bam') refs = (o.bam.indexToChr || []).map(r => ({ name: r.refName, length: r.length }));
    }
    return { text, refs };
  }
  private headerText(id: number): Promise<string> {
    const s = this.samples.get(id);
    if (!s) return Promise.reject(new Error('Sample not found'));
    if (!this.headers.has(id)) {
      this.headers.set(id, (async () => {
        if (s.kind === 'cram') return (await this.open(id)).header;
        // read, inflate, and grow the read until the header text is complete (64 kB covers most files; a header of
        // thousands of contigs and hundreds of @PG lines takes a few hundred kB)
        for (let len = 64 * 1024; ; len *= 4) {
          const bytes = await readBytes(s.file, 0, Math.min(len, s.file.size));
          const data = await unzip(bytes);   // whole blocks only; a block cut by the read end is left for the next round
          if (data.length >= 8) {
            if (!(data[0] === 66 && data[1] === 65 && data[2] === 77 && data[3] === 1)) throw new Error(`${s.file.name} is not a BAM file`);
            const lText = new DataView(data.buffer, data.byteOffset, data.byteLength).getInt32(4, true);
            if (lText < 0) throw new Error(`${s.file.name}: invalid BAM header`);
            if (8 + lText <= data.length) return new TextDecoder().decode(data.subarray(8, 8 + lText)).replace(/\0+$/, '');
          }
          if (len >= s.file.size || len >= 64 * 1024 * 1024) throw new Error(`${s.file.name}: BAM header not found`);
        }
      })().catch(e => { this.headers.delete(id); throw e; }));
    }
    return this.headers.get(id)!;
  }

  private open(id: number): Promise<Opened> {
    const s = this.samples.get(id);
    if (!s) return Promise.reject(new Error('Sample not found'));
    if (!this.opened.has(id)) {
      this.opened.set(id, (async (): Promise<Opened> => {
        if (s.kind !== 'bam' && s.kind !== 'cram') throw new Error(`${s.file.name}: no reader for ${s.kind} files in this viewer`);
        // a renamed or damaged file says so, rather than the decoder's byte-offset error
        const [magic, imagic] = await Promise.all([readBytes(s.file, 0, 4), s.kind === 'bam' ? readBytes(s.index, 0, 4) : null]);
        const ascii = (b: Uint8Array) => String.fromCharCode(...b);
        if (s.kind === 'bam' ? magic[0] !== 0x1f || magic[1] !== 0x8b : ascii(magic) !== 'CRAM') throw new Error(`${s.file.name} is not a ${s.kind.toUpperCase()} file (it does not start like one): the file is damaged, or another format named .${s.kind}`);
        if (imagic && !/^(BAI|CSI)\x01$/.test(ascii(imagic))) throw new Error(`${s.index.name} is not a BAM index (.bai): add the index made for ${s.file.name}`);
        if (s.kind === 'bam') {
          const bam = new BamFile({ bamFilehandle: handleOf(s.file), baiFilehandle: handleOf(s.index), maxCacheBytes: RECORD_CACHE_BYTES, cacheIdleTimeoutMs: RECORD_CACHE_IDLE_MS, cacheBudget: this.recordBudget });
          await bam.getHeader().catch(e => { throw e instanceof RangeError ? new Error(`${s.file.name} could not be read: it or its index ${s.index.name} is cut short or damaged`) : e; });
          const refNames = (bam.indexToChr || []).map(r => r.refName);
          const header = (await bam.getHeaderText().catch(() => '')) ?? '';
          return { kind: 'bam', bam, refNames, header };
        }
        const cram = new IndexedCramFile({
          cramFilehandle: handleOf(s.file),
          index: new CraiIndex({ filehandle: handleOf(s.index) }),
          checkSequenceMD5: false,
          useSliceWorkerPool: false,
          maxCacheBytes: RECORD_CACHE_BYTES, cacheIdleTimeoutMs: RECORD_CACHE_IDLE_MS, cacheBudget: this.recordBudget,
          fetchReferenceSequence: async (seqId: number, start: number, end: number, refName?: string) => {
            const info = await cram.cram.getReferenceInfo();
            const name = refName ?? info[seqId]?.name ?? '';
            const seq = await this.getReferenceSeq(name, start, end);
            if (seq == null || seq.length !== end - start) throw new Error(`No reference sequence for ${name}:${start}-${end} (CRAM decoding needs it)`);
            return seq;
          },
        });
        const info = await cram.cram.getReferenceInfo();
        const header = (await cram.cram.getHeaderText().catch(() => '')) ?? '';
        return { kind: 'cram', cram, refNames: info.map(r => r.name), header };
      })().catch(e => { this.opened.delete(id); throw e; }));
    }
    return this.opened.get(id)!;
  }

  /**
   * Read depth along the primary chromosomes from the index alone, no read decoded (indexcov's estimate, Pedersen BS
   * et al., GigaScience 2017;6:1-6): the compressed bytes of the reads of each stretch, per bp. BAI: the linear index
   * gives the file offset of the first read of each 16 kb window, so the bytes between two windows are its reads'.
   * Values: bytes per bp (BAI), slices per bp (CRAI): only ratios between bins of a file are used.
   * CRAI: slices hold a fixed number of reads (10,000 by samtools / htsjdk default), so the slices per bp are the depth;
   * their bytes are not used (they follow the bases' and qualities' compressibility: on NA12878, 30x, the noise per
   * 98 kb bin is 0.16 log2 by bytes against 0.02 by slices, and GC-rich stretches read +0.3 by bytes). Bins are multiples of
   * 16,384 bp; a CRAM's are at least twice its median slice span (a bin of a smaller slice would share its bytes with
   * the next one, and the noise taken from consecutive bins would be underestimated). CSI has no linear index: null.
   */
  /**
   * The file's compressed bytes per inflated byte: from up to 24 of its BGZF blocks spread along it (the starts the index
   * names), each one's compressed size in its header (BSIZE) and inflated size in its trailer (ISIZE). 0 when they cannot
   * be read.
   */
  private async bgzfRatio(bam: BamFile, starts: number[], signal?: AbortSignal): Promise<number> {
    const uniq = [...new Set(starts)].sort((a, b) => a - b);
    if (!uniq.length) return 0;
    const fh = (bam as unknown as { bam: { read: (n: number, pos: number, o?: { signal?: AbortSignal }) => Promise<Uint8Array> } }).bam;
    const n = Math.min(24, uniq.length), pick = Array.from({ length: n }, (_, i) => uniq[Math.floor(((i + 0.5) * uniq.length) / n)]);
    let c = 0, u = 0;
    try {
      await Promise.all(pick.map(async pos => {
        const h = await fh.read(18, pos, { signal });
        if (h.length < 18 || h[0] !== 0x1f || h[1] !== 0x8b || h[12] !== 0x42 || h[13] !== 0x43) return;
        const bsize = (h[16] | (h[17] << 8)) + 1;
        const t = await fh.read(4, pos + bsize - 4, { signal });
        if (t.length < 4) return;
        const isize = (t[0] | (t[1] << 8) | (t[2] << 16) | (t[3] << 24)) >>> 0;
        if (isize > 0) { c += bsize; u += isize; }
      }));
    } catch (e: any) { if (e?.name === 'AbortError') throw e; return 0; }
    return u > 0 ? c / u : 0;
  }
  async indexDepth(id: number, bin: number, signal?: AbortSignal): Promise<IndexDepth | null> {
    const s = this.samples.get(id);
    if (!s || (s.kind !== 'bam' && s.kind !== 'cram')) return null;
    const o = await this.open(id);
    throwIfAborted(signal);
    const W = 16384, mains = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), 'chrX', 'chrY'];
    const out: IndexDepth = { bin: Math.max(W, Math.round(bin / W) * W), source: o.kind === 'bam' ? 'BAI' : 'CRAI', chroms: [], windowBytes: 0, bytes: new Map() };
    const median = (a: number[]) => { const x = a.filter(v => v > 0).sort((p, q) => p - q); return x.length ? x[x.length >> 1] : 0; };
    if (o.kind === 'bam') {
      const idx = o.bam.index;
      if (!idx) return null;
      type Lin = { linearBlockPositions?: Float64Array; linearDataPositions?: Float64Array; stats?: { lineCount: number } };
      const parsed = (await idx.parse({ signal })) as { indices: (r: number) => Lin | undefined };
      const per = mains.map(chrom => { const name = resolveName(o.refNames, chrom); const x = name ? parsed.indices(o.refNames.indexOf(name)) : undefined; return { chrom, x: x && { ...x } }; })
        .filter((c): c is { chrom: string; x: Lin & { linearBlockPositions: Float64Array } } => !!c.x?.linearBlockPositions && c.x.linearBlockPositions.length >= 2);
      // A tile's start is a virtual offset: the compressed position of its BGZF block and a position inside the block once
      // inflated. Counting whole blocks only rounds each tile's bytes to blocks (about ±1 of the ~20 a 16-kb tile holds at
      // 30×); the position inside, at the file's compressed bytes per inflated byte, takes that rounding out.
      const ratio = await this.bgzfRatio(o.bam, per.flatMap(c => Array.from(c.x.linearBlockPositions)), signal);
      // the tiles before a chromosome's first read hold offset 0, not a place in the file (chrY, the acrocentrics' short
      // arms): each takes the next real offset, so that they count no bytes — read as offsets, they made the first tile with
      // reads hold every byte from the start of the file, and a chromosome's total the file's size
      // (on copies: the library's own index is left as it is)
      for (const c of per) {
        const lin = c.x.linearBlockPositions = Float64Array.from(c.x.linearBlockPositions);
        const dp = c.x.linearDataPositions = c.x.linearDataPositions ? Float64Array.from(c.x.linearDataPositions) : undefined;
        let next = -1;
        for (let i = lin.length - 1; i >= 0; i--) {
          if (lin[i] > 0 || (dp?.[i] ?? 0) > 0) next = i;
          else if (next >= 0) { lin[i] = lin[next]; if (dp) dp[i] = dp[next]; }
        }
      }
      const at = (x: Lin & { linearBlockPositions: Float64Array }, i: number) => x.linearBlockPositions[i] + (ratio ? (x.linearDataPositions?.[i] ?? 0) * ratio : 0);
      // each chromosome's mapped reads, from the index's pseudo-bin (indexcov's normalisation): bytes become reads, whatever
      // the reads' length, qualities or compression; only when every chromosome has the count
      const counted = per.every(c => (c.x.stats?.lineCount ?? 0) > 0);
      let bytesMedian: number[] = [];
      for (const { chrom, x } of per) {
        const lin = x.linearBlockPositions, n = lin.length - 1, k = out.bin / W, v = new Float64Array(Math.ceil(n / k));
        for (let i = 0; i < n; i++) v[Math.floor(i / k)] += Math.max(0, at(x, i + 1) - at(x, i));
        const total = Math.max(0, at(x, n) - at(x, 0));
        out.bytes.set(chrom, Math.max(0, lin[n] - lin[0]));
        for (let b = 0; b < v.length; b++) v[b] /= Math.min(out.bin, n * W - b * out.bin);
        bytesMedian = bytesMedian.concat(Array.from(v));
        if (counted && total > 0) { const perByte = x.stats!.lineCount / total; for (let b = 0; b < v.length; b++) v[b] *= perByte; }
        out.chroms.push({ chrom, v });
      }
      out.unit = counted ? 'reads' : 'bytes';
      out.subBlock = ratio > 0;
      // a read starts at its 16 kb tile's first block and ends a block past the window
      out.windowBytes = median(bytesMedian) * W + 65536;
      // every chromosome empty: a CSI index (no linear index), or a file without reads
      return out.chroms.length ? out : null;
    }
    const all = await (o.cram as unknown as { index: CraiIndex }).index.getIndex({ signal });
    const ids = mains.map(chrom => { const name = resolveName(o.refNames, chrom); return { chrom, sl: name ? all[o.refNames.indexOf(name)] ?? [] : [] }; }).filter(x => x.sl.length);
    const spans = ids.flatMap(x => x.sl.map(z => z.span)).sort((a, b) => a - b);
    if (spans.length) out.bin = Math.max(out.bin, Math.ceil((2 * spans[spans.length >> 1]) / W) * W);
    for (const { chrom, sl } of ids) {
      out.bytes.set(chrom, sl.reduce((t, z) => t + z.sliceBytes, 0));
      const endAt = Math.max(...sl.map(z => z.start + z.span)), v = new Float64Array(Math.ceil(endAt / out.bin));
      for (const z of sl) {
        if (z.span <= 0) continue;
        for (let b = Math.floor(z.start / out.bin); b * out.bin < z.start + z.span; b++) {
          const ov = Math.min(z.start + z.span, (b + 1) * out.bin) - Math.max(z.start, b * out.bin);
          if (ov > 0) v[b] += ov / z.span;
        }
      }
      for (let b = 0; b < v.length; b++) v[b] /= Math.min(out.bin, endAt - b * out.bin);
      out.chroms.push({ chrom, v });
    }
    out.unit = 'slices';
    // a window of 2 kb decodes its slice whole (now and then two)
    out.windowBytes = median(ids.flatMap(x => x.sl.map(z => z.sliceBytes))) * 1.2;
    return out.chroms.length ? out : null;
  }

  /**
   * Read depth from the reads themselves, for shallow (low-pass) sequencing: the reads starting in each bin of `bin` bp
   * along each chromosome asked, primary alignments with a mapping quality of `minMapq` or more, duplicates, QC failures
   * and supplementary records left out (as QDNAseq counts, Scheinin I et al., Genome Res 2014). Every read is decoded:
   * the chromosome is read in stretches of about 16 MB of the file (by its index, `bytesPerBp`), `onProgress` told the
   * share done. Values: reads per bp of each bin (only ratios between bins are used, as indexDepth's).
   */
  async readDepth(id: number, chroms: string[], bin: number, minMapq: number, opts: { signal?: AbortSignal; bytes?: Map<string, number>; onProgress?: (done: number, chrom: string) => void } = {}): Promise<{ bin: number; chroms: { chrom: string; v: Float64Array }[]; reads: number }> {
    const s = this.samples.get(id);
    if (!s || (s.kind !== 'bam' && s.kind !== 'cram')) throw new Error('the reads of a BAM or CRAM file only');
    const build = humanBuild(this.reference.build);
    const total = chroms.reduce((t, c) => t + (opts.bytes?.get(c) ?? 1), 0);
    const out: { bin: number; chroms: { chrom: string; v: Float64Array }[]; reads: number } = { bin, chroms: [], reads: 0 };
    let done = 0;
    for (const chrom of chroms) {
      const loc = await this.locate(id, chrom);
      const len = build ? chromLength(build, chrom) : null;
      if (!loc || !len) continue;
      const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
      const counts = new Float64Array(Math.ceil(len / bin)), chromBytes = opts.bytes?.get(chrom) ?? 1;
      // stretches of about 16 MB of the file: a 0.1× genome reads a chromosome at once, a 30× one 1.5 Mb at a time
      const step = Math.max(100_000, Math.min(len, Math.round(16e6 / Math.max(1e-9, chromBytes / len))));
      for (let a = 0; a < len; a += step) {
        throwIfAborted(opts.signal);
        const b = Math.min(len, a + step);
        this.warmCramReference(loc, a, b);
        const recs: any[] = loc.o.kind === 'bam'
          ? await loc.o.bam.getRecordsForRange(loc.name, a, b, { signal: opts.signal })
          : await loc.o.cram.getRecordsForRange(loc.seqId, a, b, { signal: opts.signal });
        for (const r of recs) {
          const st = view.start(r), fl = view.flags(r);
          // each read once: where it starts (a read starting before the stretch was counted with the one before)
          if (st < a || st >= b || !keepFlags(fl) || (fl & 0x800) || view.mapq(r) < minMapq) continue;
          counts[Math.floor(st / bin)]++; out.reads++;
        }
        done += (chromBytes * (b - a)) / len;
        opts.onProgress?.(done / total, chrom);
        await new Promise(res => setTimeout(res, 0));   // the page breathes between stretches
      }
      for (let k = 0; k < counts.length; k++) counts[k] /= Math.min(bin, len - k * bin);
      out.chroms.push({ chrom, v: counts });
    }
    return out;
  }

  /**
   * Reads starting in each window (0-based half-open), counted in all and with a mapping quality of `minMapq` or more:
   * primary alignments, duplicates, QC failures and supplementary records left out (keepFlags). For checking a
   * depth-scan call against its flanks with the reads themselves (a few kb per window: the index gives no MAPQ).
   */
  async mapqCounts(id: number, chrom: string, windows: { start: number; end: number }[], minMapq: number, signal?: AbortSignal): Promise<{ all: number; hq: number }[]> {
    const loc = await this.locate(id, chrom);
    if (!loc) return windows.map(() => ({ all: 0, hq: 0 }));
    const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
    const out: { all: number; hq: number }[] = [];
    for (const w of windows) this.warmCramReference(loc, w.start, w.end);
    for (const w of windows) {
      throwIfAborted(signal);
      const recs: any[] = loc.o.kind === 'bam'
        ? await loc.o.bam.getRecordsForRange(loc.name, w.start, w.end, { signal })
        : await loc.o.cram.getRecordsForRange(loc.seqId, w.start, w.end, { signal });
      let all = 0, hq = 0;
      for (const r of recs) {
        const st = view.start(r);
        if (st < w.start || st >= w.end || !keepFlags(view.flags(r)) || (view.flags(r) & 0x800)) continue;
        all++; if (view.mapq(r) >= minMapq) hq++;
      }
      out.push({ all, hq });
    }
    return out;
  }

  /** Compressed bytes per record of a file, from its last scan (a size estimate before anything is decoded). */
  private bytesPerRead = new Map<number, number>();

  private async locate(id: number, chrom: string): Promise<{ o: Opened; name: string; seqId: number } | null> {
    const o = await this.open(id);
    const name = resolveName(o.refNames, chrom);
    return name ? { o, name, seqId: o.refNames.indexOf(name) } : null;
  }

  /**
   * Compressed bytes the index says [start, end) occupies: BAI/CSI for BAM, CRAI slices for CRAM.
   * `estimatedBytesForRegions` is what the sizing wants — summing every chunk `blocksForRange` returns
   * charges a narrow window for every chunk of every overlapping bin, which on a long-read file is
   * documented as up to 5.6× the bytes the query really reads, and that is exactly the window a reader
   * spends their time in. The sum stays as the fallback for an index the library did not expose.
   */
  /**
   * A CRAM decoded without a FASTA asks the reference of each slice from the web APIs as it reaches it, one slice after
   * the other: the reference of the whole stretch about to be read is asked at once instead (its 128-kb chunks fetched
   * side by side, six at a time, and cached), so that each slice finds its bases already there. A margin covers the
   * slices that start before the stretch or end after it (a slice of 10,000 short reads spans about 35 kb at 30×).
   * Nothing for a BAM, with a FASTA, past CRAM_REF_WARM_BP, or when the bases come from elsewhere; a failure is left to
   * the slice's own request, which reports it.
   */
  private warmCramReference(loc: { o: Opened; name: string }, start: number, end: number): void {
    if (loc.o.kind !== 'cram' || this.reference.fasta || this.annotation?.embeddedSequences?.size || !humanBuild(this.reference.build)) return;
    const a = Math.max(0, start - CRAM_REF_WARM_MARGIN), b = end + CRAM_REF_WARM_MARGIN;
    if (b - a > CRAM_REF_WARM_BP) return;
    void this.getReferenceSeq(loc.name, a, b).catch(() => null);
  }

  private async indexBytes(loc: { o: Opened; name: string; seqId: number }, start: number, end: number, signal?: AbortSignal): Promise<number> {
    throwIfAborted(signal);
    if (loc.o.kind === 'bam') {
      const index = loc.o.bam.index;
      if (index) return index.estimatedBytesForRegions([{ refId: loc.seqId, start, end }], { signal });
      const chunks = await loc.o.bam.blocksForRange(loc.name, start, end, { signal });
      return chunks.reduce((a, c) => a + c.fetchedSize(), 0);
    }
    const slices = await loc.o.cram.index.getEntriesForRange(loc.seqId, start, end);
    return slices.reduce((a, sl) => a + sl.sliceBytes, 0);
  }

  /**
   * Tile width for a scan of [start, end): the window narrowed so that about TILE_RECORDS records are
   * decoded (and released) at a time, from the compressed bytes the index reports for the whole window.
   *
   * Narrow tiles cost twice. Each is read with every record overlapping it, so a read on a boundary is
   * decoded once per tile it spans (spliced reads with long N gaps span several); and each starts at the
   * index's 16 kb granularity, so the bytes before it are inflated again (see MIN_TILE_BP). The floor
   * keeps both small; a long-read library never gets near it, the width falling only when the window
   * holds many records.
   */
  private tileSize(id: number, start: number, end: number, bytes: number): number {
    const s = this.samples.get(id);
    const bpr = this.bytesPerRead.get(id) ?? BYTES_PER_READ[s?.kind === 'cram' ? 'cram' : 'bam'];
    const records = bytes / Math.max(1, bpr);
    if (!(records > TILE_RECORDS)) return MAX_TILE_BP;
    const span = Math.max(1, end - start);
    return Math.max(MIN_TILE_BP, Math.min(MAX_TILE_BP, Math.floor((span * TILE_RECORDS) / records)));
  }

  /**
   * Reads of [start, end) passing the flag (and uniqueness) filters, decoded tile by tile, at most about `cap`
   * of them: when the kept reads outgrow the cap they are thinned to every other one and the rate doubles, so
   * `kept` is always the reads whose rank (among the passing reads, in file order) is a multiple of `rate` — a
   * systematic sample that is exact (rate 1) whenever the region holds no more than `cap` reads. With `opts.pairs` the
   * sample is drawn by read name instead: a read is kept when the hash of its name (`nameHash`) is a multiple of
   * `rate`, so the two mates of a pair share their fate, as in IGV's downsampling and `samtools view --subsample`. A
   * systematic sample by rank takes each mate on its own: above the cap only about 1 kept read in `rate` kept its mate.
   * The sample is then pseudo-random rather than evenly spaced, of the same expected size. A read spanning
   * two tiles is counted in the tile holding its start (or the first tile when it starts before the window).
   * The tile width comes from the index, and the thread is handed back between tiles, so neither the memory
   * nor the pauses grow with the depth of the library. `opts.signal` drops the decoding and the fetch in flight.
   */
  private async scan(id: number, chrom: string, start: number, end: number, minMapq: number, cap: number, light: boolean, opts: ScanOptions = {}): Promise<Scan> {
    const { structural = false, signal, filter, pairs = false, secondary = false, allMapped = false, bare = false } = opts;
    const loc = await this.locate(id, chrom);
    if (!loc) return { total: 0, rate: 1, kept: [] };
    const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
    let kept: RawRead[] = [], total = 0, rate = 1, seen = 0;
    let hashes: number[] = [];   // with `pairs`: the name hash of each kept read
    const bytes = await this.indexBytes(loc, start, end, signal);
    const tileBp = this.tileSize(id, start, end, bytes);
    this.warmCramReference(loc, start, end);
    for (let ts = start; ts < end; ts += tileBp) {
      throwIfAborted(signal);
      const te = Math.min(end, ts + tileBp);
      const recs: any[] = loc.o.kind === 'bam'
        ? await loc.o.bam.getRecordsForRange(loc.name, ts, te, { signal })
        : await loc.o.cram.getRecordsForRange(loc.seqId, ts, te, { signal });
      for (const r of recs) {
        if (ts > start && view.start(r) < ts) continue; // already counted in the previous tile
        seen++;
        if (allMapped ? (view.flags(r) & 4) !== 0 : !keepFlagsWith(view.flags(r), secondary)) continue;
        if (minMapq > 0 && view.mapq(r) < mapqThreshold(minMapq)) continue;
        if (filter && !filter(view.raw(r, true, true, loc.o.refNames), () => view.raw(r, false, true, loc.o.refNames))) continue;
        if (pairs) {
          // a record without a name (a CRAM written without them) is a fragment of its own
          const h = nameHash(view.name(r) || `#${total}`);
          if ((h & (rate - 1)) === 0) {
            kept.push(view.raw(r, light, structural, loc.o.refNames)); hashes.push(h);
            if (kept.length > cap && rate < 2 ** 30) {
              rate *= 2;
              kept = kept.filter((_, i) => (hashes[i] & (rate - 1)) === 0);
              hashes = hashes.filter(x => (x & (rate - 1)) === 0);
            }
          }
        } else if (total % rate === 0) {
          kept.push(bare ? { start: view.start(r), ops: view.ops(r), flags: view.flags(r), nh: view.nh(r) } as unknown as RawRead : view.raw(r, light, structural, loc.o.refNames));
          if (kept.length > cap) { kept = kept.filter((_, i) => i % 2 === 0); rate *= 2; }
        }
        total++;
      }
      if (te < end) await yieldToUi();
    }
    if (seen >= 1000 && bytes > 0) this.bytesPerRead.set(id, bytes / seen);
    return { total, rate, kept };
  }

  /**
   * The window to read for a request: the core is always read; the margins around it are halved while the
   * index suggests they hold more reads than the budget, and dropped once they get small. Only the margins
   * count against it: around a capture target at thousands of ×, margins that hold next to nothing stay.
   */
  private async budgetWindow(id: number, chrom: string, start: number, end: number, core: { start: number; end: number }, cap: number, signal?: AbortSignal): Promise<{ start: number; end: number }> {
    const loc = await this.locate(id, chrom);
    const s = this.samples.get(id);
    if (!loc || !s) return { start, end };
    const bpr = this.bytesPerRead.get(id) ?? BYTES_PER_READ[s.kind === 'cram' ? 'cram' : 'bam'];
    const coreStart = Math.max(start, Math.min(end, core.start)), coreEnd = Math.max(coreStart, Math.min(end, core.end));
    let left = coreStart - start, right = end - coreEnd;
    let win = { start, end };
    const coreBytes = await this.indexBytes(loc, coreStart, coreEnd, signal);
    while ((left > 0 || right > 0) && ((await this.indexBytes(loc, win.start, win.end, signal)) - coreBytes) / bpr > cap) {
      left = left >= 2 * MIN_MARGIN_BP ? Math.floor(left / 2) : 0;
      right = right >= 2 * MIN_MARGIN_BP ? Math.floor(right / 2) : 0;
      win = { start: coreStart - left, end: coreEnd + right };
    }
    return win;
  }

  // ---- SashimiDataSource ----
  /** Clipped reads of this sample rescued at breakpoints seen in other samples: only the reads around the breakpoint ends are read. */
  async rescueClips(sampleId: number, chrom: string, breakpoints: Breakpoint[], minMapq: number): Promise<RescuedClips[]> {
    if (!breakpoints.length) return [];
    const k = this.providerOf(sampleId);
    if (k) return (await k.p.rescueClips?.(k.s, chrom, breakpoints, minMapq)) ?? [];
    const loc = await this.locate(sampleId, chrom);
    if (!loc) return [];
    const ends = [...new Set(breakpoints.flatMap(b => [b.start, b.end]))].sort((a, b) => a - b);
    const lo = Math.max(0, ends[0] - RESCUE_SPAN_BP), hi = ends[ends.length - 1] + RESCUE_SPAN_BP;
    if (!this.reference.fasta && hi - lo > REALIGN_MAX_BP) return [];
    // reads clipped at an end: those overlapping a short stretch around each end (merged when close)
    const ranges: { start: number; end: number }[] = [];
    for (const e of ends) { const a = Math.max(0, e - RESCUE_SPAN_BP), b = e + RESCUE_SPAN_BP; const last = ranges[ranges.length - 1]; if (last && a <= last.end) last.end = b; else ranges.push({ start: a, end: b }); }
    // full records (names included) over short stretches: a read overlapping two stretches is kept once
    const seen = new Set<string>(); const reads: RawRead[] = [];
    for (const r of ranges) {
      const { kept } = await this.scan(sampleId, chrom, r.start, r.end, minMapq, Number.MAX_SAFE_INTEGER, false, { structural: true });
      for (const x of kept) { const k = `${x.name}:${x.start}:${x.flags}:${x.cigar}`; if (!seen.has(k)) { seen.add(k); reads.push(x); } }
    }
    const clipped = clipEnds(reads).filter(e => ends.some(p => Math.abs(p - e.pos) <= RESCUE_TOLERANCE_BP));
    if (!clipped.length) return [];
    const seq = await this.getReferenceSeq(chrom, lo, hi);
    const found = rescueClipEnds(clipped, breakpoints, seq ? { start: lo, seq } : null);
    return [...found].map(([k, n]) => { const [kind, span] = k.split(':'); const [a, b] = span.split('-').map(Number); return { start: a, end: b, kind: kind as Breakpoint['kind'], count: n.count, hard: n.hard, own: false }; });
  }
  /**
   * Every mapped record of a BAM overlapping [start, end), read straight from its bytes and handed to `visit` one at a
   * time: its 0-based start, flags, NH tag (null: none) and packed CIGAR (`ops`, the first `n` entries; the array is
   * reused from one record to the next). The same records getAlignmentRecords gives — the index's chunks, inflated by
   * the BGZF library, the records starting before `end` and ending after `start` — without a record object, a CIGAR
   * text or a tag table built for each (the reads' names, bases and qualities are skipped over). False when the sample
   * is not a plain BAM (a CRAM, a file kind of a plugin): the caller reads its records instead.
   */
  async visitBamRecords(sampleId: number, chrom: string, start: number, end: number,
    visit: (start: number, flags: number, nh: number | null, ops: Uint32Array, n: number) => void, opts?: { signal?: AbortSignal }): Promise<boolean> {
    if (this.providerOf(sampleId)) return false;
    const loc = await this.locate(sampleId, chrom);
    if (!loc) return true;
    if (loc.o.kind !== 'bam') return false;
    const bam = loc.o.bam as any;
    if (!bam.index) return false;
    const chunks = await bam.index.blocksForRange(loc.seqId, start - 1, end, opts);
    let ops = new Uint32Array(256);
    /** the records of [p, data.length) handed over; the offset of the first record not whole yet, or −1 once past the window */
    const parse = (data: Uint8Array, dv: DataView, p: number): number => {
      while (p + 4 <= data.length) {
        const size = dv.getInt32(p, true), recEnd = p + 4 + size;   // the record is [p + 4, recEnd)
        if (recEnd > data.length) return p;
        const ref = dv.getInt32(p + 4, true);
        if (ref > loc.seqId) return -1;
        if (ref === loc.seqId) {
          const pos = dv.getInt32(p + 8, true);
          if (pos >= end) return -1;   // sorted: nothing further on this sequence can overlap
          const nameLen = data[p + 12], nOps = dv.getUint16(p + 16, true), flags = dv.getUint16(p + 18, true), seqLen = dv.getInt32(p + 20, true);
          const c0 = p + 36 + nameLen;
          if (ops.length < nOps) ops = new Uint32Array(nOps * 2);
          let refLen = 0;
          for (let k = 0; k < nOps; k++) {
            const v = dv.getUint32(c0 + 4 * k, true); ops[k] = v;
            const t = v & 15;
            if (t === 0 || t === 2 || t === 3 || t === 7 || t === 8) refLen += v >>> 4;
          }
          // the library's overlap test (appendInRange: end > start, an end of at least start + 1)
          if (Math.max(pos + refLen, pos + 1) > start) {
            // the NH tag among the aux fields, after the bases and qualities
            let q = c0 + 4 * nOps + ((seqLen + 1) >> 1) + seqLen, nh: number | null = null;
            while (q + 3 <= recEnd) {
              const t0 = data[q], t1 = data[q + 1], ty = data[q + 2]; q += 3;
              let v = 0, len = 0;
              switch (ty) {
                case 65: case 99: case 67: len = 1; v = ty === 99 ? dv.getInt8(q) : data[q]; break;   // A c C
                case 115: len = 2; v = dv.getInt16(q, true); break;                                  // s
                case 83: len = 2; v = dv.getUint16(q, true); break;                                  // S
                case 105: len = 4; v = dv.getInt32(q, true); break;                                  // i
                case 73: len = 4; v = dv.getUint32(q, true); break;                                  // I
                case 102: len = 4; v = dv.getFloat32(q, true); break;                                // f
                case 90: case 72: { let z = q; while (z < recEnd && data[z] !== 0) z++; len = z - q + 1; v = NaN; break; }   // Z H
                case 66: { const sub = data[q], cnt = dv.getInt32(q + 1, true); const w = sub === 99 || sub === 67 ? 1 : sub === 115 || sub === 83 ? 2 : 4; len = 5 + cnt * w; v = NaN; break; }   // B
                default: len = recEnd - q;
              }
              if (t0 === 78 && t1 === 72 && ty !== 90 && ty !== 72 && ty !== 66) { nh = v; break; }   // NH
              q += len;
            }
            visit(pos, flags, nh, ops, nOps);
          }
        }
        p = recEnd;
      }
      return p;
    };
    for (const chunk of chunks) {
      throwIfAborted(opts?.signal);
      const buf: Uint8Array = await bam.bam.read(chunk.fetchedSize(), chunk.minv.blockPosition, { signal: opts?.signal });
      // the chunk's BGZF blocks (header: BSIZE; trailer: the inflated size), inflated a few at a time: the reads past the
      // window are not inflated (a chunk runs to its bin's end, often well past it)
      const blocks: { at: number; size: number; isize: number; last: boolean }[] = [];
      for (let at = 0; at + 18 <= buf.length;) {
        if (buf[at] !== 0x1f || buf[at + 1] !== 0x8b) break;
        const size = (buf[at + 16] | (buf[at + 17] << 8)) + 1;
        if (at + size > buf.length) break;
        const t = at + size - 4, isize = (buf[t] | (buf[t + 1] << 8) | (buf[t + 2] << 16) | (buf[t + 3] << 24)) >>> 0;
        const last = chunk.minv.blockPosition + at >= chunk.maxv.blockPosition;
        blocks.push({ at, size, isize, last });
        at += size;
        if (last) break;
      }
      let rest = new Uint8Array(0), first = true, past = false;
      for (let b = 0; b < blocks.length && !past; b += SIGNATURE_INFLATE_BLOCKS) {
        throwIfAborted(opts?.signal);
        const group = blocks.slice(b, b + SIGNATURE_INFLATE_BLOCKS), g0 = group[0], gl = group[group.length - 1];
        let data: Uint8Array = await unzip(buf.subarray(g0.at, gl.at + gl.size));
        // the chunk's own bytes: from minv in its first block, up to maxv in its last (as the library slices it)
        if (gl.last) data = data.subarray(0, data.length - gl.isize + Math.min(chunk.maxv.dataPosition + 1, gl.isize));
        if (first) { data = data.subarray(chunk.minv.dataPosition); first = false; }
        if (rest.length) { const joined = new Uint8Array(rest.length + data.length); joined.set(rest); joined.set(data, rest.length); data = joined; }
        const at = parse(data, new DataView(data.buffer, data.byteOffset, data.byteLength), 0);
        if (at < 0) { past = true; break; }
        rest = data.slice(at);
      }
      if (past) return true;
    }
    return true;
  }
  async getAlignmentRecords(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal }): Promise<{ start: number; ops: ArrayLike<number>; flags: number; nh: number | null }[] | null> {
    const k = this.providerOf(sampleId);
    if (k) return k.p.getAlignmentRecords ? k.p.getAlignmentRecords(k.s, chrom, start, end, opts) : null;
    const { kept } = await this.scan(sampleId, chrom, start, end, 0, Number.MAX_SAFE_INTEGER, true, { allMapped: true, bare: true, signal: opts?.signal });
    return kept as unknown as { start: number; ops: ArrayLike<number>; flags: number; nh: number | null }[];
  }
  async getPrimaryRecord(sampleId: number, chrom: string, start: number, name: string): Promise<{ seq: string; flags: number; cigar: string } | null> {
    const k = this.providerOf(sampleId);
    if (k) return (await k.p.getPrimaryRecord?.(k.s, chrom, start, name)) ?? null;
    const { kept } = await this.scan(sampleId, chrom, start, start + 1, 0, Number.MAX_SAFE_INTEGER, false, { structural: true });
    const r = kept.find(x => x.start === start && x.name === name && !(x.flags & 2048) && x.seq);
    return r ? { seq: r.seq, flags: r.flags, cigar: r.cigar } : null;
  }
  // ---------------- Variant sites: allele counts, streamed and kept (see alleles.ts) ----------------

  /**
   * Where full variant scans run. The shell points this at a Web Worker that hosts its own LocalDataSource (see
   * variantWorker.ts): the scan then never holds the page's thread, however deep the window. Unset (and inside
   * the worker), scans run here, tile by tile.
   */
  variantScanner?: VariantScanner;
  /** What each sample has counted for its variants, one chromosome stretch per sample. */
  private alleleStates = new Map<number, AlleleState>();
  private methylStates = new Map<number, MethylState>();
  private methylLocks = new Map<number, Promise<unknown>>();
  private alleleLocks = new Map<number, Promise<unknown>>();

  /**
   * Every variant site above the thresholds in [start, end), from every read of the window: exact counts, no
   * sampling. Handed to the variant scanner when one is set, counted here otherwise.
   */
  getVariantSites(sampleId: number, chrom: string, start: number, end: number, minMapq: number, minVaf: number, opts?: VariantScanOptions): Promise<VariantScan> {
    const s = this.samples.get(sampleId);
    if (!s) return Promise.reject(new Error('Sample not found'));
    if (this.variantScanner && !s.embedded) return this.variantScanner.scan(sampleId, chrom, start, end, minMapq, minVaf, opts);
    return this.countVariants(sampleId, chrom, start, end, minMapq, minVaf, opts);
  }

  /** The sample's allele state for a request on `chrom` around [start, end): kept when the request is near it, started over otherwise. */
  private alleleState(id: number, chrom: string, start: number, end: number, secondary = false, minLength = 0): AlleleState {
    let st = this.alleleStates.get(id);
    const gap = Math.max(end - start, COVERAGE_MIN_GAP);
    if (!st || st.chrom !== chrom || st.secondary !== secondary || st.minLength !== minLength || (!st.empty && (start > st.pe + gap || end < st.ps - gap))
      || (!st.empty && Math.max(st.pe, end) - Math.min(st.ps, start) > ALLELE_MAX_SPAN)) {
      st = new AlleleState(chrom, secondary, minLength);
      this.alleleStates.set(id, st);
    }
    st.lastUsed = Date.now();
    let total = 0;
    for (const x of this.alleleStates.values()) total += x.bytes;
    for (const [k, x] of [...this.alleleStates.entries()].filter(([k]) => k !== id).sort((p, q) => p[1].lastUsed - q[1].lastUsed)) {
      if (total <= ALLELE_CACHE_BYTES) break;
      total -= x.bytes; this.alleleStates.delete(k);
    }
    return st;
  }

  /** CpG methylation of a window: counted in the worker when there is one (the reads carry their whole sequence), else here. */
  getMethylation(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; onProgress?: (fraction: number) => void }): Promise<MethylWindow> {
    const s = this.samples.get(sampleId);
    if (!s) return Promise.reject(new Error('Sample not found'));
    if (s.embedded) return Promise.reject(new Error('methylation is not part of exported pages: add the alignment file'));
    if (end - start > METHYL_MAX_BP) return Promise.reject(new Error(`Region too large for methylation (${(end - start).toLocaleString('en-US')} bp; up to ${METHYL_MAX_BP.toLocaleString('en-US')})`));
    if (this.variantScanner?.methyl) return this.variantScanner.methyl(sampleId, chrom, start, end, opts);
    return this.countMethylation(sampleId, chrom, start, end, opts);
  }

  /** The sample's methylation state for a request around [start, end): kept when near, started over otherwise; old samples' states dropped past the cache. */
  private methylState(id: number, chrom: string, start: number, end: number): MethylState {
    let st = this.methylStates.get(id);
    const gap = Math.max(end - start, COVERAGE_MIN_GAP);
    if (!st || st.chrom !== chrom || (!st.empty && (start > st.pe + gap || end < st.ps - gap))
      || (!st.empty && Math.max(st.pe, end) - Math.min(st.ps, start) > METHYL_MAX_SPAN)) {
      st = new MethylState(chrom);
      this.methylStates.set(id, st);
    }
    st.lastUsed = Date.now();
    let total = 0;
    for (const x of this.methylStates.values()) total += x.bytes;
    for (const [k, x] of [...this.methylStates.entries()].filter(([k]) => k !== id).sort((p, q) => p[1].lastUsed - q[1].lastUsed)) {
      if (total <= METHYL_CACHE_BYTES) break;
      total -= x.bytes; this.methylStates.delete(k);
    }
    return st;
  }

  /**
   * The methylation counting itself (methylation.ts): grows the sample's state over the whole blocks of [start, end)
   * (methylBlocks: each block's confidence threshold needs all its calls), each tile's reads counted against the CpGs of
   * the reference under them, then reads the window back with the blocks' thresholds.
   */
  countMethylation(sampleId: number, chrom: string, start: number, end: number, opts?: { signal?: AbortSignal; onProgress?: (fraction: number) => void }): Promise<MethylWindow> {
    const k = this.providerOf(sampleId);
    if (k) return k.p.countMethylation ? k.p.countMethylation(k.s, chrom, start, end, opts) : Promise.reject(new Error(`no methylation calls in ${k.s.file.name}`));
    const signal = opts?.signal;
    return this.locked(this.methylLocks, sampleId, async () => {
      throwIfAborted(signal);
      const loc = await this.locate(sampleId, chrom);
      if (!loc) return methylWindow([], start, end, null, start);
      const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
      const [bs, be] = methylBlocks(start, end);
      const st = this.methylState(sampleId, loc.name, bs, be);
      const scratch = { a: new Uint8Array(4096) }, mods = newModScratch();
      let cpgs: Int32Array = new Int32Array(0);
      // the CpGs of the reference under the reads of the tile about to be counted, before the (synchronous) counting
      const prepare = async (recs: any[]) => {
        let lo = Infinity, hi = -Infinity;
        for (const r of recs) {
          const rs = view.start(r);
          if (rs < lo) lo = rs;
          const ops = view.ops(r);
          let e = rs;
          for (let k = 0; k < ops.length; k++) { const op = ops[k] & 15; if (op === 0 || op === 2 || op === 3 || op === 7 || op === 8) e += ops[k] >>> 4; }
          if (e > hi) hi = e;
        }
        // from the base before the first read: a − strand read starting on the G of a CpG holds its call
        const seq = hi > lo ? await this.getReferenceSeq(chrom, Math.max(0, lo - 1), hi + 1) : '';
        if (seq == null) throw new Error(referenceMissing(chrom, lo, hi));
        cpgs = seq ? cpgSites(Math.max(0, lo - 1), seq) : new Int32Array(0);
      };
      const count = (layer: MethylCounts, r: any) => {
        // primary alignments only, as modkit pileup counts (a split read's supplementary parts are left out)
        if (!keepFlags(view.flags(r)) || (view.flags(r) & 2048)) return;
        const m = view.mods(r);
        if (!m) return;
        const ops = view.ops(r);
        const n = view.seqCodes(r, scratch);
        if (!n) return;
        // the tags describe the read as sequenced: a hard-clipped record matches them only when MN says so
        if (m.mn != null ? m.mn !== n : Array.from(ops).some(v => (v & 15) === 5)) return;
        // the haplotag, within its phase set: HP means nothing across sets
        const t = view.hap(r);
        countRead(layer, view.start(r), ops, scratch.a, n, (view.flags(r) & 16) !== 0, m.mm, m.ml, cpgs, t.hp ?? 0, mods, t.ps ?? null);
      };
      const span = Math.max(1, be - bs);
      const progress = () => opts?.onProgress?.(Math.min(1, Math.max(0, Math.min(be, st.pe) - Math.max(bs, st.ps)) / span));
      await this.fillStretch(sampleId, st, loc, bs, be, () => new MethylCounts(), count, signal, progress, prepare);
      progress();
      const ref = await this.getReferenceSeq(chrom, bs, be + 1);
      throwIfAborted(signal);
      return methylWindow([st.owned, st.spill], start, end, ref, bs);
    });
  }

  /** The allele counting itself: grows the sample's allele state over [start, end), then reads the sites back. */
  countVariants(sampleId: number, chrom: string, start: number, end: number, minMapq: number, minVaf: number, opts?: VariantScanOptions): Promise<VariantScan> {
    const k = this.providerOf(sampleId);
    if (k) return k.p.countVariants ? k.p.countVariants(k.s, chrom, start, end, minMapq, minVaf, opts) : Promise.reject(new Error(`no variant scan for ${k.s.file.name}`));
    const signal = opts?.signal;
    return this.locked(this.alleleLocks, sampleId, async () => {
      throwIfAborted(signal);
      const loc = await this.locate(sampleId, chrom);
      if (!loc) return { sites: [], total: 0, long_reads: false };
      const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
      const st = this.alleleState(sampleId, loc.name, start, end, !!opts?.secondary, minLengthOf(opts) ?? 0);
      const scratch = { a: new Uint8Array(512) };
      // the reference over the records of the tile about to be counted, fetched before the (synchronous) counting
      let ref: RefWindow | null = null;
      const prepare = async (recs: any[]) => {
        let lo = Infinity, hi = -Infinity;
        for (const r of recs) {
          const rs = view.start(r);
          if (rs < lo) lo = rs;
          const ops = view.ops(r);
          let e = rs;
          for (let k = 0; k < ops.length; k++) { const op = ops[k] & 15; if (op === 0 || op === 2 || op === 3 || op === 7 || op === 8) e += ops[k] >>> 4; }
          if (e > hi) hi = e;
        }
        if (hi <= lo) { ref = null; return; }
        // no reference, no mismatch: the tile is left uncounted (a later request counts it) rather than counted without its SNVs
        const seq = await this.getReferenceSeq(chrom, lo, hi);
        if (seq == null) throw new Error(referenceMissing(chrom, lo, hi));
        ref = refWindow(lo, seq);
      };
      const count = (layer: AlleleLayer, r: any) => {
        const flags = view.flags(r);
        if (!keepFlagsWith(flags, st.secondary)) return;
        // every read is counted, whatever its MAPQ (a minimum MAPQ is read back from the counts, not scanned again)
        const ops = view.ops(r);
        if (st.minLength && opsReadLength(ops) < st.minLength) return;
        const n = view.seqCodes(r, scratch);
        const start0 = view.start(r);
        // a phased file: the read's haplotag (HP 1, 2, … within the phase set PS) numbered for the counts
        const t = view.hap(r);
        const g = t.hp ? st.groups.of(t.hp, t.ps ?? null) : 0;
        layer.add(start0, ops, scratch.a, n, view.quals(r), ref, (flags & 16) !== 0, view.mapq(r), g);
        if (st.longReads == null) {
          let span = 0;
          // aligned bases, not the introns (N) nor the deletions (D): see isLongRead
          for (let k = 0; k < ops.length; k++) { const op = ops[k] & 15; if (op === 0 || op === 7 || op === 8) span += ops[k] >>> 4; }
          st.spans.push(span);
        }
      };
      const span = Math.max(1, end - start);
      const progress = () => {
        const done = Math.max(0, Math.min(end, st.pe) - Math.max(start, st.ps));
        opts?.onProgress?.(Math.min(1, done / span));
        if (st.longReads == null && st.spans.length) { const sp = [...st.spans].sort((x, y) => x - y); st.longReads = sp[sp.length >> 1] > 1000; st.spans = []; }
      };
      await this.fillStretch(sampleId, st, loc, start, end, () => new AlleleLayer(), count, signal, progress, prepare);
      progress();
      const longReads = st.longReads ?? false;
      const minIndel = longReads ? Math.max(1, opts?.longReadMinIndel ?? 1) : 1;
      const vaf = longReads ? Math.max(minVaf, opts?.longReadMinVaf ?? 0.2) : minVaf;
      const siteRef = refWindow(start, await this.getReferenceSeq(chrom, start, end));
      throwIfAborted(signal);
      const { sites, reads, haplotagged } = sitesFromCounts([st.owned, st.spill], minMapq, start, end, siteRef, vaf, minIndel, st.groups);
      return { sites, total: reads, long_reads: longReads, ...(haplotagged ? { haplotagged } : {}) };
    });
  }

  async getLibraryType(sampleId: number): Promise<LibraryEvidence> {
    if (!this.samples.has(sampleId)) return { type: 'unknown', source: 'none', note: 'sample not found' };
    const k = this.providerOf(sampleId);
    if (k) return k.p.getLibraryType ? k.p.getLibraryType(k.s) : { type: 'unknown', source: 'none', note: 'the file does not say' };
    return classifyHeader(await this.headerText(sampleId));
  }
  /** One alignment file's own contigs and lengths, from its header (@SQ; a BAM without: its binary reference list); none when they cannot be read. */
  async sampleContigs(sampleId: number): Promise<{ name: string; length: number }[]> {
    try {
      if (!this.samples.has(sampleId) || this.providerOf(sampleId)) return [];
      const out: { name: string; length: number }[] = [];
      for (const m of (await this.headerText(sampleId)).matchAll(/^@SQ\t(.*)$/gm)) {
        const sn = /(?:^|\t)SN:([^\t]+)/.exec(m[1])?.[1], ln = /(?:^|\t)LN:(\d+)/.exec(m[1])?.[1];
        if (sn && ln) out.push({ name: sn, length: +ln });
      }
      if (out.length) return out;
      const o = await this.open(sampleId);
      return o.kind === 'bam' ? (o.bam.indexToChr || []).map(r => ({ name: r.refName, length: r.length })) : [];
    } catch { return []; }
  }
  /** The build the file was aligned on, from its header's chromosome lengths (assembly.ts); null when it cannot tell. */
  async getAssembly(sampleId: number): Promise<AssemblyCall | null> {
    if (!this.samples.has(sampleId)) return null;
    const k = this.providerOf(sampleId);
    if (k) return k.p.getAssembly ? k.p.getAssembly(k.s) : null;
    const text = await this.headerText(sampleId);
    if (/^@SQ/m.test(text)) return assemblyOfHeader(text);
    // a BAM whose text has no @SQ line: the binary reference list
    const o = await this.open(sampleId);
    return o.kind === 'bam' ? assemblyOfHeader('', (o.bam.indexToChr || []).map(r => ({ name: r.refName, length: r.length }))) : null;
  }
  async getTranscript(geneName: string, geneId?: string, hint?: RegionHint, opts?: TranscriptLookupOptions): Promise<TranscriptData> {
    const a = this.annotation;
    const m = a ? (await a.transcript(geneName, hint)) ?? (geneId ? await a.transcript(geneId, hint) : null) : null;
    if (m) return m;
    const b = humanBuild(this.reference.build);
    if (!b) throw this.noModel(geneName);
    return getTranscript(b, geneName, geneId, hint, opts?.onLocus);
  }
  async getAllTranscripts(geneName: string, geneId?: string, hint?: RegionHint): Promise<AllTranscripts> {
    const a = this.annotation;
    const m = a ? (await a.allTranscripts(geneName, hint)) ?? (geneId ? await a.allTranscripts(geneId, hint) : null) : null;
    if (m) return m;
    const b = humanBuild(this.reference.build);
    if (!b) throw this.noModel(geneName);
    return getAllTranscripts(b, geneName, geneId, hint);
  }
  async getRunSamples(): Promise<SampleRef[]> { return this.list(); }
  async getRegionGenes(chrom: string, start: number, end: number, exclude?: string): Promise<GeneModel[]> {
    const mine = (await this.annotation?.regionGenes(chrom, start, end, exclude)) ?? [];
    const b = humanBuild(this.reference.build);
    if (!b) return mine;
    const theirs = await getRegionGenes(b, chrom, start, end, exclude);
    if (!mine.length) return theirs;
    // the file's genes win over RefSeq's of the same name
    const names = new Set(mine.map(g => g.gene_name.toUpperCase()));
    return [...mine, ...theirs.filter(g => !names.has(g.gene_name.toUpperCase()))].sort((x, y) => x.start - y.start);
  }
  async getRegionTranscripts(chrom: string, start: number, end: number): Promise<SvTranscript[]> {
    const mine = (await this.annotation?.regionTranscripts(chrom, start, end)) ?? [];
    const b = humanBuild(this.reference.build);
    if (!b) return mine;
    const theirs = await getRegionTranscripts(b, chrom, start, end);
    const genes = new Set(mine.map(t => t.gene.toUpperCase()));
    return [...mine, ...theirs.filter(t => !genes.has(t.gene.toUpperCase()))];
  }
  async getGeneAnnotations(chrom: string, start: number, end: number, symbols: string[]): Promise<{ dosage: Map<string, DosageScore>; constraint: Map<string, Constraint>; notes: string[] }> {
    const build = humanBuild(this.reference.build), notes: string[] = [];
    if (!build) return { dosage: new Map(), constraint: new Map(), notes: ['ClinGen dosage and gnomAD constraint: human builds only'] };
    const [dosage, constraint] = await Promise.all([
      getDosageScores(build, chrom, start, end).then(d => { notes.push('ClinGen dosage: UCSC Genome Browser'); return d; }).catch(e => { notes.push(`ClinGen dosage unavailable (${e?.message || e})`); return new Map<string, DosageScore>(); }),
      getConstraint(build, symbols, { chrom, start, end }).then(c => { notes.push(c.source); return c.values as Map<string, Constraint>; }).catch(e => { notes.push(`gnomAD constraint unavailable (${e?.message || e})`); return new Map<string, Constraint>(); }),
    ]);
    return { dosage, constraint, notes };
  }
  /** segmental duplications and blacklisted stretches of a chromosome (UCSC; the depth scan's mask); empty off the human builds */
  async getDifficultRegions(chrom: string) {
    const b = humanBuild(this.reference.build);
    return b ? getDifficultRegions(b, chrom, chromLength(b, chrom) ?? 300_000_000) : { segdup: [], blacklist: [] };
  }
  async getCytobands(chrom: string) {
    const b = humanBuild(this.reference.build);
    return b ? getCytobands(b, chrom, chromLength(b, chrom) ?? 300_000_000) : [];
  }
  async getPopulationSvs(chrom: string, start: number, end: number): Promise<PopulationSv[]> {
    return (await getDgvGold(this.human('DGV'), chrom, start, end)).map(parseDgvItem).filter((v): v is PopulationSv => !!v);
  }
  async getClinvar(which: 'sv' | 'snv', chrom: string, start: number, end: number, opts?: { vus?: boolean }) { return getClinvar(this.human('ClinVar'), which, chrom, start, end, opts); }
  async getProteinDomains(model: ProteinModelRef): Promise<ProteinDomain[]> { return getProteinDomains(this.human('Protein domains'), model); }
  async getCommonSnps(chrom: string, start: number, end: number) { return getCommonSnps(this.human('dbSNP'), chrom, start, end); }
  getGtexTissues(): Promise<GtexTissue[]> {
    if (this.reference.build !== 'GRCh38') return Promise.reject(new Error('GTEx tissue tracks need GRCh38 (GTEx v8/v10 are hg38)'));
    return getGtexTissues();
  }
  getGtexProfile(geneName: string, geneId: string | undefined, tissue: GtexTissue): Promise<GtexProfile> { return getGtexProfile(geneName, geneId, tissue); }
  async getReference(chrom: string, start: number, end: number): Promise<string | null> { const s = await this.getReferenceSeq(chrom, start, end); return s == null ? null : s.toUpperCase(); }
  async getRandomSample(_runId: number, excludeId: number): Promise<SampleRef> {
    const other = this.list().find(s => s.id !== excludeId);
    if (!other) throw new Error('No other sample');
    return other;
  }

  private strandCalls = new Map<number, StrandnessCall>();

  /** Every loaded file is the "run": per-exon depth of each of them, strand-aware when the library is detected as stranded. */
  async getExonUsage(_runId: number, chrom: string, strand: number, exons: [number, number][], minMapq: number): Promise<ExonUsageResponse> {
    const geneStrand = strand >= 0 ? 1 : -1;
    const samples: SampleExonDepths[] = [];
    for (const s of this.list()) {
      try {
        const perExon: Scan[] = [];
        const k = this.providerOf(s.id);
        if (k && !k.p.exonReads) throw new Error('exon depths are not available for this file');
        for (const [a, b] of exons) perExon.push(k ? await k.p.exonReads!(k.s, chrom, a, b, minMapq, EXON_USAGE_MAX_READS) : await this.scan(s.id, chrom, a, b, minMapq, EXON_USAGE_MAX_READS, true));
        let strandness = this.strandCalls.get(s.id), fraction: number | null = null;
        if (!strandness) {
          const call = detectStrandness(perExon.flatMap(x => x.kept), geneStrand);
          strandness = call.strandness; fraction = call.fraction;
          if (strandness === 'firststrand' || strandness === 'secondstrand') this.strandCalls.set(s.id, strandness);
        }
        const keep = strandKeeper(strandness, geneStrand);
        samples.push({
          sample_id: s.id, sample_name: s.name, strandness, strand_fraction: fraction,
          exons: perExon.map((sc, i) => {
            const d = exonDepth(sc.kept.filter(keep).map(r => encodeRead(r, null, 0)), exons[i][0], exons[i][1]);
            return sc.rate === 1 ? d : { median: d.median * sc.rate, mean: d.mean * sc.rate, reads: d.reads * sc.rate };
          }),
        });
      } catch (e: any) {
        samples.push({ sample_id: s.id, sample_name: s.name, strandness: 'unknown', strand_fraction: null, exons: [], error: e?.message || String(e) });
      }
    }
    return { run_id: 0, chrom, exons, samples };
  }

  // ---------------- Coverage: exact, streamed, kept ----------------
  // Coverage requests count every read of their window straight from its packed CIGAR into a per-sample
  // CoverageState (see coverage.ts): no read object, no sampling, and what was counted once is not decoded
  // again — panning back, a later request inside the same stretch, another gene model's boundaries, or
  // "unique only" toggled are answered from the counts.

  /** What each sample has counted, one chromosome stretch per sample. */
  private coverage = new Map<number, CoverageState>();
  /** Requests of one sample run one after the other: they grow the same state. */
  private coverageLocks = new Map<number, Promise<unknown>>();
  /** Whether a file's records carry NH (uniqueness from it) or not (from MAPQ), or how many were probed so far. */

  private locked<T>(locks: Map<number, Promise<unknown>>, id: number, job: () => Promise<T>): Promise<T> {
    const run = (locks.get(id) ?? Promise.resolve()).catch(() => undefined).then(job);
    // the lock holds that the job ended, not its result (else each sample's last result stays for the page's life)
    locks.set(id, run.then(() => undefined, () => undefined));
    return run;
  }

  /**
   * Counts one record into a layer. With `structural`, the records the structural evidence reads
   * (SA tag, a clip of RESCUE_MIN_CLIP bases or more, a deletion of SV_MIN_DELETION or more, a mate
   * elsewhere, on the same strand or far away) are kept whole; the others would add nothing to it
   * but their insert size, which the layer histograms instead.
   */
  private countRecord(id: number, layer: Layer, view: RecordView<any>, r: any, seqId: number, refNames: string[], structural: boolean | 'rna', secondary = false, minLength = 0): void {
    const flags = view.flags(r);
    if (!keepFlagsWith(flags, secondary)) return;
    const mapq = view.mapq(r);
    const ops = view.ops(r);
    if (minLength && opsReadLength(ops) < minLength) return;
    const start = view.start(r);
    const insert = (flags & 1) && (flags & 2) ? Math.abs(view.tlen(r)) : 0;
    layer.add(start, ops, mapq, insert, flags);
    if (!structural) return;
    let keep = false, refLen = 0;
    for (let k = 0; k < ops.length; k++) {
      const len = ops[k] >>> 4, op = ops[k] & 15;
      if ((op === 4 || op === 5) && len >= RESCUE_MIN_CLIP) keep = true;
      else if ((op === 2 || op === 1) && len >= SV_MIN_DELETION && structural !== 'rna') keep = true;
      if (op === 0 || op === 2 || op === 3 || op === 7 || op === 8) refLen += len;
    }
    // an RNA library's pairs are left out: the introns between two mates make most of them look discordant
    if (!keep && structural !== 'rna' && (flags & 1) && !(flags & 8)) {
      const mate = view.mateRef(r);
      const rev = (flags & 16) !== 0, mp = view.matePos(r);
      // the mate elsewhere, on the same strand, far away, or facing away (← →: the reverse mate on the left), from the
      // positions (aligners set the TLEN sign of such pairs differently)
      keep = mate >= 0 && (mate !== seqId || rev === ((flags & 32) !== 0) || Math.abs(view.tlen(r)) > 1000 || (Math.abs(mp - start) > OUTWARD_MIN_BP && (rev ? start < mp : mp < start)));
    }
    if (!keep) keep = typeof view.sa(r) === 'string';
    if (keep) layer.sv.push({ r: view.raw(r, true, true, refNames), mapq, end: start + refLen });
  }

  /**
   * Grows a sample's counted stretch to cover [from, to), tile by tile, each tile's records counted in
   * one synchronous step after they arrive: an abort between tiles leaves the state whole. Growing right
   * adds the reads starting in the new tiles; growing left also rebuilds the spill (see CoverageState).
   */
  private fill(id: number, st: CoverageState, loc: { o: Opened; name: string; seqId: number }, from: number, to: number, signal?: AbortSignal, onTile?: () => void | Promise<void>): Promise<void> {
    const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
    return this.fillStretch(id, st, loc, from, to, () => new Layer(st.strands),
      (layer, r) => this.countRecord(id, layer, view, r, loc.seqId, loc.o.refNames, st.structural, st.secondary, st.minLength), signal, onTile);
  }

  /**
   * Grows a counted stretch (coverage, or allele counts) to cover [from, to), tile by tile. Each tile's records are
   * counted in one synchronous step after they arrive (and after `prepare`, when given, has fetched what the counting
   * needs), so an abort between tiles leaves the state whole. Growing right adds the reads starting in the new tiles;
   * growing left also rebuilds the spill (see CoverageState).
   */
  private async fillStretch<L>(id: number, st: { owned: L; spill: L; ps: number; pe: number; readonly empty: boolean }, loc: { o: Opened; name: string; seqId: number },
    from: number, to: number, newLayer: () => L, count: (layer: L, r: any) => void, signal?: AbortSignal, onTile?: () => void | Promise<void>,
    prepare?: (recs: any[]) => Promise<void>): Promise<void> {
    const view: RecordView<any> = loc.o.kind === 'bam' ? BAM_VIEW : CRAM_VIEW;
    const records = async (a: number, b: number): Promise<any[]> => {
      const recs: any[] = loc.o.kind === 'bam'
        ? await loc.o.bam.getRecordsForRange(loc.name, a, b, { signal })
        : await loc.o.cram.getRecordsForRange(loc.seqId, a, b, { signal });
      if (prepare) { await prepare(recs); throwIfAborted(signal); }
      return recs;
    };
    let seen = 0;
    const calibrate = (bytes: number) => { if (seen >= 1000 && bytes > 0) this.bytesPerRead.set(id, bytes / seen); };
    if (st.empty) { st.ps = from; st.pe = from; }
    if (to > st.pe) this.warmCramReference(loc, st.pe, to);
    if (from < st.ps) this.warmCramReference(loc, from, st.ps);
    if (to > st.pe) {
      const a0 = st.pe, bytes = await this.indexBytes(loc, a0, to, signal);
      const tile = this.tileSize(id, a0, to, bytes);
      seen = 0;
      while (st.pe < to) {
        throwIfAborted(signal);
        const a = st.pe, b = Math.min(to, a + tile);
        const recs = await records(a, b);
        const first = st.pe === st.ps;   // nothing owned yet: the reads reaching in from the left are the spill
        for (const r of recs) {
          const rs = view.start(r);
          if (rs < a) { if (first) count(st.spill, r); continue; }
          seen++;
          count(st.owned, r);
        }
        st.pe = b;
        if (b < to) { await onTile?.(); await yieldToUi(); }
      }
      calibrate(bytes);
    }
    if (from < st.ps) {
      const b0 = st.ps, bytes = await this.indexBytes(loc, from, b0, signal);
      const tile = this.tileSize(id, from, b0, bytes);
      seen = 0;
      while (st.ps > from) {
        throwIfAborted(signal);
        const b = st.ps, a = Math.max(from, b - tile);
        const recs = await records(a, b);
        const spill = newLayer();
        for (const r of recs) {
          const rs = view.start(r);
          if (rs >= a) seen++;
          count(rs < a ? spill : st.owned, r);
        }
        st.spill = spill;
        st.ps = a;
        if (a > from) { await onTile?.(); await yieldToUi(); }
      }
      calibrate(bytes);
    }
  }

  /** The sample's state for a request on `chrom` around [start, end): kept when the request is near it, started over otherwise. */
  private coverageState(id: number, chrom: string, start: number, end: number, structural: boolean | 'rna', secondary = false, strands = false, minLength = 0): CoverageState {
    let st = this.coverage.get(id);
    const gap = Math.max(end - start, COVERAGE_MIN_GAP);
    // records kept for a genomic library include those of an RNA library (split and clipped reads), not the reverse
    // counts made with the strands answer a request without them, not the reverse
    if (!st || st.chrom !== chrom || st.secondary !== secondary || st.minLength !== minLength || (strands && !st.strands) || (structural && (!st.structural || (structural === true && st.structural === 'rna')))
      || (!st.empty && (start > st.pe + gap || end < st.ps - gap))
      || (!st.empty && Math.max(st.pe, end) - Math.min(st.ps, start) > COVERAGE_MAX_SPAN)) {
      st = new CoverageState(chrom, structural, secondary, strands, minLength);
      this.coverage.set(id, st);
    }
    st.lastUsed = Date.now();
    return st;
  }

  /** Drops the least recently used samples' counts while all of them together are over COVERAGE_CACHE_BYTES. */
  private trimCoverage(keep: number): void {
    let total = 0;
    for (const st of this.coverage.values()) total += st.bytes;
    const others = [...this.coverage.entries()].filter(([id]) => id !== keep).sort((a, b) => a[1].lastUsed - b[1].lastUsed);
    for (const [id, st] of others) { if (total <= COVERAGE_CACHE_BYTES) break; total -= st.bytes; this.coverage.delete(id); }
  }

  /**
   * Exact coverage, junctions and boundary-spanning counts of [start, end). The core (the view) is
   * counted first, in full whatever its depth, and handed to `opts.onProgress` as it fills; the
   * margins follow within `opts.maxReads` (an index estimate of what they cost) and the returned
   * `window` says how far they went. Everything counted stays with the sample for later requests.
   */
  /** reading ahead of a coverage request (warmCoverage), by sample: what it reads for, and how to stop it */
  private warming = new Map<number, { key: string; ctl: AbortController }>();
  private static warmKey = (chrom: string, o: { structural?: boolean | 'rna'; secondary?: boolean; strands?: boolean; minReadLength?: number }) =>
    `${chrom}|${o.structural || false}|${!!o.secondary}|${!!o.strands}|${o.minReadLength && o.minReadLength > 0 ? o.minReadLength : 0}`;
  /**
   * Reads a sample's alignments over [start, end) into its coverage counts ahead of the request that will ask for them:
   * the viewer calls it as soon as a gene's place is known (UCSC's search answered), while its transcript models are
   * still on their way, so that the request made once they are there finds the view counted and only slices it. The
   * same counts as getCoverage's (coverageState, fill), under the same lock; a request asking for other counts (another
   * chromosome, the strands, secondary alignments…) stops it first, as does the next warm-up of the sample. A sample read
   * by a provider, or a stretch past MAX_REGION_BP, is not read ahead.
   */
  async warmCoverage(sampleId: number, chrom: string, start: number, end: number, opts: { structural?: boolean | 'rna'; secondary?: boolean; strands?: boolean; minReadLength?: number } = {}): Promise<void> {
    if (!this.samples.has(sampleId) || this.providerOf(sampleId) || end - start > MAX_REGION_BP || end <= start) return;
    this.warming.get(sampleId)?.ctl.abort();
    const ctl = new AbortController(), key = LocalDataSource.warmKey(chrom, opts);
    this.warming.set(sampleId, { key, ctl });
    try {
      const loc = await this.locate(sampleId, chrom);
      if (!loc || ctl.signal.aborted) return;
      await this.locked(this.coverageLocks, sampleId, async () => {
        if (ctl.signal.aborted) return;
        const st = this.coverageState(sampleId, loc.name, start, end, opts.structural || false, !!opts.secondary, !!opts.strands, opts.minReadLength && opts.minReadLength > 0 ? opts.minReadLength : 0);
        if (!st.covers(start, end)) await this.fill(sampleId, st, loc, start, end, ctl.signal);
        this.trimCoverage(sampleId);
      });
    } catch (e) {
      if (!isAbortError(e)) console.warn('[sashimi] reading ahead failed (the request will read it):', e);
    } finally {
      if (this.warming.get(sampleId)?.ctl === ctl) this.warming.delete(sampleId);
    }
  }

  async getCoverage(sampleId: number, chrom: string, start: number, end: number, minMapq: number, boundaries?: BoundaryHint, opts?: CoverageOptions): Promise<SampleCoverage> {
    const s = this.samples.get(sampleId);
    if (!s) throw new Error('Sample not found');
    // a read-ahead for other counts would only make this request wait for work it throws away
    const w = this.warming.get(sampleId);
    if (w && w.key !== LocalDataSource.warmKey(chrom, { structural: opts?.structural, secondary: opts?.secondary, strands: opts?.strands, minReadLength: opts?.minReadLength })) w.ctl.abort();
    if (end - start > MAX_REGION_BP) throw new Error(`Region too large (${(end - start).toLocaleString('en-US')} bp); maximum is ${MAX_REGION_BP.toLocaleString('en-US')} bp`);
    const k = this.providerOf(sampleId);
    if (k) return k.p.getCoverage(k.s, chrom, start, end, minMapq, boundaries, opts);
    const signal = opts?.signal;
    const loc = await this.locate(sampleId, chrom);
    const result = (w: { start: number; end: number }, sl: CoverageSlice, strands?: SampleCoverage['strands']): SampleCoverage => ({
      sample_id: sampleId, sample_name: s.name, coverage: sl.coverage, junctions: sl.junctions, spanning: sl.spanning, window: w, spliced: sl.spliced, strands,
    });
    if (!loc) return result({ start, end }, await readSlice([], minMapq, start, end, boundaries));
    return this.locked(this.coverageLocks, sampleId, async () => {
      throwIfAborted(signal);
      const core = { start: Math.max(start, Math.min(end, opts?.core?.start ?? start)), end: Math.min(end, Math.max(start, opts?.core?.end ?? end)) };
      if (core.end <= core.start) { core.start = start; core.end = end; }
      const structural = opts?.structural || false;
      const st = this.coverageState(sampleId, loc.name, start, end, structural, !!opts?.secondary, !!opts?.strands, opts?.minReadLength && opts.minReadLength > 0 ? opts.minReadLength : 0);
      const strandsOf = (w: { start: number; end: number }) => (opts?.strands ? strandSlices(st, minMapq, w.start, w.end, boundaries) : Promise.resolve(undefined));
      const exact = () => ({ start: Math.max(start, st.ps), end: Math.min(end, st.pe) });
      // a partial answer costs a slice of everything counted so far, which on a wide, deep window is ~10⁶ runs: the next
      // one waits at least PROGRESS_MS and 4× what the last one took, so the partials never take over the reading
      let next = 0;
      const progress = async (force: boolean) => {
        if (!opts?.onProgress) return;
        const t0 = performance.now();
        if (!force && t0 < next) return;
        const w = exact();
        if (w.end <= w.start) return;
        const sl = await st.slice(minMapq, w.start, w.end, boundaries, yieldToUi);
        const strands = await strandsOf(w);
        throwIfAborted(signal);
        const t1 = performance.now();
        next = t1 + Math.max(PROGRESS_MS, 4 * (t1 - t0));
        opts.onProgress(result(w, sl, strands));
      };
      // 1. the view, whatever its depth
      await this.fill(sampleId, st, loc, core.start, core.end, signal, () => progress(false));
      // 2. the margins, within their budget; what was already counted costs nothing and is not trimmed
      if (!st.covers(start, end)) {
        const cap = Math.max(1000, opts?.maxReads ?? DEFAULT_MARGIN_READS);
        const win = await this.budgetWindow(sampleId, chrom, start, end, core, cap, signal);
        if (!st.covers(win.start, win.end)) {
          await progress(true);
          await this.fill(sampleId, st, loc, win.start, win.end, signal, () => progress(false));
        }
      }
      this.trimCoverage(sampleId);
      const w = exact();
      const sl = await st.slice(minMapq, w.start, w.end, boundaries, yieldToUi);
      const strands = await strandsOf(w);
      throwIfAborted(signal);
      const out = result(w, sl, strands);
      if (structural) {
        // the reference of the window lets clip clusters be placed by realignment and clipped reads be rescued at the
        // breakpoints seen: fetched when the window has something to place or rescue, the whole window with a FASTA;
        // through the web APIs REALIGN_MAX_BP of it at most, around the view (a wide view then keeps its placed clips,
        // those of its margins beyond it staying unplaced)
        const rna = structural === 'rna';
        let ev = structuralEvidence(sl.sv, loc.name, w.start, w.end, 1, null, sl.insertMedian, rna);
        {
          const hasArcs = ev.splits.length + ev.deletions.length + (ev.duplications?.length ?? 0) + (ev.inversions?.length ?? 0) > 0;
          // an insertion in a CIGAR is a tandem copy when its bases are the reference next to it: the reference is read
          // that much further on each side (up to TANDEM_MAX_BP), so that a copy starting before the window is found
          const insLen = Math.min(TANDEM_MAX_BP, longestPlaceableInsertion(sl.sv));
          if (hasRealignableClips(sl.sv) || (hasArcs && hasRescuableClips(sl.sv)) || insLen) {
            try {
              const flank = Math.max(insLen ? insLen + 200 : 0, !rna ? 0 : this.reference.fasta ? RNA_REALIGN_FLANK_BP : REALIGN_MAX_BP);
              let rs = Math.max(0, w.start - flank), re = w.end + flank;
              if (!this.reference.fasta && re - rs > REALIGN_MAX_BP) {
                const mid = Math.floor((core.start + core.end) / 2);
                rs = Math.max(0, mid - REALIGN_MAX_BP / 2); re = rs + REALIGN_MAX_BP;
              }
              let wideErr = '';
              const asked = `${chrom}:${rs + 1}-${re}`;
              let seq = await this.getReferenceSeq(chrom, rs, re).catch(e => { wideErr = String(e?.message ?? e); return null; });
              // the window alone when the wider stretch cannot be had: a tandem copy is still told by its end next to the insertion
              if (!seq && (rs < w.start || re > w.end) && (this.reference.fasta || w.end - w.start <= REALIGN_MAX_BP)) { rs = w.start; re = w.end; seq = await this.getReferenceSeq(chrom, rs, re); }
              if (seq) ev = structuralEvidence(sl.sv, loc.name, w.start, w.end, 1, { start: rs, seq }, sl.insertMedian, rna);
              if (wideErr && ev.diagnostics) ev.diagnostics.referenceError = `${asked}: ${wideErr}`;
            } catch (e) {
              console.warn('reference for clip realignment not available:', e);
              if (ev.diagnostics) ev.diagnostics.referenceError = String((e as Error)?.message ?? e);
            }
            // outside the catch: a reference that cannot be fetched is not fatal, a caller that gave up is
            throwIfAborted(signal);
          }
        }
        // only the records carrying evidence went in; the reads the evidence was gathered from are all those counted
        out.structural = { ...ev, reads: sl.spliced.reads };
      }
      return out;
    });
  }

  async getReads(sampleId: number, chrom: string, start: number, end: number, minMapq: number, maxReads: number,
    mode: 'reads' | 'collapsed', minSupport: number, minVaf: number, opts?: ReadsOptions): Promise<ReadsResponse> {
    const s = this.samples.get(sampleId);
    if (!s) throw new Error('Sample not found');
    if (end - start > MAX_READS_REGION_BP) throw new Error(`Region too large for reads (${(end - start).toLocaleString('en-US')} bp)`);
    const collapsed = mode === 'collapsed';
    // a collapsed window decodes up to 40 000 reads and groups or phases them, which froze the page on deep data: the
    // worker does it, and only the answer (sites, groups, haplotypes; no read) comes back
    if (collapsed && this.variantScanner?.collapse && !s.embedded) return this.variantScanner.collapse(sampleId, chrom, start, end, minMapq, maxReads, minSupport, minVaf, opts);
    const k = this.providerOf(sampleId);
    if (k) return k.p.getReads(k.s, chrom, start, end, minMapq, maxReads, mode, minSupport, minVaf, opts);
    const support = !collapsed ? opts?.support : undefined;
    // reads phased in reads mode: more of them read for the phasing, `maxReads` of them returned (answerReads)
    const phased = !collapsed && !support && !!opts?.phase;
    // the supporting reads are read with room to spare (only they are kept), then every k-th past the cap below: the
    // scan's own thinning halves what it holds each time it overflows, which left between half the cap and the cap; it
    // now only bounds the memory past 32 times the cap
    const cap = collapsed ? Math.max(40000, maxReads) : support ? 32 * Math.max(1, maxReads) : phased ? Math.max(READS_PHASE_CAP, maxReads) : Math.max(100, maxReads);
    const ownName = (await this.locate(sampleId, chrom))?.name ?? chrom;
    // filtered and sampled before sequences and qualities are decoded: only the reads shown pay for them; the pair
    // fields (mate position, template length) come along so that mates can be drawn linked. Without `support` the
    // sample is drawn by fragment (the name is read for it), so that pair mode shows whole pairs; the supporting reads
    // are sampled as reads, and their mates in the window added afterwards
    // a length floor and a support filter both apply before the cap (readFilter.ts)
    const minLength = minLengthOf(opts);
    const longEnough = (r: RawRead) => !minLength || rawReadLength(r) >= minLength;
    const scanned = await this.scan(sampleId, chrom, start, end, minMapq, cap, false,
      { structural: true, signal: opts?.signal, filter: support ? (r, full) => longEnough(r) && supportsRaw(r, ownName, support, full) : minLength ? longEnough : undefined, pairs: !support, secondary: !!opts?.secondary });
    const total = scanned.total;
    let raw = scanned.kept, mates = 0;
    if (support && raw.length > Math.max(1, maxReads)) {
      const want = Math.max(1, maxReads), step = raw.length / want;
      raw = Array.from({ length: want }, (_, i) => raw[Math.floor(i * step)]);
    }
    if (addsMates(support)) {
      // the mates of the supporting reads, where the window holds them (a second pass, over the names kept)
      const have = new Set(raw.map(r => `${r.name}:${r.start}:${r.flags}`));
      const want = new Set(raw.filter(r => r.flags & 1 && r.matePos != null && r.matePos >= start && r.matePos < end && (!r.mateChrom || r.mateChrom === ownName)).map(r => r.name));
      if (want.size) {
        const extra = await this.scan(sampleId, chrom, start, end, minMapq, Infinity, false,
          { structural: true, signal: opts?.signal, filter: r => want.has(r.name) && !have.has(`${r.name}:${r.start}:${r.flags}`) && longEnough(r), secondary: !!opts?.secondary });
        mates = extra.kept.length;
        raw = [...raw, ...extra.kept].sort((a, b) => a.start - b.start);
      }
    }
    const refStart = Math.max(0, start - 500);
    const ref = await this.getReferenceSeq(chrom, refStart, end + 500);
    throwIfAborted(opts?.signal);
    const reads: AlignedRead[] = raw.map(r => withMate(encodeRead(r, ref, refStart), r, ownName));
    if (opts?.methylation && !collapsed && ref) readMethylation(reads, raw, cpgSites(refStart, ref));
    const base = { sample_id: sampleId, sample_name: s.name, total, shown: reads.length - mates, ...(support ? { supporting: { mates } } : {}),
      reference: ref != null ? { start: refStart, seq: ref } : null, reference_source: ref != null ? this.lastReferenceSource : null };
    return answerReads(base, reads, start, end, mode, minSupport, minVaf, opts, phased ? Math.max(100, maxReads) : undefined);
  }
}
