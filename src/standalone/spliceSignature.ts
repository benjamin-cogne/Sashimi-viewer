/**
 * Splicing signatures: a fixed set of alternative 5′ splice site (A5SS) events whose usage shifts in a disorder, counted
 * in a sample's RNA-seq reads as rMATS-turbo counts them, and scored as the signature's authors score them.
 *
 * The first two are the RNU4-2 (ReNU syndrome) signatures of Dawes et al. (A cross-tissue splicing signature as a
 * quantitative biomarker for ReNU syndrome, medRxiv 2026, doi 10.64898/2026.09.26.26364077), as published with their
 * scoring tool renu-score (github.com/Computational-Rare-Disease-Genomics-WHG/renu_splicing_signature, config/insT.toml
 * and config/stem3.toml): the n.64_65insT signature (eleven events) and the provisional Stem III one (six events).
 * Their events are rMATS-turbo 4.3.0 A5SS events (`--libType fr-firststrand --anchorLength 1 --novelSS`, GENCODE v49 /
 * v46, GRCh38), counted as junction counts (JC).
 *
 * Counting (countA5ss) ports rMATS-turbo's own code (rMATS_pipeline/rmatspipeline/rmatspipeline.pyx, identical in
 * v4.3.0 and v4.4.0): which records are read (`filter_read`, `drop_clipping_info`, `check_strand`, `is_bam_exonread`,
 * `is_bam_multijunc`), how a read is encoded (`locate_exon`, `locate_multi` with --novelSS, `locate_novel`) and how an
 * A5SS event counts it (`count_alt35_right_flank_*` / `count_alt35_left_flank_*`, JC counts). One difference: rMATS
 * knows every exon of the gene from its GTF, this counter only the event's three exons (long, short, flanking); reads
 * whose encoding depends on another exon of the gene may count differently (tools: a comparison script against rMATS).
 *
 * Scoring (scoreSignature) is renu-score's (scoring.py): per event the log ratio log(2·IJC+1) − log(2·SJC+1) (the logit
 * of (IJC+0.5)/(IJC+SJC+1)), centred on the mean of the cohort's controls, oriented by the event's direction; the
 * uniform sum of those, the LASSO-weighted sum, and P(case) = σ(intercept + weighted sum). A sample with no read on an
 * event (IJC = SJC = 0) is scored on the events it has, never imputed.
 */
import { linkedConditions, type SampleLink } from '../components/sashimi/sampleLinks';

/** An A5SS event as rMATS writes it: 0-based starts, 1-based ends (half-open intervals), GRCh38. */
export interface A5ssEvent {
  /** renu-score's id: A5SS:GENE:chr:longExonStart_0base:longExonEnd:shortES:shortEE:flankingES:flankingEE */
  id: string;
  gene: string;
  chrom: string;
  strand: '+' | '-';
  ls: number; le: number; ss: number; se: number; fs: number; fe: number;
  /** +1: higher inclusion of the long form in cases; −1: lower */
  direction: 1 | -1;
  /** the LASSO weight (≥ 0) */
  weight: number;
}

export interface SplicingSignature {
  key: string;
  name: string;
  /** what it detects, in a line */
  summary: string;
  referenceGenome: 'GRCh38';
  intercept: number;
  /** minimum IJC + SJC for an event to be used (0: any read) */
  minReadDepth: number;
  events: A5ssEvent[];
  /** where it comes from */
  source: { citation: string; doi: string; url: string; file: string; exported?: string };
  /** the rMATS-turbo settings it was defined with */
  rmats: string;
  /** read before trusting a score */
  caveats: string[];
}

/** An event id of renu-score's form, checked as renu-score checks it (model.py Event.__post_init__). */
export function parseEventId(id: string, strand: string, direction: number, weight: number): A5ssEvent {
  const p = id.split(':');
  if (p.length !== 9 || p[0] !== 'A5SS' || !p[1] || !p[2] || p.slice(3).some(c => !/^[0-9]+$/.test(c))) throw new Error(`invalid A5SS event id: ${id}`);
  if (strand !== '+' && strand !== '-') throw new Error(`invalid strand for ${id}`);
  if (direction !== 1 && direction !== -1) throw new Error(`direction must be +1 or -1 for ${id}`);
  if (!Number.isFinite(weight) || weight < 0) throw new Error(`weight must be a nonnegative number for ${id}`);
  const [ls, le, ss, se, fs, fe] = p.slice(3).map(Number);
  const exons = ls < le && ss < se && fs < fe;
  const a5ss = strand === '+' ? ls === ss && se < le && le <= fs : ls < ss && le === se && fe <= ls;
  if (!exons || !a5ss) throw new Error(`invalid A5SS exon geometry for ${id}`);
  return { id, gene: p[1], chrom: p[2].startsWith('chr') ? p[2] : `chr${p[2]}`, strand, ls, le, ss, se, fs, fe, direction, weight };
}

const ev = (id: string, strand: '+' | '-', direction: 1 | -1, weight: number) => parseEventId(id, strand, direction, weight);
const RENU_URL = 'https://github.com/Computational-Rare-Disease-Genomics-WHG/renu_splicing_signature';
const RENU_CITATION = 'Dawes et al., A cross-tissue splicing signature as a quantitative biomarker for ReNU syndrome (medRxiv 2026)';
const RENU_DOI = '10.64898/2026.09.26.26364077';
const RENU_RMATS = 'rMATS-turbo 4.3.0, A5SS junction counts (JC), --libType fr-firststrand --anchorLength 1 --novelSS, GENCODE v49 (blood) / v46 (lymphocytes), GRCh38';
const RENU_CAVEATS = [
  'Research use: a biomarker under evaluation, not a diagnostic test.',
  'Scores are centred on the controls of the same run: score the sample with controls of the same tissue, library preparation, read length and aligner (at least two; the more the better).',
  'The signatures were developed for heterozygous de novo RNU4-2 variants of the T-loop (n.64_65insT) and of Stem III; individuals with biallelic RNU4-2 variants do not carry the 5′ splice site signature, and RNU5B-1 / RNU5A-1 variants have their own.',
  'Counts follow rMATS-turbo\'s rules (unique NH:i:1 reads, proper pairs, no indels, strand by library type); a file without NH tags gives no count, as with rMATS.',
];

/** RNU4-2 n.64_65insT, eleven events (renu-score config/insT.toml, exported 2026-11-04). */
export const RENU_INST: SplicingSignature = {
  key: 'rnu42-inst', name: 'RNU4-2 n.64_65insT', summary: 'ReNU syndrome, T-loop variant n.64_65insT: eleven A5SS events, LASSO',
  referenceGenome: 'GRCh38', intercept: -5.801580601, minReadDepth: 0,
  events: [
    ev('A5SS:TOP1:chr20:41113969:41114155:41113969:41114137:41115370:41115439', '+', -1, 1.14042455766648),
    ev('A5SS:PTBP3:chr9:112297831:112297916:112297840:112297916:112275843:112276013', '-', -1, 1.06368701929139),
    ev('A5SS:CTDSP2:chr12:57827533:57827590:57827551:57827590:57826995:57827097', '-', -1, 0.969370522153456),
    ev('A5SS:RAPGEF6:chr5:131446482:131446703:131446488:131446703:131442348:131442537', '-', -1, 0.841212521255102),
    ev('A5SS:MAP4K4:chr2:101887087:101887261:101887087:101887237:101887777:101887937', '+', 1, 0.814402833049619),
    ev('A5SS:NOSIP:chr19:49557080:49557249:49557089:49557249:49556874:49556993', '-', 1, 0.757724724952428),
    ev('A5SS:STX16:chr20:58667489:58667608:58667489:58667597:58667986:58668127', '+', 1, 0.374948358283195),
    ev('A5SS:RPS15A:chr16:18790243:18790334:18790309:18790334:18788980:18789118', '-', 1, 0.345633586259682),
    ev('A5SS:GMPR2:chr14:24233478:24233598:24233478:24233586:24235736:24235820', '+', -1, 0.323374634587344),
    ev('A5SS:KLHDC4:chr16:87756398:87756477:87756421:87756477:87755193:87755292', '-', 1, 0.312110135265812),
    ev('A5SS:PHF3:chr6:63711166:63711362:63711166:63711286:63711585:63726011', '+', -1, 0.068643539907702),
  ],
  source: { citation: RENU_CITATION, doi: RENU_DOI, url: RENU_URL, file: 'config/insT.toml', exported: '2026-11-04' },
  rmats: RENU_RMATS, caveats: RENU_CAVEATS,
};

/** RNU4-2 Stem III, six events, provisional (renu-score config/stem3.toml, exported 2026-11-30). */
export const RENU_STEM3: SplicingSignature = {
  key: 'rnu42-stem3', name: 'RNU4-2 Stem III (provisional)', summary: 'ReNU syndrome, Stem III variants (n.75–79): six A5SS events, LASSO, provisional',
  referenceGenome: 'GRCh38', intercept: -9.394622907, minReadDepth: 0,
  events: [
    ev('A5SS:SF1:chr11:64767566:64767844:64767570:64767844:64767191:64767251', '-', 1, 4.72532691961926),
    ev('A5SS:PRRC2C:chr1:171584418:171584541:171584418:171584526:171587002:171587221', '+', 1, 3.97177182167648),
    ev('A5SS:NUP98:chr11:3760487:3760626:3760538:3760626:3753315:3753408', '-', 1, 3.87857059757962),
    ev('A5SS:GNB1:chr1:1787321:1787437:1787325:1787437:1785285:1787053', '-', -1, 3.58473713458104),
    ev('A5SS:MAP4K4:chr2:101887087:101887261:101887087:101887237:101887777:101887937', '+', 1, 2.39740466331385),
    ev('A5SS:HNRNPC:chr14:21230957:21231072:21230996:21231072:21230318:21230366', '-', -1, 0.682075024850093),
  ],
  source: { citation: RENU_CITATION, doi: RENU_DOI, url: RENU_URL, file: 'config/stem3.toml', exported: '2026-11-30' },
  rmats: RENU_RMATS, caveats: RENU_CAVEATS,
};

export const SIGNATURES: SplicingSignature[] = [RENU_INST, RENU_STEM3];

/**
 * A signature file of renu-score's form (schema_version 1: name, reference_genome, intercept, min_read_depth, and
 * [[events]] tables of id, strand, direction, weight). Only that subset of TOML is read: `key = value` lines, strings in
 * double quotes, numbers, comments.
 */
export function parseSignatureToml(text: string, fileName = 'signature.toml'): SplicingSignature {
  const top: Record<string, string | number> = {};
  const events: Record<string, string | number>[] = [];
  let cur: Record<string, string | number> = top;
  for (const raw of text.split(/\r?\n/)) {
    const line = raw.replace(/\s+#.*$/, '').replace(/^#.*$/, '').trim();
    if (!line) continue;
    if (line === '[[events]]') { cur = {}; events.push(cur); continue; }
    if (/^\[/.test(line)) throw new Error(`unexpected table ${line}`);
    const m = /^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$/.exec(line);
    if (!m) throw new Error(`unreadable line: ${line}`);
    const v = m[2].trim();
    const s = /^"((?:[^"\\]|\\.)*)"$/.exec(v);
    if (s) cur[m[1]] = s[1].replace(/\\(.)/g, '$1');
    else if (/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(v)) cur[m[1]] = Number(v);
    else throw new Error(`unreadable value for ${m[1]}: ${v}`);
  }
  if (top.schema_version !== 1) throw new Error('schema_version must be 1');
  if (typeof top.name !== 'string' || !top.name.trim()) throw new Error('name must be a nonempty string');
  if (top.reference_genome !== 'GRCh38') throw new Error(`reference_genome ${String(top.reference_genome)}: only GRCh38 signatures are read`);
  if (typeof top.intercept !== 'number' || !Number.isFinite(top.intercept)) throw new Error('intercept must be a finite number');
  const min = top.min_read_depth ?? 0;
  if (typeof min !== 'number' || !Number.isInteger(min) || min < 0) throw new Error('min_read_depth must be a nonnegative integer');
  if (!events.length) throw new Error('the signature has no event');
  const out = events.map(e => parseEventId(String(e.id), String(e.strand), Number(e.direction), Number(e.weight)));
  const keys = new Set<string>();
  for (const e of out) { const k = eventKey(e); if (keys.has(k)) throw new Error(`duplicate event coordinates: ${e.id}`); keys.add(k); }
  return {
    key: `file:${fileName}`, name: top.name, summary: `${out.length} A5SS events, from ${fileName}`, referenceGenome: 'GRCh38',
    intercept: top.intercept, minReadDepth: min, events: out,
    source: { citation: `Signature file ${fileName}`, doi: '', url: '', file: fileName },
    rmats: 'as its authors defined it (match their rMATS-turbo settings)', caveats: RENU_CAVEATS,
  };
}

/** An event's identity across files: chromosome without "chr", strand and its six coordinates (renu-score event_key). */
export const eventKey = (e: { chrom: string; strand: string; ls: number; le: number; ss: number; se: number; fs: number; fe: number }) =>
  `${e.chrom.replace(/^chr/, '')}:${e.strand}:${e.ls}:${e.le}:${e.ss}:${e.se}:${e.fs}:${e.fe}`;

// ---------------------------------------------------------------- counting (rMATS-turbo's rules) ----------------

/** A library's orientation, as rMATS names it. */
export type RmatsLibType = 'fr-firststrand' | 'fr-secondstrand' | 'fr-unstranded';

export interface RmatsOptions {
  libType: RmatsLibType;
  /** --anchorLength (both signatures: 1) */
  anchor: number;
  /** --allow-clipping: soft or hard clipping at the ends is dropped rather than the read */
  allowClipping: boolean;
  /** --readLength without --variable-read-length: only reads of that length (clipped bases included); null: any length */
  readLength: number | null;
}
export const RENU_RMATS_OPTIONS: Omit<RmatsOptions, 'libType'> = { anchor: 1, allowClipping: true, readLength: null };

/** An alignment record, as much of it as rMATS reads: its CIGAR as text, or packed as BAM stores it (length << 4 | op). */
export interface AlignmentRecord { start: number; cigar?: string; ops?: ArrayLike<number>; flags: number; nh: number | null }

/** What became of the records read for an event (rMATS's read outcome counts, for the event's window). */
export interface CountOutcome {
  /** reads counted toward the event (each mate on its own) */
  used: number;
  notPaired: number; notNh1: number; noNh: number; clipped: number; badCigar: number; wrongLength: number; wrongStrand: number;
}
export interface A5ssCounts {
  ijc: number; sjc: number;
  /** IJC split as rMATS splits it: junction long → flanking, unspliced reads across the short exon's donor (junction or exon reads) */
  longToFlanking: number; shortToFlanking: number; acrossShort: number;
  outcome: CountOutcome;
}

const CIGAR_RE = /(\d+)([MIDNSHP=X])/g;
type Op = { len: number; t: string };
const parseOps = (cigar: string): Op[] => { const out: Op[] = []; CIGAR_RE.lastIndex = 0; let m: RegExpExecArray | null; while ((m = CIGAR_RE.exec(cigar))) out.push({ len: +m[1], t: m[2] }); return out; };
const OP_CHARS = 'MIDNSHP=X';
/** a packed CIGAR (BAM: length << 4 | op) as operations */


const F_PAIRED = 0x1, F_PROPER = 0x2, F_REV = 0x10, F_MATE_REV = 0x20, F_FIRST = 0x40, F_SECOND = 0x80;
/** check_strand: the transcript strand a read stands for, '.' when its flags cannot tell (rMATS drops it in a stranded library). */
function readStrand(flags: number, paired: boolean, lib: RmatsLibType): '+' | '-' | '.' {
  if (lib === 'fr-unstranded') return '.';
  const rev = (flags & F_REV) !== 0;
  if (!paired) return (rev === (lib === 'fr-firststrand')) ? '+' : '-';
  const mateRev = (flags & F_MATE_REV) !== 0, first = (flags & F_FIRST) !== 0, second = (flags & F_SECOND) !== 0;
  if (!((rev !== mateRev) && (first !== second))) return '.';
  const plus = first ? rev : !rev;   // fr-firststrand: read 1 reverse, or read 2 forward, is +
  return (plus === (lib === 'fr-firststrand')) ? '+' : '-';
}

type Tetrad = { first: number; second: number; third: number; fourth: number };
/**
 * locate_exon, line for line: where an unspliced read [mc, mec] (1-based, inclusive) starts and ends relative to the
 * gene's exons `exons` ([1-based start, 1-based end], sorted), with the anchor `a` (rl_jl).
 */
function locateExon(mc: number, mec: number, a: number, exons: [number, number][], t: Tetrad = { first: -1, second: -1, third: -1, fourth: -1 }): Tetrad {
  t.first = -1; t.second = -1; t.third = -1; t.fourth = -1;
  for (const [s1, e1] of exons) {
    const idxi = s1 - 1;
    if (mec > idxi) {
      const idxj = e1;
      if (mc > idxi) {
        if (mc > idxj) {
          if (t.first < idxj + 1) t.first = idxj + 1;
        } else if (mc < idxj) {
          if (t.first < idxi + 1) t.first = idxi + 1;
          if (t.second > idxj - 1 || t.second === -1) t.second = idxj - 1;
          if (t.second > idxj - a) {
            if (mc === idxj - a + 1) { t.first = idxj - a + 1; t.second = t.first; }
            else if (mc < idxj - a + 1) t.second = idxj - a;
          }
        } else { t.first = idxj; t.second = idxj; }
      } else if (mc < idxi) {
        if (t.second > idxi - 1 || t.second === -1) t.second = idxi - 1;
        if (t.second > idxi - a) {
          if (mc === idxi - a + 1) { t.first = idxi - a + 1; t.second = t.first; }
          else if (mc < idxi - a + 1) t.second = idxi - a;
        }
      } else { t.first = idxi; t.second = idxi; }
      if (mec < idxj) {
        if (t.fourth > idxj - 1 || t.fourth === -1) t.fourth = idxj - 1;
        if (t.third < idxi + 1) t.third = idxi + 1;
        if (t.third < idxi + a) {
          if (mec === idxi + a) { t.third = idxi + a; t.fourth = t.third; }
          else if (mec > idxi + a) t.third = idxi + a + 1;
        }
      } else if (mec > idxj) {
        if (t.third < idxj + 1) t.third = idxj + 1;
        if (t.third < idxj + a) {
          if (mec === idxj + a) { t.third = idxj + a; t.fourth = t.third; }
          else if (mec > idxj + a) t.third = idxj + a + 1;
        }
      } else { t.third = idxj; t.fourth = idxj; }
    } else if (mec < idxi) {
      if (t.fourth > idxi - 1 || t.fourth === -1) t.fourth = idxi - 1;
      if (t.second > idxi - 1 || t.second === -1) t.second = idxi - 1;
      if (t.second > idxi - a) {
        if (mc === idxi - a + 1) { t.first = idxi - a + 1; t.second = t.first; }
        else if (mc < idxi - a + 1) t.second = idxi - a;
      }
      break;
    } else { t.third = idxi; t.fourth = idxi; }
  }
  return t;
}

/**
 * locate_novel's verdict on a junction (donor end jS 1-based, acceptor start jE 0-based) for a gene known by its exons:
 * connected when both ends are exon boundaries, or (--novelSS) one is and the intron is at least `mil` (50) long.
 * rMATS first looks for the junction in the gene's transcripts; a junction between two exons of a transcript has both
 * ends at exon boundaries, so the boundary test covers it.
 */
function connected(jS: number, jE: number, exons: [number, number][], mil = 50): boolean {
  const left = exons.some(([, e]) => e === jS), right = exons.some(([s]) => s === jE + 1);
  return (left && right) || ((left || right) && jE - jS >= mil);
}

// BAM CIGAR operation codes (length << 4 | op)
const OP_M = 0, OP_N = 3, OP_S = 4, OP_H = 5;
/** scratch for one read's junctions (donor end 1-based, acceptor start 0-based; −1 when rMATS cannot place it) */
let jDon = new Int32Array(64), jAcc = new Int32Array(64);
const tetrad: Tetrad = { first: -1, second: -1, third: -1, fourth: -1 };

/**
 * An A5SS event's counter, fed one alignment record at a time (`add`), with no allocation per read: its CIGAR packed as
 * BAM stores it (length << 4 | op). The rules are countA5ss's (rMATS-turbo's, see there), which runs on this counter.
 */
export class A5ssCounter {
  readonly counts: A5ssCounts;
  private readonly exons: [number, number][];
  private readonly right: boolean;
  constructor(private readonly e: A5ssEvent, private readonly o: RmatsOptions) {
    this.exons = ([[e.ls + 1, e.le], [e.ss + 1, e.se], [e.fs + 1, e.fe]] as [number, number][])
      .filter((x, i, all) => all.findIndex(y => y[0] === x[0] && y[1] === x[1]) === i)
      .sort((x, y) => x[0] - y[0] || x[1] - y[1]);
    this.right = e.fs > e.le;   // the flanking exon downstream: A5SS on the + strand
    this.counts = { ijc: 0, sjc: 0, longToFlanking: 0, shortToFlanking: 0, acrossShort: 0, outcome: emptyOutcome() };
  }
  /** one record: its 0-based start, flags, NH tag (null: none) and its `n` CIGAR operations, packed */
  add(start: number, flags: number, nh: number | null, ops: ArrayLike<number>, n: number): void {
    const e = this.e, o = this.o, a = o.anchor, out = this.counts, oc = out.outcome;
    if (flags & 0x4) return;
    // drop_clipping_info: clipping at the ends dropped, clipping inside the read invalid
    let i0 = 0, clipped = 0;
    while (i0 < n && ((ops[i0] & 15) === OP_S || (ops[i0] & 15) === OP_H)) clipped += ops[i0++] >>> 4;
    let i1 = i0;
    while (i1 < n && (ops[i1] & 15) !== OP_S && (ops[i1] & 15) !== OP_H) i1++;
    for (let k = i1; k < n; k++) {
      if ((ops[k] & 15) === OP_S || (ops[k] & 15) === OP_H) clipped += ops[k] >>> 4;
      else { oc.badCigar++; return; }
    }
    if (i1 - i0 !== n && !o.allowClipping) { oc.clipped++; return; }
    const paired = (flags & F_PAIRED) !== 0;
    if (paired && !(flags & F_PROPER)) { oc.notPaired++; return; }
    if (nh == null) { oc.noNh++; return; }
    if (nh !== 1) { oc.notNh1++; return; }
    const strand = readStrand(flags, paired, o.libType);
    if (o.libType !== 'fr-unstranded' && (strand === '.' || strand !== e.strand)) { oc.wrongStrand++; return; }
    const m = i1 - i0;
    const exonRead = m === 1 && (ops[i0] & 15) === OP_M;
    let juncRead = m >= 3 && m % 2 === 1;
    if (juncRead) for (let k = 0; k < m; k++) if ((ops[i0 + k] & 15) !== (k % 2 ? OP_N : OP_M)) { juncRead = false; break; }
    if (!exonRead && !juncRead) { oc.badCigar++; return; }
    if (o.readLength != null) {
      let len = clipped;
      for (let k = i0; k < i1; k++) if ((ops[k] & 15) === OP_M) len += ops[k] >>> 4;
      if (len !== o.readLength) { oc.wrongLength++; return; }
    }
    if (exonRead) {
      // is_bam_exonread → locate_exon (1-based, inclusive) → count_alt35_*_flank_exon (JC part)
      const mc = start + 1, mec = mc + (ops[i0] >>> 4) - 1;
      const t = locateExon(mc, mec, a, this.exons, tetrad);
      if (!((t.first !== -1 && t.second !== -1) || (t.third !== -1 && t.fourth !== -1))) return;
      oc.used++;
      if (this.right) {
        if (t.second <= e.se - a + 1 && t.second !== -1 && t.fourth !== -1 && t.fourth <= e.le && t.third >= e.se + a) { out.acrossShort++; out.ijc++; }
      } else if (t.first > e.ls && t.second !== -1 && t.second <= e.ss - a + 1 && t.third >= e.ss + a) { out.acrossShort++; out.ijc++; }
      return;
    }
    // is_bam_multijunc → locate_multi with --novelSS: (start, start), (donor end, acceptor start) | (−1, −1)…, (end, end)
    if (Math.min(ops[i0] >>> 4, ops[i1 - 1] >>> 4) < a) return;   // valid = minAnchor >= rl_jl, else nothing stored
    const nj = (m - 1) / 2;
    if (jDon.length < nj) { jDon = new Int32Array(nj * 2); jAcc = new Int32Array(nj * 2); }
    let pos = start, any = false;
    for (let j = 0; j < nj; j++) {
      const end = pos + (ops[i0 + 2 * j] >>> 4), next = end + (ops[i0 + 2 * j + 1] >>> 4);
      if (connected(end, next, this.exons)) { jDon[j] = end; jAcc[j] = next; any = true; } else { jDon[j] = -1; jAcc[j] = -1; }
      pos = next;
    }
    const readEnd = pos + (ops[i1 - 1] >>> 4);
    if (!any) return;   // no junction rMATS can place: the read is not stored
    oc.used++;
    // jr[i] for i = 1…nj is junction i − 1; jr[0] = (start, start); jr[nj + 1] = (readEnd, readEnd)
    for (let i = 1; i <= nj; i++) {
      const d = jDon[i - 1], acc = jAcc[i - 1];
      if (this.right) {
        if (d === e.le && acc === e.fs) { out.longToFlanking++; out.ijc++; return; }
        if (d === e.se && acc === e.fs) { out.shortToFlanking++; out.sjc++; return; }
        if (i === nj && acc !== -1 && acc <= e.se - a && readEnd >= e.se + a && readEnd <= e.le) { out.acrossShort++; out.ijc++; return; }
      } else {
        if (d === e.fe && acc === e.ls) { out.longToFlanking++; out.ijc++; return; }
        if (d === e.fe && acc === e.ss) { out.shortToFlanking++; out.sjc++; return; }
        if (i === 1 && start >= e.ls && start <= e.ss - a && jDon[0] >= e.ss + a) { out.acrossShort++; out.ijc++; return; }
      }
    }
  }
}

/** a CIGAR as text, packed as BAM stores it */
function packText(cigar: string): number[] {
  const out: number[] = [];
  for (const x of parseOps(cigar)) out.push(x.len * 16 + Math.max(0, OP_CHARS.indexOf(x.t)));
  return out;
}

/**
 * The IJC and SJC (JC) of an A5SS event in a sample's records over its window, as rMATS-turbo counts them with
 * --novelSS (A5ssCounter, record by record). `records` are every alignment overlapping the event (none filtered beforehand).
 */
export function countA5ss(records: Iterable<AlignmentRecord>, e: A5ssEvent, o: RmatsOptions): A5ssCounts {
  const c = new A5ssCounter(e, o);
  for (const r of records) { const ops = r.ops ?? packText(r.cigar ?? ''); c.add(r.start, r.flags, r.nh, ops, ops.length); }
  return c.counts;
}

/**
 * A library's orientation from its spliced reads over genes of known strand (the signature's events): the share of
 * them that stand for the gene's strand under the fr-firststrand rule (read 1 reverse or read 2 forward is +, as
 * rMATS reads it). Spliced reads only (an intron's reads are the gene's transcript, whatever the noise in introns),
 * primary records, flags able to tell. At least 30 reads are needed to call it.
 */
export function libraryOfReads(windows: { strand: '+' | '-'; records: AlignmentRecord[] }[]): { call: RmatsLibType | null; fraction: number; reads: number } {
  let agree = 0, n = 0;
  for (const w of windows) for (const r of w.records) {
    if (r.flags & 0x904) continue;
    const spliced = r.ops ? Array.from(r.ops).some(x => (x & 15) === 3) : /N/.test(r.cigar ?? '');
    if (!spliced) continue;
    const s = readStrand(r.flags, (r.flags & F_PAIRED) !== 0, 'fr-firststrand');
    if (s === '.') continue;
    n++; if (s === w.strand) agree++;
  }
  const fraction = n ? agree / n : 0;
  const call: RmatsLibType | null = n < 30 ? null : fraction >= 0.8 ? 'fr-firststrand' : fraction <= 0.2 ? 'fr-secondstrand' : 'fr-unstranded';
  return { call, fraction, reads: n };
}

/**
 * The window holding every read that can count toward an event (0-based half-open): the long exon form. Each read
 * rMATS counts overlaps it — a junction to the flanking exon leaves (+ strand) or reaches (− strand) the long or the
 * short form, both inside it; a read across the short form's donor (or start) crosses a point inside it; so does the
 * crossing block of an "across" junction read — whereas reads lying only in the intron or the flanking exon never
 * count: reading them was work for nothing (the flanking exon is often as deep as the event's).
 */
export const eventWindow = (e: A5ssEvent): { start: number; end: number } => ({ start: Math.min(e.ls, e.ss), end: Math.max(e.le, e.se) });

export type EventCounts = { ijc: number; sjc: number; longToFlanking: number; acrossShort: number };
export const emptyOutcome = (): CountOutcome => ({ used: 0, notPaired: 0, notNh1: 0, noNh: 0, clipped: 0, badCigar: 0, wrongLength: 0, wrongStrand: 0 });
/**
 * One sample's counts of a list of events: each event's window read (`records`), counted with countA5ss. The same loop
 * runs on the page or in a worker (SplicingSignaturePage, variantWorker.ts), so the counts are the same wherever.
 */
export async function countSampleEvents(
  records: (chrom: string, start: number, end: number) => Promise<AlignmentRecord[] | null>,
  events: A5ssEvent[], o: RmatsOptions, onEvent?: (done: number, gene: string) => void,
  /** the records handed one at a time, straight from the file (a BAM); false when it cannot: `records` is read instead */
  visit?: (chrom: string, start: number, end: number, each: (start: number, flags: number, nh: number | null, ops: Uint32Array, n: number) => void) => Promise<boolean>,
): Promise<{ counts: Record<string, EventCounts>; outcome: CountOutcome; outcomes: Record<string, CountOutcome> }> {
  const counts: Record<string, EventCounts> = {}, outcome = emptyOutcome(), outcomes: Record<string, CountOutcome> = {};
  let done = 0;
  for (const e of events) {
    const w = eventWindow(e);
    let c: A5ssCounts;
    const counter = new A5ssCounter(e, o);
    if (visit && await visit(e.chrom, w.start, w.end, (s, f, nh, ops, n) => counter.add(s, f, nh, ops, n))) c = counter.counts;
    else {
      const recs = await records(e.chrom, w.start, w.end);
      if (recs == null) throw new Error('its file kind gives no alignment records');
      c = countA5ss(recs, e, o);
    }
    counts[e.id] = { ijc: c.ijc, sjc: c.sjc, longToFlanking: c.longToFlanking, acrossShort: c.acrossShort };
    outcomes[e.id] = { ...c.outcome };
    for (const k of Object.keys(outcome) as (keyof CountOutcome)[]) outcome[k] += c.outcome[k];
    onEvent?.(++done, e.gene);
  }
  return { counts, outcome, outcomes };
}

// ---------------------------------------------------------------- scoring (renu-score's) ----------------

export type SampleRole = 'case' | 'control';
/**
 * The samples' roles at once, by analysis (sampleLinks.ts): `first`, the first RNA sample and its linked conditions
 * tested, every other RNA sample a control; `case` / `control`, every RNA sample. A sample that is not RNA is left out.
 * A linked condition of a tested sample (the same patient, e.g. cycloheximide-treated) is never made a control.
 */
export function signatureRoles(samples: { id: number; rna: boolean }[], links: SampleLink[], how: SampleRole | 'first'): Record<number, SampleRole | 'skip'> {
  const first = samples.find(s => s.rna);
  const tested = new Set(first ? [first.id, ...linkedConditions(links, first.id)] : []);
  return Object.fromEntries(samples.map(s => [s.id, !s.rna ? 'skip' : how === 'first' ? (tested.has(s.id) ? 'case' : 'control') : how]));
}
/** The controls linked to a tested sample (conditions of the same patient), with that sample: they cannot be controls. */
export function linkedControls(roles: Record<number, SampleRole | 'skip'>, links: SampleLink[]): { control: number; tested: number }[] {
  const out: { control: number; tested: number }[] = [];
  for (const [k, r] of Object.entries(roles)) {
    if (r !== 'control') continue;
    const t = linkedConditions(links, Number(k)).find(x => roles[x] === 'case');
    if (t != null) out.push({ control: Number(k), tested: t });
  }
  return out;
}
/** `counts` by event id: absent when the event was not counted, null when its counts are NA */
export interface SignatureSampleInput { name: string; role: SampleRole; counts: Map<string, { ijc: number; sjc: number } | null> }
export type EventStatus = 'used' | 'absent_from_file' | 'missing_counts' | 'zero_coverage' | 'below_min_read_depth' | 'no_control_baseline';
export interface EventDetail {
  sample: string; role: SampleRole; event: A5ssEvent;
  ijc: number | null; sjc: number | null;
  /** log(2·IJC+1) − log(2·SJC+1) */
  logRatio: number | null;
  controlMean: number | null;
  /** direction · (log ratio − control mean) */
  contribution: number | null;
  /** weight · contribution */
  weighted: number | null;
  status: EventStatus;
}
export interface SampleScore {
  sample: string; role: SampleRole;
  uniformSum: number | null; weightedSum: number | null; linpred: number | null; probability: number | null;
  used: number; expected: number; zeroCoverage: number;
  status: 'complete' | 'partial' | 'unavailable';
}
export interface SignatureScores { samples: SampleScore[]; details: EventDetail[]; warnings: string[] }

const sigmoid = (v: number) => (v >= 0 ? 1 / (1 + Math.exp(-v)) : Math.exp(v) / (1 + Math.exp(v)));
const fsum = (xs: number[]) => { let s = 0, c = 0; for (const x of xs) { const y = x - c, t = s + y; c = (t - s) - y; s = t; } return s; };

/** renu-score's score_samples: each sample on the events it has, centred on the mean of the controls' usable values. */
export function scoreSignature(sig: SplicingSignature, samples: SignatureSampleInput[]): SignatureScores {
  const contrib = samples.map(() => [] as number[]), weighted = samples.map(() => [] as number[]), zero = samples.map(() => 0);
  const details: EventDetail[] = [], warnings: string[] = [];
  for (const e of sig.events) {
    const meas = samples.map(s => {
      const c = s.counts.get(e.id);
      if (c === undefined) return { v: null, status: 'absent_from_file' as EventStatus, c: null };
      if (c === null) return { v: null, status: 'missing_counts' as EventStatus, c: null };
      if (c.ijc === 0 && c.sjc === 0) return { v: null, status: 'zero_coverage' as EventStatus, c };
      if (c.ijc + c.sjc < sig.minReadDepth) return { v: null, status: 'below_min_read_depth' as EventStatus, c };
      return { v: Math.log(2 * c.ijc + 1) - Math.log(2 * c.sjc + 1), status: 'used' as EventStatus, c };
    });
    const ctrl = meas.filter((m, i) => samples[i].role === 'control' && m.v != null).map(m => m.v as number);
    const base = ctrl.length ? fsum(ctrl) / ctrl.length : null;
    if (base == null) warnings.push(`no usable control for ${e.gene} (${e.id}): the event cannot be centred`);
    samples.forEach((s, i) => {
      const m = meas[i];
      let status = m.status;
      if (status === 'zero_coverage') zero[i]++;
      if (status === 'used' && base == null) status = 'no_control_baseline';
      let cb: number | null = null, w: number | null = null;
      if (status === 'used') {
        cb = e.direction * ((m.v as number) - (base as number)); w = e.weight * cb;
        contrib[i].push(cb); weighted[i].push(w);
      }
      details.push({ sample: s.name, role: s.role, event: e, ijc: m.c?.ijc ?? null, sjc: m.c?.sjc ?? null, logRatio: m.v, controlMean: base, contribution: cb, weighted: w, status });
    });
  }
  const scores = samples.map((s, i): SampleScore => {
    const used = contrib[i].length;
    if (!used) return { sample: s.name, role: s.role, uniformSum: null, weightedSum: null, linpred: null, probability: null, used, expected: sig.events.length, zeroCoverage: zero[i], status: 'unavailable' };
    const ws = fsum(weighted[i]), lp = sig.intercept + ws;
    return { sample: s.name, role: s.role, uniformSum: fsum(contrib[i]), weightedSum: ws, linpred: lp, probability: sigmoid(lp), used, expected: sig.events.length, zeroCoverage: zero[i], status: used === sig.events.length ? 'complete' : 'partial' };
  });
  return { samples: scores, details, warnings };
}

/**
 * The counts of a signature's events in an rMATS A5SS.MATS.JC.txt (two groups: IJC_SAMPLE_1 … SJC_SAMPLE_2, comma-separated
 * per sample), as renu-score reads them: the same scores from rMATS's own counts, to compare with the page's.
 */
export function readRmatsJc(text: string, sig: SplicingSignature, controlGroup: 1 | 2 = 2): { samples: SignatureSampleInput[]; found: number } {
  const lines = text.split(/\r?\n/).filter(l => l.trim());
  if (!lines.length) throw new Error('empty file');
  const head = lines[0].split('\t');
  const need = ['chr', 'strand', 'longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE', 'IJC_SAMPLE_1', 'SJC_SAMPLE_1', 'IJC_SAMPLE_2', 'SJC_SAMPLE_2'];
  const miss = need.filter(n => !head.includes(n));
  if (miss.length) throw new Error(`not an rMATS A5SS JC file: no ${miss.join(', ')} column`);
  const col = Object.fromEntries(need.map(n => [n, head.indexOf(n)]));
  const byKey = new Map(sig.events.map(e => [eventKey(e), e]));
  let sizes: [number, number] | null = null;
  const per = new Map<string, ({ ijc: number; sjc: number } | null)[]>();
  for (const l of lines.slice(1)) {
    const f = l.split('\t');
    const num = (n: string) => Number(f[col[n]]);
    const k = eventKey({ chrom: f[col.chr], strand: f[col.strand], ls: num('longExonStart_0base'), le: num('longExonEnd'), ss: num('shortES'), se: num('shortEE'), fs: num('flankingES'), fe: num('flankingEE') });
    const e = byKey.get(k);
    if (!e) continue;
    const vec = (n: string) => f[col[n]].split(',').map(x => (/^\s*NA\s*$/i.test(x) || !x.trim() ? null : Number(x)));
    const [i1, s1, i2, s2] = ['IJC_SAMPLE_1', 'SJC_SAMPLE_1', 'IJC_SAMPLE_2', 'SJC_SAMPLE_2'].map(vec);
    sizes = [i1.length, i2.length];
    const pair = (i: (number | null)[], s: (number | null)[]) => i.map((x, j) => (x == null || s[j] == null ? null : { ijc: x, sjc: s[j] as number }));
    per.set(e.id, [...pair(i1, s1), ...pair(i2, s2)]);
  }
  if (!sizes) throw new Error('none of the signature\'s events is in the file: check that it is the unfiltered A5SS.MATS.JC.txt of a GRCh38 run');
  const samples: SignatureSampleInput[] = [];
  for (let g = 1; g <= 2; g++) for (let j = 0; j < sizes[g - 1]; j++) {
    const idx = (g === 1 ? 0 : sizes[0]) + j, role: SampleRole = g === controlGroup ? 'control' : 'case';
    const counts = new Map<string, { ijc: number; sjc: number } | null>();
    for (const [id, v] of per) counts.set(id, v[idx] ?? null);
    samples.push({ name: `${role}s_${j + 1}`, role, counts });
  }
  return { samples, found: per.size };
}
