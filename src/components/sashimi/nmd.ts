/**
 * Whether a loss-of-function ClinVar variant is predicted to trigger nonsense-mediated mRNA decay (NMD), on one
 * transcript (the gene's MANE Select / principal one).
 *
 * The rule (Nagy & Maquat, Trends Biochem Sci 1998; the PVS1 decision tree, Abou Tayoun et al., Hum Mutat 2018): a
 * premature stop codon more than 50 nt upstream of the last exon-exon junction triggers NMD; one in the last exon, or in
 * the last 50 nt of the penultimate exon, escapes it. A single-exon transcript has no junction: no NMD. A stop 51 to 55 nt
 * upstream is called NMD but flagged borderline (the 50–55-nt rule of the literature): ptcZone, the one rule the
 * variant panel's NMD test (spliceModel.ts nmdVerdict) applies too.
 *
 * - nonsense: the stop is the variant's codon;
 * - frameshift: the new stop is `fsTerN` / `fs*N` codons on (N counts the first changed residue as 1), when the protein
 *   HGVS gives it; else only a variant already in the escape zone is known to escape (the new stop lies further on);
 * - canonical splice site: the adjacent exon is assumed skipped. In frame (its length a multiple of 3): the protein loses
 *   those residues, no premature stop, escape. Out of frame: the new stop is assumed in the exon after the skipped one,
 *   so it escapes only when that exon is the last;
 * - start lost: no premature stop, so no NMD (the protein may start at a downstream methionine). Only a variant that
 *   hits codon 1 of the transcript given (c.1 to c.3), or whose p. name is p.Met1…: ClinVar's molecular consequence
 *   ("initiator codon variant") can be another transcript's.
 *
 * Without the sequence, the out-of-frame stop of a skipped exon and that of a frameshift without `TerN` are positions
 * assumed, not read: the call says so (`assumed`). Calls are on the genomic position, so they hold for the transcript
 * given, whatever transcript ClinVar's HGVS is written on.
 */
import type { SvTranscript } from './svGenes';
import type { ClinvarVariant } from './clinvar';

export interface NmdCall {
  /** 'nmd': predicted to trigger NMD; 'escape': predicted to escape it (or no premature stop) */
  call: 'nmd' | 'escape';
  /** a position or an outcome assumed rather than computed (no sequence, no transcript, no stop position given) */
  assumed: boolean;
  why: string;
  /** an NMD call whose stop lies 51–55 nt before the last exon junction (ptcZone 'borderline') */
  borderline?: boolean;
}

/** The distance (nt) upstream of the last exon-exon junction within which a premature stop escapes NMD (PVS1). */
export const NMD_BOUNDARY_NT = 50;
/** A stop called NMD this close (nt) to the last exon junction, or closer, is borderline (the 50–55-nt rule). */
export const NMD_BORDERLINE_NT = 55;
/**
 * Where a premature stop stands for NMD, from `d`: the nt from its first base to the last exon-exon junction in the
 * mRNA (positive upstream of it; 0 or less: in the last exon). 'escape' within NMD_BOUNDARY_NT, 'borderline' up to
 * NMD_BORDERLINE_NT (NMD by the 50-nt rule, near its edge), 'nmd' beyond.
 */
export function ptcZone(d: number): 'escape' | 'borderline' | 'nmd' {
  return d <= NMD_BOUNDARY_NT ? 'escape' : d <= NMD_BORDERLINE_NT ? 'borderline' : 'nmd';
}
/** the words of a borderline call */
export const NMD_BORDERLINE_WORDS = `borderline (${NMD_BOUNDARY_NT + 1}–${NMD_BORDERLINE_NT} nt), NMD by the ${NMD_BOUNDARY_NT}-nt rule`;

/** Exons in transcription order, with their start in transcript (mRNA) coordinates. */
const layouts = new WeakMap<SvTranscript, { exons: (SvTranscript['exons'][number] & { m0: number; len: number })[]; length: number }>();
/** the transcript's exons in mRNA order with their mRNA offsets (once a transcript object: a track asks for each variant) */
function txLayout(tx: SvTranscript) {
  const known = layouts.get(tx);
  if (known) return known;
  const lay = txLayoutOf(tx);
  layouts.set(tx, lay);
  return lay;
}
function txLayoutOf(tx: SvTranscript) {
  const exons = [...tx.exons].sort((a, b) => (tx.strand > 0 ? a.start - b.start : b.start - a.start));
  let at = 0;
  const out = exons.map(e => { const o = { ...e, m0: at, len: e.end - e.start }; at += e.end - e.start; return o; });
  return { exons: out, length: at };
}

/** mRNA coordinate of a genomic base (0-based), or null when it is not in an exon. */
function toMrna(lay: ReturnType<typeof txLayout>, strand: 1 | -1, g: number): number | null {
  for (const e of lay.exons) if (g >= e.start && g < e.end) return e.m0 + (strand > 0 ? g - e.start : e.end - 1 - g);
  return null;
}

/** `fsTer34`, `fs*34`, `fsX34`: the new stop's place, counting the first changed residue as 1. */
export function fsStop(protein: string | null): number | null {
  const m = /fs(?:Ter|\*|X)(\d+)/.exec(protein ?? '');
  return m ? Number(m[1]) : null;
}

/** what a loss-of-function variant does on the transcript, as predictNmd tests it */
type LofKind = 'start' | 'splice-donor' | 'splice-acceptor' | 'frameshift' | 'stop';

/**
 * The residue (1-based) of the premature stop a protein HGVS numbered on the transcript itself places: a frameshift's
 * `p.(Cys64Valfs*5)` (the first changed residue plus the stop's place on, less one), a stop `p.(Glu1817*)`, an indel
 * bringing one `p.(Cys1828_Glu1829delinsTer)`, `p.(Lys2_Cys3insGlyTer)`; null otherwise.
 */
export function stopResidue(p: string | null | undefined): number | null {
  const b = (p ?? '').replace(/^p\.\(?|\)$/g, '');
  let m = /^[A-Z][a-z]{2}(\d+)[A-Z][a-z]{2}fs(?:Ter|\*|X)(\d+)$/.exec(b);
  if (m) return Number(m[1]) + Number(m[2]) - 1;
  m = /^[A-Z][a-z]{2}(\d+)(?:Ter|\*|X)$/.exec(b);
  if (m) return Number(m[1]);
  m = /^[A-Z][a-z]{2}(\d+)(?:_[A-Z][a-z]{2}\d+)?(delins|ins)((?:[A-Z][a-z]{2})*?)(?:Ter|\*)$/.exec(b);
  if (m) return Number(m[1]) + (m[2] === 'ins' ? 1 : 0) + m[3].length / 3;
  return null;
}

/** whether [start, end) touches the transcript's start codon (c.1 to c.3) */
function hitsStartCodon(v: { start: number; end: number }, tx: SvTranscript): boolean {
  if (tx.cdsStart == null || tx.cdsEnd == null) return false;
  const lay = txLayout(tx), cds0 = toMrna(lay, tx.strand, tx.strand > 0 ? tx.cdsStart : tx.cdsEnd - 1);
  if (cds0 == null) return false;
  // a point (an insertion between two bases) counts by the base after it
  for (let g = v.start; g < Math.max(v.end, v.start + 1); g++) {
    const m = toMrna(lay, tx.strand, g);
    if (m != null && m >= cds0 && m < cds0 + 3) return true;
  }
  return false;
}

/**
 * The consequence of the variant computed on the transcript given (clinvarClass.ts: from ClinVar's allele, the same
 * engine as the VCF tracks): its terms (the worst first) and its protein HGVS numbered on that transcript.
 */
export interface NmdOnTx {
  terms: string[]; hgvsp: string | null;
  /** the allele's length change (alt less ref): the stop its p. name places is in the mutant mRNA, where an indel 5'
   * of the last exon junction moves that junction by as much */
  net?: number;
}

/**
 * The NMD call of a loss-of-function variant on `tx`. What it does there comes from `on` (the consequence computed on
 * that transcript) when given; else from ClinVar's protein HGVS (a start codon changed, a frameshift, a stop), then its
 * molecular consequence (splice donor / acceptor, frameshift; which may be another transcript's). Start lost only when
 * the variant hits codon 1 of `tx` (or its p. name says p.Met1).
 */
export function predictNmd(v: ClinvarVariant, tx: SvTranscript | null | undefined, on?: NmdOnTx | null): NmdCall {
  const c = (v.conseq || '').toLowerCase(), p = (on ? on.hgvsp : v.protein) ?? '';
  const startLost: NmdCall = { call: 'escape', assumed: false, why: 'start lost: no premature stop, no NMD (translation may start at a downstream methionine)' };
  if (on ? on.terms[0] === 'start_lost' : /^p\.\(?Met1(?![0-9])/.test(p)) return startLost;
  if (!tx || tx.cdsStart == null || tx.cdsEnd == null) return { call: 'nmd', assumed: true, why: 'no coding transcript to place it on: NMD assumed' };
  const lay = txLayout(tx), last = lay.exons[lay.exons.length - 1];
  const id = tx.id;
  if (!last) return { call: 'nmd', assumed: true, why: `no exon structure for ${id}: NMD assumed` };
  let kind: LofKind;
  if (on) {
    const t = on.terms[0];
    kind = t === 'splice_donor_variant' ? 'splice-donor' : t === 'splice_acceptor_variant' ? 'splice-acceptor' : t === 'frameshift_variant' ? 'frameshift' : 'stop';
  } else {
    const sp = /splice (donor|acceptor)/.exec(c);
    kind = hitsStartCodon(v, tx) ? 'start' : /fs/.test(p) ? 'frameshift' : /(Ter|\*|X)\)?$/.test(p) && !/ext/.test(p) ? 'stop'
      : sp ? (sp[1] === 'donor' ? 'splice-donor' : 'splice-acceptor') : /frameshift/.test(c) ? 'frameshift' : 'stop';
  }
  if (kind === 'start') return startLost;
  if (lay.exons.length === 1) return { call: 'escape', assumed: false, why: `single-exon transcript (${id}): no exon junction, no NMD` };
  const lastEJ = last.m0, zone = lastEJ - NMD_BOUNDARY_NT;
  /** a stop at mRNA offset m: the call by ptcZone */
  const stopCall = (m: number, what: string): NmdCall => {
    const z = ptcZone(lastEJ - m);
    return z === 'escape' ? { call: 'escape', assumed: false, why: `${what} ${where(m)}: escapes NMD` }
      : z === 'borderline' ? { call: 'nmd', assumed: false, borderline: true, why: `${what} ${where(m)}: ${NMD_BORDERLINE_WORDS}` }
      : { call: 'nmd', assumed: false, why: `${what} ${where(m)}: NMD` };
  };
  const cds0 = toMrna(lay, tx.strand, tx.strand > 0 ? tx.cdsStart : tx.cdsEnd - 1);
  const where = (m: number) => (m >= lastEJ ? 'in the last exon' : `${lastEJ - m} nt before the last exon junction`);
  // the variant's first base in transcription order
  const g = tx.strand > 0 ? v.start : v.end - 1;
  if (kind === 'splice-donor' || kind === 'splice-acceptor') {
    // the exon whose boundary the site belongs to: a donor follows an exon's 3' end, an acceptor precedes its 5' start
    const donor = kind === 'splice-donor';
    let best: (typeof lay.exons)[number] | null = null, bestD = 11;
    for (const e of lay.exons) {
      const b = donor ? (tx.strand > 0 ? e.end : e.start - 1) : (tx.strand > 0 ? e.start - 1 : e.end);
      const d = Math.min(Math.abs(v.start - b), Math.abs(v.end - 1 - b));
      if (d < bestD) { bestD = d; best = e; }
    }
    if (!best) return { call: 'nmd', assumed: true, why: `splice site not next to an exon of ${id}: NMD assumed` };
    const rank = lay.exons.indexOf(best) + 1, n = lay.exons.length;
    if ((donor && rank === n) || (!donor && rank === 1)) return { call: 'nmd', assumed: true, why: `splice site of exon ${rank}/${n} with no exon to skip: NMD assumed` };
    const hasStart = cds0 != null && cds0 >= best.m0 && cds0 < best.m0 + best.len;
    const stopM = toMrna(lay, tx.strand, tx.strand > 0 ? tx.cdsEnd - 1 : tx.cdsStart);
    const hasStop = stopM != null && stopM >= best.m0 && stopM < best.m0 + best.len;
    if (hasStart || hasStop) return { call: 'nmd', assumed: true, why: `skipping exon ${rank}/${n} would remove the ${hasStart ? 'start' : 'stop'} codon: outcome not predicted, NMD assumed` };
    const cdsEndM = stopM ?? 0;
    if (cds0 != null && (best.m0 + best.len <= cds0 || best.m0 > cdsEndM)) return { call: 'nmd', assumed: true, why: `exon ${rank}/${n} is untranslated: outcome not predicted, NMD assumed` };
    if (best.len % 3 === 0) return { call: 'escape', assumed: true, why: `exon ${rank}/${n} skipping assumed: in frame (${best.len} nt, ${best.len / 3} residues lost), no premature stop` };
    if (rank + 1 === n) return { call: 'escape', assumed: true, why: `exon ${rank}/${n} skipping assumed: out of frame, the new stop falls in the last exon` };
    return { call: 'nmd', assumed: true, why: `exon ${rank}/${n} skipping assumed: out of frame, a new stop assumed before the last exon junction` };
  }
  // the consequence computed on this transcript places the premature stop itself (its residue)
  if (on && cds0 != null) {
    if (kind === 'frameshift' && /fs(?:Ter|\*|X)\?/.test(p)) return { call: 'escape', assumed: false, why: 'frameshift with no stop codon before the transcript\'s end: no NMD (non-stop decay)' };
    const r = stopResidue(p);
    // back to reference mRNA offsets: less the indel's length when it lies before the last exon junction
    const vm = toMrna(lay, tx.strand, g), shift = vm != null && vm < lastEJ ? on.net ?? 0 : 0;
    if (r != null) return stopCall(cds0 + (r - 1) * 3 - shift, kind === 'frameshift' ? `frameshift, new stop at codon ${r},` : `stop at codon ${r}`);
  }
  const m = toMrna(lay, tx.strand, g);
  if (m == null) return { call: 'nmd', assumed: true, why: `not in an exon of ${id}: NMD assumed` };
  if (cds0 == null || m < cds0) return { call: 'nmd', assumed: true, why: `before the coding sequence of ${id}: NMD assumed` };
  const codon = cds0 + Math.floor((m - cds0) / 3) * 3;
  if (kind === 'frameshift') {
    const n = fsStop(p);
    if (n != null) {
      const stop = codon + (n - 1) * 3;
      if (stop >= lay.length) return { call: 'escape', assumed: false, why: `frameshift reading past the transcript's end (stop ${n} codons on): no NMD` };
      return stopCall(stop, `frameshift, new stop ${n} codons on,`);
    }
    return codon >= zone ? { call: 'escape', assumed: false, why: `frameshift ${where(codon)}: the new stop lies further on, escapes NMD` }
      : { call: 'nmd', assumed: true, why: `frameshift ${where(codon)}, new stop not given: NMD assumed` };
  }
  // nonsense (or a truncating change the protein HGVS shows as a stop)
  return stopCall(codon, 'stop');
}
