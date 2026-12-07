/**
 * Splicing predictions of a variant from SpliceAI-lookup (Broad Institute: github.com/broadinstitute/SpliceAI-lookup),
 * which runs SpliceAI (Jaganathan K et al., Cell 2019) and Pangolin (Zeng T & Li YI, Genome Biol 2022) on a
 * variant and returns, for each transcript of the genes it overlaps (GENCODE), the largest changes in splice-site
 * probability within `distance` bases:
 *  - SpliceAI: acceptor gain / loss, donor gain / loss (DS_AG, DS_AL, DS_DG, DS_DL, Δ score 0–1), their positions
 *    relative to the variant (DP_*), and the REF and ALT probabilities there (DS_*_REF / _ALT); per position, the REF
 *    and ALT acceptor and donor probabilities (RA, AA, RD, AD) wherever one reaches 0.01 (allNonZeroScores);
 *  - Pangolin: splice gain / loss (DS_SG ≥ 0, DS_SL ≤ 0) with their positions and REF / ALT probabilities; per
 *    position, SG_REF / SG_ALT / SL_REF / SL_ALT: the site's probability with REF and ALT in the tissue where the gain is
 *    largest (SG_*) and in the one where the loss is (SL_*): the gain is SG_ALT − SG_REF when positive, the loss
 *    SL_ALT − SL_REF when negative (the same site seen twice, never two changes).
 * Each transcript carries its id (t_id), priority (t_priority: MS MANE Select, MP MANE Plus Clinical, C canonical, N
 * other), RefSeq ids (t_refseq_ids), gene (g_name) and type (t_type). Errors come as {error}. This module parses the
 * responses into the viewer's terms; the requests are made by the data source.
 * Usual SpliceAI cut-offs: 0.2 (high recall), 0.5 (recommended), 0.8 (high precision) (Jaganathan 2019).
 */

export interface SpliceSite {
  /** Δ score (0–1; a loss is given positive here, its sign in `loss`) */
  ds: number;
  /** genomic position (1-based) of the site, and relative to the variant */
  pos: number; rel: number;
  /** probability of the site with the REF and the ALT allele, when given */
  ref: number | null; alt: number | null;
}
export interface SpliceTx {
  transcriptId: string;
  refseq: string[];
  gene: string;
  priority: 'MS' | 'MP' | 'C' | 'N';
  type: string;
  strand: string;
  /** SpliceAI: acceptor gain, acceptor loss, donor gain, donor loss */
  ag?: SpliceSite; al?: SpliceSite; dg?: SpliceSite; dl?: SpliceSite;
  /** Pangolin: splice gain, splice loss */
  sg?: SpliceSite; sl?: SpliceSite;
}
/** a position's REF and ALT probabilities: SpliceAI acceptor (a) and donor (d), or Pangolin splice gain / loss site */
export interface SpliceProfilePoint { pos: number; refA: number; altA: number; refD: number; altD: number }
export interface ModelResult {
  transcripts: SpliceTx[];
  /** the per-position profile of the transcript the server chose (MANE first, then the strongest), and its id */
  profile: SpliceProfilePoint[];
  profileTx: string | null;
  error?: string;
}
export interface SplicePrediction {
  /** the variant as asked (chrom-pos-ref-alt) */
  variant: string;
  build: 'GRCh38' | 'GRCh37';
  distance: number;
  /** masked scores (1): a gain of an annotated site or a loss of an unannotated one set to 0 (for interpretation) */
  masked: boolean;
  spliceai: ModelResult;
  pangolin: ModelResult;
}

const num = (v: unknown): number | null => { const x = typeof v === 'number' ? v : parseFloat(String(v ?? '')); return Number.isFinite(x) ? x : null; };
const site = (variantPos: number, ds: unknown, dp: unknown, ref: unknown, alt: unknown): SpliceSite | undefined => {
  const d = num(ds), p = num(dp);
  if (d == null || p == null) return undefined;
  return { ds: Math.abs(d), rel: p, pos: variantPos + p, ref: num(ref), alt: num(alt) };
};
const priorityOf = (v: unknown): SpliceTx['priority'] => (v === 'MS' || v === 'MP' || v === 'C' ? v : 'N');

/** One model's answer (SpliceAI or Pangolin), as the API returns it. */
export function parseModel(json: any, model: 'spliceai' | 'pangolin'): ModelResult {
  if (!json || typeof json !== 'object') return { transcripts: [], profile: [], profileTx: null, error: 'no answer' };
  if (json.error) return { transcripts: [], profile: [], profileTx: null, error: String(json.error) };
  const vpos = Number(json.pos);
  const transcripts: SpliceTx[] = (Array.isArray(json.scores) ? json.scores : []).map((s: any) => {
    const t: SpliceTx = {
      transcriptId: String(s.t_id ?? s.NAME ?? ''), refseq: Array.isArray(s.t_refseq_ids) ? s.t_refseq_ids.map(String) : [],
      gene: String(s.g_name ?? ''), priority: priorityOf(s.t_priority), type: String(s.t_type ?? ''), strand: String(s.t_strand ?? s.STRAND ?? ''),
    };
    if (model === 'spliceai') {
      t.ag = site(vpos, s.DS_AG, s.DP_AG, s.DS_AG_REF, s.DS_AG_ALT);
      t.al = site(vpos, s.DS_AL, s.DP_AL, s.DS_AL_REF, s.DS_AL_ALT);
      t.dg = site(vpos, s.DS_DG, s.DP_DG, s.DS_DG_REF, s.DS_DG_ALT);
      t.dl = site(vpos, s.DS_DL, s.DP_DL, s.DS_DL_REF, s.DS_DL_ALT);
    } else {
      t.sg = site(vpos, s.DS_SG, s.DP_SG, s.SG_REF, s.SG_ALT);
      t.sl = site(vpos, s.DS_SL, s.DP_SL, s.SL_REF, s.SL_ALT);
    }
    return t;
  }).filter((t: SpliceTx) => t.transcriptId);
  const profile: SpliceProfilePoint[] = (Array.isArray(json.allNonZeroScores) ? json.allNonZeroScores : []).map((p: any) => (model === 'spliceai'
    ? { pos: Number(p.pos), refA: num(p.RA) ?? 0, altA: num(p.AA) ?? 0, refD: num(p.RD) ?? 0, altD: num(p.AD) ?? 0 }
    // Pangolin's splice gain and loss probabilities (not acceptor / donor): kept as a and d for one shape
    : { pos: Number(p.pos), refA: num(p.SG_REF) ?? 0, altA: num(p.SG_ALT) ?? 0, refD: num(p.SL_REF) ?? 0, altD: num(p.SL_ALT) ?? 0 }))
    .filter((p: SpliceProfilePoint) => Number.isFinite(p.pos));
  return { transcripts, profile, profileTx: json.allNonZeroScoresTranscriptId ? String(json.allNonZeroScoresTranscriptId) : null };
}

/** the largest Δ score of a transcript, over both models */
export function maxDelta(t: SpliceTx | undefined): number {
  if (!t) return 0;
  return Math.max(0, ...[t.ag, t.al, t.dg, t.dl, t.sg, t.sl].map(s => s?.ds ?? 0));
}

/**
 * The transcripts of both models, merged by id, in the order a reader wants them: the one shown in the viewer (its
 * Ensembl id, or a RefSeq id it carries), MANE Select, MANE Plus Clinical, canonical, then the others by their
 * largest Δ score.
 */
export function mergedTranscripts(p: SplicePrediction, shown?: string | null): SpliceTx[] {
  const by = new Map<string, SpliceTx>();
  for (const t of [...p.spliceai.transcripts, ...p.pangolin.transcripts]) {
    const k = t.transcriptId.replace(/\.\d+$/, ''), had = by.get(k);
    // SpliceAI's sites from its own answer, Pangolin's from its own: neither overwrites the other's
    by.set(k, had ? { ...had, refseq: had.refseq.length ? had.refseq : t.refseq, sg: t.sg ?? had.sg, sl: t.sl ?? had.sl } : { ...t });
  }
  const stem = shown?.replace(/\.\d+$/, '');
  const isShown = (t: SpliceTx) => !!stem && (t.transcriptId.replace(/\.\d+$/, '') === stem || t.refseq.some(r => r.replace(/\.\d+$/, '') === stem));
  const rank = (t: SpliceTx) => (isShown(t) ? 0 : t.priority === 'MS' ? 1 : t.priority === 'MP' ? 2 : t.priority === 'C' ? 3 : 4);
  return [...by.values()].sort((a, b) => rank(a) - rank(b) || maxDelta(b) - maxDelta(a));
}
export const isShownTx = (t: SpliceTx, shown?: string | null) => {
  const stem = shown?.replace(/\.\d+$/, '');
  return !!stem && (t.transcriptId.replace(/\.\d+$/, '') === stem || t.refseq.some(r => r.replace(/\.\d+$/, '') === stem));
};

/** the class of a Δ score by the usual cut-offs: 'high' ≥ 0.8, 'mid' ≥ 0.5, 'low' ≥ 0.2, else 'none' */
export const deltaClass = (ds: number) => (ds >= 0.8 ? 'high' : ds >= 0.5 ? 'mid' : ds >= 0.2 ? 'low' : 'none');
