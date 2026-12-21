/**
 * VCF records as the variant tracks read them (VCF 4.x, hts-specs VCFv4.3/4.4): the header's samples, INFO and FORMAT
 * definitions and the consequence annotation it declares (VEP's CSQ, SnpEff's ANN: their sub-fields from the header's
 * Description), each record's alleles, quality, filters, INFO, and each sample's genotype read on demand (a cohort's
 * columns are not parsed until a sample is drawn). Pure: no file access (vcf.ts reads the files).
 */

import { formatBp } from './geometry';

export interface VcfFieldDef { id: string; number: string; type: string; description: string }
export interface VcfHeader {
  samples: string[];
  info: Map<string, VcfFieldDef>;
  format: Map<string, VcfFieldDef>;
  /** the INFO key holding per-transcript consequences and its sub-fields, when the file is annotated */
  csq: { key: string; tool: 'VEP' | 'SnpEff' | 'other'; fields: string[] } | null;
  /** the sequence names the header declares (##contig) */
  contigs: string[];
  /** their lengths and assembly attribute, when given (the build they are of: assembly.ts) */
  contigLengths: { name: string; length: number; assembly?: string }[];
  /**
   * the header lines a reader needs again, for an exported page: every ## line but the contigs (fileformat, INFO,
   * FORMAT, FILTER, and the provenance: source, reference, the tools' command lines and versions), then #CHROM
   */
  raw: string[];
}

export interface VcfRecord {
  chrom: string;
  /** 1-based, as written */
  pos: number;
  id: string;
  ref: string;
  alts: string[];
  qual: number | null;
  filter: string;
  /** the INFO column as written */
  infoRaw: string;
  /** its key → value map (a flag: ''), parsed when first read: a gnomAD record has hundreds of keys, a track needs one or two (infoGet) */
  readonly info: Record<string, string>;
  /** FORMAT keys, then each sample's raw column (parsed by genotypeOf) */
  formatKeys: string[];
  sampleCols: string[];
}

const unq = (s: string) => s.replace(/^"|"$/g, '');
function defOf(body: string): VcfFieldDef | null {
  const id = /(?:^|,)ID=([^,>]+)/.exec(body)?.[1];
  if (!id) return null;
  return { id, number: /Number=([^,>]+)/.exec(body)?.[1] ?? '.', type: /Type=([^,>]+)/.exec(body)?.[1] ?? 'String', description: unq(/Description="((?:[^"\\]|\\.)*)"/.exec(body)?.[1] ?? '') };
}

/** The header lines (## and the #CHROM line). */
export function parseVcfHeader(lines: string[]): VcfHeader {
  const info = new Map<string, VcfFieldDef>(), format = new Map<string, VcfFieldDef>(), contigs: string[] = [], contigLengths: VcfHeader['contigLengths'] = [];
  let samples: string[] = [];
  for (const l of lines) {
    if (l.startsWith('##INFO=<')) { const d = defOf(l.slice(8, -1)); if (d) info.set(d.id, d); }
    else if (l.startsWith('##FORMAT=<')) { const d = defOf(l.slice(10, -1)); if (d) format.set(d.id, d); }
    else if (l.startsWith('##contig=<')) {
      const id = /ID=([^,>]+)/.exec(l)?.[1];
      if (id) {
        contigs.push(id);
        const len = Number(/length=(\d+)/.exec(l)?.[1]), asm = /assembly=([^,>]+)/.exec(l)?.[1];
        if (len) contigLengths.push({ name: id, length: len, ...(asm ? { assembly: asm.replace(/^"|"$/g, '') } : {}) });
      }
    }
    else if (l.startsWith('#CHROM')) samples = l.split('\t').slice(9).map(s => s.trim()).filter(Boolean);
  }
  let csq: VcfHeader['csq'] = null;
  for (const key of ['CSQ', 'ANN', 'BCSQ', 'vep']) {
    const d = info.get(key);
    if (!d) continue;
    // VEP: "... Format: Allele|Consequence|IMPACT|SYMBOL|..."; SnpEff: "Functional annotations: 'Allele | Annotation | ...'"
    const m = /Format:\s*([^"]+)$/i.exec(d.description) ?? /annotations:\s*'([^']+)'/i.exec(d.description);
    if (!m) continue;
    csq = { key, tool: key === 'ANN' ? 'SnpEff' : key === 'CSQ' || key === 'vep' ? 'VEP' : 'other', fields: m[1].split('|').map(f => f.trim()) };
    break;
  }
  const raw = lines.filter(l => (l.startsWith('##') && !l.startsWith('##contig=')) || l.startsWith('#CHROM'));
  return { samples, info, format, csq, contigs, contigLengths, raw };
}

/** One data line; null for a malformed one. */
export function parseVcfRecord(line: string): VcfRecord | null {
  const c = line.split('\t');
  if (c.length < 8) return null;
  const pos = Number(c[1]);
  if (!Number.isFinite(pos)) return null;
  const q = Number(c[5]);
  return {
    chrom: c[0], pos, id: c[2], ref: c[3].toUpperCase(), alts: c[4] === '.' ? [] : c[4].split(',').map(a => a.toUpperCase()), qual: c[5] === '.' || !Number.isFinite(q) ? null : q,
    filter: c[6] === '.' ? '.' : c[6], infoRaw: c[7] ?? '.', formatKeys: c[8] ? c[8].split(':') : [], sampleCols: c.slice(9),
    get info(): Record<string, string> {
      const info: Record<string, string> = {};
      if (this.infoRaw && this.infoRaw !== '.') for (const kv of this.infoRaw.split(';')) { const i = kv.indexOf('='); if (i < 0) info[kv] = ''; else info[kv.slice(0, i)] = kv.slice(i + 1); }
      Object.defineProperty(this, 'info', { value: info });
      return info;
    },
  };
}
/** One INFO value without parsing the whole column (undefined: not there; '': a flag). */
export function infoGet(r: VcfRecord, key: string): string | undefined {
  const raw = r.infoRaw;
  if (!raw || raw === '.') return undefined;
  for (let from = 0; ;) {
    const i = raw.indexOf(key, from);
    if (i < 0) return undefined;
    const after = raw.charCodeAt(i + key.length);
    if ((i === 0 || raw.charCodeAt(i - 1) === 59) && (after === 61 || after === 59 || Number.isNaN(after))) {
      if (after !== 61) return '';
      const e = raw.indexOf(';', i);
      return raw.slice(i + key.length + 1, e < 0 ? undefined : e);
    }
    from = i + key.length;
  }
}

/** A record written back as a VCF data line (an exported page carries its window's records so). */
export function formatVcfRecord(r: VcfRecord): string {
  return [r.chrom, r.pos, r.id || '.', r.ref, r.alts.join(',') || '.', r.qual ?? '.', r.filter || '.', r.infoRaw || '.', ...(r.formatKeys.length ? [r.formatKeys.join(':'), ...r.sampleCols] : [])].join('\t');
}

export const filterPassed = (r: VcfRecord) => r.filter === 'PASS' || r.filter === '.';

/** A sample's FORMAT values of a record. */
export function sampleFields(r: VcfRecord, i: number): Record<string, string> {
  const col = r.sampleCols[i];
  if (col == null) return {};
  const v = col.split(':'), out: Record<string, string> = {};
  r.formatKeys.forEach((k, j) => { if (v[j] != null) out[k] = v[j]; });
  return out;
}

export type Zygosity = 'het' | 'hom' | 'hemi';
/** Whether sample `i` carries ALT allele `a` (1-based allele index) and how: null when it does not (or no call). */
export function zygosityOf(r: VcfRecord, i: number, a: number): Zygosity | null {
  const gt = (r.sampleCols[i] ?? '').split(':')[0];
  if (!gt || gt === '.') return null;
  const alleles = gt.split(/[/|]/).map(x => (x === '.' ? -1 : Number(x)));
  if (!alleles.includes(a)) return null;
  if (alleles.length === 1) return 'hemi';
  return alleles.every(x => x === a) ? 'hom' : 'het';
}
export const ZYG_TEXT: Record<Zygosity, string> = { het: 'heterozygous', hom: 'homozygous', hemi: 'hemizygous' };

/** An ALT allele trimmed of the bases it shares with REF: where it starts (0-based), what it changes, its kind. */
export interface Allele {
  /** 0-based first reference base changed (an insertion: the base after the insertion point) */
  pos0: number;
  ref: string;
  alt: string;
  kind: 'snv' | 'mnv' | 'del' | 'ins' | 'delins' | 'sv' | 'other';
  /** the ALT as written (symbolic <DEL>, a breakend, *) */
  raw: string;
}
export function alleleOf(r: VcfRecord, a: number): Allele {
  const raw = r.alts[a - 1] ?? '';
  if (/^<|[[\]]|^\*$/.test(raw) || !/^[ACGTN]+$/.test(raw)) {
    const end = Number(infoGet(r, 'END'));
    return { pos0: r.pos - 1, ref: r.ref, alt: raw, kind: /^</.test(raw) || Number.isFinite(end) ? 'sv' : 'other', raw };
  }
  let ref = r.ref, alt = raw, pos0 = r.pos - 1;
  // the common suffix, then the common prefix (the VCF anchor base)
  while (ref.length > 0 && alt.length > 0 && ref[ref.length - 1] === alt[alt.length - 1] && (ref.length > 1 || alt.length > 1)) { ref = ref.slice(0, -1); alt = alt.slice(0, -1); }
  while (ref.length > 0 && alt.length > 0 && ref[0] === alt[0]) { ref = ref.slice(1); alt = alt.slice(1); pos0++; }
  const kind = !ref.length && alt.length ? 'ins' : ref.length && !alt.length ? 'del' : ref.length === 1 && alt.length === 1 ? 'snv' : ref.length === alt.length ? 'mnv' : 'delins';
  return { pos0, ref, alt, kind, raw };
}
/**
 * The kind of a symbolic structural allele by its ALT (<DEL>, <DEL:ME:ALU>, <CN0>, <DUP:TANDEM>, <INV>, <INS:ME>);
 * null for another (a breakend, <CNV>, <CN3>: no single change on the reference)
 */
export function svKind(raw: string): 'DEL' | 'DUP' | 'INV' | 'INS' | null {
  const m = /^<(DEL|DUP|INV|INS|CN0)\b/i.exec(raw);
  if (!m) return null;
  const k = m[1].toUpperCase();
  return k === 'CN0' ? 'DEL' : k as 'DEL' | 'DUP' | 'INV' | 'INS';
}
/** The reference span an allele covers [start, end) (an insertion: the point, start = end). */
export const alleleSpan = (al: Allele, r: VcfRecord): [number, number] => {
  if (al.kind === 'sv') {
    const end = Number(infoGet(r, 'END'));
    if (Number.isFinite(end) && end > r.pos - 1) return [r.pos - 1, end];
    // no END: the allele's SVLEN (one value per ALT; negative for a deletion before VCF 4.4) after the padding base
    const len = Math.abs(Number((infoGet(r, 'SVLEN') ?? '').split(',')[Math.max(0, r.alts.indexOf(al.raw))]));
    const k = svKind(al.raw);
    if (k && k !== 'INS' && Number.isFinite(len) && len > 0) return [r.pos - 1, r.pos + len];
    return [r.pos - 1, r.pos - 1 + r.ref.length];
  }
  return [al.pos0, al.pos0 + al.ref.length];
};
/**
 * What a symbolic structural allele changes on the reference, 0-based half-open: the bases after its padding base (VCF:
 * POS is the base before the event) up to END; an insertion, the point after POS (start = end). Null for another allele.
 */
export function svEvent(al: Allele, span: [number, number]): { kind: 'DEL' | 'DUP' | 'INV' | 'INS'; start: number; end: number } | null {
  const kind = al.kind === 'sv' ? svKind(al.raw) : null;
  if (!kind) return null;
  const start = span[0] + 1;
  return { kind, start, end: kind === 'INS' ? start : Math.max(start, span[1]) };
}
/**
 * Where a structural allele is, by the bases it changes (svEvent), 1-based: chr17:43,030,001-43,140,000 <DEL>, 110 kb;
 * an insertion between its two bases (chr1:1,000^1,001 <INS>). Null for another allele.
 */
export function svWhere(chrom: string, al: Allele, span: [number, number]): string | null {
  const ev = svEvent(al, span);
  return !ev ? null : ev.kind === 'INS' ? `${chrom}:${ev.start.toLocaleString('en-US')}^${(ev.start + 1).toLocaleString('en-US')} ${al.raw}`
    : `${chrom}:${(ev.start + 1).toLocaleString('en-US')}-${ev.end.toLocaleString('en-US')} ${al.raw}, ${formatBp(ev.end - ev.start)}`;
}
/** The reference a record reaches, 0-based exclusive: its REF, or a structural allele's END / SVLEN (what a window holding it must overlap). */
export function recordReach(r: VcfRecord): number {
  let e = r.pos - 1 + Math.max(1, r.ref.length);
  if (!r.alts.some(x => x[0] === '<') && !(r.infoRaw ?? '').includes('END=')) return e;
  for (let a = 1; a <= r.alts.length; a++) {
    const al = alleleOf(r, a);
    // a gVCF's reference block (<NON_REF>, <*>) is not drawn
    if (al.kind === 'sv' && al.raw !== '<NON_REF>' && al.raw !== '<*>') e = Math.max(e, alleleSpan(al, r)[1]);
  }
  return e;
}

// ---- consequences: categories, Sequence Ontology terms and their severity (Ensembl VEP's order) ----

export type ConsCat = 'stop' | 'frameshift' | 'splice' | 'missense' | 'inframe' | 'synonymous' | 'utr' | 'intron' | 'other';
export const CONS_CATS: { k: ConsCat; label: string; color: string; bg: string; fg: string; hint: string }[] = [
  { k: 'stop', label: 'stop / start', color: '#9f1239', bg: '#ffe4e6', fg: '#9f1239', hint: 'stop gained, stop lost, start lost, transcript deleted (ablation)' },
  { k: 'frameshift', label: 'frameshift', color: '#dc2626', bg: '#fee2e2', fg: '#991b1b', hint: 'frameshift' },
  { k: 'splice', label: 'splice', color: '#7c3aed', bg: '#ede9fe', fg: '#5b21b6', hint: 'splice donor or acceptor (±1–2 bp), splice region (exon 1–3, intron 3–8 bp)' },
  { k: 'missense', label: 'missense', color: '#2563eb', bg: '#dbeafe', fg: '#1e40af', hint: 'missense, protein-altering' },
  { k: 'inframe', label: 'in-frame', color: '#d97706', bg: '#fef3c7', fg: '#92400e', hint: 'in-frame insertion or deletion' },
  { k: 'synonymous', label: 'synonymous', color: '#16a34a', bg: '#dcfce7', fg: '#166534', hint: 'synonymous, stop or start retained' },
  { k: 'utr', label: 'UTR', color: '#0891b2', bg: '#cffafe', fg: '#155e75', hint: "5′ or 3′ UTR" },
  { k: 'intron', label: 'intron', color: '#94a3b8', bg: '#f1f5f9', fg: '#334155', hint: 'intron (beyond the splice region)' },
  { k: 'other', label: 'other', color: '#64748b', bg: '#f1f5f9', fg: '#334155', hint: 'non-coding exon, upstream, downstream, intergenic, structural' },
];
export const CONS = Object.fromEntries(CONS_CATS.map(c => [c.k, c])) as Record<ConsCat, (typeof CONS_CATS)[number]>;

const SEVERITY = ['transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant', 'stop_gained', 'frameshift_variant', 'stop_lost', 'start_lost',
  'transcript_amplification', 'feature_elongation', 'feature_truncation', 'inframe_insertion', 'inframe_deletion', 'missense_variant', 'protein_altering_variant',
  'splice_donor_5th_base_variant', 'splice_region_variant', 'splice_donor_region_variant', 'splice_polypyrimidine_tract_variant', 'incomplete_terminal_codon_variant',
  'start_retained_variant', 'stop_retained_variant', 'synonymous_variant', 'coding_sequence_variant', 'mature_miRNA_variant', '5_prime_UTR_variant',
  '3_prime_UTR_variant', 'non_coding_transcript_exon_variant', 'intron_variant', 'NMD_transcript_variant', 'non_coding_transcript_variant',
  'coding_transcript_variant', 'upstream_gene_variant', 'downstream_gene_variant', 'TFBS_ablation', 'TFBS_amplification', 'TF_binding_site_variant',
  'regulatory_region_ablation', 'regulatory_region_amplification', 'regulatory_region_variant', 'intergenic_variant', 'sequence_variant'];
const rank = (t: string) => { const i = SEVERITY.indexOf(t); return i < 0 ? SEVERITY.length : i; };
/** SnpEff writes some terms its own way */
const ALIAS: Record<string, string> = { '5_prime_UTR_premature_start_codon_gain_variant': '5_prime_UTR_variant', exon_loss_variant: 'transcript_ablation', disruptive_inframe_deletion: 'inframe_deletion',
  disruptive_inframe_insertion: 'inframe_insertion', conservative_inframe_deletion: 'inframe_deletion', conservative_inframe_insertion: 'inframe_insertion', non_coding_transcript_exon_variant: 'non_coding_transcript_exon_variant',
  splice_region_variant: 'splice_region_variant', initiator_codon_variant: 'start_lost', start_lost: 'start_lost', stop_lost: 'stop_lost' };
export const normTerm = (t: string) => ALIAS[t] ?? t;
/** the most severe term of a list */
export const worstTerm = (terms: string[]) => terms.map(normTerm).sort((a, b) => rank(a) - rank(b))[0] ?? 'sequence_variant';
export function catOfTerm(t: string): ConsCat {
  const n = normTerm(t);
  if (n === 'stop_gained' || n === 'stop_lost' || n === 'start_lost' || n === 'transcript_ablation') return 'stop';
  if (n === 'frameshift_variant') return 'frameshift';
  if (/^splice_/.test(n)) return 'splice';
  if (n === 'missense_variant' || n === 'protein_altering_variant') return 'missense';
  if (/^inframe_/.test(n)) return 'inframe';
  if (/synonymous|retained/.test(n)) return 'synonymous';
  if (/UTR/.test(n)) return 'utr';
  if (n === 'intron_variant') return 'intron';
  return 'other';
}
export const termText = (t: string) => normTerm(t).replace(/_variant$/, '').replace(/_/g, ' ').replace(/^5 prime/, '5′').replace(/^3 prime/, '3′');

/** One transcript's consequence of one allele, from the file's annotation or computed here. */
export interface TxConsequence {
  transcript: string;
  gene?: string;
  terms: string[];
  cat: ConsCat;
  hgvsc?: string;
  hgvsp?: string;
  /** "exon 4/6", "intron 3/5" */
  where?: string;
  impact?: string;
  /** the annotation's other sub-fields (scores, frequencies…) */
  fields?: Record<string, string>;
  source: 'file' | 'computed';
}

const dec = (s: string) => { if (!s.includes('%')) return s; try { return decodeURIComponent(s); } catch { return s; } };
/**
 * The file's consequences of ALT allele `a` (VEP CSQ / SnpEff ANN), one per transcript. With `want` (a transcript id),
 * only that transcript's entry is read (its own, or the Ensembl one VEP says is its MANE match), else the allele's
 * first: a track needs no more, and a gnomAD record carries a hundred.
 */
export function annotatedConsequences(r: VcfRecord, h: VcfHeader, a: number, want?: string): TxConsequence[] {
  if (!h.csq) return [];
  const raw = infoGet(r, h.csq.key);
  if (!raw) return [];
  const stem = want?.replace(/\.\d+$/, '');
  const F = h.csq.fields, at = (names: string[]) => F.findIndex(f => names.includes(f.toLowerCase()));
  const iAllele = at(['allele']), iCons = at(['consequence', 'annotation']), iImpact = at(['impact', 'annotation_impact']), iGene = at(['symbol', 'gene_name', 'gene']);
  const iFeat = at(['feature', 'feature_id']), iC = at(['hgvsc', 'hgvs.c']), iP = at(['hgvsp', 'hgvs.p']), iExon = at(['exon', 'rank']), iIntron = at(['intron']), iAlleleNum = at(['allele_num']);
  const al = alleleOf(r, a), altRaw = r.alts[a - 1] ?? '';
  // VEP writes the allele trimmed of the anchor base ("-" for a deletion); SnpEff writes it as in ALT
  const vepAllele = al.kind === 'del' ? '-' : al.alt || '-';
  const out: TxConsequence[] = [];
  // an entry per transcript, ','-separated; a field holding commas itself (gnomAD's LOFTEE LoF_info) splits an entry
  // into pieces without their '|' fields: those go back onto the entry before
  const entries: string[] = [], need = F.length - 1;
  for (const piece of raw.split(',')) {
    let pipes = 0;
    for (let i = piece.indexOf('|'); i >= 0 && pipes < need; i = piece.indexOf('|', i + 1)) pipes++;
    if (entries.length && pipes < need) entries[entries.length - 1] += ',' + piece;
    else entries.push(piece);
  }
  let first: string | null = null, any = false;
  const ofAllele = (v: string[]) => (iAlleleNum >= 0 && v[iAlleleNum] ? Number(v[iAlleleNum]) === a
    : !(iAllele >= 0 && v[iAllele] && v[iAllele] !== altRaw && v[iAllele] !== vepAllele && r.alts.length > 1));
  for (const entry of entries) {
    if (stem && !entry.includes(stem)) { if (first == null && ofAllele(entry.split('|'))) first = entry; continue; }
    const v = entry.split('|');
    if (!ofAllele(v)) continue;
    if (stem && !(iFeat >= 0 && sameTranscript(v[iFeat], stem)) && !v.some(x => sameTranscript(x, stem))) { first ??= entry; continue; }
    any = true;
    const terms = (v[iCons] ?? '').split('&').filter(Boolean);
    const fields: Record<string, string> = {};
    F.forEach((f, j) => { if (v[j]) fields[f] = dec(v[j]); });
    const exon = iExon >= 0 ? v[iExon] : '', intron = iIntron >= 0 ? v[iIntron] : '';
    out.push({
      transcript: iFeat >= 0 ? v[iFeat] : '', gene: iGene >= 0 ? v[iGene] : undefined, terms, cat: catOfTerm(worstTerm(terms)),
      hgvsc: iC >= 0 && v[iC] ? dec(v[iC]) : undefined, hgvsp: iP >= 0 && v[iP] ? dec(v[iP]) : undefined,
      where: exon ? `exon ${exon}` : intron ? `intron ${intron}` : undefined, impact: iImpact >= 0 ? v[iImpact] : undefined, fields, source: 'file',
    });
  }
  // the transcript wanted is not annotated: the allele's first entry (its scores and frequencies are the allele's)
  if (stem && !any && first != null) { const one = annotatedConsequences({ pos: r.pos, ref: r.ref, alts: r.alts, infoRaw: `${h.csq.key}=${first}` } as VcfRecord, h, a); return one.slice(0, 1); }
  return out;
}
/** transcript ids without their version (NM_000059.4 = NM_000059) */
export const sameTranscript = (a: string, b: string) => !!a && !!b && a.replace(/\.\d+$/, '') === b.replace(/\.\d+$/, '');

// ---- scores and frequencies: from INFO and from the annotation's sub-fields ----

export interface Score { name: string; value: number; text: string; max: number; cut: number | null; higherWorse: boolean; source: string }
/** known scores: name patterns, scale, and the usual cut-off (REVEL 0.5, AlphaMissense 0.564 likely pathogenic, CADD 20, SpliceAI 0.5) */
export const SCORES: { name: string; re: RegExp; max: number; cut: number | null; higherWorse?: boolean }[] = [
  { name: 'REVEL', re: /^revel(_score)?$/i, max: 1, cut: 0.5 },
  { name: 'AlphaMissense', re: /^(alphamissense(_score|_am_pathogenicity)?|am_pathogenicity)$/i, max: 1, cut: 0.564 },
  { name: 'CADD', re: /^cadd(_phred)?$/i, max: 40, cut: 20 },
  { name: 'SpliceAI', re: /^spliceai(_pred_ds_max|_max)?$/i, max: 1, cut: 0.5 },
  { name: 'PrimateAI', re: /^primateai(_score)?$/i, max: 1, cut: 0.8 },
  { name: 'BayesDel', re: /^bayesdel(_addaf_score|_noaf_score)?$/i, max: 1, cut: 0.13 },
  { name: 'SIFT', re: /^sift(_score)?$/i, max: 1, cut: 0.05, higherWorse: false },
  { name: 'PolyPhen', re: /^polyphen(_score|_hvar_score)?$/i, max: 1, cut: 0.909 },
];
/**
 * An INFO value of one allele (`a`, 1-based ALT number): a list with one value per ALT (Number=A) read at the allele, one
 * per allele with REF first (Number=R) at a + 1. The header's Number when it declares the key; else, a record of several
 * ALTs whose list has exactly one value per ALT is read as Number=A. Any other value as written (Number=1, a flag…).
 */
export function infoOfAllele(r: VcfRecord, key: string, v: string, a: number, h?: VcfHeader | null): string {
  if (!v.includes(',')) return v;
  const n = h?.info.get(key)?.number, parts = v.split(',');
  if (n === 'A') return parts[a - 1] ?? '';
  if (n === 'R') return parts[a] ?? '';
  if ((n == null || n === '.') && r.alts.length > 1 && parts.length === r.alts.length) return parts[a - 1];
  return v;
}
const num = (s: string | undefined) => { if (s == null || s === '' || s === '.') return NaN; const m = /-?\d+(\.\d+)?(e-?\d+)?/i.exec(s); return m ? Number(m[0]) : NaN; };

/** SpliceAI's INFO (ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL): the largest delta score and where */
export function spliceAiOf(r: VcfRecord, al: Allele): { max: number; text: string } | null {
  const raw = infoGet(r, 'SpliceAI');
  if (!raw) return null;
  let best: { max: number; text: string } | null = null;
  for (const e of raw.split(',')) {
    const v = e.split('|');
    if (v.length < 10 || (v[0] !== al.raw && v[0] !== al.alt && r.alts.length > 1)) continue;
    const ds = [2, 3, 4, 5].map(i => Number(v[i])), names = ['acceptor gain', 'acceptor loss', 'donor gain', 'donor loss'];
    const k = ds.indexOf(Math.max(...ds));
    if (!best || ds[k] > best.max) best = { max: ds[k], text: `${names[k]} ${ds[k].toFixed(2)} at ${Number(v[6 + k]) >= 0 ? '+' : ''}${v[6 + k]} bp (${v[1]})` };
  }
  return best;
}

/**
 * The prediction scores a file gives an allele: from its annotation for the transcript (`c`), else its INFO read at the
 * allele (infoOfAllele: a Number=A list gives each ALT its own value). `a` defaults to the ALT `al` is.
 */
export function scoresOf(r: VcfRecord, al: Allele, c: TxConsequence | null, h?: VcfHeader | null, a = Math.max(1, r.alts.indexOf(al.raw) + 1)): { scores: Score[] } {
  const scores: Score[] = [];
  const seen = new Set<string>();
  const take = (k: string, v: string, source: string) => {
    for (const s of SCORES) {
      if (!s.re.test(k) || seen.has(s.name)) continue;
      // SIFT / PolyPhen as VEP writes them: "deleterious(0.01)", "probably_damaging(0.998)"
      const value = num(v);
      if (!Number.isFinite(value)) continue;
      seen.add(s.name);
      scores.push({ name: s.name, value, text: v.length > 24 ? value.toString() : v.replace(/_/g, ' '), max: s.max, cut: s.cut, higherWorse: s.higherWorse !== false, source });
    }
  };
  for (const [k, v] of Object.entries(c?.fields ?? {})) take(k, v, 'annotation');
  // (a value of '|'-separated fields, SpliceAI's, is read per allele by its own reader below)
  // a list still whole after infoOfAllele (undeclared, not one value per ALT) of a multi-allelic record: whose value is
  // which is not known, so none is given (its first may be REF's or another ALT's)
  for (const [k, v] of Object.entries(r.info)) {
    if (v.includes('|')) continue;
    const x = infoOfAllele(r, k, v, a, h);
    if (r.alts.length > 1 && x.includes(',')) continue;
    take(k, x, 'INFO');
  }
  const sa = spliceAiOf(r, al);
  if (sa && !seen.has('SpliceAI')) scores.push({ name: 'SpliceAI', value: sa.max, text: sa.text, max: 1, cut: 0.5, higherWorse: true, source: 'INFO' });
  return { scores };
}
/** keys of population frequencies: gnomAD's (VEP gnomADe_AF / gnomADg_AF, gnomAD_AF, gnomad_exomes_AF, AF_popmax…), VEP's MAX_AF */
export const POP_FREQ = /gnomad.*af|af.*gnomad|^max_af$|^af_(popmax|grpmax)$/i;
/**
 * The highest population frequency the file gives the allele (gnomAD exomes / genomes / popmax, VEP's MAX_AF), from its
 * annotation for the transcript or its INFO; a list (Number=A) read at the allele. null when it gives none: absent from
 * gnomAD, or not annotated.
 */
const freqKeys = new WeakMap<VcfHeader, string[]>();
export function popFreqOf(r: VcfRecord, a: number, c: { fields?: Record<string, string> } | null, h?: VcfHeader): number | null {
  return popFreqDetail(r, a, c, h)?.value ?? null;
}
/** popFreqOf's frequency and the key it was read from (the variant panel names it) */
export function popFreqDetail(r: VcfRecord, a: number, c: { fields?: Record<string, string> } | null, h?: VcfHeader): { value: number; key: string } | null {
  let best: { value: number; key: string } | null = null;
  const take = (k: string, v: string, perAllele: boolean) => {
    if (!POP_FREQ.test(k) || /_(ac|an|nhomalt)$/i.test(k)) return;
    const x = Number(perAllele ? infoOfAllele(r, k, v, a, h) : v.split(',')[0]);
    if (Number.isFinite(x) && x >= 0 && x <= 1 && (best == null || x > best.value)) best = { value: x, key: k };
  };
  for (const [k, v] of Object.entries(c?.fields ?? {})) take(k, v.split('&')[0], false);
  if (h) {
    // the header's frequency keys only, each read on its own: no parse of the whole INFO
    let keys = freqKeys.get(h);
    if (!keys) freqKeys.set(h, keys = [...h.info.keys()].filter(k => POP_FREQ.test(k) && !/_(ac|an|nhomalt)$/i.test(k)));
    for (const k of keys) { const v = infoGet(r, k); if (v) take(k, v, true); }
  } else for (const [k, v] of Object.entries(r.info)) take(k, v, true);
  return best;
}
/** A sample's fraction of reads carrying the allele: from AD (its count over the sum), else its AF / VAF field; null without them. */
export function vafOf(r: VcfRecord, sIdx: number, a: number): number | null {
  const f = sampleFields(r, sIdx);
  if (f.AD) {
    const ad = f.AD.split(',').map(Number);
    const tot = ad.reduce((x, y) => x + (Number.isFinite(y) ? y : 0), 0);
    if (Number.isFinite(ad[a]) && tot > 0) return ad[a] / tot;
  }
  for (const k of ['VAF', 'AF', 'FREQ']) {
    const v = f[k];
    if (!v || v === '.') continue;
    const parts = v.split(','), x = parseFloat(parts.length > 1 ? parts[a - 1] : parts[0]);
    if (Number.isFinite(x)) return /%$/.test(v) || x > 1 ? x / 100 : x;
  }
  return null;
}
/** ClinVar's significance when the file carries it (ClinVar's own VCF CLNSIG, VEP's CLIN_SIG / ClinVar_CLNSIG) */
export function clinvarOf(r: VcfRecord, c: TxConsequence | null): string | null {
  const v = r.info.CLNSIG ?? c?.fields?.CLIN_SIG ?? c?.fields?.ClinVar_CLNSIG ?? r.info.ClinVar_CLNSIG;
  return v ? dec(v).replace(/_/g, ' ').replace(/&/g, ', ') : null;
}

/** An allele's frequency in gnomAD from its API: v4.1 (exomes and genomes joint) on GRCh38, v2.1.1 on GRCh37. */
export interface GnomadFreq {
  /** all samples: exomes and genomes together */
  af: number; ac: number; an: number; hom: number;
  exomeAf: number | null; genomeAf: number | null;
  /** 'v4.1' or 'v2.1.1' */
  version: string;
}
/**
 * An allele's key in its minimal representation (the bases REF and ALT share at their ends trimmed, one anchor base
 * kept), as gnomAD names its variants: chromosome without "chr", 1-based position, REF, ALT (17-43093006-T-C).
 */
export function alleleKey(chrom: string, pos: number, ref: string, alt: string): string {
  let r = ref.toUpperCase(), a = alt.toUpperCase(), p = pos;
  while (r.length > 1 && a.length > 1 && r[r.length - 1] === a[a.length - 1]) { r = r.slice(0, -1); a = a.slice(0, -1); }
  while (r.length > 1 && a.length > 1 && r[0] === a[0]) { r = r.slice(1); a = a.slice(1); p++; }
  const c = chrom.replace(/^chr/i, '').toUpperCase();
  return `${c === 'M' ? 'MT' : c}-${p}-${r}-${a}`;
}
