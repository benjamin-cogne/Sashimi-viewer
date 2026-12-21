/**
 * ClinVar variants classified pathogenic or likely pathogenic, from the UCSC Genome Browser's ClinVar tracks (bigBed,
 * autoSql `clinVarBed` of UCSC's kent source, src/hg/utils/otto/clinvar/clinvar.as): `clinvarCnv` holds the variants of
 * 50 bp or more, `clinvarMain` the shorter ones (hg19 and hg38). `_clinSignCode` is PG (pathogenic) or LP (likely
 * pathogenic, also for "Pathogenic/Likely pathogenic") for the ones kept; conflicting interpretations are CF, left out.
 */
export type ClinvarKind = 'loss' | 'gain' | 'inv' | 'complex' | 'snv' | 'indel' | 'other';
/** what a short variant does to the protein: loss of function (truncating, canonical splice site, start lost), missense, in frame, other */
export type ClinvarEffect = 'lof' | 'missense' | 'inframe' | 'other';
export interface ClinvarVariant {
  /** the ClinVar VCV accession (or the item's name) */
  id: string;
  /** the ClinVar variation id (for the link) */
  variantId: number | null;
  /** 0-based half-open */
  start: number; end: number;
  /** PG or LP, and ClinVar's wording ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic") */
  code: 'PG' | 'LP' | 'VUS'; sign: string;
  kind: ClinvarKind; type: string;
  genes: string[];
  /** the conditions, as ClinVar names them */
  conditions: string;
  /** review stars (0 to 4), and the review status in words */
  stars: number; review: string;
  /** allele origin: germline, somatic, both, unknown */
  origin: string;
  /** a nucleotide HGVS, and a protein one when ClinVar gives it */
  hgvs: string | null; protein: string | null;
  len: number;
  /** ClinVar's molecular consequence (the first one, as UCSC keeps it: maybe another transcript's), and the class from ClinVar's words (clinvarEffectWhy: its p. name first) */
  conseq: string; effect: ClinvarEffect;
  /** the allele as ClinVar's VCF writes it (UCSC's vcfDesc: chr17:43124016:CCAGATGGGACA>C), when given */
  vcf: { pos: number; ref: string; alt: string } | null;
  /** its dbSNP id, when it has one */
  rsid: string | null;
}

/**
 * The class of a ClinVar variant from ClinVar's own words: its protein HGVS first (the p. name of its title, on
 * ClinVar's preferred transcript: a start codon changed (p.Met1…), a frameshift or a stop is loss of function, a stop
 * lost (ext) in frame, one residue for another (or as many for as many) missense, an in-frame indel in frame), then its
 * molecular consequence (ClinVar VCF's MC as UCSC keeps it: the first one, which may be another transcript's, so it only
 * decides when the p. name does not: no p. name, a synonymous or an unknown one): nonsense, frameshift, splice donor /
 * acceptor and a lost start codon loss of function; missense; in-frame indels and a lost stop codon in frame; anything
 * else (synonymous, intronic, UTR, non-coding) other. On the transcript shown, a variant naming its allele is classed
 * by the consequence computed there instead (clinvarClass.ts).
 */
export function clinvarEffectWhy(conseq: string, protein: string | null): { effect: ClinvarEffect; source: 'protein' | 'consequence' | 'none' } {
  const fromP = proteinEffect(protein ?? '');
  if (fromP) return { effect: fromP, source: 'protein' };
  const c = conseq.toLowerCase().replace(/_/g, ' ');
  if (/nonsense|stop gained|frameshift|splice (donor|acceptor)|initiator codon|start lost/.test(c)) return { effect: 'lof', source: 'consequence' };
  if (/missense/.test(c)) return { effect: 'missense', source: 'consequence' };
  if (/inframe|in-frame|stop lost/.test(c)) return { effect: 'inframe', source: 'consequence' };
  return { effect: 'other', source: c ? 'consequence' : 'none' };
}
export const clinvarEffect = (conseq: string, protein: string | null): ClinvarEffect => clinvarEffectWhy(conseq, protein).effect;

const AA = '(?:[A-Z][a-z]{2})';
/** The class a protein HGVS says (p.Glu1817Ter, p.(Glu1817*), p.Lys711fs, p.Met1?, p.Cys1787_Gly1788delinsSerAsp), or null when it says none (synonymous, p.?, none). */
function proteinEffect(p: string): ClinvarEffect | null {
  const b = p.replace(/^p\.\(?|\)$/g, '');
  if (!p.startsWith('p.') || !b || b === '?' || b === '=' || /=$/.test(b)) return null;
  if (/^Met1(?!\d)/.test(b)) return 'lof';
  if (/fs/.test(b)) return 'lof';
  // a lost stop (p.Ter1864GlnextTer?, p.Ter1864Gln): in frame
  if (/ext|^Ter\d/.test(b)) return 'inframe';
  if (/(Ter|\*|X)$/.test(b)) return 'lof';
  if (new RegExp(`^${AA}\\d+${AA}$`).test(b)) return 'missense';
  const di = new RegExp(`^${AA}\\d+(?:_${AA}\\d+)?delins((?:${AA})+)$`).exec(b);
  if (di) {
    // as many residues for as many: missense (as Ensembl VEP and the consequence computed here call it)
    const r = /^[A-Z][a-z]{2}(\d+)(?:_[A-Z][a-z]{2}(\d+))?/.exec(b)!, n = r[2] ? Number(r[2]) - Number(r[1]) + 1 : 1;
    return di[1].length / 3 === n ? 'missense' : 'inframe';
  }
  if (/del|ins|dup/.test(b)) return 'inframe';
  return null;
}

const KIND: Record<string, ClinvarKind> = { LOSS: 'loss', GAIN: 'gain', INV: 'inv', STRUCT: 'complex', SUBST: 'snv', INS: 'indel', SEQALT: 'other', SEQLEN: 'indel' };
const ORIGIN: Record<string, string> = { GERM: 'germline', SOM: 'somatic', GERMSOM: 'germline and somatic', UNK: 'unknown', NOVO: 'de novo' };
const strip = (s: unknown) => String(s ?? '').replace(/<[^>]*>/g, '').replace(/&nbsp;/g, ' ').replace(/\s+/g, ' ').trim();

/**
 * The first row of UCSC's `_jsonHgvsTable` (a JSON array of rows, each [c. or g. name, p. name, …]), read without the
 * rest: the table may hold thousands of rows (126 kB for one item), of which only the first is used. A table not shaped
 * as expected is parsed whole; null when it has no first row or is not JSON.
 */
export function hgvsFirstRow(table: string): unknown[] | null {
  const whole = (): unknown[] | null => { try { const t = JSON.parse(table); return Array.isArray(t) && Array.isArray(t[0]) ? t[0] : null; } catch { return null; } };
  let j = table.indexOf('[');
  if (j < 0 || table.slice(0, j).trim()) return whole();
  for (j++; j < table.length && /\s/.test(table[j]); j++);
  if (table[j] !== '[') return whole();
  for (let k = j + 1, str = false; k < table.length; k++) {
    const c = table.charCodeAt(k);
    if (str) { if (c === 92) k++; else if (c === 34) str = false; }
    else if (c === 34) str = true;
    else if (c === 91 || c === 123) return whole();   // a nested array or object: not the expected shape
    else if (c === 93) { try { return JSON.parse(table.slice(j, k + 1)); } catch { return whole(); } }
  }
  return whole();
}

/** One item of a UCSC ClinVar track, or null when it is not pathogenic / likely pathogenic (or unreadable). */
export function parseClinvarItem(it: Record<string, unknown>, vus = false): ClinvarVariant | null {
  const code = String(it._clinSignCode ?? '').toUpperCase();
  if (code !== 'PG' && code !== 'LP' && !(vus && code === 'VUS')) return null;
  const start = Number(it.chromStart), end = Number(it.chromEnd);
  if (!Number.isFinite(start) || !Number.isFinite(end)) return null;
  const typeCode = String(it._allTypeCode ?? '').toUpperCase();
  let kind = KIND[typeCode] ?? 'other';
  const type = strip(it.type);
  if (kind === 'other' && /deletion|loss/i.test(type)) kind = 'loss';
  else if (kind === 'other' && /duplication|gain/i.test(type)) kind = 'gain';
  // "GeneID|SYMBOL" (or the symbol alone), several separated by commas
  const genes = String(it.geneId ?? '').split(/[,;]\s*/).map(g => g.split('|').pop()!.trim()).filter(g => g && !/^\d+$/.test(g));
  let hgvs: string | null = null, protein: string | null = null;
  const row = hgvsFirstRow(String(it._jsonHgvsTable || '[]'));
  if (row) { hgvs = row[0] ? String(row[0]) : null; protein = row[1] ? String(row[1]) : null; }
  // UCSC's table often starts with an empty row ("-", "-"): the variant's ClinVar title then names it
  // ("NM_007294.4(BRCA1):c.2130del (p.Lys711fs)", the first line of the track's mouse-over)
  const title = strip(String(it._mouseOver ?? '').split(/<br\s*\/?>/i)[0]);
  const tc = /^([A-Z]{2}_\d+(?:\.\d+)?)(?:\([^)]*\))?:([cngmr]\.\S+)/.exec(title), tp = /\((p\.[^)]+)\)\s*$/.exec(title);
  if (!hgvs || hgvs === '-') hgvs = tc ? `${tc[1]}:${tc[2]}` : null;
  if (!protein || protein === '-') protein = tp ? tp[1] : null;
  const review = strip(it.reviewStatus).replace(/^.*?based on:\s*/i, '');
  const vid = Number(it._variantId);
  return {
    id: String(it.vcvId || it.name || `${start}-${end}`), variantId: Number.isFinite(vid) && vid > 0 ? vid : null,
    start, end, code, sign: strip(it.clinSign) || (code === 'PG' ? 'Pathogenic' : code === 'LP' ? 'Likely pathogenic' : 'Uncertain significance'),
    kind, type, genes, conditions: strip(it.phenotypeList), stars: Number(it._starCount ?? it.score) || 0, review,
    origin: ORIGIN[String(it._originCode ?? '').toUpperCase()] ?? strip(it.origin), hgvs, protein, len: Number(it._varLen) || end - start,
    conseq: strip(it.molConseq), effect: clinvarEffect(strip(it.molConseq), protein),
    vcf: vcfOfDesc(it.vcfDesc), rsid: /^rs\d+$/.test(strip(it.snpId)) ? strip(it.snpId) : null,
  };
}

/** UCSC's `vcfDesc` (`chr17:43124016:CCAGATGGGACA>C`, ClinVar's VCF allele, 1-based) as {pos, ref, alt}. */
function vcfOfDesc(d: unknown): ClinvarVariant['vcf'] {
  const m = /^[^:]*:(\d+):([ACGTN]+)>([ACGTN]+)$/i.exec(strip(d));
  return m ? { pos: Number(m[1]), ref: m[2].toUpperCase(), alt: m[3].toUpperCase() } : null;
}

/** ClinVar's page of a variant. */
export const clinvarUrl = (v: ClinvarVariant) => v.variantId ? `https://www.ncbi.nlm.nih.gov/clinvar/variation/${v.variantId}/` : `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(v.id)}`;
