/**
 * ENCODE candidate cis-regulatory elements (cCREs), registry v4, as UCSC serves it (hg38 `cCREregistry`, bigBed 9 + 5):
 * DNase hypersensitive sites with high H3K4me3, H3K27ac or CTCF signal, or bound by transcription factors, in at least
 * one biosample, classed by their signals and their distance to an annotated transcription start site (TSS). The
 * classes and colours are ENCODE's own (ENCODE Project Consortium, Nature 2020;583:699-710; registry v4, SCREEN 2024).
 * The four Z-scores are each signal's maximum over the biosamples ENCODE assayed: a cCRE is a candidate in some cell
 * type, not necessarily in the tissue of the patient. GRCh38 only: UCSC has no registry on GRCh37.
 */

/** ENCODE's class codes, in the order the track legend lists them */
export type CcreClass = 'PLS' | 'pELS' | 'dELS' | 'CA-H3K4me3' | 'CA-CTCF' | 'CA-TF' | 'TF' | 'CA';

export interface Ccre {
  /** ENCODE accession (EH38E…) */
  id: string;
  /** 0-based half-open */
  start: number; end: number;
  cls: CcreClass;
  /** maximum Z-score over the biosamples: DNase, H3K4me3, H3K27ac, CTCF (null when not given) */
  z: { dnase: number | null; h3k4me3: number | null; h3k27ac: number | null; ctcf: number | null };
}

/** Each class: UCSC's wording of it, its name, its colour (ENCODE's), and what defines it. */
export const CCRE_CLASSES: { k: CcreClass; ucsc: string; name: string; color: string; hint: string }[] = [
  { k: 'PLS', ucsc: 'Promoter', name: 'promoter-like', color: '#ff0000', hint: 'within 200 bp of an annotated TSS, high DNase and H3K4me3' },
  { k: 'pELS', ucsc: 'Proximal enhancer', name: 'proximal enhancer-like', color: '#ffa700', hint: 'within 2 kb of an annotated TSS, high DNase and H3K27ac' },
  { k: 'dELS', ucsc: 'Distal enhancer', name: 'distal enhancer-like', color: '#ffcd00', hint: 'more than 2 kb from an annotated TSS, high DNase and H3K27ac' },
  { k: 'CA-H3K4me3', ucsc: 'CA-H3K4me3', name: 'accessible + H3K4me3', color: '#ffaaaa', hint: 'high DNase and H3K4me3 away from an annotated TSS (an unannotated promoter?)' },
  { k: 'CA-CTCF', ucsc: 'CA-CTCF', name: 'accessible + CTCF', color: '#00b0f0', hint: 'high DNase and CTCF: an insulator or loop anchor candidate' },
  { k: 'CA-TF', ucsc: 'CA-TF', name: 'accessible + TF', color: '#be28e5', hint: 'high DNase and bound by transcription factors' },
  { k: 'TF', ucsc: 'TF', name: 'TF-bound', color: '#d876ec', hint: 'bound by transcription factors, low DNase' },
  { k: 'CA', ucsc: 'CA', name: 'accessible only', color: '#06da93', hint: 'high DNase alone' },
];
const BY_UCSC = new Map(CCRE_CLASSES.map(c => [c.ucsc.toLowerCase(), c.k]));
export const CCRE_CLASS = Object.fromEntries(CCRE_CLASSES.map(c => [c.k, c])) as Record<CcreClass, (typeof CCRE_CLASSES)[number]>;

const num = (v: unknown) => (v == null || v === '' || !Number.isFinite(Number(v)) ? null : Number(v));

/** One item of UCSC's `cCREregistry` (its class by name, or by ENCODE's code), or null when unreadable. */
export function parseCcreItem(it: Record<string, unknown>): Ccre | null {
  const start = Number(it.chromStart), end = Number(it.chromEnd);
  if (!Number.isFinite(start) || !Number.isFinite(end) || end <= start) return null;
  const raw = String(it.cCRE_class ?? it.ucscLabel ?? '').trim();
  const cls = BY_UCSC.get(raw.toLowerCase()) ?? (CCRE_CLASSES.find(c => c.k.toLowerCase() === raw.toLowerCase())?.k);
  if (!cls) return null;
  return {
    id: String(it.name ?? `${start}-${end}`), start, end, cls,
    z: { dnase: num(it.DNase_maxZ), h3k4me3: num(it.H3K4me3_maxZ), h3k27ac: num(it.H3K27ac_maxZ), ctcf: num(it.CTCF_maxZ) },
  };
}

/** A cCRE's tooltip: its class, accession, place and span, its four maximum Z-scores. */
export function ccreTitle(c: Ccre, chrom: string): string {
  const k = CCRE_CLASS[c.cls], z = (v: number | null) => (v == null ? '–' : v.toFixed(2));
  return [
    `${k.k} · ${k.name} · ${c.id}`,
    `${chrom}:${(c.start + 1).toLocaleString('en-US')}-${c.end.toLocaleString('en-US')} (${c.end - c.start} bp)`,
    k.hint,
    `max Z over ENCODE biosamples: DNase ${z(c.z.dnase)} · H3K4me3 ${z(c.z.h3k4me3)} · H3K27ac ${z(c.z.h3k27ac)} · CTCF ${z(c.z.ctcf)}`,
    'a candidate in some cell type, not necessarily active in the tissue studied',
  ].join('\n');
}
