/**
 * CADD PHRED scores (CADD v1.7: Schubach M et al., Nucleic Acids Res 2024; Kircher M et al., Nat Genet 2014) for the
 * alleles a VCF does not score, and for the known variants.
 *
 * CADD's own API (cadd.gs.washington.edu/api, cadd.bihealth.org/api) cannot be read by this page: it sends no CORS header,
 * so a browser refuses its answers to any other site; it scores SNVs only, a range at most 100 bases, and is "not thought
 * to be used for retrieving thousands or millions of variants". The same CADD 1.7 scores are tracks of the UCSC Genome
 * Browser (hg38 and hg19), read through its API (CORS *), identical to CADD's (checked on 300 SNVs: same PHRED):
 *  - SNVs: one bigWig per alternate base, cadd1_7_A / _C / _G / _T, the PHRED of each position for that base;
 *  - indels: cadd1_7_Del / cadd1_7_Ins (bigBed), the pre-scored deletions and insertions (gnomAD's and others'), each
 *    with its change (del.CT, ins.TTT) at its 0-based start, the PHRED in `phred`; an indel CADD did not pre-score has none.
 * The alleles are grouped into windows of at most 10 kb (clusters of nearby alleles), each track read once per window,
 * one request at a time; the answers are kept for the page's life. Only the windows' coordinates leave the page.
 */
import { alleleKey, alleleOf, parseVcfRecord } from '../components/sashimi/vcfModel';
import type { GenomeBuild } from './ensembl';

const API = 'https://api.genome.ucsc.edu/getData/track';
const SPAN = 10000, GAP = 2000;
/** the reference around an indel, to find its equivalent positions in a repeat (0-based half-open), or null */
export type RefAt = (chrom: string, start: number, end: number) => Promise<string | null>;

const windows = new Map<string, Promise<any[]>>();
let queue: Promise<unknown> = Promise.resolve();

/** one track over one window (cached; one request at a time) */
function trackWindow(build: GenomeBuild, track: string, chrom: string, start: number, end: number, signal?: AbortSignal): Promise<any[]> {
  const key = `${build}|${track}|${chrom}:${start}-${end}`;
  let p = windows.get(key);
  if (!p) {
    const ucscChrom = /^chr/i.test(chrom) ? chrom : `chr${chrom}`;
    p = (queue = queue.catch(() => {}).then(async () => {
      const r = await fetch(`${API}?genome=${build === 'GRCh38' ? 'hg38' : 'hg19'};track=${track};chrom=${ucscChrom};start=${start};end=${end}`, { signal });
      const body = await r.json().catch(() => null);
      if (!r.ok || !body) throw new Error(`UCSC CADD: ${body?.error ?? `HTTP ${r.status}`}`);
      const items = body[track] ?? (body[ucscChrom] && body[ucscChrom][track]) ?? [];
      return Array.isArray(items) ? items : Object.values(items).flat();
    })) as Promise<any[]>;
    windows.set(key, p);
    p.catch(() => windows.delete(key));
  }
  return p;
}

type Want = { key: string; chrom: string; pos0: number; kind: 'snv' | 'del' | 'ins' | 'other'; ref: string; alt: string };

/** an indel's equivalent placements in a repeat (its leftmost to its rightmost), as [pos0, sequence] pairs */
async function placements(w: Want, refAt?: RefAt): Promise<[number, string][]> {
  const seq = w.kind === 'del' ? w.ref : w.alt, out: [number, string][] = [[w.pos0, seq]];
  if (!refAt || !seq) return out;
  const PAD = 200, a0 = Math.max(0, w.pos0 - PAD), win = (await refAt(w.chrom, a0, w.pos0 + (w.kind === 'del' ? seq.length : 0) + PAD))?.toUpperCase();
  if (!win) return out;
  const at = (p: number) => win[p - a0];
  // leftwards: the base before equal to the sequence's last base
  let p = w.pos0, s = seq;
  while (p - 1 >= a0 && at(p - 1) === s[s.length - 1]) { p--; s = s[s.length - 1] + s.slice(0, -1); out.push([p, s]); }
  // rightwards: the base after (a deletion: after its span) equal to the sequence's first base
  p = w.pos0; s = seq;
  const after = (q: number) => at(w.kind === 'del' ? q + s.length : q);
  while (after(p) && after(p) === s[0]) { p++; s = s.slice(1) + s[0]; out.push([p, s]); }
  return out;
}

/**
 * The CADD 1.7 PHRED of each allele (VCF-style, 1-based), by alleleKey: a number, or null when CADD has none for it
 * (an indel it did not pre-score, a symbolic allele). Alleles of another build than hg38 / hg19 are not asked.
 */
export async function caddScores(build: GenomeBuild, chrom: string, alleles: { pos: number; ref: string; alt: string }[], opts?: { signal?: AbortSignal; refAt?: RefAt }): Promise<Map<string, number | null>> {
  const out = new Map<string, number | null>();
  const wants: Want[] = [];
  for (const a of alleles) {
    const key = alleleKey(chrom, a.pos, a.ref, a.alt), rec = parseVcfRecord(`${chrom}\t${a.pos}\t.\t${a.ref}\t${a.alt}\t.\t.\t.`);
    if (!rec || !/^[ACGT]+$/i.test(a.ref) || !/^[ACGT]+$/i.test(a.alt)) { out.set(key, null); continue; }
    const al = alleleOf(rec, 1);
    const kind = al.kind === 'snv' || al.kind === 'del' || al.kind === 'ins' ? al.kind : 'other';
    if (kind === 'other') { out.set(key, null); continue; }
    wants.push({ key, chrom, pos0: al.pos0, kind, ref: al.ref.toUpperCase(), alt: al.alt.toUpperCase() });
  }
  wants.sort((x, y) => x.pos0 - y.pos0);
  // windows: clusters of alleles at most GAP apart, at most SPAN long (with a margin for an indel's repeat)
  const groups: Want[][] = [];
  for (const w of wants) {
    const g = groups[groups.length - 1];
    if (g && w.pos0 - g[g.length - 1].pos0 <= GAP && w.pos0 - g[0].pos0 <= SPAN) g.push(w); else groups.push([w]);
  }
  for (const g of groups) {
    if (opts?.signal?.aborted) break;
    const start = Math.max(0, g[0].pos0 - 210), end = g[g.length - 1].pos0 + 260;
    // SNVs: the bigWig of each alternate base asked
    for (const base of [...new Set(g.filter(w => w.kind === 'snv').map(w => w.alt))]) {
      const runs = await trackWindow(build, `cadd1_7_${base}`, chrom, start, end, opts?.signal);
      for (const w of g) if (w.kind === 'snv' && w.alt === base) {
        const r = runs.find((x: any) => x.start <= w.pos0 && x.end > w.pos0);
        out.set(w.key, r && Number.isFinite(Number(r.value)) ? Number(r.value) : null);
      }
    }
    // indels: the pre-scored ones, matched by their change at any of their equivalent placements in a repeat
    for (const [kind, track] of [['del', 'cadd1_7_Del'], ['ins', 'cadd1_7_Ins']] as const) {
      const ws = g.filter(w => w.kind === kind);
      if (!ws.length) continue;
      const items = await trackWindow(build, track, chrom, start, end, opts?.signal);
      for (const w of ws) {
        let score: number | null = null;
        for (const [p, s] of await placements(w, opts?.refAt)) {
          const hit = items.find((x: any) => Number(x.chromStart) === p && String(x.change).toUpperCase() === `${kind.toUpperCase()}.${s}`);
          if (hit) { score = Number(hit.phred); break; }
        }
        out.set(w.key, Number.isFinite(score) ? score : null);
      }
    }
  }
  return out;
}
