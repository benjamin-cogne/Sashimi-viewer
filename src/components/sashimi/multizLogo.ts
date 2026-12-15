/**
 * The columns of the multiz logo: in the coding sequence of the transcript shown, one column a codon (its three bases,
 * across an exon junction when it is split), the species' codons read on the transcript's strand and translated;
 * elsewhere one column a base. Each column: its letters with their counts among the species aligned there, its
 * information content (bits; Schneider TD & Stephens RM, Nucleic Acids Res 1990, with their small-sample correction),
 * the share of those species keeping the human residue (or base), and the same two over every vertebrate of the
 * alignment: a column where only the mammals align (an intron) is not drawn as conserved as one aligned down to fish.
 */
import { translateCodon, type TxModel } from './geometry';

export interface MultizLike { start: number; end: number; species: string[]; rows: Record<string, string>; human: string }

/** One species at one column: its residue (or base), whether it is a synonymous change (codon), a deletion, or not aligned. */
export type SpeciesCell = { ch: string; synonymous?: boolean } | 'gap' | null;

export interface LogoColumn {
  kind: 'codon' | 'base';
  /** the genomic stretches the column covers (0-based half-open; a codon split by an intron has two) */
  cells: [number, number][];
  /** the human residue (or base) */
  human: string;
  /** the codon's number in the protein (codon columns) */
  codon?: number;
  /** letters with their counts, the rarest first (drawn bottom to top) */
  letters: { ch: string; n: number }[];
  /** species aligned with a residue (or base), with a deletion, and not aligned */
  aligned: number; gaps: number; missing: number;
  /** information content (bits) and its maximum (log2 20, or 2 for bases) */
  info: number; maxInfo: number;
  /** share of the aligned species with the human residue (0–1) */
  keep: number;
  /** share of every vertebrate of the alignment (aligned, deleted or not aligned) with the human residue: the highlight */
  share: number;
  /** share of the vertebrates aligned with a residue (or base): the stack's height is its information times this */
  weight: number;
  bySpecies: Record<string, SpeciesCell>;
}

const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };

/** information content of counts over an alphabet of size k (bits), with the small-sample correction */
function infoOf(counts: number[], k: number): number {
  const n = counts.reduce((a, b) => a + b, 0);
  if (!n) return 0;
  let h = 0;
  for (const c of counts) if (c) { const p = c / n; h -= p * Math.log2(p); }
  const e = (k - 1) / (2 * Math.LN2 * n);
  return Math.max(0, Math.log2(k) - h - e);
}

/** The CDS bases of a transcript in its own order (5′ to 3′), genomic 0-based positions. */
export function cdsBases(tx: TxModel): number[] {
  if (tx.cdsStart == null || tx.cdsEnd == null) return [];
  const out: number[] = [];
  for (const e of tx.exons) for (let p = Math.max(e.start, tx.cdsStart); p < Math.min(e.end, tx.cdsEnd); p++) out.push(p);
  return tx.strand < 0 ? out.reverse() : out;
}

/**
 * The logo's columns over [from, to) (within the window read): codons where the transcript codes (each codon with a
 * base in [from, to) and all three in the window), bases elsewhere; in genomic order.
 */
export function logoColumns(win: MultizLike, tx: TxModel | null, from: number, to: number): LogoColumn[] {
  const lo = Math.max(from, win.start), hi = Math.min(to, win.end);
  const at = (row: string, p: number) => row[p - win.start];
  const inCodon = new Set<number>(), cols: LogoColumn[] = [];
  const cds = tx ? cdsBases(tx) : [];
  if (cds.length) {
    const table = tx!.translTable ?? 1;
    for (let i = 0; i + 2 < cds.length; i += 3) {
      const ps = [cds[i], cds[i + 1], cds[i + 2]];
      if (!ps.some(p => p >= lo && p < hi) || ps.some(p => p < win.start || p >= win.end)) continue;
      ps.forEach(p => inCodon.add(p));
      const read = (row: string): string | null | 'gap' => {
        const b = ps.map(p => at(row, p));
        if (b.some(x => x === ' ' || x === undefined)) return null;
        if (b.some(x => x === '-')) return 'gap';
        return (tx!.strand < 0 ? b.map(x => COMP[x] ?? 'N') : b).join('');
      };
      const hc = read(win.human)!;
      const human = typeof hc === 'string' ? translateCodon(hc, table) : 'X';
      const bySpecies: Record<string, SpeciesCell> = {}, count = new Map<string, number>();
      let gaps = 0, missing = 0;
      for (const sp of win.species) {
        const c = read(win.rows[sp]);
        if (c == null) { bySpecies[sp] = null; missing++; continue; }
        if (c === 'gap') { bySpecies[sp] = 'gap'; gaps++; continue; }
        const aa = translateCodon(c, table);
        bySpecies[sp] = { ch: aa, ...(aa === human && c !== hc ? { synonymous: true } : {}) };
        count.set(aa, (count.get(aa) ?? 0) + 1);
      }
      count.set(human, (count.get(human) ?? 0) + 1);   // human is one of the vertebrates
      const aligned = [...count.values()].reduce((a, b) => a + b, 0);
      const sorted = [...ps].sort((a, b) => a - b), cells: [number, number][] = [];
      for (const p of sorted) { const last = cells[cells.length - 1]; if (last && last[1] === p) last[1] = p + 1; else cells.push([p, p + 1]); }
      cols.push({ kind: 'codon', cells, human, codon: i / 3 + 1, letters: [...count].map(([ch, n]) => ({ ch, n })).sort((a, b) => a.n - b.n),
        aligned, gaps, missing, info: infoOf([...count.values()], 20), maxInfo: Math.log2(20), keep: (count.get(human) ?? 0) / aligned, share: (count.get(human) ?? 0) / (aligned + gaps + missing), weight: aligned / (aligned + gaps + missing), bySpecies });
    }
  }
  for (let p = lo; p < hi; p++) {
    if (inCodon.has(p)) continue;
    const human = at(win.human, p), bySpecies: Record<string, SpeciesCell> = {}, count = new Map<string, number>();
    let gaps = 0, missing = 0;
    for (const sp of win.species) {
      const b = at(win.rows[sp], p);
      if (b === ' ' || b === undefined) { bySpecies[sp] = null; missing++; continue; }
      if (b === '-') { bySpecies[sp] = 'gap'; gaps++; continue; }
      bySpecies[sp] = { ch: b };
      count.set(b, (count.get(b) ?? 0) + 1);
    }
    count.set(human, (count.get(human) ?? 0) + 1);
    const aligned = [...count.values()].reduce((a, b) => a + b, 0);
    cols.push({ kind: 'base', cells: [[p, p + 1]], human, letters: [...count].map(([ch, n]) => ({ ch, n })).sort((a, b) => a.n - b.n),
      aligned, gaps, missing, info: infoOf([...count.values()], 4), maxInfo: 2, keep: (count.get(human) ?? 0) / aligned, share: (count.get(human) ?? 0) / (aligned + gaps + missing), weight: aligned / (aligned + gaps + missing), bySpecies });
  }
  return cols.sort((a, b) => a.cells[0][0] - b.cells[0][0]);
}
