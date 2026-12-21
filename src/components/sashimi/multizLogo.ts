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
  /**
   * the residue (or base) most of the other vertebrates carry, when it is not the human one: more than half of the
   * others aligned (MAJOR_MIN of them at least), a strict majority, not merely the commonest: a residue of the human
   * lineage, absent from most vertebrates
   */
  major?: { ch: string; n: number; of: number; human: number };
  bySpecies: Record<string, SpeciesCell>;
}

const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };

/** the other vertebrates aligned at a column for a majority to be told */
export const MAJOR_MIN = 10;
/** the residue more than half of the other vertebrates aligned carry where it is not the human one (human left out of the counts) */
function majorOf(count: Map<string, number>, human: string): LogoColumn['major'] {
  const others = new Map(count);
  others.set(human, (others.get(human) ?? 1) - 1);
  const of = [...others.values()].reduce((a, b) => a + b, 0);
  if (of < MAJOR_MIN) return undefined;
  const [ch, n] = [...others].sort((a, b) => b[1] - a[1])[0];
  const h = others.get(human) ?? 0;
  return ch !== human && n * 2 > of ? { ch, n, of, human: h } : undefined;
}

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
 * The CDS stretches [start, end) outside [start, end) that codons overlapping it need: the bases of a codon split by an
 * intron that lie across it (in the next exon), so that a codon at an exon's end is read whole.
 */
export function splitCodonNeeds(tx: TxModel | null, start: number, end: number): [number, number][] {
  const cds = tx ? cdsBases(tx) : [], out: number[] = [];
  for (let i = 0; i + 2 < cds.length; i += 3) {
    const ps = [cds[i], cds[i + 1], cds[i + 2]];
    if (!ps.some(p => p >= start && p < end)) continue;
    for (const p of ps) if (p < start || p >= end) out.push(p);
  }
  const ranges: [number, number][] = [];
  for (const p of out.sort((a, b) => a - b)) { const last = ranges[ranges.length - 1]; if (last && p <= last[1]) last[1] = Math.max(last[1], p + 1); else ranges.push([p, p + 1]); }
  return ranges;
}

/**
 * The logo's columns over [from, to) (within the first window read): codons where the transcript codes (each codon with
 * a base in [from, to), its three bases read from the windows: a codon split by an intron takes its other bases from
 * the window read across it), bases elsewhere; in genomic order.
 */
/**
 * `own`: a codon only where its first base (the lowest position) lies in [from, to), so that tiles side by side share
 * none; `codonsOnly`: no column outside the coding sequence (the track draws none there).
 */
export function logoColumns(wins: MultizLike | MultizLike[], tx: TxModel | null, from: number, to: number, opts: { own?: boolean; codonsOnly?: boolean } = {}): LogoColumn[] {
  const list = Array.isArray(wins) ? wins : [wins];
  // the stretch asked for, within the windows given (tiles side by side, and the pieces across introns of split codons)
  const lo = Math.max(from, Math.min(...list.map(w => w.start))), hi = Math.min(to, Math.max(...list.map(w => w.end)));
  // every species of the windows, the first window's order first
  const species = [...new Set(list.flatMap(w => w.species))];
  const inWin = (p: number) => list.find(w => p >= w.start && p < w.end);
  /** a species' base at p (`human`: the human one), from the window holding p; a space when not aligned, undefined when not read */
  const at = (sp: string, p: number) => { const w = inWin(p); if (!w) return undefined; const row = sp === 'human' ? w.human : w.rows[sp]; return row ? row[p - w.start] : ' '; };
  const inCodon = new Set<number>(), cols: LogoColumn[] = [];
  const cds = tx ? cdsBases(tx) : [];
  if (cds.length) {
    const table = tx!.translTable ?? 1;
    for (let i = 0; i + 2 < cds.length; i += 3) {
      const ps = [cds[i], cds[i + 1], cds[i + 2]];
      if ((opts.own ? !(Math.min(...ps) >= lo && Math.min(...ps) < hi) : !ps.some(p => p >= lo && p < hi)) || ps.some(p => !inWin(p))) continue;
      ps.forEach(p => inCodon.add(p));
      const read = (sp: string): string | null | 'gap' => {
        const b = ps.map(p => at(sp, p));
        if (b.some(x => x === ' ' || x === undefined)) return null;
        if (b.some(x => x === '-')) return 'gap';
        return (tx!.strand < 0 ? b.map(x => COMP[x as string] ?? 'N') : b).join('');
      };
      const hc = read('human')!;
      const human = typeof hc === 'string' ? translateCodon(hc, table) : 'X';
      const bySpecies: Record<string, SpeciesCell> = {}, count = new Map<string, number>();
      let gaps = 0, missing = 0;
      for (const sp of species) {
        const c = read(sp);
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
        aligned, gaps, missing, info: infoOf([...count.values()], 20), maxInfo: Math.log2(20), keep: (count.get(human) ?? 0) / aligned, share: (count.get(human) ?? 0) / (aligned + gaps + missing), weight: aligned / (aligned + gaps + missing), major: majorOf(count, human), bySpecies });
    }
  }
  for (let p = opts.codonsOnly ? hi : lo; p < hi; p++) {
    if (inCodon.has(p)) continue;
    const human = at('human', p) ?? 'N', bySpecies: Record<string, SpeciesCell> = {}, count = new Map<string, number>();
    let gaps = 0, missing = 0;
    for (const sp of species) {
      const b = at(sp, p);
      if (b === ' ' || b === undefined) { bySpecies[sp] = null; missing++; continue; }
      if (b === '-') { bySpecies[sp] = 'gap'; gaps++; continue; }
      bySpecies[sp] = { ch: b };
      count.set(b, (count.get(b) ?? 0) + 1);
    }
    count.set(human, (count.get(human) ?? 0) + 1);
    const aligned = [...count.values()].reduce((a, b) => a + b, 0);
    cols.push({ kind: 'base', cells: [[p, p + 1]], human, letters: [...count].map(([ch, n]) => ({ ch, n })).sort((a, b) => a.n - b.n),
      aligned, gaps, missing, info: infoOf([...count.values()], 4), maxInfo: 2, keep: (count.get(human) ?? 0) / aligned, share: (count.get(human) ?? 0) / (aligned + gaps + missing), weight: aligned / (aligned + gaps + missing), major: majorOf(count, human), bySpecies });
  }
  return cols.sort((a, b) => a.cells[0][0] - b.cells[0][0]);
}

/**
 * BLOSUM62 (Henikoff S & Henikoff JG, PNAS 1992), the amino-acid substitution scores: positive where a substitution is
 * common among related proteins (a conservative one), negative where it is rare.
 */
const BLOSUM_ORDER = 'ARNDCQEGHILKMFPSTWYV';
const BLOSUM62 = [
  [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
  [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
  [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
  [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
  [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
  [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
  [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
  [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
  [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
  [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
  [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
  [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
  [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
  [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
  [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
  [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
  [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
  [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
  [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
  [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
];
export const blosum62 = (a: string, b: string): number | null => {
  const i = BLOSUM_ORDER.indexOf(a), j = BLOSUM_ORDER.indexOf(b);
  return i < 0 || j < 0 ? null : BLOSUM62[i][j];
};
/**
 * How similar a species' residue is to the human one, 0–1: 1 when identical; a conservative substitution its BLOSUM62
 * score over the human residue's own (Leu→Ile 2/4 = 0.5, Gln→Glu 2/5 = 0.4); 0 when the score is 0 or below. Bases
 * and stops: 1 when identical, else 0.
 */
export function similarity(human: string, other: string, kind: 'codon' | 'base'): number {
  if (other === human) return 1;
  if (kind === 'base') return 0;
  const s = blosum62(human, other), self = blosum62(human, human);
  return s == null || self == null || s <= 0 ? 0 : s / self;
}

/** one clade at one column: its species keeping the human residue, aligned, with a deletion; the commonest other residue and its similarity to the human one */
export interface CladeCell { kept: number; aligned: number; gaps: number; other: string | null; sim: number }
/** the clades (their species) at a column */
export function cladeCells(c: LogoColumn, clades: { species: string[] }[]): CladeCell[] {
  return clades.map(({ species }) => {
    let kept = 0, aligned = 0, gaps = 0; const count = new Map<string, number>();
    for (const sp of species) {
      const cell = c.bySpecies[sp]; if (!cell) continue;
      aligned++; if (cell === 'gap') { gaps++; continue; }
      if (cell.ch === c.human) kept++; else count.set(cell.ch, (count.get(cell.ch) ?? 0) + 1);
    }
    const other = [...count].sort((a, b) => b[1] - a[1])[0]?.[0] ?? null;
    return { kept, aligned, gaps, other, sim: other ? similarity(c.human, other, c.kind) : 0 };
  });
}
/**
 * How far down the tree the human residue (or base) is kept: the number of clades, from the closest, keeping it in most
 * of their species aligned; a clade with nothing aligned there is passed over (it neither keeps nor breaks). 0: not
 * even the primates keep it.
 */
export function keptDepth(cells: CladeCell[]): number {
  let depth = 0;
  for (let i = 0; i < cells.length; i++) { const x = cells[i]; if (!x.aligned) continue; if (x.kept * 2 <= x.aligned) break; depth = i + 1; }
  return depth;
}

/**
 * A codon's own score in the region row: the share of the aligned vertebrates keeping the human residue (`keep`) times
 * the share of those read there that are not a deletion (aligned / (aligned + deletions)): Capra & Singh's gap penalty,
 * so that a codon deleted in many species is not scored as conserved. Species not aligned there are left out.
 */
export function regionOwn(c: LogoColumn): number {
  const read = c.aligned + c.gaps;
  return read ? c.keep * (c.aligned / read) : 0;
}

/**
 * A codon's conservation with its neighbourhood's, after Capra JA & Singh M (Bioinformatics 2007;23:1875-82: a residue's
 * score mixed with its window's, 3 residues a side, λ = 0.5): (1 − λ)·own + λ·mean of the codons within k on each side
 * that are read and aligned. own (regionOwn): the share of the aligned vertebrates keeping the human residue, with the
 * gap penalty, not their Jensen-Shannon divergence. A residue in the middle of a stretch conserved all along scores
 * higher than the same residue alone. Codons only, found by their number (across introns); a codon without neighbours
 * keeps its own score.
 */
export function regionScores(cols: LogoColumn[], k = 3, lambda = 0.5): Map<LogoColumn, number> {
  const byCodon = new Map<number, LogoColumn>(), out = new Map<LogoColumn, number>();
  for (const c of cols) if (c.kind === 'codon' && c.codon != null && c.aligned) byCodon.set(c.codon, c);
  for (const c of byCodon.values()) {
    let sum = 0, n = 0;
    for (let d = -k; d <= k; d++) { const o = d ? byCodon.get(c.codon! + d) : undefined; if (o) { sum += regionOwn(o); n++; } }
    const own = regionOwn(c);
    out.set(c, n ? (1 - lambda) * own + lambda * (sum / n) : own);
  }
  return out;
}
