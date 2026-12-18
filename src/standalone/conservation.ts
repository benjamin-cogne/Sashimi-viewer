/**
 * Base-wise conservation for the Conservation track: phyloP across 100 vertebrates (Pollard KS et al., Genome Res 2010;
 * UCSC's multiz 100-way alignment), from the UCSC Genome Browser's API: hg38 `phyloP100way`, hg19 `phyloP100wayAll`.
 * phyloP scores each base on its own: positive where it changed less than neutral evolution would (conserved, up to
 * about +7.5 on hg38), negative where it changed more (accelerated, down to −20); phastCons, its neighbour, gives
 * instead the probability that a base lies in a conserved element, smoothed over its neighbours, and would draw
 * neighbouring bases at much the same height. The API answers a base a value (a 100-kb window: about 1 s, 7 MB), so
 * windows are read in tiles of 10 kb, three requests at a time; the viewer keeps them (its tile cache follows the view).
 */
import type { GenomeBuild } from './ensembl';

const API = 'https://api.genome.ucsc.edu/getData/track';
const TILE = 10_000, PARALLEL = 3;
export const CONSERVATION_TRACK: Record<GenomeBuild, string> = { GRCh38: 'phyloP100way', GRCh37: 'phyloP100wayAll' };
/**
 * phastCons over the same 100 vertebrates (Siepel A et al., Genome Res 2005): the probability (0–1) that a base lies in
 * a conserved element, smoothed over its neighbours, where phyloP scores each base on its own.
 */
export const PHASTCONS_TRACK: Record<GenomeBuild, string> = { GRCh38: 'phastCons100way', GRCh37: 'phastCons100way' };
export type ConservationScore = 'phylop' | 'phastcons';

/** a queue a set of tracks (phyloP, phastCons, CADD's four): a heavy CADD tile never holds a light phyloP tile back */
const queues = new Map<string, { inFlight: number; waiting: (() => void)[] }>();
async function turn<T>(key: string, f: () => Promise<T>): Promise<T> {
  let q = queues.get(key); if (!q) queues.set(key, q = { inFlight: 0, waiting: [] });
  if (q.inFlight >= PARALLEL) await new Promise<void>(res => q!.waiting.push(res));
  q.inFlight++;
  try { return await f(); } finally { q.inFlight--; q.waiting.shift()?.(); }
}

/** one tile's values of each track (asked in one request), a base each (NaN where the track has none) */
function tile(build: GenomeBuild, tracks: string[], chrom: string, t: number, signal?: AbortSignal): Promise<Float32Array[]> {
  const ucscChrom = /^chr/i.test(chrom) ? chrom : `chr${chrom}`, start = t * TILE, end = start + TILE;
  return turn(tracks.join(), async () => {
    const r = await fetch(`${API}?genome=${build === 'GRCh38' ? 'hg38' : 'hg19'};track=${tracks.join(',')};chrom=${ucscChrom};start=${start};end=${end}`, { signal });
    const body = await r.json().catch(() => null);
    if (!r.ok || !body) throw new Error(`UCSC ${tracks[0]}: ${body?.error ?? `HTTP ${r.status}`}`);
    return tracks.map(track => {
      const out = new Float32Array(TILE).fill(NaN);
      for (const x of (body[track] ?? []) as { start: number; end: number; value: number }[]) {
        for (let i = Math.max(start, x.start); i < Math.min(end, x.end); i++) out[i - start] = x.value;
      }
      return out;
    });
  });
}

/**
 * Base-wise values of UCSC bigWig tracks over [start, end) (0-based half-open), one array a track (NaN: none), read in
 * 10-kb tiles (every track of a tile in one request), three requests at a time.
 */
export async function baseValues(build: GenomeBuild, tracks: string[], chrom: string, start: number, end: number, signal?: AbortSignal): Promise<Float32Array[]> {
  const out = tracks.map(() => new Float32Array(Math.max(0, end - start)).fill(NaN));
  const t0 = Math.floor(start / TILE), t1 = Math.floor((end - 1) / TILE);
  await Promise.all(Array.from({ length: t1 - t0 + 1 }, async (_, k) => {
    const t = t0 + k, got = await tile(build, tracks, chrom, t, signal), base = t * TILE;
    got.forEach((g, j) => { for (let i = Math.max(start, base); i < Math.min(end, base + TILE); i++) out[j][i - start] = g[i - base]; });
  }));
  return out;
}

/** phyloP of every base of [start, end) (0-based half-open), NaN where there is none */
export async function conservation(build: GenomeBuild, chrom: string, start: number, end: number, signal?: AbortSignal, score: ConservationScore = 'phylop'): Promise<{ start: number; values: Float32Array; track: string }> {
  const track = score === 'phastcons' ? PHASTCONS_TRACK[build] : CONSERVATION_TRACK[build];
  const [values] = await baseValues(build, [track], chrom, start, end, signal);
  return { start, values, track };
}
