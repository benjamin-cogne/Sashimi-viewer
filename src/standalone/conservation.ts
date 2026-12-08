/**
 * Base-wise conservation for the Conservation track: phyloP across 100 vertebrates (Pollard KS et al., Genome Res 2010;
 * UCSC's multiz 100-way alignment), from the UCSC Genome Browser's API: hg38 `phyloP100way`, hg19 `phyloP100wayAll`.
 * phyloP scores each base on its own: positive where it changed less than neutral evolution would (conserved, up to
 * about +7.5 on hg38), negative where it changed more (accelerated, down to −20); phastCons, its neighbour, gives
 * instead the probability that a base lies in a conserved element, smoothed over its neighbours, and would draw
 * neighbouring bases at much the same height. The API answers a base a value (a 100-kb window: about 1 s, 7 MB), so
 * windows are read in tiles of 10 kb, cached for the page's life, three requests at a time.
 */
import type { GenomeBuild } from './ensembl';

const API = 'https://api.genome.ucsc.edu/getData/track';
const TILE = 10_000, PARALLEL = 3;
export const CONSERVATION_TRACK: Record<GenomeBuild, string> = { GRCh38: 'phyloP100way', GRCh37: 'phyloP100wayAll' };

const tiles = new Map<string, Promise<Float32Array>>();
let inFlight = 0;
const waiting: (() => void)[] = [];
async function turn<T>(f: () => Promise<T>): Promise<T> {
  if (inFlight >= PARALLEL) await new Promise<void>(res => waiting.push(res));
  inFlight++;
  try { return await f(); } finally { inFlight--; waiting.shift()?.(); }
}

/** one tile's values, a base each (NaN where the alignment has none) */
function tile(build: GenomeBuild, chrom: string, t: number, signal?: AbortSignal): Promise<Float32Array> {
  const track = CONSERVATION_TRACK[build], key = `${build}|${chrom}|${t}`;
  let p = tiles.get(key);
  if (!p) {
    const ucscChrom = /^chr/i.test(chrom) ? chrom : `chr${chrom}`, start = t * TILE, end = start + TILE;
    p = turn(async () => {
      const r = await fetch(`${API}?genome=${build === 'GRCh38' ? 'hg38' : 'hg19'};track=${track};chrom=${ucscChrom};start=${start};end=${end}`, { signal });
      const body = await r.json().catch(() => null);
      if (!r.ok || !body) throw new Error(`UCSC conservation: ${body?.error ?? `HTTP ${r.status}`}`);
      const out = new Float32Array(TILE).fill(NaN);
      for (const x of (body[track] ?? []) as { start: number; end: number; value: number }[]) {
        for (let i = Math.max(start, x.start); i < Math.min(end, x.end); i++) out[i - start] = x.value;
      }
      return out;
    });
    tiles.set(key, p);
    p.catch(() => tiles.delete(key));
  }
  return p;
}

/** phyloP of every base of [start, end) (0-based half-open), NaN where there is none */
export async function conservation(build: GenomeBuild, chrom: string, start: number, end: number, signal?: AbortSignal): Promise<{ start: number; values: Float32Array; track: string }> {
  const values = new Float32Array(Math.max(0, end - start)).fill(NaN);
  const t0 = Math.floor(start / TILE), t1 = Math.floor((end - 1) / TILE);
  await Promise.all(Array.from({ length: t1 - t0 + 1 }, async (_, k) => {
    const t = t0 + k, got = await tile(build, chrom, t, signal), base = t * TILE;
    for (let i = Math.max(start, base); i < Math.min(end, base + TILE); i++) values[i - start] = got[i - base];
  }));
  return { start, values, track: CONSERVATION_TRACK[build] };
}
