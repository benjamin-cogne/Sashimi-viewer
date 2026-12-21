/**
 * Population frequencies from the gnomAD browser's API (https://gnomad.broadinstitute.org/api, GraphQL, open to any
 * page: CORS *), for the VCF alleles whose file gives none: gnomAD v4.1 on GRCh38 (exomes and genomes, and their joint
 * counts), v2.1.1 on GRCh37 (the last release on that build).
 *
 * The API limits each address (10 to 30 requests a minute, as documented and observed), a query to a cost of 25 (25
 * variant lookups), and a region to about 10,000 variants. So the alleles are looked up by region: their positions grouped into stretches of at most
 * 15 kb (one per cluster of nearby alleles), a stretch with too many gnomAD variants split in two, the requests spaced
 * to stay under the limit. Only the stretches' coordinates leave the page, never the alleles or genotypes. Results
 * are cached for the page's life: an allele of a stretch already read and not in gnomAD is absent from it (null).
 */
import { alleleKey, type GnomadFreq } from '../components/sashimi/vcfModel';
import type { Assembly } from './ensembl';
import { GNOMAD_API as API } from './gnomad';

const SPAN = 15000, GAP = 5000, PER_MINUTE = 9;

const cache = new Map<string, GnomadFreq>();
const covered = new Map<string, { start: number; end: number }[]>();
const sent: number[] = [];

/** waits for a free slot under the API's rate limit */
async function slot(signal?: AbortSignal) {
  for (;;) {
    const now = Date.now();
    while (sent.length && now - sent[0] > 60000) sent.shift();
    if (sent.length < PER_MINUTE) { sent.push(now); return; }
    const wait = 60000 - (now - sent[0]) + 200;
    await new Promise<void>((res, rej) => {
      const t = setTimeout(res, wait);
      signal?.addEventListener('abort', () => { clearTimeout(t); rej(new DOMException('aborted', 'AbortError')); }, { once: true });
    });
  }
}

class TooMany extends Error {}

async function queryRegion(build: 'GRCh38' | 'GRCh37', chrom: string, start: number, end: number, signal?: AbortSignal): Promise<Map<string, GnomadFreq>> {
  const v4 = build === 'GRCh38';
  const counts = '{ ac an homozygote_count }';
  const query = `{ region(chrom: "${chrom}", start: ${start}, stop: ${end}, reference_genome: ${build}) { variants(dataset: ${v4 ? 'gnomad_r4' : 'gnomad_r2_1'}) { variant_id exome ${counts} genome ${counts}${v4 ? ` joint ${counts}` : ''} } } }`;
  await slot(signal);
  const res = await fetch(API, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ query }), signal });
  const body = await res.json().catch(() => null);
  const err = body?.errors?.[0]?.message as string | undefined;
  if (err && /too many variants/i.test(err)) throw new TooMany(err);
  if (res.status === 429 || (err && /rate|limit/i.test(err))) throw new Error('gnomAD API: too many requests from this address, try again in a minute');
  if (!res.ok || err || !body?.data?.region) throw new Error(`gnomAD API: ${err || `HTTP ${res.status}`}`);
  const out = new Map<string, GnomadFreq>();
  type C = { ac: number; an: number; homozygote_count: number } | null;
  for (const v of body.data.region.variants as { variant_id: string; exome: C; genome: C; joint?: C }[]) {
    const [c, p, r, a] = v.variant_id.split('-');
    const e = v.exome, g = v.genome;
    const j = v.joint ?? { ac: (e?.ac ?? 0) + (g?.ac ?? 0), an: (e?.an ?? 0) + (g?.an ?? 0), homozygote_count: (e?.homozygote_count ?? 0) + (g?.homozygote_count ?? 0) };
    if (!j.an) continue;
    out.set(alleleKey(c, Number(p), r, a), {
      af: j.ac / j.an, ac: j.ac, an: j.an, hom: j.homozygote_count,
      exomeAf: e?.an ? e.ac / e.an : null, genomeAf: g?.an ? g.ac / g.an : null, version: v4 ? 'v4.1' : 'v2.1.1',
    });
  }
  return out;
}

/** what the cache says of an allele: its frequency, null when its stretch was read without it, undefined when not read */
export function gnomadLookup(build: Assembly, chrom: string, pos: number, ref: string, alt: string): GnomadFreq | null | undefined {
  const key = alleleKey(chrom, pos, ref, alt);
  const f = cache.get(`${build}:${key}`);
  if (f) return f;
  const p = Number(key.split('-')[1]);
  return covered.get(`${build}:${key.split('-')[0]}`)?.some(r => r.start <= p && r.end >= p) ? null : undefined;
}

/**
 * The gnomAD frequencies of alleles (1-based VCF positions), read by region; each finished stretch reported as it
 * comes (the page draws the filter's result as it fills). A human build only.
 */
export async function gnomadFrequencies(build: Assembly, chrom: string, alleles: { pos: number; ref: string; alt: string }[],
  opts: { signal?: AbortSignal; onPartial?: (done: number, total: number, found: Map<string, GnomadFreq | null>) => void } = {}): Promise<Map<string, GnomadFreq | null>> {
  if (build !== 'GRCh38' && build !== 'GRCh37') throw new Error('gnomAD frequencies are for GRCh38 and GRCh37');
  const c = alleleKey(chrom, 1, 'A', 'C').split('-')[0];
  const cov = covered.get(`${build}:${c}`) ?? [];
  covered.set(`${build}:${c}`, cov);
  const todo = alleles.filter(a => gnomadLookup(build, chrom, a.pos, a.ref, a.alt) === undefined).map(a => Number(alleleKey(chrom, a.pos, a.ref, a.alt).split('-')[1])).sort((x, y) => x - y);
  // stretches around the alleles: nearby ones together, none longer than SPAN
  const stretches: { start: number; end: number }[] = [];
  for (const p of todo) {
    const last = stretches[stretches.length - 1];
    if (last && p - last.end <= GAP && p - last.start <= SPAN) last.end = Math.max(last.end, p + 1);
    else stretches.push({ start: Math.max(1, p - 1), end: p + 1 });
  }
  let done = 0;
  const read = async (s: { start: number; end: number }): Promise<void> => {
    try {
      const got = await queryRegion(build, c, s.start, s.end, opts.signal);
      for (const [k, f] of got) cache.set(`${build}:${k}`, f);
      cov.push(s);
    } catch (e) {
      if (!(e instanceof TooMany) || s.end - s.start < 200) throw e;
      const mid = Math.floor((s.start + s.end) / 2);
      await read({ start: s.start, end: mid });
      await read({ start: mid + 1, end: s.end });
    }
  };
  const found = () => {
    const out = new Map<string, GnomadFreq | null>();
    for (const a of alleles) { const f = gnomadLookup(build, chrom, a.pos, a.ref, a.alt); if (f !== undefined) out.set(alleleKey(chrom, a.pos, a.ref, a.alt), f); }
    return out;
  };
  for (const s of stretches) {
    await read(s);
    opts.onPartial?.(++done, stretches.length, found());
  }
  return found();
}

/** What an export carries of the cache over a window: the stretches read there and the frequencies of the alleles given. */
export function gnomadExport(build: Assembly, chrom: string, start: number, end: number, alleles: { pos: number; ref: string; alt: string }[]):
  { chrom: string; regions: [number, number][]; freqs: Record<string, GnomadFreq> } | null {
  const c = alleleKey(chrom, 1, 'A', 'C').split('-')[0];
  const regions = (covered.get(`${build}:${c}`) ?? []).filter(r => r.end >= start && r.start <= end).map(r => [r.start, r.end] as [number, number]);
  if (!regions.length) return null;
  const freqs: Record<string, GnomadFreq> = {};
  for (const a of alleles) { const f = gnomadLookup(build, chrom, a.pos, a.ref, a.alt); if (f) freqs[alleleKey(chrom, a.pos, a.ref, a.alt)] = f; }
  // an indel as the file writes it may stand elsewhere in its repeat than gnomAD's left-aligned one (the page asks for
  // it left-aligned, gnomadKeyOf): gnomAD's indels of the same length change up to 500 bp to its left go too
  const indels = new Map<number, number[]>();
  for (const a of alleles) {
    const [, p, r, x] = alleleKey(chrom, a.pos, a.ref, a.alt).split('-');
    if (r.length !== x.length && (r.length === 1 || x.length === 1)) { const d = x.length - r.length; indels.set(d, [...(indels.get(d) ?? []), Number(p)]); }
  }
  if (indels.size) for (const [k, f] of cache) {
    if (!k.startsWith(`${build}:${c}-`)) continue;
    const [, p, r, x] = k.slice(build.length + 1).split('-'), at = Number(p);
    if (indels.get(x.length - r.length)?.some(q => at <= q && at >= q - 500)) freqs[k.slice(build.length + 1)] = f;
  }
  return { chrom: c, regions, freqs };
}
/** frequencies embedded in an exported page: put back in the cache, so that the page needs no network for them */
export function seedGnomad(build: Assembly, e: { chrom: string; regions: [number, number][]; freqs: Record<string, GnomadFreq> }) {
  for (const [k, f] of Object.entries(e.freqs)) cache.set(`${build}:${k}`, f);
  const cov = covered.get(`${build}:${e.chrom}`) ?? [];
  for (const [start, end] of e.regions) cov.push({ start, end });
  covered.set(`${build}:${e.chrom}`, cov);
}
