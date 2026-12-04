/**
 * Requests to SpliceAI-lookup's public API (github.com/broadinstitute/SpliceAI-lookup): one server per model and
 * build, `/<model>/?hg=38&variant=chr8-140300616-T-G&distance=500&mask=0`. The servers answer any page (CORS) and are
 * meant for interactive use only: blocked past 150 computed variants in 7 minutes from an address (a week's block
 * after repeated excess). So nothing is asked but what a person clicks, one variant at a time, both models one after
 * the other, and every answer is kept for the page's life (and in sessions and exports, by the viewer).
 */
import { parseModel, type SplicePrediction } from '../components/sashimi/spliceLookup';
import type { GenomeBuild } from './ensembl';

const HOST = (model: 'spliceai' | 'pangolin', build: GenomeBuild) => `https://${model}-${build === 'GRCh38' ? '38' : '37'}-xwkwwwxdwq-uc.a.run.app/${model}/`;
const cache = new Map<string, Promise<SplicePrediction>>();
let queue: Promise<unknown> = Promise.resolve();

async function ask(model: 'spliceai' | 'pangolin', build: GenomeBuild, variant: string, distance: number, masked: boolean) {
  const url = `${HOST(model, build)}?hg=${build === 'GRCh38' ? '38' : '37'}&variant=${encodeURIComponent(variant)}&distance=${distance}&mask=${masked ? 1 : 0}`;
  let res: Response;
  try { res = await fetch(url); } catch (e: any) { return { error: `${model === 'spliceai' ? 'SpliceAI' : 'Pangolin'} server unreachable (${e?.message || e})` }; }
  const body = await res.json().catch(() => null);
  if (res.status === 429) return { error: 'rate limit of SpliceAI-lookup reached (it serves a few variants a minute per address): try again in a few minutes' };
  if (!res.ok && !body?.error) return { error: `HTTP ${res.status}` };
  return body;
}

/**
 * The SpliceAI and Pangolin predictions of a variant (1-based VCF position; the server trims shared bases). Kept by
 * variant, build, distance and masking; a failed request is not kept, so a later click asks again.
 */
export function splicePredictions(build: GenomeBuild, chrom: string, pos: number, ref: string, alt: string, distance = 500, masked = true): Promise<SplicePrediction> {
  const c = chrom.replace(/^chr/i, '');
  const variant = `${build === 'GRCh38' ? 'chr' : ''}${c === 'MT' ? 'M' : c}-${pos}-${ref.toUpperCase()}-${alt.toUpperCase()}`;
  const key = `${build}|${variant}|${distance}|${masked ? 1 : 0}`;
  let p = cache.get(key);
  if (!p) {
    // one variant at a time, whatever was clicked meanwhile
    p = (queue = queue.catch(() => {}).then(async () => {
      const sai = await ask('spliceai', build, variant, distance, masked);
      const pan = await ask('pangolin', build, variant, distance, masked);
      return { variant, build, distance, masked, spliceai: parseModel(sai, 'spliceai'), pangolin: parseModel(pan, 'pangolin') } as SplicePrediction;
    })) as Promise<SplicePrediction>;
    cache.set(key, p);
    // an answer that is only errors is not kept: asked again next time
    p.then(r => { if (r.spliceai.error && r.pangolin.error) cache.delete(key); }, () => cache.delete(key));
  }
  return p;
}
