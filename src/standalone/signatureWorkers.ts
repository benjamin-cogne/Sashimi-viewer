/**
 * The splicing signatures' counting spread over workers: each sample's events counted in a worker of its own (the
 * variant worker, variantWorker.ts, message `signature`), up to one worker a spare core, so that the BGZF inflating and
 * record decoding of several samples run at the same time and off the page's thread; only the counts come back. The
 * counting is the same function wherever it runs (countSampleEvents). The workers are made for the run and closed after
 * it. Without workers (none can be made, or one fails), the samples are counted on the page, a few at a time.
 */
import VariantWorker from './variantWorker?worker&inline';
import type { LocalDataSource } from './localSource';
import { countSampleEvents, type A5ssEvent, type CountOutcome, type EventCounts, type RmatsOptions } from './spliceSignature';

export interface SampleTask { sampleId: number; opts: RmatsOptions }
export type SampleCounts = { counts: Record<string, EventCounts>; outcome: CountOutcome };

/** how many samples are counted at once: one worker a core but one (the page's), at most 6 */
export const signatureParallelism = (samples: number) =>
  Math.max(1, Math.min(samples, 6, ((typeof navigator !== 'undefined' && navigator.hardwareConcurrency) || 2) - 1));

export async function countSignatureSamples(ds: LocalDataSource, tasks: SampleTask[], events: A5ssEvent[],
  opt: { signal?: AbortSignal; onProgress?: (eventsDone: number, label: string) => void }): Promise<Map<number, SampleCounts>> {
  const out = new Map<number, SampleCounts>();
  const queue = [...tasks];
  const width = signatureParallelism(tasks.length);
  const doneBy = new Map<number, number>();
  const progress = (sampleId: number, n: number, label: string) => {
    doneBy.set(sampleId, n);
    opt.onProgress?.([...doneBy.values()].reduce((t, x) => t + x, 0), label);
  };
  const name = (id: number) => ds.sampleFiles(id)?.name ?? `sample ${id}`;
  const onPage = (t: SampleTask) => countSampleEvents((chrom, start, end) => ds.getAlignmentRecords(t.sampleId, chrom, start, end, { signal: opt.signal }), events, t.opts,
    (n, gene) => progress(t.sampleId, n, `${name(t.sampleId)} · ${gene}`));

  // the workers: each takes the next sample when it is done with one
  const workers: Worker[] = [];
  try { for (let i = 0; i < width; i++) workers.push(new VariantWorker()); }
  catch (e) { console.warn('[sashimi] splicing signature counted on the page (no worker):', e); }
  const reference = ds.reference;
  let req = 0;
  const inWorker = (w: Worker, sent: Set<number>, t: SampleTask) => new Promise<SampleCounts>((resolve, reject) => {
    const s = ds.sampleFiles(t.sampleId);
    if (!s) { reject(new Error('Sample not found')); return; }
    if (!sent.size) w.postMessage({ type: 'reference', reference });
    if (!sent.has(t.sampleId)) { w.postMessage({ type: 'sample', sample: { id: s.id, name: s.name, kind: s.kind, file: s.file, index: s.index } }); sent.add(t.sampleId); }
    const id = ++req;
    const onAbort = () => w.postMessage({ type: 'cancel', req: id });
    opt.signal?.addEventListener('abort', onAbort, { once: true });
    w.onmessage = (e: MessageEvent<any>) => {
      const m = e.data;
      if (m.req !== id) return;
      if (m.type === 'progress') progress(t.sampleId, Math.round(m.fraction * events.length), `${s.name}`);
      else { opt.signal?.removeEventListener('abort', onAbort); if (m.type === 'done') resolve(m.result); else reject(m.name === 'AbortError' ? new DOMException('cancelled', 'AbortError') : new Error(m.message)); }
    };
    w.onerror = (e: ErrorEvent) => { e.preventDefault(); reject(Object.assign(new Error(e.message || 'worker failed'), { workerFailed: true })); };
    w.postMessage({ type: 'signature', req: id, sampleId: t.sampleId, events, opts: t.opts });
  });
  const lane = async (w: Worker | null) => {
    const sent = new Set<number>();
    for (let t = queue.shift(); t; t = queue.shift()) {
      if (opt.signal?.aborted) throw new DOMException('cancelled', 'AbortError');
      let r: SampleCounts;
      if (w) {
        try { r = await inWorker(w, sent, t); }
        catch (e: any) {
          if (!e?.workerFailed) throw e;
          // a worker that fails: this sample and the next ones of the lane on the page
          console.warn('[sashimi] signature worker failed, counting on the page:', e.message);
          w.terminate(); w = null; r = await onPage(t);
        }
      } else r = await onPage(t);
      out.set(t.sampleId, r);
    }
  };
  try {
    await Promise.all(workers.length ? workers.map(w => lane(w)) : Array.from({ length: Math.min(3, tasks.length) }, () => lane(null)));
  } finally { for (const w of workers) w.terminate(); }
  return out;
}
