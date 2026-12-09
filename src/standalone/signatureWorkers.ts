/**
 * The splicing signatures' counting spread over a pool of workers (the variant worker, variantWorker.ts, messages
 * `signature` and `warm`), kept for the life of the Splicing signature page:
 *
 * - one worker a core (the page only waits while they count); each sample has its own worker (round-robin), which opens its file (header, index) as soon as the page does — in the
 *   background, while the roles are set — and keeps it: a second scoring reads nothing but the reads;
 * - with fewer samples than workers, a sample's events are split between several workers, so that one sample alone is
 *   counted on several cores too;
 * - only the counts come back.
 *
 * The counting is the same function wherever it runs (countSampleEvents), so the counts are the same. Without workers
 * (none can be made, or one fails), the samples are counted on the page, a few at a time.
 */
import VariantWorker from './variantWorker?worker&inline';
import type { LocalDataSource } from './localSource';
import { countSampleEvents, emptyOutcome, type A5ssEvent, type CountOutcome, type EventCounts, type RmatsOptions } from './spliceSignature';

/** a sample to count: its options, and its events when only some of them are wanted (the others are known) */
export interface SampleTask { sampleId: number; opts: RmatsOptions; events?: A5ssEvent[] }
export type SampleCounts = { counts: Record<string, EventCounts>; outcome: CountOutcome; outcomes: Record<string, CountOutcome> };

/** the workers: one a core (the page waits while they count), at most 8 */
export const signatureParallelism = () => Math.max(1, Math.min(8, (typeof navigator !== 'undefined' && navigator.hardwareConcurrency) || 2));

type Slot = { w: Worker | null; sent: Set<number>; queue: Promise<unknown> };

export class SignaturePool {
  private slots: Slot[] = [];
  private req = 0;
  private dead = false;
  constructor(private readonly ds: LocalDataSource) {
    const width = signatureParallelism();
    for (let i = 0; i < width; i++) {
      let w: Worker | null = null;
      try { w = new VariantWorker(); } catch (e) { console.warn('[sashimi] splicing signature counted on the page (no worker):', e); }
      if (!w) break;
      this.slots.push({ w, sent: new Set(), queue: Promise.resolve() });
    }
  }
  get size() { return this.slots.length; }
  /** the worker a sample's `part` of `parts` goes to: a sample keeps its workers from one scoring to the next */
  private slotOf(sampleIndex: number, part: number, parts: number) { return this.slots[(sampleIndex * parts + part) % this.slots.length]; }
  /** the sample's file handed to the worker once, with the reference (a CRAM needs it) */
  private send(slot: Slot, sampleId: number): boolean {
    const s = this.ds.sampleFiles(sampleId);
    if (!s || !slot.w) return false;
    if (!slot.sent.size) slot.w.postMessage({ type: 'reference', reference: this.ds.reference });
    if (!slot.sent.has(sampleId)) { slot.w.postMessage({ type: 'sample', sample: { id: s.id, name: s.name, kind: s.kind, file: s.file, index: s.index } }); slot.sent.add(sampleId); }
    return true;
  }
  /** how many parts each sample's events are split in, for `n` samples */
  private parts(n: number) { return Math.max(1, Math.floor(this.slots.length / Math.max(1, n))); }
  /**
   * Opens the samples' files in their workers ahead of the counting (header, index), in the order they will be counted:
   * a query of one base on `chrom` (an event's chromosome) does it.
   */
  warm(sampleIds: number[], chrom: string) {
    if (this.dead || !this.slots.length) return;
    const parts = this.parts(sampleIds.length);
    sampleIds.forEach((id, i) => {
      for (let k = 0; k < parts; k++) {
        const slot = this.slotOf(i, k, parts);
        if (slot.sent.has(id) || !this.send(slot, id)) continue;
        slot.w!.postMessage({ type: 'warm', req: ++this.req, sampleId: id, chrom });
      }
    });
  }
  /** one part of a sample's events counted in a worker, after what that worker was given before */
  private run(slot: Slot, sampleId: number, events: A5ssEvent[], opts: RmatsOptions, signal: AbortSignal | undefined, onDone: (n: number) => void): Promise<SampleCounts> {
    const go = () => new Promise<SampleCounts>((resolve, reject) => {
      if (!this.send(slot, sampleId)) { reject(new Error('Sample not found')); return; }
      const w = slot.w!, id = ++this.req;
      const onAbort = () => w.postMessage({ type: 'cancel', req: id });
      signal?.addEventListener('abort', onAbort, { once: true });
      const done = (f: () => void) => { signal?.removeEventListener('abort', onAbort); w.removeEventListener('message', onMsg); w.removeEventListener('error', onErr); f(); };
      const onMsg = (e: MessageEvent<any>) => {
        const m = e.data;
        if (m.req !== id) return;
        if (m.type === 'progress') onDone(Math.round(m.fraction * events.length));
        else if (m.type === 'done') done(() => resolve(m.result));
        else if (m.type === 'error') done(() => reject(m.name === 'AbortError' ? new DOMException('cancelled', 'AbortError') : new Error(m.message)));
      };
      const onErr = (e: ErrorEvent) => { e.preventDefault(); done(() => reject(Object.assign(new Error(e.message || 'worker failed'), { workerFailed: true }))); };
      w.addEventListener('message', onMsg); w.addEventListener('error', onErr);
      w.postMessage({ type: 'signature', req: id, sampleId, events, opts });
    });
    const p = slot.queue.then(go, go);
    slot.queue = p.catch(() => undefined);
    return p;
  }

  /** the samples' counts of the events: in the workers, else on the page */
  async count(tasks: SampleTask[], events: A5ssEvent[], opt: { signal?: AbortSignal; onProgress?: (eventsDone: number, label: string) => void }): Promise<Map<number, SampleCounts>> {
    const out = new Map<number, SampleCounts>();
    const doneOf = new Map<string, number>();
    const progress = (key: string, n: number, label: string) => {
      doneOf.set(key, n);
      opt.onProgress?.([...doneOf.values()].reduce((t, x) => t + x, 0), label);
    };
    const name = (id: number) => this.ds.sampleFiles(id)?.name ?? `sample ${id}`;
    const onPage = (t: SampleTask, evs: A5ssEvent[], key: string) => countSampleEvents((chrom, start, end) => this.ds.getAlignmentRecords(t.sampleId, chrom, start, end, { signal: opt.signal }), evs, t.opts,
      (n, gene) => progress(key, n, `${name(t.sampleId)} · ${gene}`),
      (chrom, start, end, each) => this.ds.visitBamRecords(t.sampleId, chrom, start, end, each, { signal: opt.signal }));
    if (this.dead || !this.slots.length) {
      // on the page: three samples at a time
      const queue = [...tasks];
      await Promise.all(Array.from({ length: Math.min(3, tasks.length) }, async () => {
        for (let t = queue.shift(); t; t = queue.shift()) out.set(t.sampleId, await onPage(t, t.events ?? events, String(t.sampleId)));
      }));
      return out;
    }
    const parts = this.parts(tasks.length);
    await Promise.all(tasks.map(async (t, i) => {
      const evs = t.events ?? events, size = Math.ceil(evs.length / parts);
      const groups = Array.from({ length: parts }, (_, k) => evs.slice(k * size, (k + 1) * size)).filter(g => g.length);
      const got = await Promise.all(groups.map(async (g, k) => {
        const key = `${t.sampleId}:${k}`, slot = this.slotOf(i, k, groups.length);
        try { return await this.run(slot, t.sampleId, g, t.opts, opt.signal, n => progress(key, n, name(t.sampleId))); }
        catch (e: any) {
          if (!e?.workerFailed) throw e;
          // a worker that fails: its part counted on the page, the worker dropped
          console.warn('[sashimi] signature worker failed, counting on the page:', e.message);
          slot.w?.terminate(); slot.w = null; this.slots = this.slots.filter(s => s.w);
          if (!this.slots.length) this.dead = true;
          return onPage(t, g, key);
        }
      }));
      // the parts put back together: the counts of each part's events, the read outcomes summed
      const merged: SampleCounts = { counts: {}, outcome: emptyOutcome(), outcomes: {} };
      for (const r of got) {
        Object.assign(merged.counts, r.counts); Object.assign(merged.outcomes, r.outcomes);
        for (const k of Object.keys(merged.outcome) as (keyof CountOutcome)[]) merged.outcome[k] += r.outcome[k];
      }
      out.set(t.sampleId, merged);
    }));
    return out;
  }
  dispose() { this.dead = true; for (const s of this.slots) s.w?.terminate(); this.slots = []; }
}
