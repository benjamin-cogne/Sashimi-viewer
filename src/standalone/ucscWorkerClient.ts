/**
 * The page's side of the UCSC worker (ucscWorker.ts): one worker for every heavy answer, started on first use; when it
 * cannot start (or is lost), the same work is done on the page.
 */
import UcscWorker from './ucscWorker?worker&inline';
import { parseBaseValues } from './baseValuesParse';
import { streamClinvar } from './trackStream';
import { TimeoutError } from './net';
import type { ClinvarVariant } from '../components/sashimi/clinvar';

let worker: Worker | null | undefined, seq = 0;
const replies = new Map<number, (r: any) => void>();

function call<R>(msg: object, transfer: Transferable[], lost: R): Promise<R> | null {
  if (worker === undefined) {
    try {
      worker = new UcscWorker();
      worker.onmessage = (e: MessageEvent<{ id: number }>) => { replies.get(e.data.id)?.(e.data); replies.delete(e.data.id); };
      // the worker lost: what waits on it fails (asked again by the track's retry), the next ones are read on the page
      worker.onerror = () => { for (const r of replies.values()) r(lost); replies.clear(); worker?.terminate(); worker = null; };
    } catch { worker = null; }
  }
  if (!worker) return null;
  const id = ++seq;
  return new Promise<R>(res => { replies.set(id, res); worker!.postMessage({ id, ...msg }, transfer); });
}

/** A base-wise tile's answer read into one array a track over [start, start + n) (parseBaseValues), in the worker. */
export function parsedBaseValues(buf: ArrayBuffer, tracks: string[], start: number, n: number): Promise<{ values: Float32Array[] | null; error: string | null }> {
  return call({ kind: 'base', buf, tracks, start, n }, [buf], { values: null, error: 'the reading worker failed' }) ?? Promise.resolve(parseBaseValues(buf, tracks, start, n));
}

/** The error of a ClinVar tile: `network` as the UCSC client's own errors (unreachable, 5xx, timeout). */
export class ClinvarTileError extends Error { constructor(msg: string, public network: boolean) { super(msg); } }

/**
 * The ClinVar variants (P, LP and VUS) of a `getData/track` request, fetched and read in the worker (streamClinvar):
 * the page never holds the answer, only the variants.
 */
export async function clinvarTile(url: string, track: string): Promise<ClinvarVariant[]> {
  const got = call<{ items: ClinvarVariant[] | null; error: string | null; network?: boolean; timeout?: boolean }>({ kind: 'clinvar', url, track }, [], { items: null, error: 'the reading worker failed', network: true });
  if (!got) return streamClinvar(url, track);
  const r = await got;
  if (r.items) return r.items;
  if (r.timeout) { const e = new TimeoutError('api.genome.ucsc.edu', 0); e.message = r.error ?? e.message; throw e; }
  throw new ClinvarTileError(r.error ?? 'ClinVar tile not read', r.network ?? true);
}
