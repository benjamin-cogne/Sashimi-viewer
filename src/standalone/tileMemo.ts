/**
 * The tiles the tracks read from the web (ClinVar, common SNPs, cCREs, phyloP / phastCons, CADD, Multiz), kept for the
 * page: every viewer asks here before asking the network, so a track switched off and on, a second view of a region, a
 * tab returned to or a gene searched again in a view reads nothing it read already (the viewer's own tile caches go with
 * the viewer, and the services' answers carry no HTTP caching). A tile is kept by its exact request (build, track,
 * chromosome, stretch); a request on its way is shared by whoever asks meanwhile. Bounded by an estimate of the memory
 * the tiles hold: past MEMO_BYTES the least recently asked tiles are let go. A failed request is not kept.
 */
export const MEMO_BYTES = 96 * 2 ** 20;

interface Entry { p: Promise<unknown>; bytes: number; settled: boolean }
const tiles = new Map<string, Entry>();
let total = 0;

function evict(): void {
  // the Map's order is the order of last use: the oldest first (a tile still on its way is never let go)
  for (const [k, e] of tiles) {
    if (total <= MEMO_BYTES) break;
    if (!e.settled) continue;
    tiles.delete(k); total -= e.bytes;
  }
}

/**
 * The tile under `key`: kept, on its way, or read now by `load`. `bytes` estimates the memory of the answer (it is
 * called once, when the answer arrives). With a `signal`, the caller stops waiting when it aborts; the shared request
 * goes on for the others (and is kept).
 */
export function memoTile<T>(key: string, load: () => Promise<T>, bytes: (v: T) => number, signal?: AbortSignal): Promise<T> {
  let e = tiles.get(key);
  if (e) { tiles.delete(key); tiles.set(key, e); }   // most recently used: last
  else {
    const entry: Entry = { p: load(), bytes: 0, settled: false };
    e = entry;
    tiles.set(key, entry);
    entry.p.then(v => {
      entry.settled = true;
      if (tiles.get(key) !== entry) return;
      entry.bytes = Math.max(1, bytes(v as T)); total += entry.bytes; evict();
    }, () => { if (tiles.get(key) === entry) tiles.delete(key); });
  }
  const p = e.p as Promise<T>;
  if (!signal) return p;
  if (signal.aborted) return Promise.reject(signal.reason ?? new DOMException('aborted', 'AbortError'));
  return new Promise<T>((res, rej) => {
    const onAbort = () => rej(signal.reason ?? new DOMException('aborted', 'AbortError'));
    signal.addEventListener('abort', onAbort, { once: true });
    p.then(v => { signal.removeEventListener('abort', onAbort); res(v); }, err => { signal.removeEventListener('abort', onAbort); rej(err); });
  });
}

/** Rough sizes for `bytes`: typed arrays by their length, lists of records by a size an item. */
export const arrayBytes = (a: { byteLength: number }[]) => a.reduce((s, x) => s + x.byteLength, 0);
export const listBytes = (per: number) => (a: unknown[]) => 64 + a.length * per;

/** For the checks: what is kept now. */
export const memoStats = () => ({ tiles: tiles.size, bytes: total });
/** For the checks: everything let go. */
export const memoClear = () => { tiles.clear(); total = 0; };
