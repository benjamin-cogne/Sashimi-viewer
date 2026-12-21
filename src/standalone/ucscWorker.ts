/**
 * Reads the heavy UCSC answers off the page's thread: the base-wise tracks' tiles (phyloP, phastCons, CADD: some MB of
 * JSON a tile, fetched on the page and handed over), and the ClinVar tiles (fetched here and read as they stream: up to
 * hundreds of MB of JSON a tile, only the variants kept sent back).
 */
import { parseBaseValues } from './baseValuesParse';
import { streamClinvar, TrackFetchError } from './trackStream';
import { isTimeout } from './net';

type Msg =
  | { id: number; kind?: 'base'; buf: ArrayBuffer; tracks: string[]; start: number; n: number }
  | { id: number; kind: 'clinvar'; url: string; track: string };

self.onmessage = (e: MessageEvent<Msg>) => {
  const m = e.data, post = (r: object, transfer: Transferable[] = []) => (self as unknown as Worker).postMessage({ id: m.id, ...r }, transfer);
  if (m.kind === 'clinvar') {
    streamClinvar(m.url, m.track).then(
      items => post({ items, error: null }),
      err => post({ items: null, error: String(err?.message || err), network: err instanceof TrackFetchError ? err.network : true, timeout: isTimeout(err) }));
    return;
  }
  const r = parseBaseValues(m.buf, m.tracks, m.start, m.n);
  post(r, r.values ? r.values.map(v => v.buffer) : []);
};
