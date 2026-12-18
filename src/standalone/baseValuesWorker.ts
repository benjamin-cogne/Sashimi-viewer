/** Reads the base-wise tracks' answers (phyloP, phastCons, CADD: some MB of JSON a tile) off the page's thread. */
import { parseBaseValues } from './baseValuesParse';

self.onmessage = (e: MessageEvent<{ id: number; buf: ArrayBuffer; tracks: string[]; start: number; n: number }>) => {
  const { id, buf, tracks, start, n } = e.data, r = parseBaseValues(buf, tracks, start, n);
  (self as unknown as Worker).postMessage({ id, ...r }, r.values ? r.values.map(v => v.buffer) : []);
};
