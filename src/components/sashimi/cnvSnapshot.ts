/**
 * The CNVs page's data in an exported page: its state (the patients' files and calls, classes, notes, sexes, groups,
 * the annotations read) as JSON, and each patient's probes or bins as columns, close to Parquet's layout so that they
 * pack small:
 *  - per chromosome, the starts delta-coded (Int32), the lengths (end − start, Uint32), the log ratios (Float32) and the
 *    z-scores when given (Float32), each array's bytes split into 4 planes (Parquet's BYTE_STREAM_SPLIT: the slowly
 *    varying high bytes together), the probe names as one UTF-8 text, a line each;
 *  - the whole deflated (gzip), as base64 in the page.
 * A Map in the state (DGV and dosage by gene, WisecondorX segments) is written as {"__map": entries} and read back.
 * Format: "SVCGH1", the JSON's length (uint32 LE), the JSON, then the columns, at the offsets the JSON gives.
 */
import { gzipSync } from 'fflate';
import { gunzip } from './cnvFormats';
import type { CghProbes, CghProbeChrom } from './cnvProbes';

const MAGIC = 'SVCGH1';

/** a patient's probes as the snapshot lists them: what CghProbes holds besides its columns, and where each column is */
interface ProbeMeta {
  key: string; name?: string;
  head: Omit<CghProbes, 'byChrom'>;
  chroms: { chrom: string; n: number; z: boolean; names: number; at: number }[];
}
export interface CghSnapshotData<S> { state: S; probes: { key: string; name?: string; probes: CghProbes }[] }

const replacer = (_k: string, v: unknown) => (v instanceof Map ? { __map: [...v.entries()] } : v instanceof Set ? { __set: [...v] } : v);
const reviver = (_k: string, v: any) => (v && typeof v === 'object' && !Array.isArray(v) ? (Array.isArray(v.__map) ? new Map(v.__map) : Array.isArray(v.__set) ? new Set(v.__set) : v) : v);

/** 4-byte values as 4 byte planes (byte 0 of every value, then byte 1…), and back */
function split4(src: Uint8Array): Uint8Array {
  const n = src.length / 4, out = new Uint8Array(src.length);
  for (let i = 0; i < n; i++) { const j = i * 4; out[i] = src[j]; out[n + i] = src[j + 1]; out[2 * n + i] = src[j + 2]; out[3 * n + i] = src[j + 3]; }
  return out;
}
function join4(src: Uint8Array): Uint8Array {
  const n = src.length / 4, out = new Uint8Array(src.length);
  for (let i = 0; i < n; i++) { const j = i * 4; out[j] = src[i]; out[j + 1] = src[n + i]; out[j + 2] = src[2 * n + i]; out[j + 3] = src[3 * n + i]; }
  return out;
}
const bytesOf = (a: Int32Array | Uint32Array | Float32Array) => new Uint8Array(a.buffer, a.byteOffset, a.byteLength);

/** The store's state and probes, packed (gzip). */
export function packCgh<S>(d: CghSnapshotData<S>): Uint8Array {
  const parts: Uint8Array[] = [];
  let at = 0;
  const push = (b: Uint8Array) => { parts.push(b); const o = at; at += b.length; return o; };
  const metas: ProbeMeta[] = d.probes.map(({ key, name, probes }) => {
    const { byChrom, ...head } = probes;
    const chroms = [...byChrom].map(([chrom, c]) => {
      const n = c.start.length, delta = new Int32Array(n), len = new Uint32Array(n);
      for (let i = 0; i < n; i++) { delta[i] = c.start[i] - (i ? c.start[i - 1] : 0); len[i] = c.end[i] - c.start[i]; }
      const o = push(split4(bytesOf(delta)));
      push(split4(bytesOf(len)));
      push(split4(bytesOf(c.lr)));
      const z = !!c.z;
      if (c.z) push(split4(bytesOf(c.z)));
      const names = new TextEncoder().encode(c.name.join('\n'));
      push(names);
      return { chrom, n, z, names: names.length, at: o };
    });
    return { key, ...(name ? { name } : {}), head, chroms };
  });
  const json = new TextEncoder().encode(JSON.stringify({ state: d.state, probes: metas }, replacer));
  const head = new Uint8Array(MAGIC.length + 4);
  head.set(new TextEncoder().encode(MAGIC));
  new DataView(head.buffer).setUint32(MAGIC.length, json.length, true);
  const all = new Uint8Array(head.length + json.length + at);
  all.set(head); all.set(json, head.length);
  let o = head.length + json.length;
  for (const p of parts) { all.set(p, o); o += p.length; }
  return gzipSync(all, { level: 6 });
}

/** The state and probes of a packed snapshot (packCgh). */
export function unpackCgh<S>(gz: Uint8Array): CghSnapshotData<S> {
  const all = gunzip(gz);
  if (new TextDecoder().decode(all.subarray(0, MAGIC.length)) !== MAGIC) throw new Error('not a CNVs snapshot');
  const jl = new DataView(all.buffer, all.byteOffset).getUint32(MAGIC.length, true), base = MAGIC.length + 4;
  const { state, probes } = JSON.parse(new TextDecoder().decode(all.subarray(base, base + jl)), reviver) as { state: S; probes: ProbeMeta[] };
  const data = base + jl;
  const take = (o: number, len: number) => all.slice(data + o, data + o + len);
  return {
    state,
    probes: probes.map(m => {
      const byChrom = new Map<string, CghProbeChrom>();
      for (const c of m.chroms) {
        const b4 = c.n * 4;
        let o = c.at;
        const delta = new Int32Array(join4(take(o, b4)).buffer); o += b4;
        const len = new Uint32Array(join4(take(o, b4)).buffer); o += b4;
        const lr = new Float32Array(join4(take(o, b4)).buffer); o += b4;
        let z: Float32Array | undefined;
        if (c.z) { z = new Float32Array(join4(take(o, b4)).buffer); o += b4; }
        const name = c.names ? new TextDecoder().decode(take(o, c.names)).split('\n') : Array.from({ length: c.n }, () => '');
        const start = new Uint32Array(c.n), end = new Uint32Array(c.n);
        let s = 0;
        for (let i = 0; i < c.n; i++) { s += delta[i]; start[i] = s; end[i] = s + len[i]; }
        byChrom.set(c.chrom, { start, end, lr, name, ...(z ? { z } : {}) });
      }
      return { key: m.key, ...(m.name ? { name: m.name } : {}), probes: { ...m.head, byChrom } };
    }),
  };
}
