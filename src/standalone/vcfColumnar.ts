/**
 * Compact storage of VCF records for exported pages, built as the reads' columnar streams are (columnar.ts):
 *  1. columns: each field is one column across the records of a block (positions as deltas, IDs rs numbers as
 *     integers, QUAL as hundredths); each INFO key and each FORMAT key is a column of its own (their values over the
 *     records, and the samples, that carry it), the keys' order per record kept as a pattern from a dictionary; an
 *     annotation of `|`-separated records (VEP CSQ, SnpEff ANN) is nested: a column per sub-field, as Parquet does;
 *  2. a string column is written whole as integers when all its values are, through a dictionary when its values
 *     repeat, else as its lengths then its bytes;
 *  3. blocks of VCF_RECORDS_PER_BLOCK records, each deflated on its own, listed at the front with their chromosome
 *     and span: a reader inflates only the blocks of the window it draws.
 * The text of each data line comes back exactly as written (the export writes them with formatVcfRecord).
 * The layout is listed in docs/embedded-format.md.
 */
import { Reader, Writer, deflate, inflate } from './columnar';

export const VCF_COLUMNAR_VERSION = 1;
export const VCF_RECORDS_PER_BLOCK = 2000;

const INT = /^(0|-?[1-9]\d{0,14})$/;

function writeStrings(w: Writer, vals: string[]) {
  w.u(vals.length);
  if (!vals.length) return;
  if (vals.every(v => INT.test(v))) { w.u(2); for (const v of vals) w.s(Number(v)); return; }
  const dict = new Map<string, number>();
  for (const v of vals) if (!dict.has(v)) { dict.set(v, dict.size); if (dict.size * 2 > vals.length) break; }
  if (dict.size * 2 <= vals.length) {
    w.u(1); w.u(dict.size);
    for (const k of dict.keys()) w.str(k);
    for (const v of vals) w.u(dict.get(v)!);
    return;
  }
  w.u(0);
  const bytes = vals.map(v => new TextEncoder().encode(v));
  for (const b of bytes) w.u(b.length);
  for (const b of bytes) w.bytes(b);
}
/**
 * An INFO column whose values are lists of `|`-separated records (VEP CSQ, SnpEff ANN, gnomAD vep): nested, as Parquet
 * stores lists: the entries per value, the fields per entry, then one column per field position.
 */
function writeInfoColumn(w: Writer, vals: string[]) {
  if (!vals.some(v => v.includes('|'))) { w.u(0); writeStrings(w, vals); return; }
  w.u(1);
  const entries = vals.map(v => v.split(','));
  writeStrings(w, entries.map(e => String(e.length)));
  const fields = entries.flat().map(e => e.split('|'));
  writeStrings(w, fields.map(f => String(f.length)));
  let width = 0; for (const f of fields) if (f.length > width) width = f.length;
  for (let j = 0; j < width; j++) writeStrings(w, fields.filter(f => f.length > j).map(f => f[j]));
}
function readInfoColumn(r: Reader): string[] {
  const mode = r.u();
  if (mode === 0) return readStrings(r);
  if (mode !== 1) throw new Error(`unknown INFO column mode ${mode}`);
  const nEntries = readStrings(r).map(Number), nFields = readStrings(r).map(Number);
  let width = 0; for (const m of nFields) if (m > width) width = m;
  const cols = Array.from({ length: width }, () => readStrings(r)), at = new Array<number>(width).fill(0);
  const entries = nFields.map(m => { const f = new Array<string>(m); for (let j = 0; j < m; j++) f[j] = cols[j][at[j]++]; return f.join('|'); });
  let e = 0;
  return nEntries.map(k => { const v = entries.slice(e, e + k).join(','); e += k; return v; });
}
function readStrings(r: Reader): string[] {
  const n = r.u();
  if (!n) return [];
  const mode = r.u(), out = new Array<string>(n);
  if (mode === 2) { for (let i = 0; i < n; i++) out[i] = String(r.s()); return out; }
  if (mode === 1) {
    const d = r.u(), dict = Array.from({ length: d }, () => r.str());
    for (let i = 0; i < n; i++) out[i] = dict[r.u()];
    return out;
  }
  if (mode !== 0) throw new Error(`unknown string column mode ${mode}`);
  const lens = Array.from({ length: n }, () => r.u()), dec = new TextDecoder();
  for (let i = 0; i < n; i++) out[i] = dec.decode(r.bytes(lens[i]));
  return out;
}

/** a QUAL written as hundredths when that gives its text back exactly */
const qualCode = (q: string) => {
  if (q === '.') return 0;
  const x = Number(q), h = Math.round(x * 100);
  return Number.isFinite(x) && x >= 0 && h < 2 ** 45 && String(h / 100) === q ? h + 2 : 1;
};

function encodeBlock(rows: string[][]): Uint8Array {
  const w = new Writer();
  const n = rows.length;
  w.u(n);
  let prev = 0;
  for (const c of rows) { const p = Number(c[1]); w.s(p - prev); prev = p; }
  const idStr: string[] = [];
  for (const c of rows) {
    const m = /^rs([1-9]\d{0,14})$/.exec(c[2]);
    if (c[2] === '.') w.u(0); else if (m) w.u(Number(m[1]) + 2); else { w.u(1); idStr.push(c[2]); }
  }
  writeStrings(w, idStr);
  writeStrings(w, rows.map(c => c[3]));
  writeStrings(w, rows.map(c => c[4]));
  const qualStr: string[] = [];
  for (const c of rows) { const k = qualCode(c[5]); w.u(k); if (k === 1) qualStr.push(c[5]); }
  writeStrings(w, qualStr);
  writeStrings(w, rows.map(c => c[6]));
  // INFO: each record's keys (in order, `k=` when it has a value), then a column per key
  const patterns: string[] = [], infoCols = new Map<string, string[]>();
  for (const c of rows) {
    const toks: string[] = [];
    if (c[7] !== '.') for (const kv of c[7].split(';')) {
      const i = kv.indexOf('=');
      if (i < 0) { toks.push(kv); continue; }
      const k = kv.slice(0, i);
      toks.push(k + '=');
      let col = infoCols.get(k); if (!col) infoCols.set(k, col = []);
      col.push(kv.slice(i + 1));
    }
    patterns.push(c[7] === '.' ? '.' : toks.join(';'));
  }
  writeStrings(w, patterns);
  w.u(infoCols.size);
  for (const [k, vals] of infoCols) { w.str(k); writeInfoColumn(w, vals); }
  // the columns after INFO: how many, FORMAT, each sample's field count, then a column per FORMAT key (records × samples)
  for (const c of rows) w.u(c.length - 8);
  writeStrings(w, rows.filter(c => c.length > 8).map(c => c[8]));
  const counts: number[] = [], fmtCols = new Map<string, string[]>();
  for (const c of rows) {
    if (c.length <= 9) continue;
    const keys = c[8].split(':');
    for (let s = 9; s < c.length; s++) {
      const f = c[s].split(':');
      counts.push(f.length);
      for (let j = 0; j < f.length; j++) {
        const k = keys[j] ?? `#${j}`;
        let col = fmtCols.get(k); if (!col) fmtCols.set(k, col = []);
        col.push(f[j]);
      }
    }
  }
  writeStrings(w, counts.map(String));
  w.u(fmtCols.size);
  for (const [k, vals] of fmtCols) { w.str(k); writeStrings(w, vals); }
  return w.done();
}

function decodeBlock(bytes: Uint8Array, chrom: string): string[] {
  const r = new Reader(bytes);
  const n = r.u();
  const pos = new Array<number>(n);
  let p = 0;
  for (let i = 0; i < n; i++) { p += r.s(); pos[i] = p; }
  const idCode = Array.from({ length: n }, () => r.u());
  const idStr = readStrings(r); let ii = 0;
  const ids = idCode.map(k => (k === 0 ? '.' : k === 1 ? idStr[ii++] : `rs${k - 2}`));
  const ref = readStrings(r), alt = readStrings(r);
  const qCode = Array.from({ length: n }, () => r.u());
  const qStr = readStrings(r); let qi = 0;
  const qual = qCode.map(k => (k === 0 ? '.' : k === 1 ? qStr[qi++] : String((k - 2) / 100)));
  const filter = readStrings(r);
  const patterns = readStrings(r);
  const infoCols = new Map<string, { vals: string[]; i: number }>();
  for (let k = r.u(); k > 0; k--) { const key = r.str(); infoCols.set(key, { vals: readInfoColumn(r), i: 0 }); }
  const extra = Array.from({ length: n }, () => r.u());
  const fmt = readStrings(r); let fi = 0;
  const counts = readStrings(r).map(Number); let ci = 0;
  const fmtCols = new Map<string, { vals: string[]; i: number }>();
  for (let k = r.u(); k > 0; k--) { const key = r.str(); fmtCols.set(key, { vals: readStrings(r), i: 0 }); }
  const out = new Array<string>(n);
  for (let i = 0; i < n; i++) {
    const info = patterns[i] === '.' ? '.' : patterns[i].split(';').map(t => {
      if (!t.endsWith('=')) return t;
      const k = t.slice(0, -1), col = infoCols.get(k)!;
      return `${k}=${col.vals[col.i++]}`;
    }).join(';');
    const c = [chrom, String(pos[i]), ids[i], ref[i], alt[i], qual[i], filter[i], info];
    if (extra[i] > 0) {
      const f = fmt[fi++], keys = f.split(':');
      c.push(f);
      for (let s = 1; s < extra[i]; s++) {
        const m = counts[ci++], parts: string[] = [];
        for (let j = 0; j < m; j++) { const col = fmtCols.get(keys[j] ?? `#${j}`)!; parts.push(col.vals[col.i++]); }
        c.push(parts.join(':'));
      }
    }
    out[i] = c.join('\t');
  }
  return out;
}

export interface VcfBlock { chrom: string; start: number; end: number; n: number; offset: number; bytes: number }
export interface VcfStream { blocks: VcfBlock[]; data: Uint8Array }

/**
 * A VCF's data lines (tab-separated, as formatVcfRecord writes them) as one stream: deduplicated, sorted by chromosome
 * (first seen first) and position, cut in blocks. (Its header lines go beside it, as text: the page lists the tracks
 * from them before inflating anything.)
 */
export async function encodeVcf(lines: Iterable<string>): Promise<Uint8Array> {
  const byChrom = new Map<string, string[][]>();
  for (const l of new Set(lines)) {
    const c = l.split('\t');
    if (c.length < 8 || !Number.isFinite(Number(c[1])) || !/^\d+$/.test(c[1])) continue;
    let a = byChrom.get(c[0]); if (!a) byChrom.set(c[0], a = []);
    a.push(c);
  }
  const chroms = [...byChrom.keys()];
  const blocks: { chrom: number; start: number; end: number; n: number; data: Uint8Array }[] = [];
  for (const [ci, ch] of chroms.entries()) {
    const rows = byChrom.get(ch)!.sort((a, b) => Number(a[1]) - Number(b[1]));
    for (let i = 0; i < rows.length; i += VCF_RECORDS_PER_BLOCK) {
      const b = rows.slice(i, i + VCF_RECORDS_PER_BLOCK);
      const start = Number(b[0][1]) - 1;
      let end = start + 1; for (const c of b) end = Math.max(end, Number(c[1]) - 1 + Math.max(1, c[3].length));
      blocks.push({ chrom: ci, start, end, n: b.length, data: await deflate(encodeBlock(b)) });
    }
  }
  const w = new Writer();
  w.u(VCF_COLUMNAR_VERSION);
  w.u(chroms.length); for (const c of chroms) w.str(c);
  w.u(blocks.length);
  for (const b of blocks) { w.u(b.chrom); w.u(b.start); w.u(b.end - b.start); w.u(b.n); w.u(b.data.length); }
  for (const b of blocks) w.bytes(b.data);
  return w.done();
}

/** The block directory of a stream (nothing inflated). */
export function readVcfStream(data: Uint8Array): VcfStream {
  const r = new Reader(data);
  const v = r.u();
  if (v > VCF_COLUMNAR_VERSION) throw new Error(`variant stream version ${v}: this page reads up to ${VCF_COLUMNAR_VERSION}`);
  const chroms = Array.from({ length: r.u() }, () => r.str());
  const nb = r.u(), blocks: VcfBlock[] = [];
  for (let i = 0; i < nb; i++) {
    const chrom = chroms[r.u()], start = r.u(), end = start + r.u(), n = r.u(), bytes = r.u();
    blocks.push({ chrom, start, end, n, offset: 0, bytes });
  }
  let o = r.n;
  for (const b of blocks) { b.offset = o; o += b.bytes; }
  return { blocks, data };
}

/** The data lines of one block. */
export async function readVcfBlock(s: VcfStream, b: VcfBlock): Promise<string[]> {
  return decodeBlock(await inflate(s.data.subarray(b.offset, b.offset + b.bytes)), b.chrom);
}
