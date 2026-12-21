/**
 * Checks of the network layer of the annotation tracks: (1) a track answer split into its items as it streams
 * (trackStream.ts), whatever the cuts, and the ClinVar variants read that way identical to those of the answer parsed
 * whole; (2) the first row of a ClinVar HGVS table read alone as the whole table gives it; (3) the page's tile memory
 * (tileMemo.ts): one request for concurrent asks, bounded by bytes, least recently used out first, failures not kept, a
 * caller's abort not cancelling the others; (4) fetchTimed: a host that never answers fails in time as a TimeoutError;
 * (5) Ensembl's MANE flags (mane=1) read, and none claimed when the answer has none; (6) a UCSC failure sends the gene
 * models to Ensembl for a pause only (tried twice first), UCSC asked again after it.
 *   npm run check
 */
import { TrackItemSplitter } from '../src/standalone/trackStream';
import { hgvsFirstRow, parseClinvarItem } from '../src/components/sashimi/clinvar';
import { memoTile, memoStats, memoClear, MEMO_BYTES } from '../src/standalone/tileMemo';
import { fetchTimed, isTimeout } from '../src/standalone/net';
import * as ensembl from '../src/standalone/ensembl';
import * as ucsc from '../src/standalone/ucsc';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
let seed = 11;
const rnd = () => (seed = (seed * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff;

function split(text: string, track: string, cuts: 'random' | 'chars' | 'whole'): { items: string[]; error: string | null } {
  const items: string[] = [];
  const s = new TrackItemSplitter(track, j => items.push(j));
  if (cuts === 'whole') s.push(text);
  else for (let i = 0; i < text.length;) { const n = cuts === 'chars' ? 1 : 1 + Math.floor(rnd() * 40); s.push(text.slice(i, i + n)); i += n; }
  return { items, error: s.error };
}

const hgvsTable = (rows: string[][]) => JSON.stringify(rows);
function clinvarAnswer(): { text: string; items: Record<string, unknown>[] } {
  const items: Record<string, unknown>[] = [];
  const codes = ['PG', 'LP', 'VUS', 'LB', 'B', 'CF', 'pg'];
  for (let k = 0; k < 60; k++) {
    items.push({
      chrom: 'chr17', chromStart: 43_000_000 + k * 7, chromEnd: 43_000_001 + k * 7, name: `VCV${k}`, _clinSignCode: codes[k % codes.length],
      clinSign: k % 2 ? 'Pathogenic' : 'Likely pathogenic', geneId: '672|BRCA1', type: 'single nucleotide variant', molConseq: k % 3 ? 'missense variant' : 'nonsense',
      // strings with quotes, backslashes, brackets and braces, and non-ASCII characters, as ClinVar's texts have
      phenotypeList: `Breast-ovarian cancer, "familial" {1} [${k}] \\ é ✓`, _mouseOver: `<b>NM_007294.4(BRCA1):c.${k}A>G (p.Lys${k}Glu)</b><br>more`,
      _jsonHgvsTable: k % 5 === 0 ? hgvsTable([['-', '-'], ['c.1A>G', 'p.Met1?']]) : k % 5 === 1 ? '[]' : hgvsTable([[`c.${k}A>G`, `p.Lys${k}Glu`], ...Array.from({ length: 30 }, (_, j) => [`c.${j}[A>G]`, 'p.(=)'])]),
      vcfDesc: `chr17:${43_000_001 + k * 7}:A>G`, snpId: `rs${k}`, _starCount: k % 4, _variantId: 1000 + k, vcvId: `VCV00000${k}`, reviewStatus: 'criteria provided', _originCode: 'GERM', _allTypeCode: 'SUBST',
    });
  }
  const text = `{ "downloadTime": "2026:12:21T08:13:29Z", "track": "clinvarMain", "columnTypes": [ { "name": "chrom", "sqlType": "varchar" } ], "clinvarMain": ${JSON.stringify(items, null, 1)} , "itemsReturned": ${items.length}}`;
  return { text, items };
}

async function main() {
  // (1) the splitter
  const { text, items } = clinvarAnswer();
  for (const cuts of ['whole', 'random', 'chars'] as const) {
    const got = split(text, 'clinvarMain', cuts);
    ok(got.items.length === items.length, `${cuts}: ${got.items.length} items of ${items.length}`);
    ok(got.items.every((j, k) => JSON.stringify(JSON.parse(j)) === JSON.stringify(items[k])), `${cuts}: items as given`);
  }
  const KEPT = /"_clinSignCode"\s*:\s*"(?:PG|LP|VUS)"/i;
  const whole = (JSON.parse(text).clinvarMain as Record<string, unknown>[]).map(it => parseClinvarItem(it, true)).filter(Boolean);
  const streamed = split(text, 'clinvarMain', 'random').items.filter(j => KEPT.test(j)).map(j => parseClinvarItem(JSON.parse(j), true)).filter(Boolean);
  ok(JSON.stringify(whole) === JSON.stringify(streamed), 'ClinVar variants streamed = parsed whole');
  ok(whole.length === items.filter(it => /^(PG|LP|VUS)$/i.test(String(it._clinSignCode))).length, 'P, LP and VUS kept, the others left');
  // other shapes: items by chromosome, a bare array, an error, no item, arrays of objects elsewhere ignored
  const byChrom = split(`{"t": {"chr1": [{"a": 1}, {"a": [2, {"b": 3}]}], "chr2": [{"a": 4}]}, "other": [{"x": 1}]}`, 't', 'chars');
  ok(byChrom.items.join('|') === '{"a": 1}|{"a": [2, {"b": 3}]}|{"a": 4}', `items by chromosome: ${byChrom.items.join('|')}`);
  ok(split(`[{"a":1},{"a":2}]`, 't', 'chars').items.length === 2, 'a bare array');
  const err = split(`{ "error": "track \\"x\\" not found", "statusCode": 400 }`, 'x', 'chars');
  ok(err.items.length === 0 && err.error === 'track "x" not found', `an error answer: ${err.error}`);
  ok(split(`{"t": [], "u": [{"a": 1}]}`, 't', 'random').items.length === 0, 'no item');

  // (2) the first row of the HGVS table
  const tables = ['[]', '[["-", "-"]]', '[["c.1A>G", "p.Met1?"], ["x", "y"]]', '[ [ "c.[1A>G;2C>T]", "p.(Lys1\\"Glu)" ] , ["z"]]', '[["a", ["nested"]], ["b"]]', 'not json', '', '[["\\u00e9\\\\", "]"]]', '{"a": 1}'];
  for (const t of tables) {
    let ref: unknown = null;
    try { const x = JSON.parse(t); ref = Array.isArray(x) && Array.isArray(x[0]) ? x[0] : null; } catch { ref = null; }
    ok(JSON.stringify(hgvsFirstRow(t)) === JSON.stringify(ref), `first row of ${t}: ${JSON.stringify(hgvsFirstRow(t))} vs ${JSON.stringify(ref)}`);
  }

  // (3) the tile memory
  memoClear();
  let loads = 0;
  const slow = (v: number, ms = 5) => () => { loads++; return new Promise<number[]>(res => setTimeout(() => res([v]), ms)); };
  const [a, b] = await Promise.all([memoTile('k1', slow(1), () => 10), memoTile('k1', slow(1), () => 10)]);
  ok(loads === 1 && a === b, `one request for two asks (${loads})`);
  await memoTile('k1', slow(1), () => 10);
  ok(loads === 1, 'kept');
  await memoTile('bad', () => Promise.reject(new Error('x')), () => 1).catch(() => {});
  await new Promise(r => setTimeout(r, 0));
  let again = 0;
  await memoTile('bad', () => { again++; return Promise.resolve([1]); }, () => 1);
  ok(again === 1, 'a failure is not kept');
  memoClear(); loads = 0;
  const third = Math.floor(MEMO_BYTES / 3) + 1;
  await memoTile('A', slow(1), () => third); await memoTile('B', slow(2), () => third);
  await memoTile('A', slow(1), () => third);   // A used: B is now the oldest
  await memoTile('C', slow(3), () => third);   // past the budget: B out
  ok(memoStats().bytes <= MEMO_BYTES, `bounded: ${memoStats().bytes}`);
  loads = 0; await memoTile('A', slow(1), () => third); ok(loads === 0, 'the most recently used kept');
  loads = 0; await memoTile('B', slow(2), () => third); ok(loads === 1, 'the least recently used let go');
  memoClear(); loads = 0;
  const ctl = new AbortController();
  const p1 = memoTile('S', slow(9, 30), () => 1, ctl.signal), p2 = memoTile('S', slow(9, 30), () => 1);
  ctl.abort();
  ok(await p1.then(() => false, e => e?.name === 'AbortError' || ctl.signal.aborted), 'the caller that aborts stops waiting');
  ok((await p2)[0] === 9 && loads === 1, 'the others still get the tile');

  // (4) fetchTimed: a host that takes the request and never answers
  const realFetch = globalThis.fetch;
  globalThis.fetch = ((_u: string, init?: RequestInit) => new Promise((_res, rej) => init?.signal?.addEventListener('abort', () => rej(init.signal!.reason ?? new DOMException('aborted', 'AbortError'))))) as typeof fetch;
  const t0 = Date.now();
  const e1 = await fetchTimed('https://api.genome.ucsc.edu/x', {}, 50).then(() => null, e => e);
  ok(isTimeout(e1) && /api\.genome\.ucsc\.edu did not answer/.test(e1?.message) && Date.now() - t0 < 1000, `timeout: ${e1?.message}`);
  const own = new AbortController(); setTimeout(() => own.abort(), 10);
  const e2 = await fetchTimed('https://x.org/', { signal: own.signal }, 5000).then(() => null, e => e);
  ok(e2 && !isTimeout(e2), `the caller's abort is not a timeout (${e2?.name})`);

  // (5) Ensembl's MANE flags
  const tx = (id: string, canonical: number, mane?: object[]) => ({ id, is_canonical: canonical, biotype: 'protein_coding', start: 100, end: 900, Exon: [{ start: 100, end: 300 }, { start: 600, end: 900 }], Translation: { id: `P${id}`, start: 150, end: 800 }, ...(mane ? { MANE: mane } : {}) });
  let ensAsked = '';
  const answer = (body: unknown, status = 200) => Promise.resolve(new Response(JSON.stringify(body), { status, headers: { 'Content-Type': 'application/json' } }));
  globalThis.fetch = ((u: string) => {
    ensAsked = u;
    if (u.includes('GENEA')) return answer({ display_name: 'GENEA', seq_region_name: '17', strand: 1, start: 100, end: 900, Transcript: [tx('ENST1', 0, []), tx('ENST2', 1, [{ type: 'MANE_Select', refseq_match: 'NM_1.1' }])] });
    if (u.includes('GENEB')) return answer({ display_name: 'GENEB', seq_region_name: '17', strand: 1, start: 100, end: 900, Transcript: [tx('ENST3', 1)] });
    if (u.includes('GENEC')) return answer({ display_name: 'GENEC', seq_region_name: '17', strand: 1, start: 100, end: 900, Transcript: [tx('ENST4', 1, [])] });
    return answer({ error: 'not found' }, 404);
  }) as typeof fetch;
  const ta = await ensembl.getTranscript('GRCh38', 'GENEA');
  ok(/mane=1/.test(ensAsked), 'Ensembl asked for the MANE flags');
  ok(ta.transcript_id === 'ENST2' && ta.model_kind === 'mane' && ta.is_mane_select === true && !ta.mane_unknown, `MANE Select read from Ensembl (${ta.transcript_id} ${ta.model_kind})`);
  const tb = await ensembl.getTranscript('GRCh38', 'GENEB');
  ok(tb.model_kind === 'canonical' && tb.mane_unknown === true, 'no MANE field: nothing said of MANE');
  const tc = await ensembl.getTranscript('GRCh38', 'GENEC');
  ok(tc.model_kind === 'canonical' && !tc.mane_unknown, 'MANE field empty: canonical, not MANE Select');
  const all = await ensembl.getAllTranscripts('GRCh38', 'GENEA');
  ok(all.transcripts[0].id === 'ENST2' && all.transcripts[0].is_mane, 'the transcript list puts MANE Select first');

  // (6) a UCSC failure: Ensembl for this request and a pause, UCSC again after it; a timeout as a network error
  let now = 1_000_000;
  const realNow = Date.now; Date.now = () => now;
  let ucscDown = true, ucscCalls = 0;
  const gp = (name: string, sym: string) => ({ name, name2: sym, chrom: 'chr17', strand: '+', txStart: 99, txEnd: 900, cdsStart: 149, cdsEnd: 800, exonStarts: '99,599,', exonEnds: '300,900,' });
  globalThis.fetch = ((u: string) => {
    if (u.startsWith('https://api.genome.ucsc.edu')) {
      ucscCalls++;
      if (ucscDown === true) return Promise.reject(new TypeError('Failed to fetch'));
      const track = /track=([^;&]+)/.exec(u)?.[1];
      if (u.includes('/search')) { const q = /search=([^;&]+)/.exec(u)![1]; return answer({ positionMatches: [{ matches: [{ position: 'chr17:100-900', posName: q }] }] }); }
      if (track === 'ncbiRefSeqCurated') return answer({ ncbiRefSeqCurated: [gp('NM_5.1', 'GENEA'), gp('NM_6.1', 'GENED')] });
      if (track === 'ncbiRefSeqSelect') return answer({ ncbiRefSeqSelect: [gp('NM_5.1', 'GENEA'), gp('NM_6.1', 'GENED')] });
      if (track === 'mane') return answer({ mane: [{ name: 'NM_5.1' }, { name: 'NM_6.1' }] });
      return answer({ [track ?? 'x']: [] });
    }
    if (u.includes('GENEA') || u.includes('GENED')) return answer({ display_name: u.includes('GENEA') ? 'GENEA' : 'GENED', seq_region_name: '17', strand: 1, start: 100, end: 900, Transcript: [tx('ENST9', 1, [{ type: 'MANE_Select' }])] });
    return answer({ error: 'not found' }, 404);
  }) as typeof fetch;
  const warn = console.warn; console.warn = () => {};
  const f1 = await ucsc.getTranscript('GRCh38', 'GENEA');
  ok(f1.source === 'ensembl' && f1.model_kind === 'mane', `UCSC unreachable: Ensembl, MANE Select read (${f1.transcript_id} ${f1.model_kind})`);
  ok(ucscCalls >= 2, `the failed request tried twice before falling back (${ucscCalls})`);
  ucscDown = false; ucscCalls = 0;
  const f2 = await ucsc.getTranscript('GRCh38', 'GENED');
  ok(f2.source === 'ensembl' && ucscCalls === 0, 'during the pause: Ensembl, UCSC not asked');
  now += 21_000;
  const f3 = await ucsc.getTranscript('GRCh38', 'GENED');
  ok(f3.source === 'refseq' && f3.transcript_id === 'NM_6.1' && f3.model_kind === 'mane', `after the pause: UCSC again (${f3.source} ${f3.transcript_id})`);
  console.warn = warn;
  Date.now = realNow;
  globalThis.fetch = realFetch;

  console.log(`${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
main().catch(e => { console.error(e); process.exit(1); });
