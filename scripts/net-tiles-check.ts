/**
 * Checks of the network layer of the annotation tracks: (1) a track answer split into its items as it streams
 * (trackStream.ts), whatever the cuts, and the ClinVar variants read that way identical to those of the answer parsed
 * whole; (2) the first row of a ClinVar HGVS table read alone as the whole table gives it; (3) the page's tile memory
 * (tileMemo.ts): one request for concurrent asks, bounded by bytes, least recently used out first, failures not kept, a
 * caller's abort not cancelling the others; (4) fetchTimed: a host that never answers fails in time as a TimeoutError,
 * an answer that keeps coming is never cut however long it takes, one that stops half-way fails, and the caller's signal
 * is let go once the body is read; (5) Ensembl's MANE flags (mane=1) read, and none claimed when the answer has none or
 * on GRCh37; (6) a UCSC failure sends the gene models to Ensembl for a pause only (tried twice first), UCSC asked again
 * after it; GRCh37's RefSeq Select not said "no MANE Select"; (7) the common SNPs share that pause: a network failure
 * sends their chunks to Ensembl until it ends, a refusal only the chunk refused.
 *   npm run check
 */
import { TrackItemSplitter } from '../src/standalone/trackStream';
import { hgvsFirstRow, parseClinvarItem } from '../src/components/sashimi/clinvar';
import { memoTile, memoStats, memoClear, MEMO_BYTES } from '../src/standalone/tileMemo';
import { fetchTimed, isTimeout } from '../src/standalone/net';
import * as ensembl from '../src/standalone/ensembl';
import * as ucsc from '../src/standalone/ucsc';
import { getCommonSnps, snpSourceLabel } from '../src/standalone/snps';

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
  // an answer that comes slowly but keeps coming: 12 pieces 40 ms apart (480 ms in all) under a 150-ms deadline
  const enc = new TextEncoder();
  const dribble = (pieces: number, gap: number, stallAfter = Infinity) => ((_u: string, init?: RequestInit) => {
    let n = 0, t: ReturnType<typeof setTimeout> | undefined;
    const body = new ReadableStream<Uint8Array>({
      pull: c => new Promise<void>(res => {
        if (n >= stallAfter) return;   // stops sending, connection left open
        t = setTimeout(() => { if (n++ < pieces) c.enqueue(enc.encode('x'.repeat(1000))); else c.close(); res(); }, gap);
      }),
      cancel: () => clearTimeout(t),
    });
    init?.signal?.addEventListener('abort', () => clearTimeout(t));
    return Promise.resolve(new Response(body, { status: 206 }));
  }) as typeof fetch;
  globalThis.fetch = dribble(12, 40);
  const t1 = Date.now();
  const slowBody = await fetchTimed('https://hgdownload.soe.ucsc.edu/x.maf', {}, 150).then(r => r.status === 206 ? r.arrayBuffer() : null).then(b => b?.byteLength, e => e);
  ok(slowBody === 12_000 && Date.now() - t1 >= 400, `a slow answer still coming is read whole (${typeof slowBody === 'number' ? slowBody : slowBody?.message}, ${Date.now() - t1} ms)`);
  globalThis.fetch = dribble(12, 20, 3);
  const t2 = Date.now();
  const e3 = await fetchTimed('https://hgdownload.soe.ucsc.edu/x.maf', {}, 150).then(r => r.arrayBuffer()).then(() => null, e => e);
  ok(isTimeout(e3) && /stopped sending for 0\.2 s/.test(e3?.message) && Date.now() - t2 < 1000, `an answer that stops half-way fails (${e3?.message}, ${Date.now() - t2} ms)`);
  ok(/did not answer within 1\.5 s/.test(new (e1.constructor as any)('h', 1500).message), 'a 1.5-s deadline is said 1.5 s');
  // the caller's signal: its listener let go once the body is read
  globalThis.fetch = dribble(2, 5);
  const mine = new AbortController();
  let listeners = 0;
  const add = mine.signal.addEventListener.bind(mine.signal), rem = mine.signal.removeEventListener.bind(mine.signal);
  mine.signal.addEventListener = ((...a: Parameters<typeof add>) => { listeners++; add(...a); }) as typeof add;
  mine.signal.removeEventListener = ((...a: Parameters<typeof rem>) => { listeners--; rem(...a); }) as typeof rem;
  for (let k = 0; k < 5; k++) await (await fetchTimed('https://api.genome.ucsc.edu/y', { signal: mine.signal }, 1000)).arrayBuffer();
  ok(listeners === 0, `no listener left on the caller's signal (${listeners})`);
  // the caller's abort while the body comes
  globalThis.fetch = dribble(50, 20);
  const mid = new AbortController();
  const r4 = await fetchTimed('https://api.genome.ucsc.edu/z', { signal: mid.signal }, 1000);
  setTimeout(() => mid.abort(), 60);
  const e4 = await r4.arrayBuffer().then(() => null, e => e);
  ok(e4 && !isTimeout(e4), `the caller's abort while the body comes stops it, not as a timeout (${e4?.name})`);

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
  const tc37 = await ensembl.getTranscript('GRCh37', 'GENEC');
  ok(tc37.model_kind === 'canonical' && tc37.mane_unknown === true, 'GRCh37: its empty MANE lists claim nothing');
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
  const f4 = await ucsc.getTranscript('GRCh37', 'GENEA');
  ok(f4.source === 'refseq' && f4.model_kind === 'canonical' && f4.mane_unknown === true, `GRCh37 RefSeq Select: MANE status not given (${f4.model_kind} ${f4.mane_unknown})`);

  // (7) common SNPs: a network failure pauses UCSC for them too, a refusal sends only that chunk to Ensembl
  let snpMode: 'down' | 'refuse' | 'up' = 'down', snpUcsc = 0, snpEns = 0;
  globalThis.fetch = ((u: string, init?: RequestInit) => {
    if (u.startsWith('https://api.genome.ucsc.edu')) {
      snpUcsc++;
      if (snpMode === 'down') return Promise.reject(new TypeError('Failed to fetch'));
      if (snpMode === 'refuse') return answer({ error: 'no such track' }, 400);
      const from = Number(/start=(\d+)/.exec(u)?.[1] ?? 0);
      return answer({ dbSnp155Common: [{ name: 'rs1', chromStart: from + 10, chromEnd: from + 11, ref: 'A', alts: 'G,', minorAlleleFreq: '0.2,', class: 'snv' }] });
    }
    snpEns++;
    if (init?.method === 'POST') return answer({ rs9: { MAF: 0.3 } });
    const from = Number(/:(\d+)-/.exec(u)?.[1] ?? 0);
    return answer([{ id: 'rs9', start: from + 20, end: from + 20, alleles: ['C', 'T'] }]);
  }) as typeof fetch;
  memoClear();
  const s1 = await getCommonSnps('GRCh38', 'chr17', 100_000, 100_100);
  ok(s1.length === 1 && s1[0].source === 'ensembl' && snpUcsc === 1, `UCSC down: the chunk from Ensembl (${s1.map(v => v.id)})`);
  ok(snpSourceLabel(s1) === 'Ensembl variation · 1000 Genomes MAF', `label: ${snpSourceLabel(s1)}`);
  snpMode = 'up'; snpUcsc = 0;
  const s2 = await getCommonSnps('GRCh38', 'chr17', 200_000, 200_100);
  ok(s2[0]?.source === 'ensembl' && snpUcsc === 0, 'during the pause: Ensembl, UCSC not asked');
  now += 21_000;
  const s3 = await getCommonSnps('GRCh38', 'chr17', 100_000, 100_100);
  ok(s3.length === 1 && s3[0].id === 'rs1' && snpUcsc === 1, `after the pause: dbSNP from UCSC again (${s3.map(v => v.id)})`);
  ok(snpSourceLabel([...s2, ...s3]).includes('part from Ensembl'), 'mixed sources said');
  snpMode = 'refuse'; snpUcsc = 0; snpEns = 0;
  const s4 = await getCommonSnps('GRCh38', 'chr17', 300_000, 300_100);
  snpMode = 'up';
  const s5 = await getCommonSnps('GRCh38', 'chr17', 400_000, 400_100);
  ok(s4[0]?.source === 'ensembl' && s5[0]?.source === 'dbSNP155' && snpUcsc === 2, `a refusal: that chunk from Ensembl, no pause (${snpUcsc} UCSC asks)`);
  console.warn = warn;
  Date.now = realNow;
  globalThis.fetch = realFetch;

  finished = true;
  console.log(`${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
// a request left waiting for ever empties the event loop: node would leave quietly, as if all had passed
let finished = false;
process.on('exit', code => { if (!finished && !code) { console.log('FAIL the check stopped half-way (a request waiting for ever)'); process.exitCode = 1; } });
main().catch(e => { console.error(e); process.exit(1); });
