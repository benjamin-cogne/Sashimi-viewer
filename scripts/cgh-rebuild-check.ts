/**
 * Checks of the pure parts added for the call view of a read-depth scan, on invented data: the depth by the index
 * (bytes of a stretch, its calibration on the windows read), the rule of "Load all reads" (cghReads.ts), the junctions
 * offered for a call and the model's input made of those chosen, the depth check on the windows read put end to end,
 * and the description given to the SV browser (cghCallModel.ts, on svModel.ts).
 *   npx esbuild scripts/cgh-rebuild-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/cgh-rebuild-check.mjs && node <tmp>/cgh-rebuild-check.mjs
 */
import { coversCall, indexBytes, indexScale, loadAllRule, loadAllWindow, meanOfRuns, LOAD_ALL_MAX_BP, LOAD_ALL_MAX_BYTES, type ReadArc, type ReadsWindowData } from '../src/components/sashimi/cghReads';
import { callJunctions, joinWindows, modelJunctions, rebuildCall, svBrowserText } from '../src/components/sashimi/cghCallModel';
import { parseSv } from '../src/components/sashimi/svNomenclature';
import type { CoverageRun } from '../src/components/sashimi/types';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };
const near = (a: number, b: number, tol: number) => Math.abs(a - b) <= tol;

// ---- the depth by the index ----
const BIN = 16_384;
{
  // 100 bins: 0.5 bytes per bp, 0.25 in bins 40-59 (a one-copy loss)
  const v = Float64Array.from({ length: 100 }, (_, i) => (i >= 40 && i < 60 ? 0.25 : 0.5)), idx = { bin: BIN, v };
  ok('bytes of two whole bins, and a block at each end', indexBytes(idx, 0, 2 * BIN) === 0.5 * 2 * BIN + 2 * 65536, indexBytes(idx, 0, 2 * BIN));
  ok('bytes of parts of bins of two values', near(indexBytes(idx, 39.5 * BIN, 40.5 * BIN) - 2 * 65536, 0.5 * BIN * 0.5 + 0.25 * BIN * 0.5, 1e-6));
  ok('bytes past the last bin: nothing more', indexBytes(idx, 99 * BIN, 200 * BIN) === 0.5 * BIN + 2 * 65536);
  // exact depth 30× where the index says 0.5, 15× where it says 0.25: 60× per unit
  const runs = (s: number, e: number, d: number): CoverageRun[] => [{ start: s, end: e, depth: d }];
  const w1: ReadsWindowData = { start: 30 * BIN + 100, end: 40 * BIN, coverage: runs(30 * BIN + 100, 40 * BIN, 30) };
  const w2: ReadsWindowData = { start: 40 * BIN, end: 45 * BIN + 7, coverage: runs(40 * BIN, 45 * BIN + 7, 15) };
  const c = indexScale(idx, [w1, w2]);
  ok('calibration: exact mean over index mean on the bases read', !!c && near(c.scale, 60, 1e-9) && c.bins === 16, c);
  // a window in which the exact depth is twice what the index would give elsewhere: the ratio of the means
  const c2 = indexScale(idx, [{ ...w1, coverage: runs(w1.start, w1.end, 60) }, w2]);
  const b1 = w1.end - w1.start, b2 = w2.end - w2.start;
  ok('calibration is the ratio of the sums', !!c2 && near(c2.scale, (60 * b1 + 15 * b2) / (0.5 * b1 + 0.25 * b2), 1e-9), c2);
  ok('calibration: a window inside one bin still calibrates', near(indexScale(idx, [{ start: 5 * BIN + 10, end: 5 * BIN + 5000, coverage: runs(5 * BIN, 6 * BIN, 12) }])?.scale ?? 0, 24, 1e-9));
  ok('no window, no exact depth, or an empty index: no calibration', indexScale(idx, []) === null && indexScale(idx, [{ ...w1, coverage: [] }]) === null && indexScale({ bin: BIN, v: new Float64Array(100) }, [w1]) === null);
  ok('mean of runs counts uncovered bases as 0', meanOfRuns([{ start: 10, end: 20, depth: 8 }, { start: 30, end: 40, depth: 4 }], 0, 40) === 3 && meanOfRuns([], 0, 10) === 0);
}

// ---- "Load all reads" ----
{
  const c = { start: 10_000_001, end: 10_800_000 };
  const w = loadAllWindow(c, 400_000, 64_444_167);
  ok('the call with 250 kb at most on each side', w.start === 9_750_000 && w.end === 11_050_000, w);
  ok('a smaller margin is kept', loadAllWindow({ start: 1_000_001, end: 1_100_000 }, 100_000, 64_444_167).start === 900_000);
  ok('kept on the chromosome', loadAllWindow({ start: 100_001, end: 900_000 }, 400_000, 1_000_000).start === 0 && loadAllWindow({ start: 100_001, end: 900_000 }, 400_000, 1_000_000).end === 1_000_000);
  ok('under both limits: offered', loadAllRule(1_300_000, 20e6).ok && loadAllRule(LOAD_ALL_MAX_BP, LOAD_ALL_MAX_BYTES).ok);
  const big = loadAllRule(LOAD_ALL_MAX_BP + 1, 1e6), heavy = loadAllRule(1_300_000, LOAD_ALL_MAX_BYTES + 1);
  ok('over the reader\'s window: not offered, the reason said', !big.ok && /5\.00 Mb/.test(big.why), big);
  ok('over the bytes limit: not offered, the reason said', !heavy.ok && /250 MB/.test(heavy.why), heavy);
  ok('no estimate: the size alone decides', loadAllRule(1_300_000, null).ok && !loadAllRule(6_000_000, null).ok);
  ok('whole call covered or not', coversCall(c, [w]) && !coversCall(c, [{ start: 9_875_000, end: 10_125_000 }, { start: 10_675_000, end: 10_925_000 }]));
}

// ---- the junctions offered, the model's input ----
const bin = 98_304, loss = { start: 10_027_009, end: 10_813_440, kind: 'loss' as const };
const ends = [{ start: 9_875_000, end: 10_125_000 }, { start: 10_675_000, end: 10_925_000 }];
const del: ReadArc = { cls: 'deletion', start: 10_003_215, end: 10_806_940, reads: 21, pairs: 25 };
const inv: ReadArc = { cls: 'inversion', start: 10_010_000, end: 10_790_000, reads: 9, pairs: 4, pm: 5, mp: 4 };
const invPairs: ReadArc = { cls: 'inversion', start: 10_050_000, end: 10_700_000, reads: 0, pairs: 6 };
const inner: ReadArc = { cls: 'deletion', start: 10_300_000, end: 10_500_000, reads: 30, pairs: 30 };
const oneEnd: ReadArc = { cls: 'deletion', start: 10_005_000, end: 10_400_000, reads: 40, pairs: 40 };
{
  const js = callJunctions(loss, bin, [inner, oneEnd, invPairs, inv, del], ends);
  ok('listed: an end within 1.5 bins of a call\'s end; the rebuilding junction first and alone ticked, then both ends near, then by support',
    js.length === 4 && js[0].arc === del && js[1].arc === inv && js[2].arc === invPairs && js[3].arc === oneEnd && js[0].best && js.slice(1).every(j => !j.best), js.map(j => j.key));
  ok('both ends / one end at the call\'s', js[0].both && js[1].both && js[2].both && !js[3].both);
  ok('an end outside the windows read: listed, not usable', js[0].usable && js[1].usable && js[2].usable && !js[3].usable);
  ok('the whole call read: every listed junction usable', callJunctions(loss, bin, [oneEnd, del], [{ start: 9_750_000, end: 11_050_000 }]).every(j => j.usable));
  ok('no arc near the call: nothing listed', callJunctions(loss, bin, [inner], ends).length === 0);
  ok('a gain with a deletion-type junction: listed, none ticked', callJunctions({ ...loss, kind: 'gain' }, bin, [del], ends).length === 1 && !callJunctions({ ...loss, kind: 'gain' }, bin, [del], ends)[0].best);
}
{
  const m = modelJunctions('chr20', [inv, del], 550);
  ok('named along the chromosome', m.map(j => j.id).join() === 'J1,J2,J3' && m[0].kind === 'deletion' && m[1].kind === 'inversion');
  ok('deletion-type: tail(start) to head(end)', m[0].a.side === 'tail' && m[0].a.pos === del.start && m[0].b.side === 'head' && m[0].b.pos === del.end && m[0].reads === 46 && m[0].precision === 5 && m[0].evidence === 'split 21 · pairs 25', m[0]);
  ok('inversion read both ways: tail-tail and head-head, each with its reads', m[1].a.side === 'tail' && m[1].b.side === 'tail' && m[1].reads === 9 && m[2].a.side === 'head' && m[2].b.side === 'head' && m[2].reads === 8 && !m[1].assumed, m.slice(1));
  const d = modelJunctions('chr21', [{ cls: 'duplication', start: 24_001_733, end: 24_604_290, reads: 0, pairs: 7 }], 550)[0];
  ok('tandem duplication-type: tail(end) to head(start); pairs alone placed within an insert', d.a.side === 'tail' && d.a.pos === 24_604_290 && d.b.side === 'head' && d.b.pos === 24_001_733 && d.precision === 550 && !!d.assumed, d);
  const p = modelJunctions('chr20', [invPairs], null);
  ok('inversion from pairs alone: both junctions assumed', p.length === 2 && p.every(j => !!j.assumed && j.reads === 6 && j.precision === 500), p);
  ok('nothing chosen: no junction', modelJunctions('chr20', [], 550).length === 0);
}

// ---- the windows put end to end, and the depth check on them ----
/** flat coverage of [s, e) at `d`, with the depth `inside` between a and b */
const cov = (s: number, e: number, d: number, a: number, b: number, inside: number): CoverageRun[] => {
  const out: CoverageRun[] = [];
  for (let x = s; x < e; x += 500) { const y = Math.min(e, x + 500), mid = (x + y) / 2, base = mid >= a && mid < b ? inside : d; out.push({ start: x, end: y, depth: base + ((x / 500) % 3) - 1 }); }
  return out;
};
{
  const wins: ReadsWindowData[] = ends.map(w => ({ ...w, coverage: cov(w.start, w.end, 30, del.start, del.end, 15) }));
  const j = joinWindows(wins, 9_875_000, 10_925_000);
  ok('positions on the windows put end to end', j.at(9_875_000) === 0 && j.at(10_000_000) === 125_000 && j.at(10_125_000) === 250_000 && j.at(10_400_000) === 250_000 && j.at(10_675_000) === 250_000 && j.at(10_925_000) === 500_000 && j.length === 500_000);
  ok('bases read of a stretch', j.read(del.start, del.end) === (10_125_000 - del.start) + (del.end - 10_675_000) && j.read(10_200_000, 10_600_000) === 0);
  const r = rebuildCall('chr20', modelJunctions('chr20', [del], 550), wins, { zygosity: 'het', flankCopies: 2 })!;
  const [A, B, C] = r.depth.segments;
  ok('deletion: A · C, B lost', r.path === 'der(20) = A · C' && r.rec.lost.map(s => s.letter).join() === 'B' && r.rec.segs.length === 3, r.path);
  ok('segments keep the genome\'s coordinates', B.seg.start === del.start && B.seg.end === del.end && A.seg.start === 9_875_000 && C.seg.end === 10_925_000, [B.seg.start, B.seg.end]);
  ok('deletion on one copy: 2 · 1 · 2 expected; observed 2 · 1 · 2 on the reads loaded; fits', A.expected === 2 && B.expected === 1 && C.expected === 2 && near(A.observed!, 2, 0.05) && near(B.observed!, 1, 0.05) && near(C.observed!, 2, 0.05) && r.depth.verdict === 'explained',
    r.depth.segments.map(s => [s.expected, s.observed]));
  ok('the middle not read: B measured on its part read, said so', !r.whole && r.read[1] === j.read(del.start, del.end) && r.read[0] === del.start - 9_875_000, r.read);
  const hom = rebuildCall('chr20', modelJunctions('chr20', [del], 550), wins, { zygosity: 'hom', flankCopies: 2 })!;
  ok('on each copy: 0 expected, the depth (1 copy) does not fit', hom.depth.segments[1].expected === 0 && hom.depth.segments[1].fits === false && hom.depth.verdict === 'unexplained');
  // the unread middle must not count as depth 0: read whole with the same depth, the same answer
  const all: ReadsWindowData[] = [{ start: 9_750_000, end: 11_050_000, coverage: cov(9_750_000, 11_050_000, 30, del.start, del.end, 15) }];
  const w = rebuildCall('chr20', modelJunctions('chr20', [del], 550), all, { zygosity: 'het', flankCopies: 2 })!;
  ok('read whole: the same copies, the whole segment measured', w.whole && near(w.depth.segments[1].observed!, 1, 0.05) && w.read[1] === del.end - del.start && w.depth.verdict === 'explained', w.depth.segments.map(s => s.observed));
  const hemi = rebuildCall('chrX', modelJunctions('chrX', [del], 550), all.map(x => ({ ...x, coverage: cov(x.start, x.end, 15, del.start, del.end, 0.01) })), { zygosity: 'het', flankCopies: 1 })!;
  ok('one copy outside the event (a male\'s X): 1 · 0 · 1 expected', hemi.depth.segments.map(s => s.expected).join() === '1,0,1' && near(hemi.depth.segments[1].observed!, 0, 0.1), hemi.depth.segments.map(s => [s.expected, s.observed]));
  ok('nothing read or no junction: no reconstruction', rebuildCall('chr20', [], wins, { zygosity: 'het', flankCopies: 2 }) === null && rebuildCall('chr20', modelJunctions('chr20', [del], 550), [], { zygosity: 'het', flankCopies: 2 }) === null);
}
{
  const dup: ReadArc = { cls: 'duplication', start: 24_001_733, end: 24_604_290, reads: 14, pairs: 18 };
  const all: ReadsWindowData[] = [{ start: 23_750_000, end: 24_850_000, coverage: cov(23_750_000, 24_850_000, 30, dup.start, dup.end, 45) }];
  const r = rebuildCall('chr21', modelJunctions('chr21', [dup], 550), all, { zygosity: 'het', flankCopies: 2 })!;
  ok('tandem duplication: A · B · B · C, 3 copies of B expected and observed', r.path === 'der(21) = A · B · B · C' && r.depth.segments[1].expected === 3 && near(r.depth.segments[1].observed!, 3, 0.05) && r.depth.verdict === 'explained', [r.path, r.depth.segments.map(s => [s.expected, s.observed])]);
  const flat = rebuildCall('chr21', modelJunctions('chr21', [dup], 550), [{ ...all[0], coverage: cov(23_750_000, 24_850_000, 30, 0, 0, 30) }], { zygosity: 'het', flankCopies: 2 })!;
  ok('a junction the depth does not follow: said', flat.depth.verdict === 'unexplained' && flat.depth.segments[1].fits === false && near(flat.depth.segments[1].observed!, 2, 0.05));
  const both = rebuildCall('chr20', modelJunctions('chr20', [del, inv], 550), [{ start: 9_750_000, end: 11_050_000, coverage: cov(9_750_000, 11_050_000, 30, del.start, del.end, 15) }], { zygosity: 'het', flankCopies: 2 })!;
  ok('several junctions chosen: more segments, one model', both.rec.segs.length === 5 && both.rec.junctions.length === 3, [both.rec.segs.length, both.path]);
}

// ---- the SV browser's description ----
{
  const len = () => 64_444_167;
  const t = svBrowserText('chr20', [del]);
  ok('a deletion-type junction: del, 1-based', t.text === 'chr20:g.10003216_10806940del', t);
  const p = parseSv(t.text!, 'GRCh38', len);
  ok('the SV browser reads it back: the same junction', p.junctions.length === 1 && p.junctions[0].a.pos === del.start && p.junctions[0].b.pos === del.end && p.junctions[0].kind === 'deletion', p.junctions);
  ok('dup and inv', svBrowserText('chr21', [{ cls: 'duplication', start: 24_001_733, end: 24_604_290, reads: 1, pairs: 0 }]).text === 'chr21:g.24001734_24604290dup' && svBrowserText('chr20', [inv]).text === 'chr20:g.10010001_10790000inv');
  const two = svBrowserText('chr20', [{ ...inner, start: 10_900_000, end: 10_950_000 }, del]);
  ok('two junctions apart: the allele form, in order, read back', two.text === 'chr20:g.[10003216_10806940del;10900001_10950000del]' && parseSv(two.text!, 'GRCh38', len).junctions.length === 2, two);
  ok('overlapping junctions, or none: no description, the reason said', svBrowserText('chr20', [del, inv]).text === null && /overlap/.test(svBrowserText('chr20', [del, inv]).why) && svBrowserText('chr20', []).text === null);
}

console.log(`cgh-rebuild-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
