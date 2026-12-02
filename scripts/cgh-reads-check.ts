/**
 * Checks of the pure parts of the reads behind a call (src/components/sashimi/cghReads.ts), on invented data: the
 * windows read for a call, the junctions made from the evidence of two windows, the junction that rebuilds a call.
 *   npx esbuild scripts/cgh-reads-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/cgh-reads-check.mjs && node <tmp>/cgh-reads-check.mjs
 */
import { arcsOfEvidence, nearJunction, readWindows, rebuildJunction, arcLocus, supportText, type ReadArc } from '../src/components/sashimi/cghReads';
import type { StructuralEvidence } from '../src/components/sashimi/types';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };
const margin = (c: { start: number; end: number }) => Math.max((c.end - c.start) / 2, 100_000);
const LEN = 64_444_167;

// ---- windows ----
{
  const c = { start: 10_000_001, end: 10_080_000 };   // 80 kb: with ± 100 kb, 280 kb
  const w = readWindows(c, 16_384, margin(c), LEN);
  ok('short call: one window, the call ± margin', w.length === 1 && w[0].start === 9_900_000 && w[0].end === 10_180_000, w);
}
{
  const c = { start: 10_000_001, end: 10_120_000 };   // 120 kb: 320 kb with margins, over the limit
  const w = readWindows(c, 16_384, margin(c), LEN);
  // ends ± 24,576: 49 kb windows, 71 kb apart: under the reader's 100 kb gap, read as one
  ok('ends closer than the reader gap: joined', w.length === 1 && w[0].start === 10_000_000 - 24_576 && w[0].end === 10_120_000 + 24_576, w);
}
{
  const c = { start: 10_000_001, end: 10_800_000 }, bin = 98_304;
  const w = readWindows(c, bin, margin(c), LEN);
  ok('long call, 98 kb bins: two windows capped at 250 kb', w.length === 2 && w[0].start === 9_875_000 && w[0].end === 10_125_000 && w[1].start === 10_675_000 && w[1].end === 10_925_000, w);
  const w2 = readWindows(c, 16_384, margin(c), LEN);
  ok('long call, 16 kb bins: two windows of ± 1.5 bins', w2.length === 2 && w2[0].end - w2[0].start === 49_152 && w2[1].start === 10_800_000 - 24_576, w2);
  const w3 = readWindows(c, 1000, margin(c), LEN);
  ok('small bins: ± 10 kb at least', w3.length === 2 && w3[0].end - w3[0].start === 20_000, w3);
}
{
  const c = { start: 50_001, end: 900_000 };
  const w = readWindows(c, 98_304, margin(c), 1_000_000);
  ok('windows kept on the chromosome', w[0].start === 0 && w[w.length - 1].end === 1_000_000, w);
  const c2 = { start: 10_000_001, end: 10_450_000 };   // windows of 250 kb, 200 kb apart: joined (the reader would decode the gap)
  const w4 = readWindows(c2, 98_304, margin(c2), LEN);
  ok('windows closer than their width: joined', w4.length === 1 && w4[0].start === 9_875_000 && w4[0].end === 10_575_000, w4);
}

// ---- arcs ----
const ev = (p: Partial<StructuralEvidence>): StructuralEvidence => ({ deletions: [], splits: [], duplications: [], inversions: [], insertions: [], discordant: [], elsewhere: [], clips: [], insertMedian: 400, reads: 1000, ...p });
{
  // the same deletion junction seen from both windows (each sees one end), the pairs too; a 300 bp deletion in a read
  const left = ev({ deletions: [{ start: 10_000_000, end: 10_800_000, count: 6 }, { start: 9_990_000, end: 9_990_300, count: 9 }], discordant: [{ start: 9_999_700, end: 10_800_250, count: 5, kind: 'deletion' }] });
  const right = ev({ deletions: [{ start: 10_000_005, end: 10_800_000, count: 5 }], discordant: [{ start: 9_999_650, end: 10_800_300, count: 4, kind: 'deletion' }, { start: 10_700_000, end: 10_790_000, count: 2, kind: 'duplication' }] });
  const arcs = arcsOfEvidence([left, right], 3);
  ok('one junction from two windows: larger counts, pairs joined, small deletion and weak arc out',
    arcs.length === 1 && arcs[0].cls === 'deletion' && arcs[0].start === 10_000_000 && arcs[0].end === 10_800_000 && arcs[0].reads === 6 && arcs[0].pairs === 5, arcs);
  ok('weak arcs kept at a support of 1', arcsOfEvidence([left, right], 1).length === 2);
  ok('texts', arcLocus('chr20', arcs[0]) === 'chr20:10,000,001-10,800,000' && arcLocus('chr20', arcs[0], '') === 'chr20:10000001-10800000' && supportText(arcs[0]) === '6 split reads, 5 pairs', [arcLocus('chr20', arcs[0]), supportText(arcs[0])]);
  const only = arcsOfEvidence([ev({ discordant: [{ start: 5_000_000, end: 5_600_000, count: 4, kind: 'duplication' }] }), undefined], 3);
  ok('pairs alone: an arc of their class, no reads', only.length === 1 && only[0].cls === 'duplication' && only[0].reads === 0 && only[0].pairs === 4, only);
  ok('a discordant arc without kind is deletion-type', arcsOfEvidence([ev({ discordant: [{ start: 1000, end: 90_000, count: 3 }] })], 3)[0]?.cls === 'deletion');
}

// ---- the junction that rebuilds a call ----
{
  const bin = 98_304, loss = { start: 10_027_009, end: 10_813_440, kind: 'loss' as const }, gain = { ...loss, kind: 'gain' as const };
  const del: ReadArc = { cls: 'deletion', start: 10_000_000, end: 10_800_000, reads: 3, pairs: 9 };
  const dup: ReadArc = { cls: 'duplication', start: 10_000_000, end: 10_800_000, reads: 20, pairs: 20 };
  const weak: ReadArc = { cls: 'deletion', start: 10_020_000, end: 10_810_000, reads: 0, pairs: 4 };
  const inner: ReadArc = { cls: 'deletion', start: 10_300_000, end: 10_500_000, reads: 50, pairs: 50 };
  const far: ReadArc = { cls: 'deletion', start: 10_000_000, end: 11_100_000, reads: 50, pairs: 50 };
  ok('loss: the deletion-type junction at its ends, the best supported', rebuildJunction(loss, bin, [weak, inner, far, dup, del]) === del);
  ok('gain: the duplication-type junction', rebuildJunction(gain, bin, [weak, inner, far, dup, del]) === dup);
  ok('a class that does not agree: none', rebuildJunction(gain, bin, [del, weak]) === null && rebuildJunction(loss, bin, [dup]) === null);
  ok('ends beyond 1.5 bins: none', rebuildJunction(loss, bin, [inner, far]) === null);
  ok('1.5 bins is the limit, at each end', rebuildJunction(loss, bin, [{ ...del, start: loss.start - 1 - 147_456 }]) !== null && rebuildJunction(loss, bin, [{ ...del, start: loss.start - 1 - 147_457 }]) === null);
  const tieReads: ReadArc = { cls: 'deletion', start: 10_000_000, end: 10_800_000, reads: 4, pairs: 0 };
  ok('equal support: the one placed by reads', rebuildJunction(loss, bin, [weak, tieReads]) === tieReads);
  ok('no arc: none', rebuildJunction(loss, bin, []) === null);
  ok('one end only: named apart, not the rebuilding junction', nearJunction(loss, bin, [far, inner, dup]) === far && nearJunction(loss, bin, [del, inner]) === null && nearJunction(gain, bin, [far]) === null);
}

console.log(`cgh-reads-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
