/**
 * Checks of the bases an axis displays at full scale (geometry.ts displayedSegments / displayedBp), which the base-wise
 * tracks (phyloP / phastCons, CADD, Multiz) are read, drawn and capped by, and of the tile cache's clip
 * (browserTiles.ts) that reads only those runs:
 * (1) the linear axis: the whole view; (2) No introns (introns 1 unit each, flanks compressed): the exons only, a view
 * across a gene counted by its exons, not its genomic span; (3) Equal introns: an intron shorter than its drawn width
 * (expanded) counts, a long one does not; neighbours merged; (4) a clipped tile read over its runs only, a tile with no
 * run neither read nor a gap; the gaps are the runs; the tile read whole stands for its parts.
 *   npx esbuild scripts/displayed-bases-check.ts --bundle --platform=node --outfile=/tmp/db-check.cjs && node /tmp/db-check.cjs
 */
import { LINEAR_AXIS, equalIntronAxis, REMOVED_INTRON_V, displayedSegments, displayedBp, holdsRuns, joinRuns, sparseRef, type TxModel } from '../src/components/sashimi/geometry';
import { TileCache } from '../src/components/sashimi/browserTiles';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
const tick = () => new Promise(r => setTimeout(r, 0));

/** an invented gene: three exons of 100, 200 and 100 bp, introns of 10 kb and 50 bp */
const tx: TxModel = {
  geneName: 'G', transcriptId: 'T', isMane: true, modelKind: 'mane', chrom: 'chr1', strand: 1, start: 100_000, end: 110_450,
  exons: [{ start: 100_000, end: 100_100, rank: 1 }, { start: 110_100, end: 110_300, rank: 2 }, { start: 110_350, end: 110_450, rank: 3 }],
  cdsStart: 100_050, cdsEnd: 110_400,
};

async function main() {
  // (1) linear
  ok(JSON.stringify(displayedSegments(LINEAR_AXIS, 10, 500)) === '[[10,500]]', 'linear: the whole view');
  ok(displayedBp(LINEAR_AXIS, 10, 500) === 490, 'linear: the span');
  ok(displayedSegments(LINEAR_AXIS, 5, 5).length === 0, 'empty view');
  // (2) No introns : the introns under a pixel at any zoom, the flanks compressed as Equal introns compresses them
  const noIntrons = equalIntronAxis(tx, REMOVED_INTRON_V, 120);
  const segs = displayedSegments(noIntrons, 90_000, 120_000);
  ok(JSON.stringify(segs) === '[[100000,100100],[110100,110300],[110350,110450]]', `No introns: the exons only ${JSON.stringify(segs)}`);
  ok(displayedBp(noIntrons, 90_000, 120_000) === 400, 'No introns: 400 bases displayed over 30 kb');
  ok(JSON.stringify(displayedSegments(noIntrons, 100_050, 110_200)) === '[[100050,100100],[110100,110200]]', 'clipped to the view');
  ok(displayedBp(noIntrons, 100_200, 110_000) === 0, 'a view inside an intron displays nothing');
  ok(noIntrons.toV(110_100) - noIntrons.toV(100_100) < 0.01, 'the exons touch');
  for (const p of [99_000, 100_000, 100_099, 100_100, 103_000, 110_099, 110_100, 110_330, 110_449, 112_000]) ok(Math.abs(noIntrons.fromV(noIntrons.toV(p)) - p) < 0.01, `position ${p} keeps its place`);
  // (3) Equal introns at 120 units: the 10-kb intron compressed (left out), the 50-bp one expanded (kept, merged with its exons)
  const equal = equalIntronAxis(tx, 120);
  ok(JSON.stringify(displayedSegments(equal, 100_000, 110_450)) === '[[100000,100100],[110100,110450]]', `Equal introns: ${JSON.stringify(displayedSegments(equal, 100_000, 110_450))}`);
  // the segments agree with the axis: a displayed base is at least a unit wide, a left-out one less
  for (const p of [100_050, 110_200, 110_320, 105_000, 99_000, 111_000]) {
    const w = equal.toV(p + 1) - equal.toV(p), shown = displayedSegments(equal, p, p + 1).length > 0;
    ok(shown === w >= 1 - 1e-9, `base ${p}: ${w.toFixed(3)} units, shown ${shown}`);
  }
  // (4) the clip of the tile cache: tiles of 1000 over [99 000, 112 000) under No introns
  {
    const asked: [number, number][] = [];
    const c = new TileCache<[number, number]>((a, b) => { asked.push([a, b]); return Promise.resolve([[a, b]]); }, 1e9, 0, () => {});
    const clip = (a: number, b: number) => displayedSegments(noIntrons, a, b);
    c.want(99_000, 112_000, 1000, 0, clip);
    for (let k = 0; k < 10; k++) await tick();
    const got = asked.map(r => r.join('-')).sort();
    ok(got.join() === ['100000-100100', '110100-110300', '110350-110450'].sort().join(), `only the exons read: ${got}`);
    const all = c.collect(99_000, 112_000, 1000, clip);
    ok(all.gaps.length === 0 && all.tiles === 2 && all.items.length === 3, `complete, two tiles counted: ${all.tiles} tiles, ${all.gaps.length} gaps`);
    // the linear axis then: those tiles read whole, the parts standing in meanwhile
    c.want(110_000, 111_000, 1000, 0, null);
    const mid = c.collect(110_000, 111_000, 1000);
    ok(mid.gaps.length === 1 && mid.items.length === 2, `the parts stand in while the whole tile loads: ${mid.items.length} items`);
    for (let k = 0; k < 10; k++) await tick();
    ok(asked.some(r => r[0] === 110_000 && r[1] === 111_000), 'the whole tile read on the linear axis');
    // back to No introns: nothing read again (the whole tile holds its parts)
    const n = asked.length;
    c.want(99_000, 112_000, 1000, 0, clip);
    for (let k = 0; k < 10; k++) await tick();
    ok(asked.length === n, 'nothing read again');
    const back = c.collect(110_000, 111_000, 1000, clip);
    ok(back.items.length === 1 && back.items[0].join() === '110000,111000', 'the whole tile used');
  }
  // the gaps of a clipped view still to come: the runs, not the tiles
  {
    const c = new TileCache<number>(() => new Promise(() => {}), 1e9, 0, () => {});
    const clip = (a: number, b: number) => displayedSegments(noIntrons, a, b);
    const got = c.collect(99_000, 112_000, 1000, clip);
    ok(JSON.stringify(got.gaps) === '[[100000,100100],[110100,110300],[110350,110450]]', `gaps are the runs: ${JSON.stringify(got.gaps)}`);
  }
  // the reference read by pieces, for the bases of a view whose introns are removed
  {
    ok(JSON.stringify(joinRuns([[0, 10], [15, 20], [200, 210]], 50)) === '[[0,20],[200,210]]', 'near runs are read as one, far ones apart');
    const ref = sparseRef([{ start: 100, seq: 'ACGT' }, { start: 110, seq: 'GG' }])!;
    ok(ref.start === 100 && ref.seq === 'ACGTNNNNNNGG', `each base at its place, N between the pieces: ${ref.seq}`);
    ok(holdsRuns(ref, [[101, 104], [110, 112]]) && !holdsRuns(ref, [[103, 111]]) && !holdsRuns(ref, [[104, 105]]), 'a run over a gap was not read');
    ok(holdsRuns({ start: 5, seq: 'AAAA' }, [[5, 9]]) && !holdsRuns({ start: 5, seq: 'AAAA' }, [[5, 10]]), 'a reference read whole holds its own bases');
    ok(sparseRef([]) === null, 'nothing read, no reference');
  }
  console.log(`${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
main();
