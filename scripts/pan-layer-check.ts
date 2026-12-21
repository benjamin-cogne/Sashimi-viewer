/**
 * Checks of panLayerHolds (src/components/sashimi/geometry.ts), which keeps the reads track's layer built on the anchored
 * scale while the view pans or zooms: the layer serves every view inside its two views, on either axis direction, and
 * is let go once the view leaves it, is zoomed in more than twice, or the axis, plot or direction change.
 *   npx esbuild scripts/pan-layer-check.ts --bundle --platform=node --outfile=/tmp/pan-layer-check.cjs && node /tmp/pan-layer-check.cjs
 */
import { LINEAR_AXIS, makeScale, makePanScale, panAnchor, panLayerHolds, equalIntronAxis, type TxModel } from '../src/components/sashimi/geometry';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };

const L = 90, W = 1200;
for (const reverse of [false, true]) {
  const at = (a: number, b: number, w = W, axis = LINEAR_AXIS) => makeScale(axis, a, b, L, w, reverse);
  const view = at(10_000, 12_000);
  const { anchor, span } = panAnchor(view);
  const layer = makePanScale(LINEAR_AXIS, anchor, span, L, W, reverse);
  const tag = reverse ? 'reversed' : 'forward';
  // the layer maps a position where the view does, up to a shift: the transform alone places it
  const shift = view.x(10_500) - layer.x(10_500);
  ok(Math.abs(view.x(11_700) - layer.x(11_700) - shift) < 1e-6, `${tag}: the layer is the view shifted`);
  ok(panLayerHolds(layer, view), `${tag}: the view it was built for`);
  // panned within the layer's two views (it spans 9,000-13,000): held, either way
  for (const d of [-900, -500, 0, 400, 900]) ok(panLayerHolds(layer, at(10_000 + d, 12_000 + d)), `${tag}: panned ${d} bp`);
  ok(!panLayerHolds(layer, at(8_900, 10_900)), `${tag}: panned out of its left end`);
  ok(!panLayerHolds(layer, at(11_100, 13_100)), `${tag}: panned out of its right end`);
  // zoomed: in up to twice, out while inside it
  ok(panLayerHolds(layer, at(10_500, 11_500)), `${tag}: zoomed in twice`);
  ok(!panLayerHolds(layer, at(10_600, 11_400)), `${tag}: zoomed in more than twice`);
  ok(panLayerHolds(layer, at(9_500, 12_500)), `${tag}: zoomed out within it`);
  ok(!panLayerHolds(layer, at(8_000, 14_000)), `${tag}: zoomed out past it`);
  // another plot width, or the other direction
  ok(!panLayerHolds(layer, at(10_000, 12_000, W - 1)), `${tag}: the plot resized`);
  ok(!panLayerHolds(layer, makeScale(LINEAR_AXIS, 10_000, 12_000, L, W, !reverse)), `${tag}: the axis flipped`);
  // another axis (equal introns)
  const tx = { geneName: 'G', transcriptId: 't', isMane: true, modelKind: 'mane', chrom: 'chr1', strand: 1, start: 9_000, end: 14_000, cdsStart: null, cdsEnd: null, exons: [{ start: 9_000, end: 10_500, rank: 1 }, { start: 13_000, end: 14_000, rank: 2 }] } as unknown as TxModel;
  const eq = equalIntronAxis(tx);
  ok(!panLayerHolds(layer, at(10_000, 12_000, W, eq)), `${tag}: another axis`);
  const eqView = at(9_500, 13_500, W, eq), eqA = panAnchor(eqView), eqLayer = makePanScale(eq, eqA.anchor, eqA.span, L, W, reverse);
  ok(panLayerHolds(eqLayer, eqView), `${tag}: equal introns, the view it was built for`);
}
console.log(`pan-layer-check: ${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
