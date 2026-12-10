/**
 * Checks of the tile cache shared by the tracks (src/components/sashimi/browserTiles.ts): (1) the tiles in view asked
 * for centre first, three at a time; (2) the ring ahead asked for only once the view is complete, never after a move
 * (stop) and never twice; (3) a gap a tile still on its way, filled as it lands; (4) the cache follows the view: past
 * three times the view and its ring, the tiles farthest from it dropped first, never the view's own.
 *   npx esbuild scripts/tiles-check.ts --bundle --platform=node --outfile=/tmp/tiles-check.cjs && node /tmp/tiles-check.cjs
 */
import { TileCache } from '../src/components/sashimi/browserTiles';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
const tick = () => new Promise(r => setTimeout(r, 0));

/** a fetcher answering only when told: the tiles asked for in order, and a hand to let each one land */
function rig() {
  const asked: number[] = [], waiting = new Map<number, () => void>();
  let inFlight = 0, most = 0;
  const cache = new TileCache<number>((a, _b, size) => {
    const i = a / size;
    asked.push(i); inFlight++; most = Math.max(most, inFlight);
    return new Promise(res => waiting.set(i, () => { inFlight--; waiting.delete(i); res([i]); }));
  }, 1e9, 0, () => {});
  const land = async (...is: number[]) => { for (const i of is) waiting.get(i)?.(); await tick(); await tick(); };
  const landAll = async () => { while (waiting.size) await land(...waiting.keys()); };
  return { cache, asked, waiting, land, landAll, most: () => most };
}

async function main() {
  const S = 100;
  // (1) a view over tiles 10..18 (centre 14.5 → tile 14): 14 first, then outwards; three at a time
  {
    const r = rig();
    r.cache.want(1000, 1900, S, S);
    ok(r.asked.join() === '14,13,15', `first three centre-first: ${r.asked}`);
    await r.landAll();
    const view = r.asked.slice(0, 9);
    ok(view.join() === '14,13,15,12,16,11,17,10,18', `view centre outwards: ${view}`);
    ok(r.most() <= 3, `at most 3 at once: ${r.most()}`);
    // (2) then the ring, once: 9 and 19
    ok(r.asked.slice(9).sort().join() === '19,9', `ring after the view: ${r.asked.slice(9)}`);
    await r.landAll();
    ok(r.asked.length === 11, 'nothing more once the ring is in');
    const got = r.cache.collect(1000, 1900, S);
    ok(!got.loading && got.gaps.length === 0 && got.items.length === 9, 'view complete');
  }
  // (2) a move (stop) before the view is complete: no ring, the queued tiles dropped
  {
    const r = rig();
    r.cache.want(0, 1000, S, S);
    r.cache.stop();
    await r.landAll();
    ok(r.asked.length === 3, `stop: only what was on its way lands (${r.asked.length})`);
    // (3) the gaps: the 7 tiles never asked for
    const got = r.cache.collect(0, 1000, S);
    ok(got.gaps.length === 7 && got.items.length === 3, `gaps where missing: ${got.gaps.length}`);
    r.cache.want(0, 1000, S, S);
    await r.landAll();
    ok(r.cache.collect(0, 1000, S).gaps.length === 0, 'filled once asked again');
    ok(r.asked.filter(i => i === 10).length === 1, 'the ring once');
  }
  // (3) progressive: a gap closes as its tile lands, the others still gaps
  {
    const r = rig();
    r.cache.want(0, 500, S, 0);
    await r.land(2);
    const got = r.cache.collect(0, 500, S);
    ok(got.items.join() === '2' && got.gaps.length === 4, `the centre tile shown alone first: ${got.items} / ${got.gaps.length} gaps`);
  }
  // (4) eviction: walk right, view 2 tiles + ring 2 → keep up to 12; the farthest (leftmost) go first
  {
    const r = rig();
    for (let k = 0; k < 20; k++) { r.cache.want(k * 200, k * 200 + 200, S, S); await r.landAll(); }
    const all = r.cache.collect(0, 5000, S).items;
    ok(all.length <= 12, `bounded: ${all.length} tiles kept`);
    ok(all.includes(38) && all.includes(39) && all.includes(37) && all.includes(40), 'view and ring kept');
    ok(!all.includes(0) && !all.includes(10), 'the far ones dropped');
    ok(Math.min(...all) >= 28, `kept near the view: ${Math.min(...all)}..${Math.max(...all)}`);
  }
  // errors: kept as such (no ask loop), asked again by retry
  {
    let n = 0;
    const c = new TileCache<number>(() => (++n === 1 ? Promise.reject(new Error('down')) : Promise.resolve([1])), 1e9, 0, () => {});
    c.want(0, 100, S, 0); await tick(); await tick();
    ok(c.collect(0, 100, S).error === 'down' && n === 1, 'error kept');
    c.retry(); await tick(); await tick();
    ok(c.collect(0, 100, S).error === null && n === 2, 'retry asks again');
  }
  console.log(`${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
main();
