// Fluidity harness: opens the built page in headless Chromium, and measures hover, pan and zoom (Ctrl + wheel, as the
// viewer zooms only with Ctrl or Cmd held) on a locus with the tracks asked for, then a zoom out from the bases: 30
// Ctrl + wheel steps from a 100-bp view with the base-wise tracks on. It prints the cost of each phase (CDP metrics,
// ms a step) and the long tasks, and exits with 1 when a long task of the zoom out from the bases passed 100 ms.
// Needs a browser and the network (gene models and tracks from UCSC); not part of npm run check.
//
//   npx vite build --outDir /tmp/sv-build && \
//   NODE_PATH=$(npm root -g) node scripts/perf/pw-perf.mjs /tmp/sv-build/index.html
//
// Arguments: the page (default: sashimi-viewer.html at the repository's root). Environment: LOC (default BRCA1), TRACKS
// (switch names of the Tracks menu, comma-separated, for the first phases), BAM (a BAM or CRAM and its index,
// comma-separated, opened first), ZOUT_LOC (default chr17:43,104,830-43,104,930), ZOUT_TRACKS (default phyloP,CADD),
// ZOUT_GAP (ms between the steps, default 30), SETTLE (ms left for the tracks to load, default 12000).
// Playwright is resolved as a CommonJS module, so NODE_PATH reaches a global install.
import { createRequire } from 'node:module';
import { resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const root = resolve(fileURLToPath(import.meta.url), '../../..');
const PAGE = resolve(process.argv[2] || resolve(root, 'sashimi-viewer.html'));
const env = (k, d) => process.env[k] || d;
const LIMIT_MS = 100;

const browser = await chromium.launch({ proxy: process.env.HTTPS_PROXY ? { server: process.env.HTTPS_PROXY } : undefined });
const ctx = await browser.newContext({ ignoreHTTPSErrors: true, viewport: { width: 1400, height: 1300 } });

/** a page on a locus, the tracks switched on, their data left to land */
async function open(loc, tracks) {
  const p = await ctx.newPage();
  await p.addInitScript(() => { window.__lt = []; new PerformanceObserver(l => { for (const e of l.getEntries()) window.__lt.push(Math.round(e.duration)); }).observe({ type: 'longtask', buffered: true }); });
  await p.goto('file://' + PAGE); await p.waitForTimeout(800);
  if (process.env.BAM) { await p.locator('input[type=file][multiple]').first().setInputFiles(process.env.BAM.split(',')); await p.waitForTimeout(2500); }
  const box = p.locator('input[aria-label="Gene or locus"]'); await box.fill(loc); await box.press('Enter'); await p.waitForTimeout(6000);
  for (const t of tracks) {
    await p.locator('[data-category="tracks"]').first().click(); await p.waitForTimeout(250);
    const sw = p.getByRole('switch', { name: new RegExp(t) }).first();
    if (await sw.getAttribute('aria-checked') !== 'true') await sw.click();
    await p.waitForTimeout(250); await p.keyboard.press('Escape');
  }
  await p.waitForTimeout(+env('SETTLE', 12000));
  await p.evaluate(() => { window.__lt = []; });
  return p;
}

/** a phase of `n` steps a frame apart; its cost a step from the CDP metrics, and its long tasks */
async function phase(p, cdp, name, n) {
  const met = async () => Object.fromEntries((await cdp.send('Performance.getMetrics')).metrics.map(m => [m.name, m.value]));
  await p.evaluate(() => { window.__lt = []; });
  const m0 = await met();
  const wall = await p.evaluate(async ([name, n]) => {
    const svg = document.querySelector('svg[data-sashimi-plot]'), R = svg.getBoundingClientRect(), y = R.top + 60;
    const raf = () => new Promise(res => requestAnimationFrame(() => setTimeout(res, 0)));
    const ev = (t, x, o = {}) => svg.dispatchEvent(new MouseEvent(t, { clientX: x, clientY: y, bubbles: true, buttons: 1, ...o }));
    const t0 = performance.now();
    if (name === 'pan') ev('mousedown', R.left + 600);
    for (let i = 0; i < n; i++) {
      if (name === 'hover') ev('mousemove', R.left + 300 + i * 20, { buttons: 0 });
      if (name === 'pan') ev('mousemove', R.left + 600 + (i + 1) * 8 * (i < n / 2 ? 1 : -1));
      // the viewer zooms with Ctrl (or Cmd) held only
      if (name === 'zoom') svg.dispatchEvent(new WheelEvent('wheel', { clientX: R.left + 700, clientY: y, deltaY: i < n / 2 ? -100 : 100, ctrlKey: true, bubbles: true, cancelable: true }));
      await raf();
    }
    if (name === 'pan') ev('mouseup', R.left + 600);
    // the zoom's rest (the tracks drawn per base rebuilt) counted with it
    await new Promise(r => setTimeout(r, name === 'zoom' ? 600 : 50));
    return (performance.now() - t0) / n;
  }, [name, n]);
  const m1 = await met(), d = k => Math.round((m1[k] - m0[k]) * 1000 / n * 10) / 10;
  return { wall: Math.round(wall), task: d('TaskDuration'), script: d('ScriptDuration'), layout: d('LayoutDuration'), style: d('RecalcStyleDuration'), longTasks: await p.evaluate(() => window.__lt) };
}

/** the zoom out from the bases: Ctrl + wheel steps out, a few ms apart (a trackpad or a wheel spun), then its rest */
async function zoomOutFromBases(p, n, gap) {
  await p.evaluate(() => { window.__lt = []; });
  const steps = await p.evaluate(async ([n, gap]) => {
    const svg = document.querySelector('svg[data-sashimi-plot]'), R = svg.getBoundingClientRect();
    const y = (document.querySelector('[data-cons-track]') || document.querySelector('[data-cadd-track]') || svg).getBoundingClientRect().top + 30;
    const nodes = () => [...document.querySelectorAll('[data-cons-track],[data-cadd-track],[data-multiz-track]')].reduce((t, e) => t + e.querySelectorAll('*').length, 0);
    const out = [];
    for (let i = 0; i < n; i++) {
      const t0 = performance.now();
      svg.dispatchEvent(new WheelEvent('wheel', { clientX: R.left + 700, clientY: y, deltaY: 100, ctrlKey: true, bubbles: true, cancelable: true }));
      await new Promise(res => requestAnimationFrame(() => setTimeout(res, 0)));
      out.push({ ms: Math.round(performance.now() - t0), nodes: nodes() });
      await new Promise(res => setTimeout(res, gap));
    }
    return out;
  }, [n, gap]);
  await p.waitForTimeout(2000);
  const after = await p.evaluate(() => [...document.querySelectorAll('[data-cons-track],[data-cadd-track],[data-multiz-track]')].reduce((t, e) => t + e.querySelectorAll('*').length, 0));
  return { stepMs: steps.map(s => s.ms), maxNodes: Math.max(...steps.map(s => s.nodes)), nodesAfterRest: after, longTasks: await p.evaluate(() => window.__lt) };
}

let failed = false;
{
  const LOC = env('LOC', 'BRCA1'), TRACKS = env('TRACKS', '').split(',').filter(Boolean);
  const p = await open(LOC, TRACKS);
  const nodes = await p.evaluate(() => document.querySelector('svg[data-sashimi-plot]')?.querySelectorAll('*').length);
  const cdp = await ctx.newCDPSession(p);
  await cdp.send('Performance.enable');
  const r = { hover: await phase(p, cdp, 'hover', 30), pan: await phase(p, cdp, 'pan', 40), zoom: await phase(p, cdp, 'zoom', 12) };
  await p.waitForTimeout(1500);
  r.afterZoom = await phase(p, cdp, 'pan', 20);
  console.log(JSON.stringify({ LOC, TRACKS: TRACKS.join('+') || 'none', nodes, ...r }));
  await p.close();
}
{
  const LOC = env('ZOUT_LOC', 'chr17:43,104,830-43,104,930'), TRACKS = env('ZOUT_TRACKS', 'phyloP,CADD').split(',').filter(Boolean);
  const p = await open(LOC, TRACKS);
  const z = await zoomOutFromBases(p, 30, +env('ZOUT_GAP', 30));
  const worst = Math.max(0, ...z.longTasks);
  failed = worst > LIMIT_MS;
  console.log(JSON.stringify({ phase: 'zoom out from the bases', LOC, TRACKS: TRACKS.join('+'), ...z, worstLongTask: worst, verdict: failed ? `FAIL: a long task of ${worst} ms (limit ${LIMIT_MS})` : 'ok' }));
  await p.close();
}
await browser.close();
process.exit(failed ? 1 : 0);
