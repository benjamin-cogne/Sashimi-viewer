// Runs every check (scripts/*-check.ts): the invented fixtures written first in a temporary folder, each script bundled
// by esbuild (a stand-in worker for the CNV store) next to itself (fixtures read relative to it), then run.
// Usage: npm run check
import { build } from 'esbuild';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, mkdirSync, readdirSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const T = mkdtempSync(join(tmpdir(), 'sashimi-checks-'));
const node = args => execFileSync('node', args, { stdio: 'inherit' });
node(['scripts/cnv-probe-fixture.mjs', join(T, 'fx.zip'), '--split', join(T, 'po'), '--layouts', join(T, 'lay')]);
mkdirSync(join(T, 'dens'));
for (const n of [60000, 110000, 180000, 400000, 1000000]) node(['scripts/cnv-probe-fixture.mjs', join(T, 'fx.zip'), '--density', String(n), join(T, 'dens', `d${n}.txt`)]);
const args = { 'cnv-probeonly-check': [join(T, 'po')], 'cnv-probe-layouts-check': [join(T, 'lay'), join(T, 'po')], 'cnv-store-check': [join(T, 'fx.zip')], 'cnv-array-check': [join(T, 'dens')] };
const worker = { name: 'test-worker', setup(b) {
  b.onResolve({ filter: /[?]worker/ }, () => ({ path: 'w', namespace: 'w' }));
  b.onLoad({ filter: /.*/, namespace: 'w' }, () => ({ contents: 'export default class { constructor() { return new globalThis.TestWorker(); } }', loader: 'js' }));
} };
const failed = [];
for (const f of readdirSync('scripts').filter(x => x.endsWith('-check.ts')).sort()) {
  const n = f.slice(0, -3), out = join('scripts', `.${n}.mjs`);
  console.log(`\n== ${n}`);
  try {
    await build({ entryPoints: [join('scripts', f)], bundle: true, platform: 'node', format: 'esm', outfile: out, logLevel: 'warning', plugins: [worker],
      banner: { js: "import { createRequire as __cr } from 'module'; const require = __cr(import.meta.url);" } });
    node([out, ...(args[n] ?? [])]);
  } catch { failed.push(n); } finally { rmSync(out, { force: true }); }
}
rmSync(T, { recursive: true, force: true });
console.log(failed.length ? `\nFAILED: ${failed.join(', ')}` : '\nall checks passed');
process.exit(failed.length ? 1 : 0);
