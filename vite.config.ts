import { defineConfig, type Plugin } from 'vite'
import react from '@vitejs/plugin-react'
import { viteSingleFile } from 'vite-plugin-singlefile'
import { readdirSync, readFileSync } from 'node:fs'
import { gzipSync } from 'node:zlib'

const pkg = JSON.parse(readFileSync(new URL('./package.json', import.meta.url), 'utf8')) as { version: string }

// Vite decodes each inline worker (the variant worker: ~1 MB of base64, ~40-70 ms) as the page starts, used or not:
// decoded on the first `new Worker` instead, once. Fails the build if a Vite update changes the code it rewrites.
const lazyInlineWorkers = (): Plugin => ({
  name: 'lazy-inline-workers',
  transform(code, id) {
    if (!/[?&]worker&inline\b/.test(id)) return;
    const a = 'const blob = typeof self', b = 'objURL = blob && (self.URL || self.webkitURL).createObjectURL(blob);';
    if (!code.includes(a) || !code.includes(b)) throw new Error(`lazy-inline-workers: Vite's inline worker code changed (${id})`);
    return code.replace(a, 'let blob_; const blob = () => blob_ ??= typeof self').replace(b, 'objURL = blob() && (self.URL || self.webkitURL).createObjectURL(blob());');
  },
});

// The home page's pictures (src/assets/home/*.svg, ~500 kB of text) as one gzipped string, ~95 kB in the page once in
// base64: they share their glyphs and markup, so they pack better together. src/standalone/homeFeatures.ts unpacks them.
const homeShots = (): Plugin => {
  const id = 'virtual:home-shots', dir = new URL('./src/assets/home/', import.meta.url);
  return {
    name: 'home-shots',
    resolveId: x => (x === id ? `\0${id}` : undefined),
    load(x) {
      if (x !== `\0${id}`) return;
      const svgs = readdirSync(dir).filter(f => f.endsWith('.svg')).sort().map(f => [f.slice(0, -4), readFileSync(new URL(f, dir), 'utf8')]);
      return `export default ${JSON.stringify(gzipSync(JSON.stringify(Object.fromEntries(svgs)), { level: 9 }).toString('base64'))}`;
    },
  };
};

// Builds the viewer as ONE self-contained HTML file: dist/index.html, then copied by
// scripts/finish.mjs to dist/sashimi-viewer.html and to ./sashimi-viewer.html (tracked in git).
export default defineConfig({
  plugins: [react(), viteSingleFile(), lazyInlineWorkers(), homeShots()],
  define: { __APP_VERSION__: JSON.stringify(pkg.version) },
  server: { port: 3000 },
  build: {
    outDir: 'dist',
    rollupOptions: { input: 'index.html' },
    target: 'esnext',
    assetsInlineLimit: 100_000_000,
    chunkSizeWarningLimit: 100_000,
    sourcemap: false,
  },
  // the variant worker (src/standalone/variantWorker.ts) is inlined in the page as a classic script, the widest
  // browser support; its libraries' dynamic imports are folded into that one script, which cannot load chunks
  worker: { format: 'iife', rollupOptions: { output: { inlineDynamicImports: true } } },
  esbuild: { drop: ['debugger'] },
})
