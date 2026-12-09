import { defineConfig, type Plugin } from 'vite'
import react from '@vitejs/plugin-react'
import { viteSingleFile } from 'vite-plugin-singlefile'
import { readFileSync } from 'node:fs'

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

// Builds the viewer as ONE self-contained HTML file: dist/index.html, then copied by
// scripts/finish.mjs to dist/sashimi-viewer.html and to ./sashimi-viewer.html (tracked in git).
export default defineConfig({
  plugins: [react(), viteSingleFile(), lazyInlineWorkers()],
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
