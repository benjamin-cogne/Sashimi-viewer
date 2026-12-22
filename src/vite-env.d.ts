/// <reference types="vite/client" />

interface ImportMetaEnv {
  /** "1" in the unreleased build published under /dev/ (set by .github/workflows/pages.yml). */
  readonly VITE_DEV_MODE?: string;
  readonly VITE_DEV_BRANCH?: string;
  readonly VITE_DEV_SHA?: string;
  readonly VITE_DEV_DATE?: string;
  /** URL of the stable build, linked from the DEV MODE banner. */
  readonly VITE_STABLE_URL?: string;
}

/** version from package.json, injected by the build */
declare const __APP_VERSION__: string;

/** the home page's pictures, packed by the build (vite.config.ts): base64 of the gzipped JSON { name: SVG } */
declare module 'virtual:home-shots' { const packed: string; export default packed }

// sql.js with its WebAssembly inlined (variantDbRead.ts): typed where it is used
declare module 'sql.js/dist/sql-wasm-inline.js';
