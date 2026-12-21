/**
 * A variant database (variantDb.ts) read away from the page's thread (variantDbRead.ts): asked with { file }; answers
 * { progress } as it reads, its variants in { variants } pieces (each a short task for the page to take in), then
 * { done } or { error }.
 */
import { readVariantDb } from './variantDbRead';

/** variants a message: what the page decodes in one task */
const PIECE = 5000;

self.onmessage = async (e: MessageEvent<{ file: Blob & { name: string } }>) => {
  const { file } = e.data;
  try {
    const variants = await readVariantDb(new Uint8Array(await file.arrayBuffer()), file.name, progress => self.postMessage({ progress }));
    for (let i = 0; i < variants.length; i += PIECE) self.postMessage({ variants: variants.slice(i, i + PIECE) });
    self.postMessage({ done: true });
  } catch (err) {
    self.postMessage({ error: (err as Error)?.message || String(err) });
  }
};
