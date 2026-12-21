/**
 * The page's side of the variant database worker (variantDbWorker.ts): a database file read there, its variants taken
 * in piece by piece, then indexed here (variantDb.ts VariantDb). Kept apart from variantDb.ts, which the variant worker
 * holds too, so that only the page carries this worker.
 */
import VariantDbWorker from './variantDbWorker?worker&inline';
import { VariantDb, type DbVariant } from './variantDb';

/**
 * Reads the file in a worker (variantDbRead.ts): an error when it is not SQLite, or lacks the tables of a variant
 * database. `onProgress` is told the fraction of its rows read.
 */
export async function openVariantDb(file: Blob & { name: string }, onProgress?: (fraction: number) => void): Promise<VariantDb> {
  // read whole, then copied into SQLite's memory: a larger file would take the tab
  if (file.size > 200e6) throw new Error(`${file.name}: over 200 MB, not read (a variant database is read whole into memory)`);
  let worker: Worker;
  try { worker = new VariantDbWorker(); } catch (e) { throw new Error(`no worker to read it in (${(e as Error)?.message || e})`); }
  const variants = await new Promise<DbVariant[]>((resolve, reject) => {
    const got: DbVariant[] = [];
    worker.onmessage = (e: MessageEvent<{ progress?: number; variants?: DbVariant[]; done?: boolean; error?: string }>) => {
      const m = e.data;
      if (m.progress != null) onProgress?.(m.progress);
      else if (m.variants) for (const v of m.variants) got.push(v);
      else { worker.terminate(); if (m.done) resolve(got); else reject(new Error(m.error || 'the variant database worker failed')); }
    };
    worker.onerror = e => { worker.terminate(); reject(new Error(e.message || 'the variant database worker failed')); };
    worker.postMessage({ file });
  });
  return new VariantDb(file.name, variants);
}

