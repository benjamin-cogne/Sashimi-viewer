/**
 * The reading of a laboratory's variant database (variantDb.ts) with sql.js: its tables walked row by row into the
 * variants, their annotations, history and patients. It runs in a worker (variantDbWorker.ts), the page's thread kept
 * free; nothing of the page is imported, so that the worker can hold it.
 */
import type { DbVariant } from './variantDb';

interface Stmt { step(): boolean; get(): unknown[]; free(): void }
interface SqlJs { Database: new (data: Uint8Array) => { exec(sql: string): { columns: string[]; values: unknown[][] }[]; prepare(sql: string): Stmt; close(): void } }

export const chrOf = (c: string) => (/^chr/i.test(c) ? `chr${c.slice(3)}` : `chr${c}`).replace(/^chrMT$/i, 'chrM');
// text, whether the column holds TEXT or a BLOB of its bytes (a database may store the alleles so)
const s = (x: unknown) => (x == null ? '' : x instanceof Uint8Array ? new TextDecoder().decode(x) : String(x));
const n = (x: unknown) => (x == null || x === '' ? null : Number(x));

/**
 * The variants of the database in `bytes` (an error when it is not SQLite, or lacks the tables of a variant database);
 * `onProgress` told the fraction of the rows read as it goes.
 */
export async function readVariantDb(bytes: Uint8Array, name: string, onProgress?: (fraction: number) => void): Promise<DbVariant[]> {
  const { default: initSqlJs } = await import('sql.js/dist/sql-wasm-inline.js') as unknown as { default: (o?: object) => Promise<SqlJs> };
  const SQL = await initSqlJs();
  const db = new SQL.Database(bytes);
  try {
    const rows = (sql: string) => db.exec(sql)[0]?.values ?? [];
    const tables = new Set(rows("select name from sqlite_master where type = 'table'").map(r => String(r[0])));
    for (const t of ['variant', 'gene_annotation', 'variant_history']) if (!tables.has(t)) throw new Error(`${name}: no table "${t}" (not a variant database)`);
    const cols = (t: string) => new Set(rows(`pragma table_info("${t}")`).map(r => String(r[1])));
    // the rows of every table walked, for the progress
    const walked = ['variant', 'gene_annotation', 'variant_history', ...(tables.has('variant_patient') ? ['variant_patient'] : [])];
    const total = walked.reduce((k, t) => k + Number(rows(`select count(*) from "${t}"`)[0]?.[0] ?? 0), 0) || 1;
    let done = 0;
    const each = (sql: string, f: (r: unknown[]) => void) => {
      const st = db.prepare(sql);
      try { while (st.step()) { f(st.get()); if (++done % 20_000 === 0) onProgress?.(done / total); } } finally { st.free(); }
    };
    const byId = new Map<number, DbVariant>();
    each('select variant_id, assembly, chromosome, start, end, type, gNomen, deleted, inserted from variant', r => {
      const asm = /37|hg19/i.test(s(r[1])) ? 'GRCh37' : 'GRCh38';
      byId.set(Number(r[0]), { id: Number(r[0]), assembly: asm, chrom: chrOf(s(r[2])), start: Number(r[3]), end: Number(r[4]), type: s(r[5]), g: s(r[6]), ref: s(r[7]), alt: s(r[8]), ann: [], history: [], patients: [] });
    });
    each('select variant_id, transcript, gene_symbol, hgnc_id, cNomen, pNomen, coding_effect, is_coding from gene_annotation', r => {
      byId.get(Number(r[0]))?.ann.push({ transcript: s(r[1]), gene: s(r[2]), hgnc: n(r[3]), c: s(r[4]), p: s(r[5]), effect: s(r[6]), coding: !!Number(r[7]) });
    });
    const hc = cols('variant_history');
    each(`select variant_id, created, updated, updated_by, acmg, classification, note, ${hc.has('hgnc_id') ? 'hgnc_id' : 'null'} from variant_history order by coalesce(updated, created), id`, r => {
      byId.get(Number(r[0]))?.history.push({ created: s(r[1]), updated: s(r[2]), by: s(r[3]), acmg: s(r[4]), cls: n(r[5]), note: s(r[6]), hgnc: n(r[7]) });
    });
    if (tables.has('variant_patient')) {
      const pc = cols('variant_patient'), fam = tables.has('patient');
      const opt = (c: string) => (pc.has(c) ? `vp.${c}` : 'null');
      each(`select vp.variant_id, vp.patient_id, ${fam ? 'p.family_id' : 'null'}, vp.comment, vp.phenotype, vp.hpo_ids, vp.rna_analysis, ${opt('created')}, ${opt('created_by')}, ${opt('hgnc_id')}
          from variant_patient vp${fam ? ' left join patient p on p.patient_id = vp.patient_id' : ''}`, r => {
        byId.get(Number(r[0]))?.patients.push({ id: s(r[1]), family: s(r[2]), comment: s(r[3]), phenotype: s(r[4]), hpo: s(r[5]), rna: s(r[6]), created: s(r[7]), by: s(r[8]), hgnc: n(r[9]) });
      });
    }
    onProgress?.(1);
    return [...byId.values()].filter(v => Number.isFinite(v.start) && Number.isFinite(v.end));
  } finally { db.close(); }
}
