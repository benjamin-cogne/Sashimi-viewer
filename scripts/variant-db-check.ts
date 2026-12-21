/**
 * Checks the reading of a variant database (src/standalone/variantDbRead.ts, variantDbWorker.ts, variantDbClient.ts)
 * on SQLite files built here with invented rows: (1) a variant's fields, annotations, history (oldest first) and
 * patients with their family, alleles stored as BLOBs, chromosome spellings, both assemblies; (2) the progress rises
 * to 1; (3) the files that are not a variant database fail with their reason; (4) through the worker (a stand-in here
 * running variantDbWorker.ts), 12,001 variants come back in pieces, whole and in order, indexed by window.
 *   npx tsx scripts/variant-db-check.ts
 */
import { readVariantDb } from '../src/standalone/variantDbRead';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };

interface Db { run(sql: string, params?: unknown[]): void; export(): Uint8Array; close(): void }
const SCHEMA = `create table variant(variant_id integer primary key, assembly text, chromosome text, start int, end int, type text, gNomen text, deleted text, inserted text);
create table gene_annotation(variant_id int, transcript text, gene_symbol text, hgnc_id int, cNomen text, pNomen text, coding_effect text, is_coding int);
create table variant_history(id integer primary key, variant_id int, created text, updated text, updated_by text, acmg text, classification int, note text, hgnc_id int);
create table patient(patient_id text, family_id text);
create table variant_patient(variant_id int, patient_id text, comment text, phenotype text, hpo_ids text, rna_analysis text);`;

// the stand-in worker: variantDbWorker.ts run here, its messages handed to the page's side
const scope: { onmessage: ((e: { data: unknown }) => void) | null; postMessage: (m: unknown) => void } = { onmessage: null, postMessage: () => {} };
(globalThis as any).self = scope;
(globalThis as any).TestWorker = class {
  onmessage: ((e: { data: unknown }) => void) | null = null; onerror = null;
  constructor() { scope.postMessage = m => { const d = structuredClone(m); setTimeout(() => this.onmessage?.({ data: d })); }; }
  postMessage(m: unknown) { setTimeout(() => scope.onmessage?.({ data: m })); }
  terminate() {}
};

async function main() {
  const { default: initSqlJs } = await import('sql.js/dist/sql-wasm-inline.js') as unknown as { default: () => Promise<{ Database: new (d?: Uint8Array) => Db }> };
  const SQL = await initSqlJs();
  const make = (fill: (db: Db) => void, schema = SCHEMA) => { const db = new SQL.Database(); db.run(schema); fill(db); const b = db.export(); db.close(); return b; };

  // (1) the fields of a few variants
  const small = make(db => {
    db.run("insert into variant values (1, 'GRCh38', '17', 43094464, 43094464, 'Substitution', 'g.43094464A>G', ?, ?)", [new TextEncoder().encode('A'), new TextEncoder().encode('G')]);
    db.run("insert into variant values (2, 'hg19', 'chrMT', 100, 102, 'Deletion', 'g.100_102del', 'ACG', '')");
    db.run("insert into variant values (3, 'GRCh38', 'X', 'n/a', 5, 'Substitution', 'g.?', 'A', 'C')");
    db.run("insert into gene_annotation values (1, 'NM_007294.4', 'BRCA1', 1100, 'c.1A>G', 'p.(Met1?)', 'start_lost', 1), (1, 'NR_0001.1', 'BRCA1', 1100, 'n.5A>G', '', 'non_coding', 0)");
    db.run("insert into variant_history values (10, 1, '2024-01-01', '2024-03-01', 'b', 'PS3', 5, 'later', 1100), (11, 1, '2023-01-01', null, 'a', 'PM2', 3, 'first', null)");
    db.run("insert into patient values ('P1', 'F9')");
    db.run("insert into variant_patient values (1, 'P1', 'het', 'ph', 'HP:0000001', 'none'), (2, 'P2', '', '', '', '')");
  });
  const ps: number[] = [];
  const vs = await readVariantDb(small, 'small.db', p => ps.push(p));
  ok(vs.length === 2, `the variant without a start is left out (${vs.length})`);
  const [a, b] = vs;
  ok(a.id === 1 && a.assembly === 'GRCh38' && a.chrom === 'chr17' && a.start === 43094464 && a.end === 43094464 && a.ref === 'A' && a.alt === 'G', 'variant 1, its BLOB alleles as text');
  ok(b.assembly === 'GRCh37' && b.chrom === 'chrM' && b.ref === 'ACG' && b.alt === '', 'variant 2: hg19 is GRCh37, chrMT is chrM');
  ok(a.ann.length === 2 && a.ann[0].transcript === 'NM_007294.4' && a.ann[0].coding && !a.ann[1].coding && a.ann[0].hgnc === 1100, 'annotations');
  ok(a.history.map(h => h.note).join() === 'first,later' && a.history[1].cls === 5 && a.history[0].hgnc === null && a.history[1].hgnc === 1100, 'history oldest first');
  ok(a.patients.length === 1 && a.patients[0].family === 'F9' && a.patients[0].hpo === 'HP:0000001' && b.patients[0].family === '', 'patients and their family');
  // (2) progress
  ok(ps.length > 0 && ps[ps.length - 1] === 1 && ps.every((p, i) => !i || p >= ps[i - 1]), `progress rises to 1 (${ps.join()})`);
  // (3) not a variant database
  const fails = async (bytes: Uint8Array, re: RegExp, what: string) => {
    try { await readVariantDb(bytes, 'x.db'); ok(false, `${what}: read`); } catch (e) { ok(re.test((e as Error).message), `${what}: ${(e as Error).message}`); }
  };
  await fails(new TextEncoder().encode('not sqlite at all, just text'.repeat(40)), /not a database/, 'a text file');
  await fails(make(() => {}, 'create table other(x int);'), /no table "variant"/, 'another database');

  // (4) through the worker, in pieces
  const N = 12_001;
  const big = make(db => {
    db.run('begin');
    for (let i = 1; i <= N; i++) {
      db.run('insert into variant values (?, ?, ?, ?, ?, ?, ?, ?, ?)', [i, 'GRCh38', String(1 + (i % 3)), i * 100, i * 100, 'Substitution', `g.${i * 100}A>G`, 'A', 'G']);
      db.run('insert into variant_history (variant_id, created, classification) values (?, ?, ?)', [i, '2024-01-01', i % 6]);
    }
    db.run('commit');
  });
  await import('../src/standalone/variantDbWorker');
  const { openVariantDb } = await import('../src/standalone/variantDbClient');
  let msgs = 0;
  const vdb = await openVariantDb(Object.assign(new Blob([big]), { name: 'big.db' }), () => msgs++);
  ok(vdb.variants.length === N && vdb.variants.every((v, i) => v.id === i + 1), `${N} variants back, in order (${vdb.variants.length})`);
  ok(vdb.counts.GRCh38 === N && !vdb.counts.GRCh37, 'counts by assembly');
  ok(msgs > 0, 'progress told through the worker');
  // one assembly: nothing lifted
  const hits = await vdb.query('GRCh38', 'chr2', 100_000, 200_000);
  // (one assembly: nothing to lift)
  const want = Array.from({ length: N }, (_, i) => i + 1).filter(i => 1 + (i % 3) === 2 && i * 100 - 1 < 200_000 && i * 100 > 100_000);
  ok(hits.map(h => h.v.id).join() === want.join(), `a window's variants (${hits.length} of ${want.length})`);
  try { await openVariantDb(Object.assign(new Blob([new Uint8Array(100)]), { name: 'zero.db' })); ok(false, 'zeros read'); } catch (e) { ok(/not a database/.test((e as Error).message), `an error through the worker: ${(e as Error).message}`); }

  console.log(`variant-db-check: ${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
main();
