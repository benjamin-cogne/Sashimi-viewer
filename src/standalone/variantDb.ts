/**
 * A laboratory's variant database (SQLite: tables variant, gene_annotation, variant_history, variant_patient,
 * patient), dropped on the page and read here with sql.js (SQLite compiled to WebAssembly), whole, into memory: a few
 * thousand variants load in well under a second, and a window's variants are then a lookup. Nothing is sent anywhere.
 *
 * Coordinates are HGVS-style, 1-based inclusive (variant.start / end, `g.` name); each variant carries its assembly
 * (GRCh37 or GRCh38). The viewer asks on its build: variants of the other one are lifted over (Ensembl's assembly map,
 * liftover.ts) and keep their own names.
 */
import type { GenomeBuild } from './ensembl';
import { liftSegments, liftRange } from './liftover';

export interface DbAnnotation { transcript: string; gene: string; hgnc: number | null; c: string; p: string; effect: string; coding: boolean }
export interface DbHistory { created: string; updated: string; by: string; acmg: string; cls: number | null; note: string; hgnc: number | null }
export interface DbPatient { id: string; family: string; comment: string; phenotype: string; hpo: string; rna: string; created: string; by: string; hgnc: number | null }
export interface DbVariant {
  id: number;
  assembly: GenomeBuild;
  /** chr-prefixed */
  chrom: string;
  /** 1-based, inclusive, as stored */
  start: number; end: number;
  type: string; g: string; ref: string; alt: string;
  ann: DbAnnotation[];
  /** oldest first */
  history: DbHistory[];
  patients: DbPatient[];
}
/** a variant placed on the view's build (0-based half-open; its own coordinates when it was lifted) */
export interface DbVariantHit { v: DbVariant; start: number; end: number; lifted: boolean }

/** the file names read as a variant database */
export const VARIANT_DB_EXT = /\.(db|sqlite3?)$/i;

const chrOf = (c: string) => (/^chr/i.test(c) ? `chr${c.slice(3)}` : `chr${c}`).replace(/^chrMT$/i, 'chrM');
const s = (x: unknown) => (x == null ? '' : String(x));
const n = (x: unknown) => (x == null || x === '' ? null : Number(x));

export class VariantDb {
  readonly name: string;
  readonly variants: DbVariant[];
  /** assembly → chromosome → variants sorted by start */
  private index = new Map<GenomeBuild, Map<string, DbVariant[]>>();
  constructor(name: string, variants: DbVariant[]) {
    this.name = name; this.variants = variants;
    for (const v of variants) {
      let a = this.index.get(v.assembly); if (!a) this.index.set(v.assembly, a = new Map());
      let l = a.get(v.chrom); if (!l) a.set(v.chrom, l = []);
      l.push(v);
    }
    for (const a of this.index.values()) for (const l of a.values()) l.sort((x, y) => x.start - y.start);
  }
  get counts(): Partial<Record<GenomeBuild, number>> {
    const out: Partial<Record<GenomeBuild, number>> = {};
    for (const v of this.variants) out[v.assembly] = (out[v.assembly] ?? 0) + 1;
    return out;
  }
  /** the variants of one assembly over [start, end) 0-based (a variant of 1-based [s, e] overlaps when s - 1 < end and e > start) */
  private on(asm: GenomeBuild, chrom: string, start: number, end: number): DbVariant[] {
    const l = this.index.get(asm)?.get(chrOf(chrom));
    if (!l) return [];
    // the longest stored variant bounds how far left one may start and still reach the window
    let lo = 0, hi = l.length;
    const from = start - 1_000_000;
    while (lo < hi) { const m = (lo + hi) >> 1; if (l[m].start < from) lo = m + 1; else hi = m; }
    const out: DbVariant[] = [];
    for (let i = lo; i < l.length && l[i].start - 1 < end; i++) if (l[i].end > start) out.push(l[i]);
    return out;
  }
  /** the variants over [start, end) (0-based) of `build`, those of the other assembly lifted to it */
  async query(build: GenomeBuild, chrom: string, start: number, end: number, signal?: AbortSignal): Promise<DbVariantHit[]> {
    const out: DbVariantHit[] = this.on(build, chrom, start, end).map(v => ({ v, start: v.start - 1, end: v.end, lifted: false }));
    const other: GenomeBuild = build === 'GRCh38' ? 'GRCh37' : 'GRCh38';
    if (!this.index.get(other)?.size) return out;
    // the window on the other assembly, then each of its variants back on this one
    const there = liftRange(await liftSegments(build, other, chrom, start + 1, end, signal), start + 1, end);
    if (!there) return out;
    const vs = this.on(other, there.chrom, there.start - 1, there.end);
    if (!vs.length) return out;
    const back = await liftSegments(other, build, there.chrom, Math.min(...vs.map(v => v.start)), Math.max(...vs.map(v => v.end)), signal);
    for (const v of vs) {
      const r = liftRange(back, v.start, v.end);
      if (r && r.chrom.replace(/^chr/i, '') === chrom.replace(/^chr/i, '') && r.end > start && r.start - 1 < end) out.push({ v, start: r.start - 1, end: r.end, lifted: true });
    }
    return out.sort((a, b) => a.start - b.start);
  }
}

/** the class of a variant now: its latest history entry's (null: never classified) */
export const latestClass = (v: DbVariant): number | null => {
  for (let i = v.history.length - 1; i >= 0; i--) if (v.history[i].cls != null) return v.history[i].cls;
  return null;
};

/** Reads the file: an error when it is not SQLite, or lacks the tables of a variant database. */
export async function openVariantDb(file: Blob & { name: string }): Promise<VariantDb> {
  const { default: initSqlJs } = await import('sql.js/dist/sql-wasm-inline.js') as unknown as { default: (o?: object) => Promise<SqlJs> };
  const SQL = await initSqlJs();
  const db = new SQL.Database(new Uint8Array(await file.arrayBuffer()));
  try {
    const tables = new Set((db.exec("select name from sqlite_master where type = 'table'")[0]?.values ?? []).map(r => String(r[0])));
    for (const t of ['variant', 'gene_annotation', 'variant_history']) if (!tables.has(t)) throw new Error(`${file.name}: no table "${t}" (not a variant database)`);
    const rows = (sql: string) => db.exec(sql)[0]?.values ?? [];
    const cols = (t: string) => new Set(rows(`pragma table_info("${t}")`).map(r => String(r[1])));
    const byId = new Map<number, DbVariant>();
    for (const r of rows('select variant_id, assembly, chromosome, start, end, type, gNomen, deleted, inserted from variant')) {
      const asm = /37|hg19/i.test(s(r[1])) ? 'GRCh37' : 'GRCh38';
      byId.set(Number(r[0]), { id: Number(r[0]), assembly: asm, chrom: chrOf(s(r[2])), start: Number(r[3]), end: Number(r[4]), type: s(r[5]), g: s(r[6]), ref: s(r[7]), alt: s(r[8]), ann: [], history: [], patients: [] });
    }
    for (const r of rows('select variant_id, transcript, gene_symbol, hgnc_id, cNomen, pNomen, coding_effect, is_coding from gene_annotation')) {
      byId.get(Number(r[0]))?.ann.push({ transcript: s(r[1]), gene: s(r[2]), hgnc: n(r[3]), c: s(r[4]), p: s(r[5]), effect: s(r[6]), coding: !!Number(r[7]) });
    }
    const hc = cols('variant_history');
    for (const r of rows(`select variant_id, created, updated, updated_by, acmg, classification, note, ${hc.has('hgnc_id') ? 'hgnc_id' : 'null'} from variant_history order by coalesce(updated, created), id`)) {
      byId.get(Number(r[0]))?.history.push({ created: s(r[1]), updated: s(r[2]), by: s(r[3]), acmg: s(r[4]), cls: n(r[5]), note: s(r[6]), hgnc: n(r[7]) });
    }
    if (tables.has('variant_patient')) {
      const pc = cols('variant_patient'), fam = tables.has('patient');
      const opt = (c: string) => (pc.has(c) ? `vp.${c}` : 'null');
      for (const r of rows(`select vp.variant_id, vp.patient_id, ${fam ? 'p.family_id' : 'null'}, vp.comment, vp.phenotype, vp.hpo_ids, vp.rna_analysis, ${opt('created')}, ${opt('created_by')}, ${opt('hgnc_id')}
          from variant_patient vp${fam ? ' left join patient p on p.patient_id = vp.patient_id' : ''}`)) {
        byId.get(Number(r[0]))?.patients.push({ id: s(r[1]), family: s(r[2]), comment: s(r[3]), phenotype: s(r[4]), hpo: s(r[5]), rna: s(r[6]), created: s(r[7]), by: s(r[8]), hgnc: n(r[9]) });
      }
    }
    return new VariantDb(file.name, [...byId.values()].filter(v => Number.isFinite(v.start) && Number.isFinite(v.end)));
  } finally { db.close(); }
}

interface SqlJs { Database: new (data: Uint8Array) => { exec(sql: string): { columns: string[]; values: unknown[][] }[]; close(): void } }
