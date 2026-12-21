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
import { parseVcfHeader, parseVcfRecord, type VcfHeader, type VcfRecord } from '../components/sashimi/vcfModel';
import { checkRef } from './variantResolve';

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
/** a variant placed on the view's build (0-based half-open; its own coordinates when it was lifted; `minus`: lifted onto the other strand) */
export interface DbVariantHit { v: DbVariant; start: number; end: number; lifted: boolean; minus?: boolean }

/** the file names read as a variant database */
export const VARIANT_DB_EXT = /\.(db|sqlite3?)$/i;

const chrOf = (c: string) => (/^chr/i.test(c) ? `chr${c.slice(3)}` : `chr${c}`).replace(/^chrMT$/i, 'chrM');
// text, whether the column holds TEXT or a BLOB of its bytes (a database may store the alleles so)
const s = (x: unknown) => (x == null ? '' : x instanceof Uint8Array ? new TextDecoder().decode(x) : String(x));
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
      // the strand of the stretch it lifted through: its bases read reverse-complemented on this build when -1
      const minus = back.find(g => v.start >= g.from.start && v.start <= g.from.end)?.to.strand === -1;
      if (r && r.chrom.replace(/^chr/i, '') === chrom.replace(/^chr/i, '') && r.end > start && r.start - 1 < end) out.push({ v, start: r.start - 1, end: r.end, lifted: true, minus });
    }
    return out.sort((a, b) => a.start - b.start);
  }
}

/** the classes (latest entry of a variant's history): 1 benign … 5 pathogenic, 0 or none not classified */
export const VDB_CLASS: Record<number, { name: string; color: string; bg: string }> = {
  0: { name: 'not classified', color: '#64748b', bg: '#f1f5f9' }, 1: { name: 'benign', color: '#15803d', bg: '#dcfce7' }, 2: { name: 'likely benign', color: '#4d7c0f', bg: '#ecfccb' },
  3: { name: 'uncertain significance', color: '#b45309', bg: '#fef3c7' }, 4: { name: 'likely pathogenic', color: '#c2410c', bg: '#ffedd5' }, 5: { name: 'pathogenic', color: '#b91c1c', bg: '#fee2e2' },
};
/** the class of a variant now: its latest history entry's (null: never classified) */
export const latestClass = (v: DbVariant): number | null => {
  for (let i = v.history.length - 1; i >= 0; i--) if (v.history[i].cls != null) return v.history[i].cls;
  return null;
};

/** Reads the file: an error when it is not SQLite, or lacks the tables of a variant database. */
export async function openVariantDb(file: Blob & { name: string }): Promise<VariantDb> {
  // read whole, then copied into SQLite's memory: a larger file would take the tab
  if (file.size > 200e6) throw new Error(`${file.name}: over 200 MB, not read (a variant database is read whole into memory)`);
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

const VDB_HEADER_LINES = [
  '##fileformat=VCFv4.2',
  '##INFO=<ID=DBID,Number=1,Type=Integer,Description="The variant\'s id in the variant database">',
  '##INFO=<ID=CLASS,Number=1,Type=Integer,Description="Its latest classification in the database (1 benign, 2 likely benign, 3 uncertain significance, 4 likely pathogenic, 5 pathogenic; 0 not classified)">',
  '##INFO=<ID=DBG,Number=1,Type=String,Description="Its genomic name in the database, on its own assembly">',
  '##INFO=<ID=DBREF,Number=1,Type=String,Description="The bases the database stores as deleted, when the genome holds others there (REF drawn from the genome)">',
  '##INFO=<ID=GREF,Number=1,Type=String,Description="With DBREF: the bases the genome holds over the variant\'s span">',
  '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
];
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
const revComp = (s: string) => [...s.toUpperCase()].reverse().map(b => COMP[b] ?? 'N').join('');

/**
 * The database as a VCF file without samples (vcf.ts's VcfFile, as the viewer reads it): a record a variant over a window,
 * its alleles written on the view's build from the reference (a deletion, duplication or delins anchored on the base
 * before it, as VCF does), so that the variants get the VCF tracks' consequences, filters, protein view and panel. Each
 * record knows its variant (variantOf), whose history and patients the panel shows.
 */
export class VariantDbVcf {
  readonly header: VcfHeader = parseVcfHeader(VDB_HEADER_LINES);
  readonly info: { name: string; samples: string[]; mode: 'whole'; annotation: null; records: number };
  private byRecord = new WeakMap<VcfRecord, DbVariant>();
  /** the variants whose stored bases the genome contradicts, met so far (a window at a time): id → build */
  readonly refMismatch = new Set<number>();
  /** told when that set grows */
  onRefMismatch: ((n: number) => void) | null = null;
  constructor(readonly db: VariantDb, private refAt: (chrom: string, start: number, end: number) => Promise<string | null>) {
    this.info = { name: db.name, samples: [], mode: 'whole', annotation: null, records: db.variants.length };
  }
  variantOf(rec: VcfRecord): DbVariant | null { return this.byRecord.get(rec) ?? null; }
  async records(build: GenomeBuild, chrom: string, start: number, end: number): Promise<{ records: VcfRecord[]; capped: boolean }> {
    const hits = await this.db.query(build, chrom, start, end);
    if (!hits.length) return { records: [], capped: false };
    // the reference over them all and a base each side (the anchors)
    const a = Math.max(0, Math.min(...hits.map(h => h.start)) - 1), b = Math.max(...hits.map(h => h.end)) + 1;
    const seq = (await this.refAt(chrom, a, b))?.toUpperCase() ?? null;
    const base = (p1: number) => (seq ? seq[p1 - 1 - a] ?? 'N' : 'N');
    const bases = (s1: number, e1: number) => (seq ? seq.slice(s1 - 1 - a, e1 - a) : '');
    const out: VcfRecord[] = [];
    for (const h of hits) {
      const v = h.v, s1 = h.start + 1, e1 = h.end, t = v.type.toLowerCase();
      // the bases the database gives, turned when the lift put them on the other strand
      const flip = !!h.minus, turn = (x: string) => (flip ? revComp(x) : x.toUpperCase());
      const ins = turn(v.alt).replace(/[^ACGTN]/g, '');
      // the bases the database stores as there, checked against the genome's: a variant that disagrees is kept, drawn on
      // the genome's bases, marked (INFO DBREF, as stored) and counted
      const stored = v.ref.toUpperCase(), there = !seq || t.startsWith('ins') ? '' : bases(s1, Math.max(s1, e1));
      const refBad = !!there && /^[ACGTN]+$/.test(stored) && !!checkRef(turn(stored), there);
      let pos: number, ref: string, alt: string;
      // a substitution of several bases (an MNV) over all of them
      if (t.startsWith('sub')) { pos = s1; ref = seq ? bases(s1, Math.max(s1, e1)) : v.ref.toUpperCase(); alt = ins; }
      else if (t.startsWith('dup')) { pos = e1; ref = base(e1); alt = ref + bases(s1, e1); }
      else if (t.startsWith('ins')) { pos = s1; ref = base(s1); alt = ref + ins; }
      else if (t.startsWith('delins')) { pos = s1 - 1; ref = base(s1 - 1) + bases(s1, e1); alt = base(s1 - 1) + ins; }
      else { pos = s1 - 1; ref = base(s1 - 1) + bases(s1, e1); alt = base(s1 - 1); }
      if (!seq && !t.startsWith('sub')) continue;   // an indel needs its anchor base
      if (!ref || !alt || ref === alt || /[^ACGTN]/.test(ref + alt)) continue;
      const rec = parseVcfRecord(`${chrom}\t${pos}\t.\t${ref}\t${alt}\t.\tPASS\tDBID=${v.id};CLASS=${latestClass(v) ?? 0};DBG=${v.assembly}:${v.chrom}:${v.g.replace(/[;=\s]/g, '_')}${refBad ? `;DBREF=${stored};GREF=${there}` : ''}`);
      if (!rec) continue;
      if (refBad && !this.refMismatch.has(v.id)) { this.refMismatch.add(v.id); this.onRefMismatch?.(this.refMismatch.size); }
      this.byRecord.set(rec, v);
      out.push(rec);
    }
    return { records: out.sort((x, y) => x.pos - y.pos), capped: false };
  }
}
