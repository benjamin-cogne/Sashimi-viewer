/**
 * A page opened on a JSON configuration, written by hand or by a laboratory's own software, as igv.js takes one:
 *
 *   sashimi-viewer.html#config=run42/P1.json
 *
 *   { "genome": "hg38", "locus": "BRCA1",
 *     "tracks": [{ "name": "Patient", "url": "P1.bam", "indexURL": "P1.bam.bai", "library": "rna" },
 *                { "url": "family.vcf.gz" }],
 *     "sashimi": { "introns": "none", "protein": true, "knownVariants": ["NM_007294.4:c.5123C>A"] } }
 *
 * `genome`, `locus`, `tracks`, `url`, `indexURL`, `name`, `type` and `format` are igv.js's words with igv.js's meaning; what is
 * the viewer's own is under `sashimi`. A value that cannot be right stops the page with all that is wrong, each by its path
 * (`tracks[1].url`); an option the viewer does not have is not an error (an igv.js configuration holds many), but is listed.
 * Relative URLs are taken from the configuration's own address. docs/config.md describes it for users.
 */
import type { ViewerSettings } from '../components/SashimiViewer';
import type { LibraryStrand } from '../components/sashimi/types';
import type { GenomeBuild } from './ensembl';
import type { LinkFile } from './link';
import { fileKindOf } from './fileKinds';
import { MAPQ_THRESHOLDS } from './coverage';

/** A track to open: a file at a URL, and what the configuration says of an RNA / DNA library. */
export interface ConfigTrack extends LinkFile { library?: 'rna' | 'dna'; strand?: LibraryStrand }
export interface ViewerConfig {
  build: GenomeBuild;
  /** genes or places to open, a view each */
  loci: string[];
  tracks: ConfigTrack[];
  knownVariants: { text: string; label: string }[];
  settings: Partial<ViewerSettings>;
  /** what was read but does nothing here, a phrase each */
  ignored: string[];
}

/** igv.js's genome identifiers of the two human builds, and the viewer's own names */
const GENOMES: Record<string, GenomeBuild> = { hg38: 'GRCh38', hg38_1kg: 'GRCh38', grch38: 'GRCh38', hg19: 'GRCh37', grch37: 'GRCh37', b37: 'GRCh37', '1kg_v37': 'GRCh37' };
/** igv.js tracks the viewer draws by itself */
const OWN_TRACKS = new Set(['sequence', 'ruler', 'ideogram']);

type Obj = Record<string, unknown>;
const isObj = (x: unknown): x is Obj => !!x && typeof x === 'object' && !Array.isArray(x);
const show = (x: unknown) => { const t = JSON.stringify(x) ?? String(x); return t.length > 40 ? `${t.slice(0, 39)}…` : t; };

/** Whether a JSON text is a configuration rather than a session file or something else. */
export function isConfig(text: string): boolean {
  try { const j = JSON.parse(text); return isObj(j) && !('app' in j) && ('genome' in j || 'reference' in j || 'tracks' in j); } catch { return false; }
}

/** Reads a configuration found at `base` (null: a file of this computer, its URLs then have to be whole). Throws with every error, a line each. */
export function parseConfig(text: string, base: string | null): ViewerConfig {
  let raw: unknown;
  try { raw = JSON.parse(text); } catch (e: any) { throw new Error(`not valid JSON: ${e?.message ?? e}`); }
  if (!isObj(raw)) throw new Error('a configuration is a JSON object: { "genome": "hg38", "tracks": [ … ] }');
  const errors: string[] = [], ignored: string[] = [];
  const bad = (path: string, want: string, got: unknown) => { errors.push(`${path}: ${want}${got === undefined ? '' : `, not ${show(got)}`}`); };
  const others = (o: Obj, known: string[], path: string) => { for (const k of Object.keys(o)) if (!known.includes(k)) ignored.push(`${path}${k}`); };
  const text1 = (o: Obj, k: string, path: string): string | undefined => {
    if (o[k] == null) return undefined;
    if (typeof o[k] === 'string' && (o[k] as string).trim()) return (o[k] as string).trim();
    bad(`${path}${k}`, 'a text', o[k]); return undefined;
  };
  const oneOf = <T extends string>(o: Obj, k: string, path: string, list: readonly T[]): T | undefined => {
    if (o[k] == null) return undefined;
    const v = typeof o[k] === 'string' ? list.find(x => x === (o[k] as string).trim().toLowerCase()) : undefined;
    if (!v) bad(`${path}${k}`, `one of ${list.map(x => `"${x}"`).join(', ')}`, o[k]);
    return v;
  };
  others(raw, ['genome', 'reference', 'locus', 'tracks', 'sashimi'], '');

  // ---- genome: always asked for, a wrong build shows the wrong gene without a word ----
  const ref = raw.reference, genome = raw.genome ?? (isObj(ref) ? ref.id : ref);
  const build = typeof genome === 'string' ? GENOMES[genome.trim().toLowerCase()] : undefined;
  if (genome == null && ref == null) errors.push('genome: missing, "hg38" or "hg19"');
  else if (!build) bad(raw.genome != null ? 'genome' : 'reference', '"hg38" or "hg19" (another genome is opened from its FASTA and GFF3 files, not from a configuration yet)', genome);

  // ---- locus ----
  const loci: string[] = [];
  if (raw.locus != null) (Array.isArray(raw.locus) ? raw.locus : [raw.locus]).forEach((l, i) => {
    if (typeof l !== 'string' || !l.trim()) bad(Array.isArray(raw.locus) ? `locus[${i}]` : 'locus', 'a gene ("BRCA1") or a place ("chr17:43,044,295-43,125,483")', l);
    else if (l.trim().toLowerCase() === 'all') ignored.push('locus "all" (the whole genome has no view here)');
    else loci.push(l.trim());
  });

  // ---- tracks ----
  const tracks: ConfigTrack[] = [];
  const urlOf = (o: Obj, k: string, path: string): string | undefined => {
    const v = text1(o, k, path);
    if (!v) return undefined;
    let u: URL;
    try { u = new URL(v, base ?? undefined); } catch { errors.push(`${path}${k}: ${base ? `not a URL: ${show(v)}` : `a relative address (${show(v)}) in a configuration opened from this computer: give the whole URL (https://…)`}`); return undefined; }
    if (!/^https?:$/.test(u.protocol)) { bad(`${path}${k}`, 'an http(s) URL', v); return undefined; }
    return u.toString();
  };
  if (raw.tracks != null && !Array.isArray(raw.tracks)) bad('tracks', 'a list', raw.tracks);
  else (raw.tracks as unknown[] | undefined ?? []).forEach((t, i) => {
    const at = `tracks[${i}]`, path = `${at}.`;
    if (!isObj(t)) { bad(at, 'an object with a "url"', t); return; }
    const type = typeof t.type === 'string' ? t.type.toLowerCase() : '';
    if (OWN_TRACKS.has(type)) return;
    const name = text1(t, 'name', path);
    if (t.url == null) { errors.push(`${path}url: missing`); return; }
    const url = urlOf(t, 'url', path), index = urlOf(t, t.indexURL != null || t.indexUrl == null ? 'indexURL' : 'indexUrl', path);
    if (!url) return;
    // what the file is: `format`, else its extension
    const file = new URL(url).pathname.toLowerCase(), said = typeof t.format === 'string' ? t.format.trim().toLowerCase().replace(/^\./, '') : '';
    const format = said || /\.(bam|cram|vcf)(\.b?gz)?$/.exec(file)?.[1] || (fileKindOf(file) ? 'own' : '');
    if (!['bam', 'cram', 'vcf', 'own'].includes(format)) {
      const what = said || type || /\.([a-z0-9]+(\.b?gz)?)$/.exec(file)?.[1] || 'of an unknown format';
      ignored.push(`${at}${name ? ` "${name}"` : ''} (${what}: a configuration opens BAM, CRAM and VCF files; give "format" when the URL has no extension)`);
      return;
    }
    const vcf = format === 'vcf';
    // known words with nothing to do here are not listed as ignored: said once in the documentation
    others(t, ['name', 'type', 'format', 'url', 'indexURL', 'indexUrl', 'indexed', 'sourceType', ...(vcf ? [] : ['library', 'strand'])], path);
    tracks.push({ url, ...(index ? { index } : {}), ...(name ? { name } : {}), ...(format === 'own' ? {} : { format: format as 'bam' | 'cram' | 'vcf' }),
      ...(vcf ? {} : { library: oneOf(t, 'library', path, ['rna', 'dna'] as const), strand: oneOf(t, 'strand', path, ['reverse', 'forward', 'unstranded'] as const) }) });
  });

  // ---- the viewer's own options ----
  const settings: Partial<ViewerSettings> = {}, knownVariants: ViewerConfig['knownVariants'] = [];
  const own = raw.sashimi;
  if (own != null && !isObj(own)) bad('sashimi', 'an object', own);
  else if (isObj(own)) {
    const p = 'sashimi.', seen = ['knownVariants'];
    const on = (k: string, set: (v: boolean) => void) => { seen.push(k); if (own[k] == null) return; if (typeof own[k] === 'boolean') set(own[k] as boolean); else bad(p + k, 'true or false', own[k]); };
    const num = (k: string, lo: number, hi: number, set: (v: number) => void, whole = true) => {
      seen.push(k); const v = own[k];
      if (v == null) return;
      if (typeof v === 'number' && v >= lo && v <= hi && (!whole || Number.isInteger(v))) set(v); else bad(p + k, `a ${whole ? 'whole ' : ''}number from ${lo} to ${hi}`, v);
    };
    const pick = <T extends string>(k: string, list: readonly T[], set: (v: T) => void) => { seen.push(k); const v = oneOf(own, k, p, list); if (v) set(v); };
    /** true, false, or one of the words that also switch it on */
    const onOr = <T extends string>(k: string, list: readonly T[], set: (v: boolean, word?: T) => void) => {
      seen.push(k); const v = own[k];
      if (v == null) return;
      const w = typeof v === 'string' ? list.find(x => x === v.trim().toLowerCase()) : undefined;
      if (typeof v === 'boolean') set(v); else if (w) set(true, w); else bad(p + k, `true, false or ${list.map(x => `"${x}"`).join(' or ')}`, v);
    };
    pick('introns', ['real', 'equal', 'none'] as const, v => { settings.equalIntrons = v === 'equal'; settings.noIntrons = v === 'none'; });
    on('protein', v => { settings.vcfProtein = v; });
    onOr('clinvar', ['vus'] as const, (v, w) => { settings.clinvar = v; settings.clinvarVus = !!w; });
    onOr('conservation', ['phylop', 'phastcons'] as const, (v, w) => { settings.conservation = v; if (w) settings.consScore = w; });
    on('multiz', v => { settings.multiz = v; });
    on('cadd', v => { settings.caddTrack = v; });
    on('regulatory', v => { settings.regulatory = v; });
    on('commonSnps', v => { settings.commonSnps = v; });
    on('allTranscripts', v => { settings.allTranscripts = v; });
    seen.push('transcript'); { const v = text1(own, 'transcript', p); if (v) settings.transcriptId = v; }
    on('reads', v => { settings.reads = v; });
    on('strands', v => { settings.strands = v; });
    on('methylation', v => { settings.methylation = v; });
    on('secondary', v => { settings.secondary = v; });
    on('intronRetention', v => { settings.intronRetention = v; });
    pick('arcLabels', ['reads', 'usage'] as const, v => { settings.arcLabels = v; });
    num('minJunctionReads', 1, 100_000, v => { settings.minJunctionReads = v; settings.minJunctionReadsSet = true; });
    num('minUsage', 0, 100, v => { settings.minUsagePct = v; }, false);
    pick('depthAxis', ['shared', 'own', 'relative'] as const, v => { settings.depthAxis = v; });
    seen.push('minMapq');
    if (own.minMapq != null) { if ((MAPQ_THRESHOLDS as readonly unknown[]).includes(own.minMapq)) settings.minMapq = own.minMapq as number; else bad(`${p}minMapq`, `one of ${MAPQ_THRESHOLDS.join(', ')}`, own.minMapq); }
    others(own, seen, p);
    if (own.knownVariants != null && !Array.isArray(own.knownVariants)) bad(`${p}knownVariants`, 'a list', own.knownVariants);
    else (own.knownVariants as unknown[] | undefined ?? []).forEach((v, i) => {
      const at = `${p}knownVariants[${i}]`;
      if (typeof v === 'string' && v.trim()) knownVariants.push({ text: v.trim(), label: '' });
      else if (isObj(v) && typeof v.variant === 'string' && v.variant.trim()) { knownVariants.push({ text: v.variant.trim(), label: text1(v, 'label', `${at}.`) ?? '' }); others(v, ['variant', 'label'], `${at}.`); }
      else bad(at, 'a variant ("NM_007294.4:c.5123C>A") or { "variant": …, "label": … }', v);
    });
  }
  if (errors.length || !build) throw new Error(errors.join('\n'));
  return { build, loci, tracks, knownVariants, settings, ignored };
}
