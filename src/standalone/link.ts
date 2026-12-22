/**
 * Deep links: another tool (a variant interpretation site such as MobiDetails, a report generator,
 * a database export) can open the viewer on a variant or a locus. The parameters travel in the URL
 * fragment (`#variant=…`), which never reaches a server log, or in the query string.
 *
 *   #variant=NC_000017.11:g.43094464G>A&label=BRCA1%20c.5266dupC&pad=100
 *
 *   variant   HGVS g. with an NC_ accession (its version gives the build), `chr17:g.43094464G>A`,
 *             a pseudo-VCF `17-43094464-G-A` / `chr17:43094464:G:A`, or a bare `chr17:43094464`.
 *             Several separated by commas. Deletions / duplications draw as bands.
 *   locus     A position or interval (`chr17:43094464`, `chr17:43000000-43100000`) to show, when the
 *             window should not be derived from the variants.
 *   pad       Flank in bp around a point variant or position (default 100).
 *   label     Text drawn next to the marker (c. / p. notation); one per variant, separated by commas.
 *             A `+` before a digit or `*` is kept (`c.157+5G>A`, `c.*12`); any other `+` is a space, as a
 *             form-encoded link writes it (`label=BRCA1+c.5266dupC`). `%2B` is always a plus.
 *   gene      Symbol used when no RefSeq gene covers the locus (fallback lookup).
 *   build     GRCh38 (default) or GRCh37; only needed when no variant carries an accession.
 *   reads     `1` opens with the reads track on (off by default).
 *   bam, cram, file
 *             An alignment file at a URL (remote.ts), read by HTTP Range requests; repeat the parameter for
 *             several (`file` takes any kind the viewer reads). Relative URLs are taken from the page's own
 *             address (`bam=data/P1.bam` beside a hosted page). A URL carrying its own query string (a
 *             pre-signed link) is percent-encoded so that its `&` and `=` stay in it.
 *   index     The index of each file, in the same order, when it is not beside it (x.bam.bai or x.bai).
 *   name      The sample name of each file, in the same order (else the file name).
 *   config    A JSON configuration at a URL (config.ts): its genome, tracks and options. A `variant` or `locus` (a gene
 *             symbol too) beside it says where to open in place of the configuration's own locus.
 *
 * Files may come with or without a locus. A link naming no file waits for the user's files, then opens
 * the view on the requested window. Files on the page's own server open by themselves; files on another
 * server are opened once the user agrees (a link could otherwise show another server's data as theirs).
 */
import type { KnownVariant } from '../components/sashimi/types';
import { kindOfVcfAllele, parseHgvsGenomic, normalizeChrom } from '../components/sashimi/knownVariants';
import { parseLocus } from '../components/sashimi/geometry';
import type { GenomeBuild } from './ensembl';

export interface LinkRequest {
  build: GenomeBuild;
  /** the build was said (`build`, or a variant's accession), not the default */
  buildSaid: boolean;
  /** Variants to draw (0-based half-open, as the viewer's known-variant layer expects). */
  variants: KnownVariant[];
  /** Window to open, 1-based inclusive. */
  view: { chrom: string; start: number; end: number };
  /** Point or interval the locus label points at, 1-based inclusive. */
  mark: { chrom: string; start: number; end: number };
  pad: number;
  gene?: string;
  reads: boolean;
}

const DEFAULT_PAD = 100;
const MAX_PAD = 5_000_000;
const padOf = (p: URLSearchParams) => { const n = Number(p.get('pad')); return Number.isFinite(n) && n > 0 ? Math.min(MAX_PAD, Math.round(n)) : DEFAULT_PAD; };

/**
 * The parameters of a fragment or query string. URLSearchParams reads `+` as a space (form encoding), which turned the
 * intronic offset of `c.157+5G>A`, typed as is in a link, into `c.157 5G>A`: a `+` before a digit or `*` (an HGVS offset,
 * a 3′ UTR position) is kept as a plus.
 */
const params = (text: string) => new URLSearchParams(text.replace(/\+(?=[0-9*])/g, '%2B'));
function readParams(hash: string, search: string): URLSearchParams {
  const h = hash.replace(/^#\/?/, '');
  const p = params(h.includes('=') ? h : '');
  if (!LINK_KEYS.some(k => p.has(k))) return params(search.replace(/^\?/, ''));
  return p;
}
/** a fragment holding one of these is the link (else the query string is) */
const LINK_KEYS = ['variant', 'variants', 'locus', 'region', 'pos', 'bam', 'cram', 'vcf', 'file', 'config'];

/** An alignment file named by a link: its URL as written (relative or absolute), its index and sample name when given. */
export interface LinkFile { url: string; index?: string; name?: string; /** what it is, when its URL has no extension to tell */ format?: 'bam' | 'cram' | 'vcf' }

/**
 * The configuration a link names (`config`), and what is typed beside it: the place to open (`locus`: a gene symbol or
 * coordinates) and the variants parseLink cannot place alone (`NM_007294.4:c.5123C>A`), read once the genome is known.
 */
export function parseConfigLink(hash: string, search: string): { url: string; locus?: string; variants: { text: string; label: string }[]; pad: number } | null {
  const p = readParams(hash, search), url = p.get('config')?.trim();
  if (!url) return null;
  const labels = (p.get('label') || '').split(',').map(s => s.trim());
  const variants = (p.get('variant') || p.get('variants') || '').split(',').map((v, i) => ({ text: v.trim(), label: labels[i] ?? '' }))
    .filter(v => v.text && !variantOf(v.text, 0, undefined, ''));
  return { url, locus: p.get('locus')?.trim() || undefined, variants, pad: padOf(p) };
}

/** The files a link names (`bam`, `cram`, `vcf`, `file`, in their order; `index` and `name` matched by position). */
export function parseLinkFiles(hash: string, search: string): LinkFile[] {
  // read without the `+` repair of params(): a `+` in a URL is the URL's own
  const h = hash.replace(/^#\/?/, '');
  let p = new URLSearchParams(h.includes('=') ? h : '');
  if (!LINK_KEYS.some(k => p.has(k))) p = new URLSearchParams(search.replace(/^\?/, ''));
  const urls = [...p.entries()].filter(([k, v]) => (k === 'bam' || k === 'cram' || k === 'vcf' || k === 'file') && v.trim()).map(([, v]) => v.trim());
  const indexes = p.getAll('index').map(s => s.trim()), names = p.getAll('name').map(s => s.trim());
  return urls.map((url, i) => ({ url, index: indexes[i] || undefined, name: names[i] || undefined }));
}

/** Pseudo-VCF `17-43094464-G-A`, `chr17:43094464:G:A`, `17 43094464 G A` (1-based position). */
function parsePseudoVcf(text: string): { chrom: string; pos: number; ref: string; alt: string } | null {
  const m = text.trim().match(/^(?:chr)?([0-9]{1,2}|X|Y|MT|M)[-:\s_]+(\d+)[-:\s_]+([ACGTN]+)[-:\s_]+([ACGTN]+)$/i);
  if (!m) return null;
  const chrom = normalizeChrom(m[1]);
  return chrom ? { chrom, pos: Number(m[2]), ref: m[3].toUpperCase(), alt: m[4].toUpperCase() } : null;
}

function variantOf(text: string, index: number, label: string | undefined, fallbackChrom: string): KnownVariant | null {
  const t = text.trim();
  if (!t) return null;
  const hgvs = parseHgvsGenomic(t, fallbackChrom);
  if (hgvs && hgvs.chrom) {
    // a substitution names both bases: its VCF allele without the reference (indels need it: variantResolve.ts)
    const sub = /g\.(\d+)([ACGT])>([ACGT])(?![ACGT])/i.exec(t);
    const vcf = sub && hgvs.kind === 'snv' ? { pos: Number(sub[1]), ref: sub[2].toUpperCase(), alt: sub[3].toUpperCase() } : undefined;
    return { id: `link${index}`, kind: hgvs.kind, chrom: hgvs.chrom, start: hgvs.start, end: hgvs.end, label: label || hgvs.label, text: t, source: 'indication', build: hgvs.build, ...(vcf ? { vcf } : {}) };
  }
  const vcf = parsePseudoVcf(t);
  if (vcf) {
    // VCF anchors indels on the base before the event; the affected span is the reference allele
    const isSnv = vcf.ref.length === 1 && vcf.alt.length === 1;
    const start = isSnv ? vcf.pos - 1 : vcf.pos;
    const end = Math.max(start + 1, vcf.pos - 1 + vcf.ref.length);
    const kind = kindOfVcfAllele(vcf.ref, vcf.alt);
    return { id: `link${index}`, kind, chrom: vcf.chrom, start, end, label: label || `${vcf.chrom}:${vcf.pos} ${vcf.ref}>${vcf.alt}`, text: t, source: 'indication', build: null, vcf: { pos: vcf.pos, ref: vcf.ref, alt: vcf.alt } };
  }
  const locus = parseLocus(t);
  if (locus) {
    const point = locus.start === locus.end;
    return { id: `link${index}`, kind: point ? 'snv' : 'other', chrom: locus.chrom, start: locus.start - 1, end: locus.end, label: label || `${locus.chrom}:${locus.start.toLocaleString('en-US')}${point ? '' : `-${locus.end.toLocaleString('en-US')}`}`, text: t, source: 'indication', build: null };
  }
  return null;
}

/**
 * A variant of interest typed by the user: a locus (chr17:43,094,464 or chr17:43,094,464-43,094,470), an HGVS
 * genomic notation (NC_000017.11:g.43094464A>G, chr17:g.43094464A>G) or a VCF-like line (chr17 43094464 A G).
 * `label` is the text drawn next to it (a gene and protein change, say); null when nothing parses.
 */
export function variantOfInterest(text: string, label: string, id: string): KnownVariant | null {
  const v = variantOf(text, 0, label.trim() || undefined, '');
  return v ? { ...v, id } : null;
}

/** The request carried by the page URL, or null when there is none (or nothing parses). */
export function parseLink(hash: string, search: string): LinkRequest | null {
  const p = readParams(hash, search);
  const variantText = p.get('variant') || p.get('variants') || '';
  const locusText = p.get('locus') || p.get('region') || p.get('pos') || '';
  if (!variantText && !locusText) return null;

  const pad = padOf(p);
  const labels = (p.get('label') || '').split(',').map(s => s.trim());
  const locus = locusText ? parseLocus(locusText) : null;
  const fallbackChrom = locus?.chrom ?? '';
  const variants = variantText.split(',').map((v, i) => variantOf(v, i + 1, labels[i] || undefined, fallbackChrom)).filter((v): v is KnownVariant => !!v);
  if (!variants.length && !locus) return null;

  const buildParam = (p.get('build') || p.get('genome') || '').toUpperCase();
  const said: GenomeBuild | undefined = /37|19/.test(buildParam) ? 'GRCh37' : /38/.test(buildParam) ? 'GRCh38' : variants.find(v => v.build)?.build ?? undefined;
  const build: GenomeBuild = said ?? 'GRCh38';
  // The build warning of the tooltip is for notations that disagree with the page build
  for (const v of variants) if (v.build === build) v.build = null;

  let mark: LinkRequest['mark'];
  if (locus) mark = { chrom: locus.chrom, start: locus.start, end: locus.end };
  else {
    const chrom = variants[0].chrom;
    const same = variants.filter(v => v.chrom === chrom);
    mark = { chrom, start: Math.min(...same.map(v => v.start)) + 1, end: Math.max(...same.map(v => v.end)) };
  }
  // The window is the mark plus the flank on each side, for a single base as for a band
  const view = { chrom: mark.chrom, start: Math.max(1, mark.start - pad), end: mark.end + pad };

  const gene = (p.get('gene') || '').trim() || undefined;
  const reads = /^(1|true|yes|on)$/i.test(p.get('reads') || '');
  return { build, buildSaid: !!said, variants, view, mark, pad, gene, reads };
}

/** One line describing the request, for the waiting notice. */
export function describeLink(req: LinkRequest): string {
  const what = req.variants.length ? req.variants.map(v => v.label === v.text ? v.text : `${v.text} (${v.label})`).join(', ') : `${req.mark.chrom}:${req.mark.start.toLocaleString('en-US')}${req.mark.end > req.mark.start ? `-${req.mark.end.toLocaleString('en-US')}` : ''}`;
  return `${what} · ${req.build} · window ${req.view.chrom}:${req.view.start.toLocaleString('en-US')}-${req.view.end.toLocaleString('en-US')}`;
}

/**
 * A link to the SV browser: `#sv=DEL%2020:399240-599326` (or `?sv=…`), with `&build=GRCh37` when needed. `sv` holds what
 * the SV browser's box takes: a rearrangement (HGVS, ISCN sequence form, or DEL / DUP / INV before coordinates),
 * coordinates, a chromosome or a gene. The page opens on the SV browser with it, no alignment needed.
 */
export function parseSvLink(hash: string, search: string): { text: string; build?: GenomeBuild } | null {
  for (const raw of [hash.replace(/^#\/?/, ''), search.replace(/^\?/, '')]) {
    if (!raw.includes('sv=')) continue;
    // `+` is a space here (a form-encoded link), as no SV notation holds a plus
    const p = new URLSearchParams(raw);
    const text = (p.get('sv') || '').trim();
    if (!text) continue;
    const b = (p.get('build') || p.get('genome') || '').toUpperCase();
    return { text, build: /37|19/.test(b) ? 'GRCh37' : /38/.test(b) ? 'GRCh38' : undefined };
  }
  return null;
}

/**
 * The page a link opens straight away: the SV browser (#sv, or #sv=… with a search) or its CNVs page (#cgh);
 * `page=sv` / `page=cgh` read the same, in the fragment or the query. null: neither.
 */
export function parsePageLink(hash: string, search: string): 'sv' | 'cgh' | null {
  for (const raw of [hash.replace(/^#\/?/, ''), search.replace(/^\?/, '')]) {
    const keys = raw.split('&').filter(Boolean).map(x => { try { return decodeURIComponent(x.split('=')[0]).toLowerCase(); } catch { return ''; } });
    if (keys.includes('cgh') || keys.includes('array-cgh')) return 'cgh';
    if (keys.includes('sv')) return 'sv';
    const page = new URLSearchParams(raw).get('page')?.toLowerCase();
    if (page === 'cgh' || page === 'array-cgh') return 'cgh';
    if (page === 'sv') return 'sv';
  }
  return null;
}

/**
 * The page's address with the SV browser in its fragment: `sv=` and its search (and `build` when GRCh37), `sv` alone for
 * the SV browser without a search, `cgh` for its CNVs page; page null: none of them (the viewer).
 */
export function svLinkHref(text: string | null, build: GenomeBuild, page: 'sv' | 'cgh' | null = text ? 'sv' : null): string {
  const raw = window.location.hash.replace(/^#\/?/, '');
  const p = new URLSearchParams(raw.includes('=') || /(^|&)(sv|cgh)(&|$)/.test(raw) ? raw : '');
  p.delete('sv'); p.delete('cgh'); p.delete('page');
  if (page === 'sv') p.set('sv', text ?? '');
  if (page === 'cgh') p.set('cgh', '');
  if (page === 'sv' && text && build === 'GRCh37') p.set('build', 'GRCh37');
  else if (!p.has('variant') && !p.has('locus')) p.delete('build');
  // a page without a search reads #sv or #cgh, not #sv=
  const h = p.toString().replace(/%3A/gi, ':').replace(/%2C/gi, ',').replace(/(^|&)(sv|cgh)=(?=&|$)/g, '$1$2');
  return `${window.location.pathname}${window.location.search}${h ? `#${h}` : ''}`;
}
