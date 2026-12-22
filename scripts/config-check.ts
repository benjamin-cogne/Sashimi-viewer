// JSON configurations (src/standalone/config.ts): what is read, what is refused with its path, what is listed as not used.
// Usage: npm run check
import { isConfig, parseConfig } from '../src/standalone/config';
import { parseConfigLink, parseLink, parseLinkFiles } from '../src/standalone/link';

let n = 0, bad = 0;
const ok = (what: string, got: unknown, want: unknown) => {
  n++;
  if (JSON.stringify(got) !== JSON.stringify(want)) { bad++; console.log(`FAIL ${what}\n  got  ${JSON.stringify(got)}\n  want ${JSON.stringify(want)}`); }
};
const BASE = 'https://ngs.lab/runs/42/P1.json';
const read = (j: unknown, base: string | null = BASE) => parseConfig(JSON.stringify(j), base);
const errs = (j: unknown, base: string | null = BASE): string[] => { try { read(j, base); return []; } catch (e: any) { return e.message.split('\n'); } };

// the igv.js example of its README, as it stands
const igv = read({ genome: 'hg38', locus: 'chr8:127,736,588-127,739,371', tracks: [{ name: 'HG00103', url: 'https://s3.example/HG00103.cram', indexURL: 'https://s3.example/HG00103.cram.crai', format: 'cram' }] });
ok('igv.js example', igv, { build: 'GRCh38', loci: ['chr8:127,736,588-127,739,371'], tracks: [{ url: 'https://s3.example/HG00103.cram', index: 'https://s3.example/HG00103.cram.crai', name: 'HG00103', format: 'cram' }], knownVariants: [], settings: {}, ignored: [] });

// URLs relative to the configuration, signed ones kept whole, a file without extension told by its format
const t = read({ genome: 'hg19', tracks: [{ url: 'P1.bam' }, { url: '/shared/C.bam?sig=a%2Bb&x=1' }, { url: '../fam.vcf.gz', type: 'variant' }, { url: '/files/17', format: 'BAM', indexURL: '/files/18', library: 'RNA', strand: 'reverse' }] });
ok('build hg19', t.build, 'GRCh37');
ok('relative URLs', t.tracks.map(x => x.url), ['https://ngs.lab/runs/42/P1.bam', 'https://ngs.lab/shared/C.bam?sig=a%2Bb&x=1', 'https://ngs.lab/runs/fam.vcf.gz', 'https://ngs.lab/files/17']);
ok('format without extension, library', t.tracks[3], { url: 'https://ngs.lab/files/17', index: 'https://ngs.lab/files/18', format: 'bam', library: 'rna', strand: 'reverse' });

// the viewer's options
const o = read({ genome: 'hg38', locus: ['BRCA1', 'TP53'], sashimi: { introns: 'none', protein: true, clinvar: 'vus', conservation: 'phastcons', minJunctionReads: 5, minUsage: 2.5, minMapq: 10, transcript: 'NM_007294.4', knownVariants: ['NM_007294.4:c.5123C>A', { variant: '17-43106487-A-C', label: 'p.Cys61Gly' }] } });
ok('loci', o.loci, ['BRCA1', 'TP53']);
ok('options', o.settings, { equalIntrons: false, noIntrons: true, vcfProtein: true, clinvar: true, clinvarVus: true, conservation: true, consScore: 'phastcons', transcriptId: 'NM_007294.4', minJunctionReads: 5, minJunctionReadsSet: true, minUsagePct: 2.5, minMapq: 10 });
ok('known variants', o.knownVariants, [{ text: 'NM_007294.4:c.5123C>A', label: '' }, { text: '17-43106487-A-C', label: 'p.Cys61Gly' }]);

// not used here: listed, the rest read
ok('ignored', read({ genome: 'hg38', showRuler: true, tracks: [{ type: 'sequence' }, { url: 'x.bw', type: 'wig', name: 'Cov' }, { url: 'x.bam', height: 100, headers: { Authorization: 'x' } }], sashimi: { zoom: 2 } }).ignored,
  ['showRuler', 'tracks[1] "Cov" (wig: a configuration opens BAM, CRAM and VCF files; give "format" when the URL has no extension)', 'tracks[2].height', 'tracks[2].headers', 'sashimi.zoom']);

// refused, all at once, each by its path
ok('genome asked for', errs({ tracks: [] }), ['genome: missing, "hg38" or "hg19"']);
ok('another genome', errs({ genome: 'mm10' }).length, 1);
ok('igv.js session reference', read({ reference: { id: 'hg38', fastaURL: 'https://x/hg38.fa' } }).build, 'GRCh38');
ok('custom reference refused', errs({ reference: { fastaURL: 'https://x/a.fa' } }).length, 1);
ok('all errors, by path', errs({ genome: 'hg38', locus: 12, tracks: [{ name: 'a' }, { url: 'ftp://x/a.bam' }, { url: 'a.bam', strand: 'minus' }], sashimi: { introns: 'off', protein: 'yes', minJunctionReads: 0, minMapq: 15 } }).map(e => e.split(':')[0]),
  ['locus', 'tracks[0].url', 'tracks[1].url', 'tracks[2].strand', 'sashimi.introns', 'sashimi.protein', 'sashimi.minJunctionReads', 'sashimi.minMapq']);
ok('script URL refused', errs({ genome: 'hg38', tracks: [{ url: 'javascript:alert(1)//a.bam' }] }).length, 1);
ok('relative URL without a base', errs({ genome: 'hg38', tracks: [{ url: 'P1.bam' }] }, null)[0].startsWith('tracks[0].url: a relative address'), true);
ok('not JSON', (() => { try { parseConfig('{', BASE); return ''; } catch (e: any) { return e.message.slice(0, 14); } })(), 'not valid JSON');
ok('a session is no configuration', [isConfig('{"app":"sashimi-viewer","genome":"hg38"}'), isConfig('{"genome":"hg38"}'), isConfig('[1]'), isConfig('x')], [false, true, false, false]);

// the link
ok('config link', parseConfigLink('#config=run42/P1.json', ''), { url: 'run42/P1.json', variants: [], pad: 100 });
ok('config link with a gene', parseConfigLink('', '?config=/a%20b.json&locus=BRCA1'), { url: '/a b.json', locus: 'BRCA1', variants: [], pad: 100 });
ok('a transcript name beside it waits for the genome', parseConfigLink('#config=a.json&variant=chr17:g.43106487A>C,NM_007294.4:c.4986+5G>A&label=x,y&pad=50', ''), { url: 'a.json', variants: [{ text: 'NM_007294.4:c.4986+5G>A', label: 'y' }], pad: 50 });
ok('a gene is no place of its own', parseLink('#config=a.json&locus=BRCA1', ''), null);
ok('files beside it', parseLinkFiles('#config=a.json&bam=b.bam', '').map(f => f.url), ['b.bam']);
ok('build said by an accession, or not', [parseLink('#variant=NC_000017.11:g.43094464G>A', '')?.buildSaid, parseLink('#variant=chr17:g.43094464G>A', '')?.buildSaid], [true, false]);

console.log(`config-check: ${n - bad} passed, ${bad} failed`);
process.exit(bad ? 1 : 0);
