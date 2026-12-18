// Unit checks of the review fixes (invented data only): CBS hybrid search, chrX copy numbers without a sex, the
// header-less export's ISCN column, PARs per build, log-ratio column guessing, a report without a Genome line.
// Run: npx esbuild scripts/cnv-fixes-check.ts --bundle --platform=node --outfile=/tmp/cnv-fixes-check.cjs && node /tmp/cnv-fixes-check.cjs
import { detect, segmentChrom, agrees, chrYPart, EXACT_MAX } from '../src/components/sashimi/cnvSegment';
import { parseCghFile, exportCghFile, type CghFile } from '../src/components/sashimi/cnvIntervals';
import { parseVcf } from '../src/components/sashimi/cnvVcf';
import { wcxCbsCall } from '../src/components/sashimi/cnvWisecondor';
import { estCopies, mosaicOf, parOf } from '../src/components/sashimi/cnvMosaic';
import { guessLrMore, guessCols, OWN_ISCN_HEADER } from '../src/components/sashimi/cnvMapping';
import { gunzip, xlsxRows } from '../src/components/sashimi/cnvFormats';
import { gzipSync, zipSync, strToU8 } from 'fflate';
import { hiddenBySex, seriesOf, resetSeries, seriesSize, bestOverlap, trioVerdict } from '../src/components/sashimi/cnvSeries';
import { exportProbeCalls, probeOnlyFile, probeOnlyCnvs, pageCalls, isPageCall } from '../src/components/sashimi/cnvProbeOnly';
import { cgh, passes, analysedBy } from '../src/components/sashimi/cnvStore';
import { SEG_DEFAULTS } from '../src/components/sashimi/cnvSegment';
import type { CghProbeChrom } from '../src/components/sashimi/cnvProbes';
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
let seed = 3; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const chromOf = (n: number, ev: [number, number, number][]): CghProbeChrom => {
  const lr = Float32Array.from({ length: n }, (_, i) => gauss() * 0.15 + ev.reduce((s, [a, b, v]) => s + (i >= a && i < b ? v : 0), 0));
  return { start: Uint32Array.from({ length: n }, (_, i) => i * 1000 + 1), end: Uint32Array.from({ length: n }, (_, i) => i * 1000 + 60), lr, name: [] };
};
// 2. a long stretch (hybrid search) finds a 300-probe loss in 40k probes and a 30-probe gain; a short one is searched exactly
{
  const p = chromOf(40000, [[12000, 12300, -0.9], [30000, 30030, 0.8]]);
  const t0 = performance.now(), r = detect({ sample: '', build: 'GRCh37', n: 40000, byChrom: new Map([['chr1', p]]), dlrs: null });
  eq('hybrid: events', r.events.map(e => [e.kind, Math.round(e.i0 / 10), Math.round(e.i1 / 10)]), [['loss', 1200, 1230], ['gain', 3000, 3003]]);
  console.log('     40k-probe stretch in', Math.round(performance.now() - t0), 'ms; EXACT_MAX', EXACT_MAX);
}
// 3. a typeless table read from copy numbers, no sex: chrX x2 (a male's gain) and x1 (a female's loss) both kept, flagged
{
  const t = ['Chromosome\tStart\tEnd\tCN', 'chrX\t10000000\t12000000\t2', 'chrX\t20000000\t21000000\t1', 'chr3\t1000000\t2000000\t2', 'chr3\t3000000\t4000000\t3', 'chrX\t100000\t200000\t2'].join('\n');
  const cols = { chrom: 0, start: 1, stop: 2, pos: -1, type: -1, copies: 3, iscn: -1, lr: -1, probes: -1, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 };
  const f = parseCghFile(t, 'x.tsv', 'P1', { cols, opts: { delim: '\t', headerRow: 0, zeroBased: false, sizeUnit: 'kb', build: null, typeMap: {} } });
  eq('X no sex: kept', f.samples[0].cnvs.map(c => [c.chrom, c.copies, c.kind, !!c.cnSex]), [['chrX', 2, 'gain', true], ['chrX', 1, 'loss', true], ['chr3', 3, 'gain', false]]);
  eq('X no sex: warned', f.warnings.some(w => /chrX row.*no sex/.test(w)), true);
  const m = parseCghFile('Sex: male\n' + t, 'x.tsv', 'P1', { cols, opts: { delim: '\t', headerRow: 1, zeroBased: false, sizeUnit: 'kb', build: null, typeMap: {} } });
  // review 8: a male stated in the file: x1 kept (flagged), hidden for a male, listed again when the sex is corrected
  const mc = m.samples[0].cnvs;
  eq('X male in file: x1 kept, flagged', mc.map(c => [c.chrom, c.copies, c.kind, !!c.cnSex]), [['chrX', 2, 'gain', true], ['chrX', 1, 'loss', true], ['chr3', 3, 'gain', false]]);
  eq('X male in file: hidden by sex', [hiddenBySex(mc[1], 'male'), hiddenBySex(mc[1], 'female'), hiddenBySex(mc[0], 'male'), hiddenBySex(mc[0], 'female')], [true, false, false, true]);
  eq('X male in file: no "no sex" warning', m.warnings.some(w => /no sex/.test(w)), false);
}
// 6. header-less export with Classification / Comment columns inside the rows: the ISCN after the widest row, no data overwritten
{
  const t = ['chr1\t1000000\t2000000\tGain\tVUS\tnote a\t3\t0.5\textra1', 'chr2\t1000000\t2000000\tLoss\t\t\t5\t-0.9\textra2'].join('\n');
  const cols = { chrom: 0, start: 1, stop: 2, pos: -1, type: 3, copies: -1, iscn: -1, lr: 7, probes: 6, size: -1, band: -1, genes: -1, cls: 4, note: 5, sample: -1, sup: -1 };
  const f = parseCghFile(t, 'x.tsv', 'P1', { cols, opts: { delim: '\t', headerRow: -1, zeroBased: false, sizeUnit: 'kb', build: 'GRCh37', typeMap: {} } });
  const out = exportCghFile(f, c => c.classification, c => c.note, c => `ISCN-${c.chrom}`).split('\n');
  eq('header-less export', out, ['chr1\t1000000\t2000000\tGain\tVUS\tnote a\t3\t0.5\textra1\tISCN-chr1', 'chr2\t1000000\t2000000\tLoss\t\t\t5\t-0.9\textra2\tISCN-chr2']);
}
// 7. PARs per build: a GRCh38 chrX call at 2.75 Mb is in PAR1 (diploid in a male), in GRCh37 it is not
{
  const c = { id: 'x', sample: 'S', sampleKey: 'S', chrom: 'chrX', start: 2700000, end: 2750000, cytoband: '', genes: [], sizeKb: 50, kind: 'loss' as const, typeText: '', probes: 5, logRatio: -1, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: 0 };
  eq('GRCh38 PAR1: x1 (diploid)', estCopies(c, 'male', 'GRCh38')?.n, 1);
  eq('GRCh37 non-PAR: x0 (hemizygous)', estCopies(c, 'male', 'GRCh37')?.n, 0);
  eq('mosaic GRCh38 PAR: no sex needed', mosaicOf(c, undefined, 'GRCh38')?.ok, true);
  eq('GRCh38 PARs', parOf('GRCh38'), { chrX: [[10001, 2781479], [155701383, 156030895]], chrY: [[10001, 2781479], [56887903, 57217415]] });
  const y = { chrom: 'chrY', kind: 'gain', start: 56900000, end: 57000000 }, x = { chrom: 'chrX', kind: 'gain', start: 155713480, end: 155813480 };
  eq('GRCh38 PAR2: chrY call meets its chrX twin', agrees(y, x, 'GRCh38'), true);
  const py: CghProbeChrom = { start: Uint32Array.from([20000, 2700000, 2800000, 56900000]), end: Uint32Array.from([20060, 2700060, 2800060, 56900060]), lr: Float32Array.from([1, 1, 1, 1]), name: [] };
  eq('chrY PAR probes dropped, GRCh38', Array.from(chrYPart(py, true, 'GRCh38').lr).map(v => Number.isNaN(v) ? 'NaN' : v), ['NaN', 'NaN', 1, 'NaN']);
  eq('chrY PAR probes dropped, GRCh37', Array.from(chrYPart(py, true, 'GRCh37').lr).map(v => Number.isNaN(v) ? 'NaN' : v), ['NaN', 1, 1, 1]);
}
// 9. guessLrMore: a Gain column of counts is not a log ratio; LogRatio_gain is; Loss with values within ±5 is
{
  const cols = { chrom: 0, start: 1, stop: 2, pos: -1, type: -1, copies: -1, iscn: -1, lr: -1, probes: -1, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 };
  const h = ['chr', 'start', 'end', 'Gain count', 'Loss', 'LogRatio gain'], rows = [['1', '1', '2', '120', '-0.8', '0'], ['2', '1', '2', '300', '0', '12']];
  const r = guessLrMore(h, rows, cols);
  eq('guessLrMore', [r.cols.lr, r.lrMore], [4, [5]]);
}
// 10. an interval-based report without a Genome line: a header line naming the build, else GRCh37 assumed and said
{
  const body = ['AberrationNo\tChr\tCytoband\tStart\tStop\t#Probes\tAmplification\tGain\tLoss\tDeletion\tpval\tGene Names', 'INV1', '1\tchr1\tp36\t1000000\t2000000\t10\t0\t0\t-0.8\t0\t1e-9\tA'];
  const a = parseCghFile(['Aberration Algorithm: ADM-2', 'Reference: GRCh38 design', '', ...body].join('\n'), 'r.xls');
  eq('report: build from another header line', [a.build, a.warnings.some(w => /no genome build/.test(w))], ['GRCh38', false]);
  const b = parseCghFile(['Aberration Algorithm: ADM-2', '', ...body].join('\n'), 'r.xls');
  eq('report: none, GRCh37 assumed and said', [b.build, b.warnings.some(w => /GRCh37 assumed/.test(w))], [null, true]);
}
// 2 bis: below EXACT_MAX the search is the exact one (same breakpoints as a brute force on a short stretch)
{
  const p = chromOf(600, [[200, 260, -0.7]]);
  eq('exact segments', segmentChrom('chr2', p, 0.15, 8).map(s => [s.i0, s.i1]), [[0, 199], [200, 259], [260, 599]]);
}
// export: mixed line endings written back as read (a CR LF title line, LF after)
{
  const t = 'title:\tINTERVAL_TABLE\r\nGenome\thg19\n\nChromosome\tStart\tStop\tType\tClassification\nchr1\t1000000\t2000000\tGain\tbénin;;\n';
  const f = parseCghFile(t, 'm.txt', 'M');
  eq('mixed line endings kept', exportCghFile(f, c => c.classification, () => '').split(/(\r\n|\n)/).filter(x => /\r?\n/.test(x)), ['\r\n', '\n', '\n', '\n', '\n']);
  eq('untouched class kept as written', exportCghFile(f, c => c.classification, () => '').includes('\tbénin;;\t'), true);
}
// review 3: a copy-number range is typed from the range, never skipped as normal
{
  const t = ['Chromosome\tStart\tEnd\tISCN', 'chr3\t1000000\t2000000\tarr[GRCh37] 3p26.3(1000000_2000000)x2~3', 'chr4\t1000000\t2000000\tarr[GRCh37] 4p16.3(1000000_2000000)x1~2',
    'chrX\t10000000\t12000000\tarr[GRCh37] Xp22.2(10000000_12000000)x1~2'].join('\n');
  const cols = { chrom: 0, start: 1, stop: 2, pos: -1, type: -1, copies: -1, iscn: 3, lr: -1, probes: -1, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 };
  const f = parseCghFile('Sex: male\n' + t, 'r.tsv', 'P1', { cols, opts: { delim: '\t', headerRow: 1, zeroBased: false, sizeUnit: 'kb', build: null, typeMap: {} } });
  eq('ranges typed', f.samples[0].cnvs.map(c => [c.chrom, `${c.copies}~${c.copiesHi}`, c.kind, !!c.cnSex]), [['chr3', '2~3', 'gain', false], ['chr4', '1~2', 'loss', false], ['chrX', '1~2', 'gain', false]]);
}
// review 6: an invented 80k-probe chromosome (hybrid search), a 5-probe deletion at -0.8 (sigma 0.15) found
{
  const p = chromOf(80000, [[41003, 41008, -0.8]]);
  const t0 = performance.now(), r = detect({ sample: '', build: 'GRCh37', n: 80000, byChrom: new Map([['chr1', p]]), dlrs: null });
  eq('80k: 5-probe deletion found', r.events.map(e => [e.kind, e.i0, e.i1]), [['loss', 41003, 41007]]);
  console.log('     80k-probe stretch in', Math.round(performance.now() - t0), 'ms');
}
// review 9: the ISCN column added at export is named for the page, not read back as the file's own, rewritten at the next export
{
  const t = ['Chromosome\tStart\tEnd\tType', 'chr1\t1000000\t2000000\tGain'].join('\n');
  const f = parseCghFile(t, 'a.tsv', 'P1');
  const e1 = exportCghFile(f, () => 'VUS', () => 'n', () => 'ISCN-A');
  eq('own ISCN header', e1.split('\n')[0].split('\t'), ['Chromosome', 'Start', 'End', 'Type', 'Classification', 'Comment', OWN_ISCN_HEADER]);
  eq('own ISCN column not guessed', guessCols(e1.split('\n')[0].split('\t'), [e1.split('\n')[1].split('\t')]).iscn, -1);
  const g = parseCghFile(e1, 'a.classified.txt', 'P1');
  eq('read back: no file ISCN', g.samples[0].cnvs[0].iscn, null);
  const e2 = exportCghFile(g, () => 'Pathogenic', () => 'n2', () => 'ISCN-B').split('\n');
  eq('re-export: the column rewritten, none added', [e2[0].split('\t').length, e2[1].split('\t').slice(-3)], [7, ['Pathogenic', 'n2', 'ISCN-B']]);
  const bed = parseCghFile('chr1\t1000\t5000\tdel\n', 'b.bed', 'P2');
  eq('BED: three last columns', exportCghFile(bed, () => 'VUS', () => 'n', () => 'ISCN-C').trim().split('\t').slice(-3), ['VUS', 'n', 'ISCN-C']);
}
// review 7: probes-only export: rows left without a band counted in the header
{
  const f = probeOnlyFile('CGH_Log_Ratio.txt', 'S', 'GRCh37');
  const c = (chrom: string, band: string) => ({ id: chrom, sample: 'S', sampleKey: f.samples[0].key, chrom, start: 1000, end: 50000, cytoband: band, genes: [], sizeKb: 49, kind: 'loss' as const, typeText: '', probes: 5, logRatio: -1, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: -1 });
  const fx = { ...f, samples: [{ ...f.samples[0], cnvs: [c('chr1', 'p36.33'), c('chr2', '')] }] };
  const out = exportProbeCalls(fx, SEG_DEFAULTS, new Date(), { band: x => x.cytoband, copies: () => '', iscn: () => '', cls: () => '', note: () => '' }).split('\n');
  eq('no-band rows counted', out.filter(l => l.startsWith('# Rows without a cytoband')), ['# Rows without a cytoband (UCSC cytobands not read): 1']);
}
// an array's probe event added to its calls (from CBS); a BED reads no class back (its own calls neither), an interval-based report does (its Classification and Comment columns)
{
  const add = (f: CghFile) => { const x = f.samples[0], c = wcxCbsCall(x.key, x.name, -1, { chrom: 'chr7', start: 5000001, end: 6000000, kind: 'loss', mean: -0.81234, n: 42 }); return { ...f, samples: [{ ...x, cnvs: [...x.cnvs, c] }, ...f.samples.slice(1)] }; };
  const back = (name: string, f: CghFile, read: (t: string) => CghFile, cls = true) => {
    const t = exportCghFile(add(f), c => (c.fromCbs ? 'VUS' : ''), c => (c.fromCbs ? 'added' : ''), undefined), g = read(t), cs = g.samples.flatMap(x => x.cnvs);
    const c = cs.find(y => y.fromCbs);
    eq(`${name}: added call read back`, [cs.length, c && [c.chrom, c.start, c.end, c.kind, c.classification, c.note, c.typeText.includes('from CBS')]], [f.samples.flatMap(x => x.cnvs).length + 1, ['chr7', 5000001, 6000000, 'loss', cls ? 'VUS' : '', cls ? 'added' : '', true]]);
    eq(`${name}: no count warning`, g.warnings.filter(w => /announces/.test(w)), []);
    return { t, g };
  };
  const tab = ['Genome: hg19', 'Chromosome\tStart\tStop\tType\t#Probes\tLog Ratio(log2)', '7\t100000\t200000\tLoss\t10\t-0.9', '8\t100000\t300000\tGain\t12\t0.6', 'P1=2', ''].join('\n');
  const cols = { chrom: 0, start: 1, stop: 2, pos: -1, type: 3, copies: -1, iscn: -1, lr: 5, probes: 4, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 }, opts = { delim: '\t', headerRow: 1, zeroBased: false, sizeUnit: 'kb' as const, build: null, typeMap: {} };
  const { t: tt, g: tg } = back('mapped table', parseCghFile(tab, 'P1.txt', 'P1', { cols, opts }), t => parseCghFile(t, 'P1.classified.txt', 'P1', { cols: { ...cols, cls: 6, note: 7 }, opts }));
  eq('mapped table: row in the file\'s form, before the trailing blank line', tt.split('\n').slice(-3), ['P1=2', '7\t5000001\t6000000\tLoss (from CBS)\t42\t-0.8123\tVUS\tadded', '']);
  eq('mapped table: its probes and log ratio', [tg.samples[0].cnvs.at(-1)!.probes, tg.samples[0].cnvs.at(-1)!.logRatio], [42, -0.8123]);
  back('BED', parseCghFile('chr1\t1000\t5000\tdel\n', 'b.bed', 'P2'), t => parseCghFile(t, 'b.classified.bed', 'P2'), false);
  const rep = ['Genome: hg19', 'AberrationNo\tChr\tCytoband\tStart\tStop\t#Probes\tAmplification\tGain\tLoss\tDeletion', 'S1', '1\tchr2\tp1\t100000\t200000\t5\t0\t0\t-0.7\t0', 'S2', '1\tchr3\tq1\t100000\t200000\t6\t0\t0.5\t0\t0', ''].join('\n');
  const { t: rt } = back('interval-based report', parseCghFile(rep, 'R.xls'), t => parseCghFile(t, 'R.classified.xls'));
  eq('report: under its sample', rt.split('\n').filter(l => /from CBS|^S1$/.test(l)).map(l => l.split('\t').slice(0, 2)), [['S1'], ['S1'], ['from CBS', 'chr7']]);
  const vcf = ['##fileformat=VCFv4.2', '##reference=GRCh37', '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3', '1\t1000\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=50000\tGT\t0/1', ''].join('\n');
  const { t: vt } = back('VCF', parseVcf(vcf, 'v.vcf'), t => parseVcf(t, 'v.classified.vcf'));
  eq('VCF: chromosome as the file writes it', vt.split('\n').at(-2)!.split('\t').slice(0, 2), ['7', '5000000']);
}
// T1: a call the page detected keeps its patient's own minimum: the filter row's (file calls) does not hide it
{
  const po = probeOnlyFile('x/S.txt', 'S', 'GRCh37'), [pc] = probeOnlyCnvs([{ chrom: 'chr1', start: 1, end: 50_000, kind: 'loss', n: 4, mean: -1 } as never], po.samples[0].key, 'S');
  const st = cgh.get(), fileCall = { ...pc, id: 'f|1' }, high = { ...st, filter: { ...st.filter, minProbes: 10, minKb: 0 } };
  eq('T1: page call kept under a higher filter minimum, file call hidden', [isPageCall(pc), passes(high, pc), passes(high, fileCall)], [true, true, false]);
  // the 'under minimums' list uses the same rule: a page call is never listed twice (kept and below)
  eq('T1: below-list rule matches the filter', [analysedBy(pc, high.filter), analysedBy(fileCall, high.filter)], [true, false]);
  eq('T1: WisecondorX bins without aberrations: page-called', [pageCalls(po), pageCalls({ ...po, format: 'cytogenomics', wcx: { stem: 's', bin: 5000, calls: null, bins: 's_bins.bed' } } as never), pageCalls({ ...po, format: 'cytogenomics', wcx: { stem: 's', bin: 5000, calls: 's_aberrations.bed', bins: 's_bins.bed' } } as never)], [true, true, false]);
}
{
  // T13: the series counts the patient itself, keeps a closed patient, grows with a new one, and recounts on demand
  const call = (id: string, start: number) => ({ id, chrom: 'chr7', kind: 'loss', start, end: start + 100000, copies: 1 });
  const pat = (name: string, start: number) => ({ name: name + '.txt', samples: [{ key: name, name, cnvs: [call(name + '-c', start)] }] }) as unknown as CghFile;
  const A = pat('A', 1000000), B = pat('B', 1000000), C = pat('C', 5000000);
  resetSeries();
  const one = seriesOf([A, B]).get('A-c')!;
  eq('T13: A among 2, B carries it: 2/2', [one.hits.length + 1, one.others + 1], [2, 2]);
  const closed = seriesOf([A]).get('A-c')!;
  eq('T13: B closed: still 2/2, B marked closed', [closed.hits.length + 1, closed.others + 1, !!closed.hits[0]?.gone], [2, 2, true]);
  const more = seriesOf([A, C]).get('A-c')!;
  eq('T13: C added (no call there): 2/3', [more.hits.length + 1, more.others + 1, seriesSize()], [2, 3, 3]);
  resetSeries();
  const again = seriesOf([A, C]).get('A-c')!;
  eq('T13: recount from the loaded patients: 1/2', [again.hits.length + 1, again.others + 1], [1, 2]);
}
{
  // T14: trio, an index call against its parents' calls (same type, reciprocal overlap >= 70 %)
  const del = (start: number, end: number, kind = 'loss') => ({ chrom: 'chr7', kind, start, end });
  const idx = del(1_000_000, 1_100_000);
  const m = bestOverlap(idx, [del(1_010_000, 1_100_000)]), f = bestOverlap(idx, [del(1_000_000, 1_100_000, 'gain'), del(1_000_000, 1_300_000)]);
  eq('T14: mother 90 %, father: a gain and a call 3x larger', [m != null ? Math.round(m * 100) : null, f], [90, null]);
  eq('T14: verdicts', [trioVerdict(m, f), trioVerdict(null, 0.8), trioVerdict(0.9, 0.8), trioVerdict(null, null)], ['mother', 'father', 'both', 'denovo']);
}
{
  // T15: a gzip unpacks whole under the cap, and is refused past it (a crafted archive: 2 MB from a few kB)
  const raw = new Uint8Array(2_000_000).fill(65), gz = gzipSync(raw);
  eq('T15: unpacked under the cap', gunzip(gz).length, raw.length);
  let refused = false; try { gunzip(gz, 1_000_000); } catch { refused = true; }
  eq('T15: refused past the cap', refused, true);
}
{
  // T16: an .xlsx read in linear time: its rows (an empty one, a shared string, an inline one), and a crafted sheet of
  // 40,000 unclosed rows read at once (the lazy regex took seconds)
  const xl = (sheet: string) => zipSync({ 'xl/workbook.xml': strToU8('<workbook><sheets><sheet name="a" r:id="rId1"/></sheets></workbook>'),
    'xl/_rels/workbook.xml.rels': strToU8('<Relationships><Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>'),
    'xl/sharedStrings.xml': strToU8('<sst><si><t>chr1</t></si><si/><si><t>del</t></si></sst>'), 'xl/worksheets/sheet1.xml': strToU8(sheet) });
  const rows = xlsxRows(xl('<worksheet><sheetData><row r="1"><c r="A1" t="s"><v>0</v></c><c r="C1"><v>12</v></c></row><row r="2"/><row r="3"><c r="B3" t="inlineStr"><is><t>x</t></is></c><c r="C3" t="s"><v>2</v></c></row></sheetData></worksheet>'));
  eq('T16: xlsx rows', rows, [['chr1', '', '12'], [], ['', 'x', 'del']]);
  const t0 = Date.now(); xlsxRows(xl(`<worksheet><sheetData>${'<row r="1"><c><v>1</v>'.repeat(40000)}</sheetData></worksheet>`));
  eq('T16: 40,000 unclosed rows under a second', Date.now() - t0 < 1000, true);
}
{
  // T17: an interval-based report exported classified by this page, read again: its classes and notes kept, written back in the same columns
  const rep = ['Genome: hg19', 'AberrationNo\tChr\tCytoband\tStart\tStop\t#Probes\tAmplification\tGain\tLoss\tDeletion\tpval\tGene Names\tClassification\tComment',
    'DEMO17', '1\tchr1\tp36.33\t1000000\t1200000\t9\t0\t0\t-0.9\t0\t1e-9\tA\tBenign\tseen before', '2\tchr2\tq11\t5000000\t5100000\t5\t0\t0.6\t0\t0\t1e-6\tB\t\t', ''].join('\n');
  const f = parseCghFile(rep, 'DEMO17.IntervalBasedReport.classified.xls');
  eq('T17: classes and notes read', f.samples[0].cnvs.map(c => [c.classification, c.note]), [['Benign', 'seen before'], ['', '']]);
  const out = exportCghFile(f, c => c.classification, c => c.note);
  eq('T17: written back, one Classification column', out.split(/\r?\n/).find(l => l.startsWith('AberrationNo'))!.split('\t').filter(h => h === 'Classification').length, 1);
}
console.log(bad ? `${bad} FAILED` : 'all ok');
process.exit(bad ? 1 : 0);
