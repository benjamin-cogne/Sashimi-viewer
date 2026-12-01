// Unit checks of the consolidation corrections (invented data only): missing values and invalid coordinates in the
// probe parsers, the segmentation's status, the account of a patient's ISCN.
// Run: npx esbuild scripts/cgh-consol-check.ts --bundle --platform=node --outfile=/tmp/cgh-consol-check.cjs && node /tmp/cgh-consol-check.cjs
import { parseProbes, type CghProbeChrom, type ProbeSpec } from '../src/components/sashimi/cghProbes';
import { detect, SEG_DEFAULTS, coverageText } from '../src/components/sashimi/cghSegment';
import { parseCghFile, type CghCnv } from '../src/components/sashimi/cghIntervals';
import { callIscn, patientIscnReport, incompleteIscn } from '../src/components/sashimi/cghIscn';
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
const enc = (t: string) => new TextEncoder().encode(t);
let seed = 11; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const HEAD = 'AMADID\t000001\thg19\nProbe Name\tChrName\tStart\tStop\tFeatureNum\tDescription\tName of Gene\tNormalized log ratio(S1)\n';
const row = (n: string, c: string, s: string, e: string, v?: string) => [n, c, s, e, '1', 'd', 'g', ...(v === undefined ? [] : [v])].join('\t');

// A1. a missing value is NaN (the probe kept), never 0; a written 0 stays 0
{
  const p = parseProbes(enc(HEAD + [row('a', '1', '1000', '1059', '0'), row('b', '1', '2000', '2059', ''), row('c', '1', '3000', '3059', '  '), row('d', '1', '4000', '4059'),
    row('e', '1', '5000', '5059', 'NaN'), row('f', '1', '6000', '6059', 'NA'), row('g', '1', '7000', '7059', '-0.5'), row('h', '1', '8000', '8059', '0.0')].join('\n') + '\n'));
  const lr = [...p.byChrom.get('chr1')!.lr].map(v => (Number.isNaN(v) ? 'NaN' : v));
  eq('A1 CytoGenomics layout: 0 stays 0, empty / blank / absent / NaN / NA are NaN, probes kept', [p.n, lr], [8, [0, 'NaN', 'NaN', 'NaN', 'NaN', 'NaN', -0.5, 0]]);
}
// A2. invalid coordinates: the row left out, counted, never repaired; two probes at one position both kept
{
  const p = parseProbes(enc(HEAD + [row('ok1', '1', '1000', '1059', '0.1'), row('ok2', '1', '1000', '1059', '0.2'), row('empty', '1', '', '1059', '0.1'), row('blank', '1', ' ', ' ', '0.1'),
    row('neg', '1', '-5', '60', '0.1'), row('dec', '1', '10.5', '60', '0.1'), row('txt', '1', 'abc', '60', '0.1'), row('inv', '1', '5000', '4000', '0.1'), row('zero', '1', '0', '59', '0.1'),
    row('far', '1', '249250600', '249250700', '0.1'), row('last', '1', '249250562', '249250621', '0.3'), row('unk', 'Un_gl000220', '', '', '0.1')].join('\n') + '\n'));
  const c = p.byChrom.get('chr1')!;
  eq('A2 CytoGenomics layout: 3 valid rows kept (two at one position), 8 ignored and counted', [p.n, p.badCoords, [...c.start], c.name], [3, 8, [1000, 1000, 249250562], ['ok1', 'ok2', 'last']]);
  const sp = (zeroBased: boolean, build: 'GRCh37' | null = 'GRCh37'): ProbeSpec => ({ delim: '\t', headerRow: 0, chrom: 0, start: 1, end: 2, lr: 3, name: -1, sample: 'S', zeroBased, build, layout: 't' });
  const t = 'chrom\tstart\tend\tlog2\n' + ['1\t0\t100\t0.1', '1\t200\t300\t', '1\t\t400\t0.2', '1\t500\t450\t0.2', '1\t-1\t9\t0.2', '1\t600\t700\t0', '1\t249250600\t249250700\t0.1', 'chr1\t800\t800\t0.4'].join('\n') + '\n';
  const z = parseProbes(enc(t), sp(true)), o = parseProbes(enc(t), sp(false)), nb = parseProbes(enc(t), sp(false, null));
  eq('A2 0-based layout: a 0 start kept (moved to 1), empty / inverted / negative / beyond chr1 ignored', [z.n, z.badCoords, [...z.byChrom.get('chr1')!.start]], [4, 4, [1, 201, 601, 801]]);
  eq('A2 1-based layout: a 0 start is not a place', [o.n, o.badCoords, [...o.byChrom.get('chr1')!.start]], [3, 5, [200, 600, 800]]);
  eq('A2 no build: the chromosome\'s end is not checked', [nb.n, nb.badCoords], [4, 4]);
  eq('A2 missing value NaN, 0 kept (other layouts)', [...z.byChrom.get('chr1')!.lr].map(v => (Number.isNaN(v) ? 'NaN' : +v.toFixed(2))), [0.1, 'NaN', 0, 0.4]);
  // calls tables: negative, non-integer, beyond the chromosome (build stated) left out and counted
  const f = parseCghFile('Genome\thg19\nChromosome\tStart\tStop\tType\nchr1\t1000\t2000\tDeletion\nchr1\t-5\t2000\tDeletion\nchr1\t10.5\t2000\tDeletion\nchr1\t249250000\t249251000\tGain\nchr2\t\t500\tGain\n', 'calls.txt');
  eq('A2 calls table: 1 read, 3 ignored for their coordinates (counted), the empty start not read as 0', [f.samples[0].cnvs.length, f.warnings.filter(w => /invalid coordinates/.test(w)).map(w => w.slice(0, 6)), f.skipped], [1, ['3 rows'], 4]);
}
// A3. the segmentation's status: no normal-looking result from a failure
{
  const chromOf = (lr: number[]): CghProbeChrom => ({ start: Uint32Array.from(lr, (_, i) => i * 1000 + 1), end: Uint32Array.from(lr, (_, i) => i * 1000 + 60), lr: Float32Array.from(lr), name: [] });
  const pr = (m: [string, number[]][]) => ({ sample: 'S', build: 'GRCh37' as const, n: 0, byChrom: new Map(m.map(([c, v]) => [c, chromOf(v)])), dlrs: null });
  const noise = (n: number) => Array.from({ length: n }, () => gauss() * 0.12);
  const flat = detect(pr([['chr1', Array(500).fill(0)]]), SEG_DEFAULTS, false);
  eq('A3 zero noise: not performed, with its reason, no event, no noise put in its place', [flat.status, /noise estimate is zero/.test(flat.reason ?? ''), flat.events.length, flat.sigma, flat.analysed.length], ['notPerformed', true, 0, 0, 0]);
  const few = detect(pr([['chr1', [0.1]], ['chr2', [NaN, NaN]]]), SEG_DEFAULTS, false);
  eq('A3 too few probes: not performed', [few.status, /too few probes/.test(few.reason ?? '')], ['notPerformed', true]);
  const none = detect(pr([]), SEG_DEFAULTS, false);
  eq('A3 no probe: not performed', [none.status, none.reason], ['notPerformed', 'no probe on chr1-22, X, Y']);
  const quiet = detect(pr([['chr1', noise(800)], ['chrX', noise(300)], ['chrY', noise(60)]]), SEG_DEFAULTS, false);
  eq('A3 usable profile, no event: completed (the only status allowing "no CNV"); chrY said left out for a patient not declared male', [quiet.status, quiet.events.length, quiet.analysed, quiet.excluded], ['completed', 0, ['chr1', 'chrX'], [{ chrom: 'chrY', why: 'patient not declared male' }]]);
  eq('A3 coverage in words', coverageText(quiet), '2 chromosomes analysed; not analysed: chrY (patient not declared male)');
  const male = detect(pr([['chr1', noise(800)], ['chrY', noise(60)]]), SEG_DEFAULTS, true);
  eq('A3 male: chrY analysed', [male.status, male.analysed, male.excluded], ['completed', ['chr1', 'chrY'], []]);
  // one chromosome fails (its arrays unreadable): partial, the others kept
  const broken = pr([['chr1', [...noise(400), ...Array.from({ length: 20 }, () => -0.9 + gauss() * 0.1), ...noise(400)]], ['chr2', noise(300)]]);
  Object.defineProperty(broken.byChrom.get('chr2')!, 'start', { get() { throw new Error('unreadable'); } });
  const part = detect(broken, SEG_DEFAULTS, false);
  eq('A3 one chromosome fails: partial, said with the chromosome, the other one\'s event kept', [part.status, /chr2 could not be segmented/.test(part.reason ?? ''), part.events.length, part.analysed], ['partial', true, 1, ['chr1']]);
}
// A4. a patient's ISCN: the event that cannot be written is counted and named, never dropped silently
{
  const call = (chrom: string, start: number, end: number, kind: 'loss' | 'gain', logRatio: number | null): CghCnv => ({ id: `${chrom}:${start}`, sample: 'S', sampleKey: 'k', chrom, start, end, cytoband: '', genes: [], sizeKb: (end - start) / 1000, kind,
    typeText: '', probes: 10, logRatio, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: 0 });
  const a = call('chr22', 18894835, 21505417, 'loss', -0.95), b = call('chr3', 1000000, 2000000, 'gain', null), c = call('chr5', 100, 200, 'loss', -1);
  const ia = callIscn(a, 'GRCh37', 'q11.21', 'female'), ib = callIscn(b, 'GRCh37', 'p26.3', 'female'), ic = callIscn(c, 'GRCh37', '', 'female');
  const r = patientIscnReport('GRCh37', [{ c: a, part: ia.part, why: ia.why }, { c: b, part: ib.part, why: ib.why }, { c: c, part: ic.part, why: ic.why }]);
  eq('A4 one written, two left out with their reasons', [r.text, r.selected, r.rendered, r.omitted.map(o => o.reason)],
    ['arr[GRCh37] 22q11.21(18,894,835_21,505,417)x1', 3, 1, ['no copy number (none in the file, none estimated from the log ratio)', 'no cytoband']]);
  eq('A4 the note', incompleteIscn(r.omitted.length), 'Incomplete ISCN: 2 events omitted');
  const none = patientIscnReport('GRCh37', [{ c: b, part: ib.part, why: ib.why }]);
  eq('A4 none can be written: no line (and 1 chosen, so not a normal result)', [none.text, none.selected, none.rendered], [null, 1, 0]);
}
console.log(bad ? `${bad} FAILED` : 'all ok'); process.exit(bad ? 1 : 0);
