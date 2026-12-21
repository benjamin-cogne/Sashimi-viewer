/**
 * Checks of the signal tracks (src/standalone/signal.ts, src/components/sashimi/signalTrack.ts), on files built here:
 * (1) the kind of experiment and its scale told from the values, for each kind a pipeline writes (bedtools genomecov,
 * CNV log2 ratios, Bismark methylation, β values in a `.bed`, MACS2 fold enrichment, z-scores, −log10 p-values), and a
 * track line's viewLimits winning; (2) a `.bed` told a bedGraph by its content, a BED of genes not; (3) a window merged
 * into bins past 200,000 intervals keeps every bin's min, max and mean (brute force); (4) the pixel columns keep the
 * extremes of the values under them, on a reversed axis too (brute force); (5) gaps are no data, not 0; (6) zeros alone
 * do not make a percentage (a low-pass depth, an RNA CPM with empty introns); (7) the genome build, from a bigWig's
 * chromosome lengths and a track line's db=, and the warning when it is not the page's.
 *   npx tsx scripts/signal-check.ts
 */
import { openSignal, isBedGraph, windowOf, signalBuild, signalBuildMismatch, type SignalKind } from '../src/standalone/signal';
import { signalColumns, columnsExtent, signalRange } from '../src/components/sashimi/signalTrack';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };
let seed = 7;
const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
const gauss = () => Math.sqrt(-2 * Math.log(rnd() || 1e-9)) * Math.cos(2 * Math.PI * rnd());
const file = (name: string, rows: [number, number, number][], header = '') => new File([header + rows.map(([s, e, v]) => `chr1\t${s}\t${e}\t${v}`).join('\n') + '\n'], name);
const steps = (n: number, w: number, f: (i: number) => number): [number, number, number][] => Array.from({ length: n }, (_, i) => [i * w, i * w + w, f(i)]);

async function main() {
  // (1) kinds and scales
  const cases: [string, File, SignalKind, [number, number] | null][] = [
    ['genomecov', file('s.bedGraph', steps(5000, 20, () => Math.max(0, Math.round(30 + gauss() * 6)))), 'counts', null],
    ['CNV log2', file('s.cnr.bedgraph', steps(3000, 500, i => +(((i > 1000 && i < 1400) ? -1 : 0) + gauss() * 0.15).toFixed(3))), 'log2', [-2, 2]],
    ['Bismark %', file('x_CpG.bismark.bedGraph', steps(3000, 40, i => (i % 3 ? 100 : i % 7 ? 0 : +(rnd() * 100).toFixed(1)))), 'percent', [0, 100]],
    ['β in a .bed', file('beta.bed', steps(3000, 40, () => +rnd().toFixed(3))), 'fraction', [0, 1]],
    ['MACS2 FE', file('chip_FE.bdg', steps(5000, 50, i => +(1 + rnd() * 2 + 20 * Math.exp(-(((i - 2500) / 10) ** 2))).toFixed(3))), 'positive', null],
    ['z-score', file('z.bedgraph', steps(5000, 10, () => +(gauss() * 2).toFixed(3))), 'signed', null],
    ['−log10 p', file('peaks_pval.bdg', steps(5000, 50, () => +(rnd() * 8).toFixed(3))), 'pvalue', null],
    ['viewLimits', file('v.bedgraph', steps(500, 10, () => +(rnd() * 5).toFixed(2)), 'track type=bedGraph name="custom" viewLimits=0:20\n'), 'positive', [0, 20]],
  ];
  for (const [label, f, kind, fixed] of cases) {
    const s = await openSignal(f);
    ok(s.info.profile.kind === kind, `${label}: kind ${s.info.profile.kind}, expected ${kind} (${s.info.profile.why})`);
    ok(JSON.stringify(s.info.profile.fixed) === JSON.stringify(fixed), `${label}: fixed ${JSON.stringify(s.info.profile.fixed)}, expected ${JSON.stringify(fixed)}`);
  }
  // (2) a .bed told by its content
  ok(await isBedGraph(file('b.bed', steps(300, 10, () => 0.5)), 'b.bed'), 'a 4-column numeric .bed is a bedGraph');
  ok(!(await isBedGraph(new File(['chr1\t100\t200\tBRCA1\t0\t-\nchr1\t300\t400\tTP53\t0\t+\n'], 'genes.bed'), 'genes.bed')), 'a BED of genes is not');
  ok(await isBedGraph(new File(['track type=bedGraph\nchr1\t0\t10\t1\n'], 'x.bed'), 'x.bed'), 'a track type=bedGraph line');
  // (3) binning past 200,000 intervals keeps each bin's extremes and its mean (brute force)
  {
    const n = 300_000, starts = new Int32Array(n), ends = new Int32Array(n), vals = new Float32Array(n);
    for (let i = 0; i < n; i++) { starts[i] = i * 3; ends[i] = i * 3 + 2 + (i % 2); vals[i] = Math.round(gauss() * 100) / 10; }
    const w = windowOf('chr1', 0, n * 3, 100, starts, ends, vals);
    ok(w.binned, 'binned past 200,000 intervals');
    let bad = 0;
    for (let k = 0; k < w.starts.length; k += 97) {
      let mn = Infinity, mx = -Infinity, sum = 0, cov = 0;
      for (let i = Math.max(0, Math.floor(w.starts[k] / 3) - 2); i < n && starts[i] < w.ends[k]; i++) {
        const ov = Math.min(ends[i], w.ends[k]) - Math.max(starts[i], w.starts[k]);
        if (ov <= 0) continue;
        mn = Math.min(mn, vals[i]); mx = Math.max(mx, vals[i]); sum += vals[i] * ov; cov += ov;
      }
      if (mn !== w.min[k] || mx !== w.max[k] || Math.abs(sum / cov - w.mean[k]) > 1e-4) bad++;
    }
    ok(bad === 0, `binned extremes and means: ${bad} bins off`);
  }
  // (4) pixel columns keep the extremes under them, forward and reversed axis; (5) a gap is no data
  {
    const rows = steps(4000, 25, i => (i >= 2000 && i < 2100 ? NaN : Math.round(gauss() * 50))).filter(r => !Number.isNaN(r[2]));
    const s = await openSignal(file('c.bedGraph', rows));
    const w = (await s.window('chr1', 0, 100_000, 1))!;
    for (const reverse of [false, true]) {
      const W = 800, x = (p: number) => (reverse ? W - (p / 100_000) * W : (p / 100_000) * W);
      const c = signalColumns(w, x, 0, W);
      let bad = 0;
      for (let col = 0; col < W; col += 7) {
        let mn = Infinity, mx = -Infinity;
        for (const [a, b, v] of rows) { const xa = Math.min(x(a), x(b)), xb = Math.max(x(a), x(b)); if (xb > col && xa < col + 1) { mn = Math.min(mn, v); mx = Math.max(mx, v); } }
        if (mn === Infinity ? c.has[col] !== 0 : c.min[col] !== mn || c.max[col] !== mx) bad++;
      }
      ok(bad === 0, `pixel extremes (${reverse ? 'reversed' : 'forward'} axis): ${bad} columns off`);
      const gapCol = Math.floor(reverse ? W - (51_250 / 100_000) * W : (51_250 / 100_000) * W);
      ok(c.has[gapCol] === 0, `the gap is no data (${reverse ? 'reversed' : 'forward'})`);
      const ext = columnsExtent(c)!, r = signalRange(s.info.profile, 'auto', ext);
      ok(r[0] === -Math.max(Math.abs(ext[0]), Math.abs(ext[1])) && r[1] === -r[0], 'a signed kind is drawn ± its largest magnitude');
    }
  }
  // (6) 0 and 100 counted apart: zeros alone (a depth's or a CPM's empty stretches) are no percentage
  {
    const kinds: [string, File, SignalKind, [number, number] | null][] = [
      ['low-pass depth 0–6, 40 % zeros', file('lowpass.depth.bedGraph', steps(20000, 1000, () => (rnd() < 0.4 ? 0 : Math.floor(rnd() * 6) + 1))), 'counts', null],
      ['RNA CPM 0–80, introns 0', file('rna.cpm.bedGraph', steps(20000, 100, i => (i % 2 ? 0 : +(rnd() * 80).toFixed(2)))), 'positive', null],
      ['a CpG depth named like methylation: whole numbers below 100', file('cpg_depth.bedGraph', steps(5000, 40, () => (rnd() < 0.3 ? 0 : Math.floor(rnd() * 60)))), 'counts', null],
      ['methylation % without a telling name: 0 and 100 both pile up', file('sample1.bedGraph', steps(3000, 40, i => (i % 3 === 0 ? 0 : i % 3 === 1 ? 100 : +(rnd() * 100).toFixed(1)))), 'percent', [0, 100]],
      ['a percentage of integers reaching 100', file('sample2.bedGraph', steps(3000, 40, i => (i % 4 === 0 ? 0 : i % 4 === 1 ? 100 : Math.round(rnd() * 100)))), 'percent', [0, 100]],
    ];
    for (const [label, f, kind, fixed] of kinds) {
      const s = await openSignal(f);
      ok(s.info.profile.kind === kind, `${label}: kind ${s.info.profile.kind}, expected ${kind} (${s.info.profile.why})`);
      ok(JSON.stringify(s.info.profile.fixed) === JSON.stringify(fixed), `${label}: fixed ${JSON.stringify(s.info.profile.fixed)}, expected ${JSON.stringify(fixed)}`);
    }
  }
  // (7) the genome build: a bigWig's chromosome lengths (tiny bigWigs written with pyBigWig, chr17 alone, three values
  // over hg19's BRCA1 exon 24: hg19 chr17 is 81,195,210 bp, hg38's 83,257,441), a bedGraph's track line db=
  {
    const bw = (b64: string) => new File([Buffer.from(b64, 'base64')], 'x.bw');
    const h19 = await openSignal(bw(HG19_BW)), h38 = await openSignal(bw(HG38_BW));
    ok(h19.info.asm?.build === 'GRCh37' && /chr17 is 81,195,210 bp/.test(h19.info.asm.note), `hg19 bigWig: ${JSON.stringify(h19.info.asm)}`);
    ok(h38.info.asm?.build === 'GRCh38', `hg38 bigWig: ${JSON.stringify(h38.info.asm)}`);
    ok(!!signalBuildMismatch(h19.info, 'GRCh38') && /GRCh37/.test(signalBuildMismatch(h19.info, 'GRCh38')!), 'an hg19 bigWig on GRCh38 warns');
    ok(signalBuildMismatch(h19.info, 'GRCh37') === null && signalBuildMismatch(h38.info, 'GRCh38') === null, 'a bigWig on its own build does not warn');
    ok(signalBuildMismatch(h19.info, 'custom') === null, 'a custom genome: nothing said');
    const w = (await h19.window('chr17', 41196300, 41196700, 1))!;
    ok(w.starts.length === 3 && w.starts[0] === 41196311 && w.mean[1] === 4.25, 'the bigWig values read, 0-based');
    const db19 = await openSignal(file('cnv.bedgraph', steps(500, 1000, () => +(gauss() * 0.15).toFixed(3)), 'track type=bedGraph name="cnv" db=hg19\n'));
    ok(db19.info.track.db === 'hg19' && db19.info.asm?.build === 'GRCh37', `db=hg19: ${JSON.stringify(db19.info.asm)}`);
    ok(!!signalBuildMismatch(db19.info, 'GRCh38') && signalBuildMismatch(db19.info, 'GRCh37') === null, 'db=hg19 warns on GRCh38 only');
    const db38 = await openSignal(file('c38.bedgraph', steps(50, 10, () => 1), 'track type=bedGraph db=hg38\n'));
    ok(db38.info.asm?.build === 'GRCh38' && signalBuildMismatch(db38.info, 'GRCh38') === null, 'db=hg38 on GRCh38: no warning');
    const mm = await openSignal(file('m.bedgraph', steps(50, 10, () => 1), 'track type=bedGraph db=mm10\n'));
    ok(mm.info.asm?.other === 'mm10' && !!signalBuildMismatch(mm.info, 'GRCh38'), 'db=mm10: another genome, warned');
    const none = await openSignal(file('n.bedgraph', steps(50, 10, () => 1)));
    ok(none.info.asm === null && signalBuildMismatch(none.info, 'GRCh38') === null, 'a bedGraph telling no build: nothing said');
    ok(signalBuild([{ name: 'chr1', length: 249250621 }], { db: 'hg38' })?.build === 'GRCh37', 'the lengths win over a db=');
  }
  console.log(`signal-check: ${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
// pyBigWig: addHeader([('chr17', length)], maxZooms=0); addEntries chr17 41196311-41196411 1.5, 41196411-41196511 4.25, 41196511-41196611 2.0
const HG19_BW = 'JvyPiAQAAABoAAAAAAAAAJkAAAAAAAAAzQAAAAAAAAAAAAAAAAAAAAAAAABAAAAAAAAAAACAAAAAAAAAAAAAACwBAAAAAAAAAAAAAAAA+D8AAAAAAAARQAAAAAAAOIhAAAAAAID+okCRjMp4AQAAAAUAAAAIAAAAAQAAAAAAAAAAAAAAAAAAAAEAAQBjaHIxNwAAAADK8NYEAQAAAAAAAAB4nGNgYGAQn13C5DynhIkBChgZmMFi1bNBYgfsQfR9MLvD4T5CrQMAaB4N/uCsaCRAAAAAAQAAAAAAAAAAAAAAF5t0AgAAAABDnHQCHAAAAAAAAAABAAAAAAAAAAEAAQAAAAAAF5t0AgAAAABDnHQCoQAAAAAAAAAsAAAAAAAAACb8j4g=';
const HG38_BW = 'JvyPiAQAAABoAAAAAAAAAJkAAAAAAAAAzQAAAAAAAAAAAAAAAAAAAAAAAABAAAAAAAAAAACAAAAAAAAAAAAAACwBAAAAAAAAAAAAAAAA+D8AAAAAAAARQAAAAAAAOIhAAAAAAID+okCRjMp4AQAAAAUAAAAIAAAAAQAAAAAAAAAAAAAAAAAAAAEAAQBjaHIxNwAAAABhaPYEAQAAAAAAAAB4nGNgYGAQn13C5DynhIkBChgZmMFi1bNBYgfsQfR9MLvD4T5CrQMAaB4N/uCsaCRAAAAAAQAAAAAAAAAAAAAAF5t0AgAAAABDnHQCHAAAAAAAAAABAAAAAAAAAAEAAQAAAAAAF5t0AgAAAABDnHQCoQAAAAAAAAAsAAAAAAAAACb8j4g=';
void main();
