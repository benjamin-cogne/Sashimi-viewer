/**
 * The CNV screen button of the viewer's toolbar: a sample's read depth along the chromosome of the view, or along every primary
 * chromosome, from its index alone (LocalDataSource.indexDepth, depthScan.ts), segmented and called (CBS), shown in the
 * viewer (CnvScanPanel.tsx); from there also on the array-CGH page as a probes-only patient (ISCN, ClinGen, export).
 */
import { useRef, useState } from 'react';
import { Icon, Popover } from '../components/sashimi/controls';
import { cgh } from '../components/sashimi/cghStore';
import { depthProfile, scanCalls, scanTable, sexOfDepth, type Band, type DepthBins, type ScanCall, type ScanResult, type ScanSex } from '../components/sashimi/depthScan';
import type { GenomeBuild } from './ensembl';
import type { LocalDataSource, LocalSample } from './localSource';

const MAIN = /^chr([1-9]|1\d|2[0-2]|X|Y)$/;
/** bins asked for: about 100 kb over the genome (30,000 "probes", a 60k array's spacing), 16 kb on one chromosome */
const BIN_GENOME = 6 * 16384, BIN_CHROM = 16384;
const canon = (c: string) => { const b = c.replace(/^chr/i, '').toUpperCase(); return `chr${b === 'MT' ? 'M' : b}`; };
const kb = (n: number) => `${(n / 1000).toFixed(n < 100_000 ? 1 : 0)} kb`;

/** a scan done: what the viewer's panel draws */
export interface CnvScan {
  key: number; sample: LocalSample; refs: LocalSample[]; build: GenomeBuild; sex: ScanSex;
  /** the chromosome scanned alone, else the whole genome */
  chrom: string | null;
  bin: number; result: ScanResult; calls: ScanCall[]; segs: Map<string, { start: number; end: number; mean: number }[]>;
  bands: Map<string, Band[]>;
  /** how it was made, line by line (the panel's header, the table's `#` lines) */
  about: { src: string; norm: string; sex: string };
  /** the same bins on the array-CGH page, as a probes-only patient */
  toCgh: () => void;
}

export function DepthScanButton({ ds, samples, build, chromOfView, onResult, onCghShown }: {
  ds: LocalDataSource; samples: LocalSample[]; build: GenomeBuild;
  /** the chromosome of the view shown (read when the panel opens) */
  chromOfView: () => string | null;
  /** a scan done: drawn in the viewer */
  onResult: (s: CnvScan) => void;
  /** a scan put on the array-CGH page: show the page */
  onCghShown: () => void;
}) {
  const usable = samples.filter(s => (s.kind === 'bam' || s.kind === 'cram') && !s.embedded && !s.pending);
  const [open, setOpen] = useState(false);
  const [id, setId] = useState<number | null>(null);
  const [scope, setScope] = useState<'chrom' | 'genome'>('chrom');
  /** 'own': the sample's autosomal median; 'others': the median of every other sample; else one sample's id */
  const [norm, setNorm] = useState<string>('own');
  const [sexPick, setSexPick] = useState<'auto' | ScanSex>('auto');
  const [busy, setBusy] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  if (!usable.length) return null;
  const chrom = (() => { const c = chromOfView(); return c && MAIN.test(canon(c)) ? canon(c) : null; })();
  const sample = usable.find(s => s.id === id) ?? usable.find(s => s.lib?.type === 'dna') ?? usable[0];
  const others = usable.filter(s => s.id !== sample.id);
  const sc = scope === 'chrom' && !chrom ? 'genome' : scope;

  const run = async () => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    setError(null); setBusy('reading the index…');
    try {
      const refsOf = norm === 'own' ? [] : norm === 'others' ? others : others.filter(s => String(s.id) === norm);
      const want = sc === 'chrom' ? BIN_CHROM : BIN_GENOME;
      const read = async (s: LocalSample, bin: number): Promise<DepthBins> => {
        const d = await ds.indexDepth(s.id, bin, ac.signal);
        if (!d) throw new Error(`${s.name}: its index gives no depth${s.kind === 'bam' ? ' (a .csi index has no linear index: index the BAM as .bai, samtools index -b)' : ''}`);
        return d;
      };
      let all = await Promise.all([sample, ...refsOf].map(s => read(s, want)));
      // one bin size for all (a CRAM's bins are at least twice its slices): the others read again at the largest
      const B = Math.max(...all.map(d => d.bin));
      all = await Promise.all(all.map((d, i) => (d.bin === B ? d : read([sample, ...refsOf][i], B))));
      setBusy('reading the cytobands…');
      const bands = new Map<string, Band[]>();
      await Promise.all(all[0].chroms.map(async c => { try { bands.set(c.chrom, (await ds.getCytobands(c.chrom)) ?? []); } catch { /* offline: nothing masked but the PARs */ } }));
      if (ac.signal.aborted) return;
      const guess = all.map(d => sexOfDepth(d, build));
      const sex = sexPick === 'auto' ? guess[0].sex : sexPick;
      const r = depthProfile(all[0], { build, sex, bands, refs: all.slice(1).map((d, i) => ({ d, sex: guess[i + 1].sex })), only: sc === 'chrom' ? [chrom!] : undefined });
      if (!r.rows.some(x => Number.isFinite(x.lr))) throw new Error(`${sample.name}: no read in the index${sc === 'chrom' ? ` on ${chrom}` : ''}`);
      const normText = !refsOf.length ? 'the sample\'s own autosomal median' : refsOf.length === 1 ? `${refsOf[0].name} (same bins)` : `the median of ${refsOf.map(s => s.name).join(', ')}`;
      const src = all[0] && sample.kind === 'cram' ? 'CRAI slices' : 'BAI linear index';
      const sexText = `${sex}${sexPick === 'auto' ? ` (from the depth: X ${guess[0].x.toFixed(2)}, Y ${guess[0].y.toFixed(2)} of the autosomes)` : ' (chosen)'}`;
      const lines = [
        `Read depth from the index of ${sample.file.name} (${src}), not from the reads`,
        `Region: ${sc === 'chrom' ? chrom : 'chr1-22, X, Y'}; bins of ${B} bp (${r.n} bins, ${r.masked} left out: centromeres, heterochromatin, PARs, no reads)`,
        `Normalised by: ${normText}; log2 of the depth ratio, centred on the autosomes; sex ${sexText}`,
      ];
      const text = scanTable(r, { sample: `${sample.name} · depth`, build, lines });
      setBusy('calling…');
      await new Promise(res => setTimeout(res, 0));
      const { calls, segs } = scanCalls(r, build, sex);
      onResult({
        key: Date.now(), sample, refs: refsOf, build, sex, chrom: sc === 'chrom' ? chrom : null, bin: B, result: r, calls, segs, bands,
        about: { src, norm: normText, sex: sexText },
        toCgh: () => {
          cgh.addComputed({
            name: `${sample.name}.depth-scan.tsv`, sample: `${sample.name} · depth`, build, text, sex, chrom: sc === 'chrom' ? chrom! : undefined,
            meta: [['Read depth from', `${sample.file.name} (${src})`], ['Region', sc === 'chrom' ? chrom! : 'chr1-22, X, Y'], ['Bins', `${kb(B)} (${r.n}; ${r.masked} left out)`], ['Normalised by', normText], ['Sex', sexText], ['Noise per bin (log2)', r.noise.toFixed(3)]],
          });
          onCghShown();
        },
      });
      setBusy(null); setOpen(false);
    } catch (e) {
      if (ac.signal.aborted) return;
      setBusy(null); setError((e as Error).message);
    }
  };

  const radio = (on: boolean) => `w-3.5 h-3.5 rounded-full border grid place-items-center ${on ? 'border-accent-600' : 'border-slate-300'}`;
  const choice = (on: boolean, label: React.ReactNode, hint: string, pick: () => void, disabled = false) => (
    <button type="button" onClick={pick} disabled={disabled} title={hint} className="w-full flex items-start gap-2 px-1.5 py-1 rounded-md text-left hover:bg-slate-50 disabled:opacity-40 disabled:hover:bg-transparent">
      <span className={`${radio(on)} mt-0.5 shrink-0`}>{on && <span className="w-1.5 h-1.5 rounded-full bg-accent-600" />}</span>
      <span className="text-[12px] text-slate-800">{label}</span>
    </button>
  );
  return (
    <Popover width={360} open={open} onOpenChange={v => { setOpen(v); if (!v) { abort.current?.abort(); setBusy(null); } }} label="CNV screen"
      title="CNV screen: the read depth of a sample along this chromosome, or the whole genome, from its index alone (seconds), shown like an array-CGH with its gains and losses"
      buttonClass="inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border border-slate-200 bg-white text-[12.5px] font-medium text-slate-700 hover:bg-slate-50 whitespace-nowrap"
      button={<><Icon name="depth" size={15} />CNV screen</>}>
      <div className="space-y-2.5 text-[12px] text-slate-700" data-depth-scan>
        <div className="font-semibold text-slate-900">Read depth along the genome, from the index</div>
        <label className="flex items-center gap-2">
          <span className="w-16 text-slate-500">Sample</span>
          <select value={sample.id} onChange={e => { setId(Number(e.target.value)); setNorm('own'); }} aria-label="Sample to scan"
            className="flex-1 min-w-0 border border-slate-200 rounded-md px-1.5 py-1 bg-white text-[12px]">
            {usable.map(s => <option key={s.id} value={s.id}>{s.name}{s.lib?.type === 'rna' ? ' (RNA)' : ''}</option>)}
          </select>
        </label>
        {sample.lib?.type === 'rna' && <div className="text-[11px] text-amber-700">An RNA-seq sample: its depth is expression, not copy number.</div>}
        <div>
          <div className="text-slate-500 mb-0.5">Region</div>
          {choice(sc === 'chrom', <>This chromosome{chrom ? <> · <b>{chrom}</b></> : ' (no view open)'} <span className="text-slate-400">bins of 16 kb</span></>, 'The chromosome of the view, in bins of 16 kb (BAM; a CRAM\'s follow its slices); the depth is normalised over the whole genome all the same', () => setScope('chrom'), !chrom)}
          {choice(sc === 'genome', <>All main chromosomes · chr1–22, X, Y <span className="text-slate-400">bins of ~100 kb</span></>, 'Every primary chromosome, in bins of 98 kb (about 30,000 bins): the whole-genome view of the array-CGH page', () => setScope('genome'))}
        </div>
        <label className="flex items-center gap-2">
          <span className="w-16 text-slate-500">Normalise</span>
          <select value={norm} onChange={e => setNorm(e.target.value)} aria-label="Normalise by"
            title="The expected depth of each bin. The sample's own median leaves the waves of GC content and mappability; other samples of the same protocol (same capture, same sequencer) take them out, as a CNV caller's reference does"
            className="flex-1 min-w-0 border border-slate-200 rounded-md px-1.5 py-1 bg-white text-[12px]">
            <option value="own">the sample's own genome median</option>
            {others.length > 1 && <option value="others">the median of the {others.length} other samples</option>}
            {others.map(s => <option key={s.id} value={String(s.id)}>{s.name}</option>)}
          </select>
        </label>
        <label className="flex items-center gap-2">
          <span className="w-16 text-slate-500">Sex</span>
          <select value={sexPick} onChange={e => setSexPick(e.target.value as 'auto' | ScanSex)} aria-label="Sex"
            title="A male's X and Y are doubled, so that a normal male X is at 0 as with a sex-matched array reference. Automatic: from the depth of chrX against the autosomes"
            className="flex-1 min-w-0 border border-slate-200 rounded-md px-1.5 py-1 bg-white text-[12px]">
            <option value="auto">from the depth of chrX</option><option value="female">female</option><option value="male">male</option>
          </select>
        </label>
        <div className="text-[11px] text-slate-500 leading-snug">
          An estimate from the index: the bytes of the reads in each bin (BAI, indexcov's method) or the CRAM slices of a fixed number of reads per bp (CRAI). No read is decoded, so a 30× genome takes seconds, even from a URL.
          A gain or loss of one copy over 3 bins or more is seen; repeats and segmental duplications can mislead. The plot and its calls open above the tracks; each call can be checked with its reads (mapping quality), and the scan sent to the array-CGH page.
        </div>
        {error && <div className="text-[11.5px] text-red-600" role="alert">{error}</div>}
        <div className="flex items-center justify-end gap-2">
          {busy && <span className="text-[11px] text-slate-500">{busy}</span>}
          <button type="button" onClick={() => void run()} disabled={!!busy}
            className="h-7 px-3 rounded-lg text-xs font-semibold bg-accent-600 text-white hover:bg-accent-700 disabled:opacity-40" data-depth-scan-run>Scan</button>
        </div>
      </div>
    </Popover>
  );
}
