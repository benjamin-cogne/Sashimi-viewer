/**
 * The CNV screen button of the viewer's toolbar: a sample's read depth along the chromosome of the view, or along every primary
 * chromosome, from its index alone (LocalDataSource.indexDepth, depthScan.ts), made a probes-only patient of the
 * array-CGH store (calls by its CBS, annotation, ISCN, classification) and shown in the viewer (CnvScanPanel.tsx).
 */
import { useRef, useState } from 'react';
import { Icon, Popover } from '../components/sashimi/controls';
import { cgh } from '../components/sashimi/cghStore';
import { depthProfile, scanOpts, scanTable, sexOfDepth, type Band, type ScanSex } from '../components/sashimi/depthScan';
import type { GenomeBuild } from './ensembl';
import type { IndexDepth, LocalDataSource, LocalSample } from './localSource';
import { isRemote } from './remote';

const MAIN = /^chr([1-9]|1\d|2[0-2]|X|Y)$/;
/** bins asked for: about 100 kb over the genome (30,000 "probes", a 60k array's spacing), 16 kb on one chromosome */
const BIN_GENOME = 6 * 16384, BIN_CHROM = 16384;
const canon = (c: string) => { const b = c.replace(/^chr/i, '').toUpperCase(); return `chr${b === 'MT' ? 'M' : b}`; };
const AUTO_KEY = 'sashimi.cnvAutoCheck';
const kb = (n: number) => `${(n / 1000).toFixed(n < 100_000 ? 1 : 0)} kb`;

/** a scan done: a probes-only patient of the array-CGH store (cghKey), shown in the viewer (CnvScanPanel.tsx) */
export interface CnvScan {
  /** its patient on the array-CGH store */
  cghKey: string;
  sample: LocalSample; refs: LocalSample[]; build: GenomeBuild; sex: ScanSex;
  /** the chromosome scanned alone, else the whole genome */
  chrom: string | null;
  bin: number; bands: Map<string, Band[]>; difficult: Map<string, { start: number; end: number }[]>;
  /** chromosome lengths covered by the bins */
  lengths: Map<string, number>;
  /** how it was made (the panel's header) */
  about: { src: string; norm: string; sex: string; bins: number; masked: number; hard: number; noise: number; minProbes: number; minLr: number };
  /** the read check run by itself once the calls are made (asked with a reference sample) */
  autoCheck: boolean;
  /** what a window of the read check costs per file, the sample's first then the references' (from their index), and whether it comes from a URL */
  cost: { name: string; remote: boolean; windowBytes: number }[];
}


export function DepthScanButton({ ds, samples, build, chromOfView, onResult }: {
  ds: LocalDataSource; samples: LocalSample[]; build: GenomeBuild;
  /** the chromosome of the view shown (read when the panel opens) */
  chromOfView: () => string | null;
  /** a scan done: shown in the viewer */
  onResult: (s: CnvScan) => void;
}) {
  const usable = samples.filter(s => (s.kind === 'bam' || s.kind === 'cram') && !s.embedded && !s.pending);
  const [open, setOpen] = useState(false);
  const [id, setId] = useState<number | null>(null);
  const [scope, setScope] = useState<'chrom' | 'genome'>('chrom');
  /** 'own': the sample's autosomal median; 'others': the median of every other sample; else one sample's id */
  const [norm, setNorm] = useState<string>('own');
  const [sexPick, setSexPick] = useState<'auto' | ScanSex>('auto');
  const [maskHard, setMaskHard] = useState(true);
  /** the read check run by itself after a scan against a reference (remembered in this browser) */
  const [autoCheck, setAutoCheckState] = useState(() => { try { return localStorage.getItem(AUTO_KEY) !== '0'; } catch { return true; } });
  const setAutoCheck = (v: boolean) => { setAutoCheckState(v); try { localStorage.setItem(AUTO_KEY, v ? '1' : '0'); } catch { /* storage blocked */ } };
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
      const read = async (s: LocalSample, bin: number): Promise<IndexDepth> => {
        const d = await ds.indexDepth(s.id, bin, ac.signal);
        if (!d) throw new Error(`${s.name}: its index gives no depth${s.kind === 'bam' ? ' (a .csi index has no linear index: index the BAM as .bai, samtools index -b)' : ''}`);
        return d;
      };
      let all = await Promise.all([sample, ...refsOf].map(s => read(s, want)));
      // one bin size for all (a CRAM's bins are at least twice its slices): the others read again at the largest
      const B = Math.max(...all.map(d => d.bin));
      all = await Promise.all(all.map((d, i) => (d.bin === B ? d : read([sample, ...refsOf][i], B))));
      setBusy(maskHard ? 'reading the cytobands, segmental duplications, blacklist…' : 'reading the cytobands…');
      const bands = new Map<string, Band[]>(), difficult = new Map<string, { start: number; end: number }[]>();
      let hardFailed = false;
      await Promise.all(all[0].chroms.map(async c => {
        try { bands.set(c.chrom, (await ds.getCytobands(c.chrom)) ?? []); } catch { /* offline: nothing masked but the PARs */ }
        if (maskHard) try { const h = await ds.getDifficultRegions(c.chrom); difficult.set(c.chrom, [...h.segdup, ...h.blacklist]); } catch { hardFailed = true; }
      }));
      if (ac.signal.aborted) return;
      const guess = all.map(d => sexOfDepth(d, build));
      const sex = sexPick === 'auto' ? guess[0].sex : sexPick;
      const r = depthProfile(all[0], { build, sex, bands, difficult, refs: all.slice(1).map((d, i) => ({ d, sex: guess[i + 1].sex })), only: sc === 'chrom' ? [chrom!] : undefined });
      if (!r.rows.some(x => Number.isFinite(x.lr))) throw new Error(`${sample.name}: no read in the index${sc === 'chrom' ? ` on ${chrom}` : ''}`);
      const normText = !refsOf.length ? 'the sample\'s own autosomal median' : refsOf.length === 1 ? `${refsOf[0].name} (same bins)` : `the median of ${refsOf.map(s => s.name).join(', ')}`;
      const src = sample.kind === 'cram' ? 'CRAI slices' : 'BAI linear index';
      const sexText = `${sex}${sexPick === 'auto' ? ` (from the depth: X ${guess[0].x.toFixed(2)}, Y ${guess[0].y.toFixed(2)} of the autosomes)` : ' (chosen)'}`;
      const o = scanOpts(refsOf.length > 0);
      const hardText = maskHard ? (hardFailed ? 'segmental duplications / blacklist not read (offline): not left out' : `${r.difficult} bins half in segmental duplications or the ENCODE blacklist left out`) : 'segmental duplications and blacklist kept';
      const lines = [
        `Read depth from the index of ${sample.file.name} (${src}), not from the reads`,
        `Region: ${sc === 'chrom' ? chrom : 'chr1-22, X, Y'}; bins of ${B} bp (${r.n} bins, ${r.masked} left out: centromeres, heterochromatin, PARs, no reads; ${hardText})`,
        `Normalised by: ${normText}; log2 of the depth ratio, centred on the autosomes; sex ${sexText}`,
        `Calls: CBS, ${o.minProbes} bins or more, |mean log2| ${o.minLr} or more`,
      ];
      const name = `${sample.name} · depth`;
      const text = scanTable(r, { sample: name, build, lines });
      const cghKey = cgh.addComputed({
        name: `${sample.name}.depth-scan.tsv`, sample: name, build, text, sex, open: false, opts: o, chrom: sc === 'chrom' ? chrom! : undefined,
        meta: [['Read depth from', `${sample.file.name} (${src})`], ['Region', sc === 'chrom' ? chrom! : 'chr1-22, X, Y'], ['Bins', `${kb(B)} (${r.n}; ${r.masked} left out)`], ['Difficult regions', hardText], ['Normalised by', normText], ['Sex', sexText], ['Noise per bin (log2)', r.noise.toFixed(3)], ['Calls', `CBS, >= ${o.minProbes} bins, |log2| >= ${o.minLr}`]],
      });
      const lengths = new Map<string, number>();
      for (const x of r.rows) lengths.set(x.chrom, Math.max(lengths.get(x.chrom) ?? 0, x.end));
      onResult({ cghKey, sample, refs: refsOf, build, sex, chrom: sc === 'chrom' ? chrom : null, bin: B, bands, difficult, lengths,
        about: { src, norm: normText, sex: sexText, bins: r.n, masked: r.masked, hard: r.difficult, noise: r.noise, ...o },
        autoCheck: autoCheck && refsOf.length > 0,
        cost: [sample, ...refsOf].map((x, i) => ({ name: x.name, remote: isRemote(x.file), windowBytes: all[i].windowBytes })) });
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
        <label className="flex items-start gap-2 text-[12px]" title="Bins half covered or more by segmental duplications (UCSC genomicSuperDups: 1 kb or more at 90 % identity or more) or the ENCODE blacklist are left out: reads map there ambiguously, and their depth follows the copies of the paralogues, the main source of false calls. A CNV of the unique sequence between duplications (22q11.2 between its LCRs) is still seen">
          <input type="checkbox" checked={maskHard} onChange={e => setMaskHard(e.target.checked)} className="mt-0.5" aria-label="Leave out difficult regions" />
          <span>Leave out segmental duplications and the ENCODE blacklist <span className="text-slate-400">(UCSC)</span></span>
        </label>
        <label className="flex items-start gap-2 text-[12px]" title="Once the calls are made, each is checked with its reads (MAPQ 20 or more, inside against its flanks, over the reference sample's): its verdict and z-score go in its note. Only against a reference sample, where the check stands on its own; at once for files of this computer, from URLs when it costs 300 MB or less (else the button gives the cost)">
          <input type="checkbox" checked={autoCheck} onChange={e => setAutoCheck(e.target.checked)} className="mt-0.5" aria-label="Check the calls with their reads" />
          <span className={norm === 'own' ? 'text-slate-400' : ''}>Check the calls with their reads when done <span className="text-slate-400">(with a reference sample)</span></span>
        </label>
        <div className="text-[11px] text-slate-500 leading-snug">
          An estimate from the index: the bytes of the reads in each bin (BAI, indexcov's method) or the CRAM slices of a fixed number of reads per bp (CRAI). No read is decoded, so a 30× genome takes seconds, even from a URL.
          Calls need 5 bins and |log2| 0.3 with a reference sample (0.4 without). They open above the tracks in the array-CGH view (annotation, ISCN, classification); a click on a call opens it in the viewer, and each call can be checked with its reads (mapping quality).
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
