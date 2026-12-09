/**
 * The CNV screen button of the viewer's toolbar: a sample's read depth along the chromosome of the view, or along every primary
 * chromosome, from its index alone (LocalDataSource.indexDepth, depthScan.ts), made a probes-only patient of the
 * CNVs store (calls by its CBS, annotation, ISCN, classification): the CNVs page opens on it (main.tsx), with the scan's
 * own strip (CnvScanStrip.tsx).
 */
import { useEffect, useRef, useState } from 'react';
import { Icon, Popover } from '../components/sashimi/controls';
import { cgh } from '../components/sashimi/cghStore';
import { CHECK_MAPQ, SCAN_MIN_BINS, depthProfile, gcCurveLine, scanOpts, scanTable, sexOfDepth, type Band, type DepthBins, type ScanGc, type ScanSex } from '../components/sashimi/depthScan';
import { gcAssemblyMismatch, gcOfBuild } from '../components/sashimi/gcContent';
import { GC_CELL } from '../components/sashimi/gcContentData';
import type { GenomeBuild } from './ensembl';
import type { IndexDepth, LocalDataSource, LocalSample } from './localSource';
import { isRemote } from './remote';

const MAIN = /^chr([1-9]|1\d|2[0-2]|X|Y)$/;
/** bins asked for: about 100 kb over the genome (30,000 "probes", a 60k array's spacing), 16 kb on one chromosome */
/**
 * Bins of a scan from the index: 32 kb over the genome (two BAI tiles), 16 kb on one chromosome. Tiles measured to the
 * byte inside their BGZF blocks (localSource.ts indexDepth): on GIAB HG002 (60×), 32 kb bins are less noisy than the
 * 98 kb bins of whole blocks were (0.033 against 0.037 log2 on its own median).
 */
const BIN_GENOME = 2 * 16384, BIN_CHROM = 16384;
const canon = (c: string) => { const b = c.replace(/^chr/i, '').toUpperCase(); return `chr${b === 'MT' ? 'M' : b}`; };
const AUTO_KEY = 'sashimi.cnvAutoCheck', MIN_BINS_KEY = 'sashimi.cnvMinBins', GC_KEY = 'sashimi.cnvGc';
/** the reads scan: past this many bytes of reads to decode it is not shallow sequencing (the index scan reads a 30× genome in seconds) */
const READS_MAX_BYTES = 4e9;
const gb = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.max(1, Math.round(b / 1e6))} MB`);
const kb = (n: number) => `${(n / 1000).toFixed(n < 100_000 ? 1 : 0)} kb`;

/** how a scan was made (its patient's strip on the CNVs page) */
export interface ScanAbout { src: string; norm: string; sex: string; bins: number; masked: number; hard: number; noise: number; minProbes: number; minLr: number;
  /** the GC correction: applied, asked but not applied (`gcText` says why), or off; the noise without it when applied; what it did (curve, figures) */
  gc: 'on' | 'not applied' | 'off'; gcText: string; noiseBefore: number | null; gcInfo?: ScanGc; gcLine?: string }
/** a scan's bins under one state of the GC correction: the table of bins, the patient's header lines, the strip's figures */
export interface ScanVariant { text: string; meta: [string, string][]; about: ScanAbout; /** a bin with a log ratio */ any: boolean; lengths: Map<string, number> }
/** the notes the read check writes start so (a note of the user's own is never overwritten) */
export const CHECK_NOTE = `reads MAPQ≥${CHECK_MAPQ}:`;

/** a scan done: a probes-only patient of the CNVs store (cghKey), shown on the CNVs page with its own strip (CnvScanStrip.tsx) */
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
  about: ScanAbout;
  /** the same scan's bins with (true) or without the GC correction, from the raw depth bins kept (the patient's switch) */
  variant: (gc: boolean) => ScanVariant;
  /** why the GC correction cannot be applied to this scan at all (its file is of another assembly), known when scanning */
  gcBlocked?: string;
  /** the read check run by itself once the calls are made (asked with a reference sample) */
  autoCheck: boolean;
  /** the depth from the index, or from the reads counted (shallow sequencing: no read check, its counts are the reads') */
  source: 'index' | 'reads'; minMapq: number;
  /** what a window of the read check costs per file, the sample's first then the references' (from their index), and whether it comes from a URL */
  cost: { name: string; remote: boolean; windowBytes: number; /** the compressed bytes of each chromosome's reads, by the index */ bytes: Map<string, number> }[];
}


export function DepthScanButton({ ds, samples, build, chromOfView, onResult, ask, bare }: {
  ds: LocalDataSource; samples: LocalSample[]; build: GenomeBuild;
  /** the chromosome of the view shown (read when the panel opens) */
  chromOfView: () => string | null;
  /** a scan done: its patient is on the CNVs store; `last`: the last of the scans asked (the CNVs page opens on it) */
  onResult: (s: CnvScan, last: boolean) => void;
  /** asked from elsewhere (the Apps menu): the panel opens (on that sample, or on all, when given); a new key each time */
  ask?: { key: number; sampleId?: number; all?: boolean } | null;
  /** no button of its own: the panel only, opened by `ask` (the CNVs page's launcher), under the place it is put */
  bare?: boolean;
}) {
  const usable = samples.filter(s => (s.kind === 'bam' || s.kind === 'cram') && !s.embedded && !s.pending);
  const [open, setOpen] = useState(false);
  const [id, setId] = useState<number | null>(null);
  /** every DNA sample scanned in turn, each a patient of its own (the CNVs page opens on the last) */
  const [all, setAll] = useState(false);
  useEffect(() => { if (!ask) return; if (ask.all) setAll(true); else if (ask.sampleId != null) { setAll(false); setId(ask.sampleId); } setOpen(true); }, [ask?.key]); // eslint-disable-line react-hooks/exhaustive-deps
  const [scope, setScope] = useState<'chrom' | 'genome'>('chrom');
  /** 'own': the sample's autosomal median; 'others': the median of every other sample; else one sample's id */
  const [norm, setNorm] = useState<string>('own');
  const [sexPick, setSexPick] = useState<'auto' | ScanSex>('auto');
  const [maskHard, setMaskHard] = useState(true);
  /** the read check run by itself after a scan against a reference (remembered in this browser) */
  const [autoCheck, setAutoCheckState] = useState(() => { try { return localStorage.getItem(AUTO_KEY) !== '0'; } catch { return true; } });
  const setAutoCheck = (v: boolean) => { setAutoCheckState(v); try { localStorage.setItem(AUTO_KEY, v ? '1' : '0'); } catch { /* storage blocked */ } };
  /** each sample's depth corrected for the GC content of its bins (remembered in this browser) */
  const [gcOn, setGcOnState] = useState(() => { try { return localStorage.getItem(GC_KEY) !== '0'; } catch { return true; } });
  const setGcOn = (v: boolean) => { setGcOnState(v); try { localStorage.setItem(GC_KEY, v ? '1' : '0'); } catch { /* storage blocked */ } };
  const [busy, setBusy] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  /** the depth from the index (seconds), or from the reads themselves, counted in bins of `binKb` (shallow sequencing) */
  const [source, setSource] = useState<'index' | 'reads'>('index');
  const [binKb, setBinKb] = useState(100);
  const [minMapq, setMinMapq] = useState(20);
  /** consecutive bins a call needs (CBS's segment of that many bins or more), remembered in this browser */
  const [minBins, setMinBinsState] = useState(() => { try { const v = Number(localStorage.getItem(MIN_BINS_KEY)); return v >= 2 && v <= 100 ? v : SCAN_MIN_BINS; } catch { return SCAN_MIN_BINS; } });
  const setMinBins = (v: number) => { const n = Math.max(2, Math.min(100, Math.round(v) || SCAN_MIN_BINS)); setMinBinsState(n); try { localStorage.setItem(MIN_BINS_KEY, String(n)); } catch { /* storage blocked */ } };
  /** the field while it is typed (kept within 2–100 when left, not at each key: 12 could not be typed) */
  const [minBinsText, setMinBinsText] = useState<string | null>(null);
  // a scan still running when the button goes (the viewer remounted): stopped, it would open the CNVs page later
  useEffect(() => () => abort.current?.abort(), []);
  /** what the reads scan would decode, by the indexes */
  const [estimate, setEstimate] = useState<{ key: string; bytes: number } | null>(null);
  const chrom = (() => { const c = chromOfView(); return c && MAIN.test(canon(c)) ? canon(c) : null; })();
  const sample = usable.find(s => s.id === id) ?? usable.find(s => s.lib?.type === 'dna') ?? usable[0];
  const others = usable.filter(s => s.id !== sample?.id);
  const dnaSamples = usable.some(s => s.lib?.type === 'dna') ? usable.filter(s => s.lib?.type === 'dna') : usable.filter(s => s.lib?.type !== 'rna');
  /** a sample's reference samples, as the normalisation chosen says: none, every other sample, or the one picked (none for itself) */
  const refsFor = (x: LocalSample) => (norm === 'own' ? [] : norm === 'others' ? usable.filter(s => s.id !== x.id) : usable.filter(s => String(s.id) === norm && s.id !== x.id));
  const sc = scope === 'chrom' && !chrom ? 'genome' : scope;
  const refsOf = norm === 'own' ? [] : norm === 'others' ? others : others.filter(s => String(s.id) === norm);
  const estKey = sample ? [sample, ...refsOf].map(s => s.id).join(',') : '';
  useEffect(() => {
    if (!open || source !== 'reads' || !sample || estimate?.key === estKey) return;
    let off = false;
    void Promise.all([sample, ...refsOf].map(s => ds.indexDepth(s.id, BIN_GENOME))).then(ds2 => {
      if (off) return;
      // the whole genome is counted, whatever is shown
      const bytes = ds2.reduce((t, d) => t + (d ? [...d.bytes.values()].reduce((u, b) => u + b, 0) : 0), 0);
      setEstimate({ key: estKey, bytes });
    }).catch(() => { /* said when scanning */ });
    return () => { off = true; };
  }, [open, source, estKey]); // eslint-disable-line react-hooks/exhaustive-deps
  if (!usable.length || !sample) return null;

  /** one sample scanned against its references: its patient put on the CNVs page and told (false: stopped) */
  const scanOne = async (sample: LocalSample, refsOf: LocalSample[], ac: AbortController, setBusy: (t: string | null) => void, last: boolean): Promise<boolean> => {
    setBusy('reading the index…');
    {
      const want = sc === 'chrom' ? BIN_CHROM : BIN_GENOME;
      const read = async (s: LocalSample, bin: number): Promise<IndexDepth> => {
        const d = await ds.indexDepth(s.id, bin, ac.signal);
        if (!d) throw new Error(`${s.name}: its index gives no depth${s.kind === 'bam' ? ' (a .csi index has no linear index: index the BAM as .bai, samtools index -b)' : ''}`);
        return d;
      };
      // the index first in both cases: the reads scan takes from it the sex, the cost, and the level of a chromosome scanned alone
      let all = await Promise.all([sample, ...refsOf].map(s => read(s, want)));
      // one bin size for all (a CRAM's bins are at least twice its slices): the others read again at the largest
      let B = Math.max(...all.map(d => d.bin));
      all = await Promise.all(all.map((d, i) => (d.bin === B ? d : read([sample, ...refsOf][i], B))));
      // the reads scan counts the whole genome even for one chromosome shown: its level and the sex come from the other
      // chromosomes' reads (the index of a shallow genome cannot tell them: a BGZF block spans hundreds of kb at 0.1×)
      const chroms = source === 'reads' ? all[0].chroms.map(c => c.chrom) : sc === 'chrom' ? [chrom!] : all[0].chroms.map(c => c.chrom);
      let bins: DepthBins[] = all, readsText = '';
      if (source === 'reads') {
        const bytes = all.reduce((t, d) => t + chroms.reduce((u, c) => u + (d.bytes.get(c) ?? 0), 0), 0);
        if (bytes > READS_MAX_BYTES) throw new Error(`${gb(bytes)} of reads to decode: not shallow sequencing (0.1–2×). The index scan reads this depth in seconds`);
        B = Math.max(1000, Math.round(binKb * 1000));
        const t0 = performance.now(), counted: number[] = [];
        bins = [];
        for (const [i, s] of [sample, ...refsOf].entries()) {
          const r = await ds.readDepth(s.id, chroms, B, minMapq, { signal: ac.signal, bytes: all[i].bytes,
            onProgress: (f, c) => setBusy(`reading the reads of ${s.name}… ${Math.round(f * 100)} % (${c})`) });
          bins.push(r); counted.push(r.reads);
        }
        readsText = `${counted.map((n, i) => `${[sample, ...refsOf][i].name} ${n.toLocaleString('en-US')}`).join(', ')} reads of MAPQ >= ${minMapq} counted in ${((performance.now() - t0) / 1000).toFixed(0)} s`;
      }
      setBusy(maskHard ? 'reading the cytobands, segmental duplications, blacklist…' : 'reading the cytobands…');
      const bands = new Map<string, Band[]>(), difficult = new Map<string, { start: number; end: number }[]>();
      let hardFailed = false;
      await Promise.all(bins[0].chroms.map(async c => {
        try { bands.set(c.chrom, (await ds.getCytobands(c.chrom)) ?? []); } catch { /* offline: nothing masked but the PARs */ }
        if (maskHard) try { const h = await ds.getDifficultRegions(c.chrom); difficult.set(c.chrom, [...h.segdup, ...h.blacklist]); } catch { hardFailed = true; }
      }));
      if (ac.signal.aborted) return false;
      // the sex from the depth of chrX over the autosomes (the reads' counts for a reads scan)
      const guess = bins.map(d => sexOfDepth(d, build));
      const sex = sexPick === 'auto' ? guess[0].sex : sexPick;
      const refSex = (i: number) => guess[i + 1].sex;
      // the GC table is the build's: a file whose header gives other chromosome lengths is of another assembly, and is not corrected
      // (looked for whatever the checkbox says: the patient's own switch may ask for the correction later)
      let gcSkip: string | undefined;
      for (const s of [sample, ...refsOf]) {
        let why: string | null | undefined;
        // not asked for this scan: a header that cannot be read does not stop it
        try { why = gcAssemblyMismatch(build, await ds.sampleContigs(s.id)); } catch (e) { if (gcOn) throw e; }
        if (why) { gcSkip = refsOf.length ? `${s.name}: ${why}` : why; break; }
      }
      if (ac.signal.aborted) return false;
      const normText = !refsOf.length ? 'the sample\'s own autosomal median' : refsOf.length === 1 ? `${refsOf[0].name} (same bins)` : `the median of ${refsOf.map(s => s.name).join(', ')}`;
      const src = source === 'reads' ? `reads of MAPQ ≥ ${minMapq}, counted (shallow sequencing)` : sample.kind === 'cram' ? 'CRAI slices' : 'BAI linear index';
      const sexText = `${sex}${sexPick === 'auto' ? ` (from the depth: X ${guess[0].x.toFixed(2)}, Y ${guess[0].y.toFixed(2)} of the autosomes)` : ' (chosen)'}`;
      const o = scanOpts(refsOf.length > 0, minBins);
      const name = `${sample.name} · depth`, only = sc === 'chrom' ? [chrom!] : undefined, region = sc === 'chrom' ? chrom! : 'chr1-22, X, Y';
      /** the scan's bins with or without the GC correction (the raw depth bins are kept: the patient's switch asks for the other) */
      const variant = (gc: boolean): ScanVariant => {
        const r = depthProfile(bins[0], { build, sex, bands, difficult, refs: bins.slice(1).map((d, i) => ({ d, sex: refSex(i) })), only,
          gc: gc ? gcOfBuild(build) : undefined, gcCell: GC_CELL, gcSkip });
        const hardText = maskHard ? (hardFailed ? 'segmental duplications / blacklist not read (offline): not left out' : `${r.difficult} bins half in segmental duplications or the ENCODE blacklist left out`) : 'segmental duplications and blacklist kept';
        // the GC correction: what was done, in words; the noise per bin with and without it
        const g = r.gc, gcLine = g ? gcCurveLine(g, build) : null;
        const gcState: 'on' | 'not applied' | 'off' = !g ? 'off' : g.applied ? 'on' : 'not applied';
        const gcText = !g ? 'off' : !g.applied ? `not applied: ${g.why}`
          : `on: ${refsOf.length ? 'each sample\'s depth (the sample\'s, each reference\'s)' : 'the depth'} divided by the depth expected at the bin's GC content, from the sample's own kept autosomal bins (median per 1 % GC class, a curve; reference ${build})`;
        const noiseText = `${r.noise.toFixed(3)}${g?.applied && Number.isFinite(g.noiseBefore) ? ` (${g.noiseBefore.toFixed(3)} before GC correction)` : ''}`;
        const lines = [
          source === 'reads' ? `Read depth from the reads of ${sample.file.name}: ${readsText}; each read counted where it starts (primary alignments; duplicates, QC failures, supplementary records left out)${sc === 'chrom' ? '; the whole genome counted, its autosomes the level of the chromosome shown' : ''}` : `Read depth from the index of ${sample.file.name} (${src}), not from the reads`,
          `Region: ${region}; bins of ${B} bp (${r.n} bins, ${r.masked} left out: centromeres, heterochromatin, PARs, no reads; ${hardText})`,
          `Normalised by: ${normText}; log2 of the depth ratio, centred on the autosomes; sex ${sexText}`,
          `GC correction: ${gcText}`,
          ...(gcLine ? [`GC curve: ${gcLine}`] : []),
          `Noise per bin (log2): ${noiseText}`,
          `Calls: CBS, ${o.minProbes} bins or more, |mean log2| ${o.minLr} or more`,
        ];
        const lengths = new Map<string, number>();
        for (const x of r.rows) lengths.set(x.chrom, Math.max(lengths.get(x.chrom) ?? 0, x.end));
        return {
          text: scanTable(r, { sample: name, build, lines }), any: r.rows.some(x => Number.isFinite(x.lr)), lengths,
          meta: [['Read depth from', `${sample.file.name} (${src})`], ['Region', region], ['Bins', `${kb(B)} (${r.n}; ${r.masked} left out)`], ['Difficult regions', hardText], ['Normalised by', normText], ['GC correction', gcText], ...(gcLine ? [['GC curve', gcLine] as [string, string]] : []), ['Sex', sexText], ['Noise per bin (log2)', noiseText], ['Calls', `CBS, >= ${o.minProbes} bins, |log2| >= ${o.minLr}`]],
          about: { src, norm: normText, sex: sexText, bins: r.n, masked: r.masked, hard: r.difficult, noise: r.noise, ...o, gc: gcState, gcText, noiseBefore: g?.applied && Number.isFinite(g.noiseBefore) ? g.noiseBefore : null, ...(g ? { gcInfo: g } : {}), ...(gcLine ? { gcLine } : {}) },
        };
      };
      const v = variant(gcOn);
      if (!v.any) throw new Error(`${sample.name}: no read ${source === 'reads' ? `of MAPQ ${minMapq} or more` : 'in the index'}${sc === 'chrom' ? ` on ${chrom}` : ''}`);
      // the array-CGH table hides calls of fewer probes than its filter: a scan asking for fewer bins lowers it
      if (cgh.get().filter.minProbes > o.minProbes) cgh.setFilter({ minProbes: o.minProbes });
      // a scan run again replaces its patient: the classes and the notes typed stay on the calls of the same coordinates; the read check's own notes are made again
      const cghKey = cgh.addComputed({ name: `${sample.name}.depth-scan.tsv`, sample: name, build, text: v.text, sex, open: false, opts: o, bin: B, source, chrom: sc === 'chrom' ? chrom! : undefined, meta: v.meta,
        keepNote: n => !n.startsWith(CHECK_NOTE) });
      onResult({ cghKey, sample, refs: refsOf, build, sex, chrom: sc === 'chrom' ? chrom : null, bin: B, bands, difficult, lengths: v.lengths, about: v.about, variant, ...(gcSkip ? { gcBlocked: gcSkip } : {}),
        // the reads scan counted the reads already (MAPQ filtered); its windows of a shallow genome hold a read or two
        autoCheck: autoCheck && refsOf.length > 0 && source === 'index', source, minMapq,
        cost: [sample, ...refsOf].map((x, i) => ({ name: x.name, remote: isRemote(x.file), windowBytes: all[i].windowBytes, bytes: all[i].bytes })) }, last);
      return true;
    }
  };
  /** the scan asked: the sample chosen, or every DNA sample in turn (one failing does not stop the others) */
  const run = async () => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    setError(null);
    const list = all ? dnaSamples : [sample];
    const failed: string[] = [];
    let done = 0;
    for (const [i, x] of list.entries()) {
      const say = (t: string | null) => setBusy(t && list.length > 1 ? `${x.name} (${i + 1}/${list.length}): ${t}` : t);
      try { if (await scanOne(x, refsFor(x), ac, say, i === list.length - 1)) done++; }
      catch (e) { if (ac.signal.aborted) return; failed.push(list.length > 1 ? `${x.name}: ${(e as Error).message}` : (e as Error).message); }
      if (ac.signal.aborted) return;
    }
    setBusy(null);
    if (failed.length) setError(failed.join(' · '));
    if (done && !failed.length) setOpen(false);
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
      buttonClass={bare ? 'invisible w-0 h-0' : "inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border border-slate-200 bg-white text-[12.5px] font-medium text-slate-700 hover:bg-slate-50 whitespace-nowrap"}
      button={<><Icon name="depth" size={15} />CNV screen</>}>
      <div className="space-y-2.5 text-[12px] text-slate-700" data-depth-scan>
        <div className="font-semibold text-slate-900">Read depth along the genome</div>
        <label className="flex items-center gap-2">
          <span className="w-16 text-slate-500">Sample</span>
          <select value={all ? 'all' : sample.id} onChange={e => { if (e.target.value === 'all') setAll(true); else { setAll(false); setId(Number(e.target.value)); } setNorm('own'); }} aria-label="Sample to scan"
            className="flex-1 min-w-0 border border-slate-200 rounded-md px-1.5 py-1 bg-white text-[12px]">
            {usable.map(s => <option key={s.id} value={s.id}>{s.name}{s.lib?.type === 'rna' ? ' (RNA)' : ''}</option>)}
            {dnaSamples.length > 1 && <option value="all">All DNA samples ({dnaSamples.length})</option>}
          </select>
        </label>
        {all && <div className="text-[11px] text-slate-500" data-depth-scan-all>{dnaSamples.map(s => s.name).join(', ')}: scanned in turn, each a patient of its own on the CNVs page{norm === 'others' ? ', each against the others' : norm !== 'own' ? ', each against the sample chosen (itself: its own median)' : ''}.</div>}
        {!all && sample.lib?.type === 'rna' && <div className="text-[11px] text-amber-700">An RNA-seq sample: its depth is expression, not copy number.</div>}
        <div>
          <div className="text-slate-500 mb-0.5">Region</div>
          {choice(sc === 'chrom', <>This chromosome{chrom ? <> · <b>{chrom}</b></> : ' (no view open)'} <span className="text-slate-400">{source === 'reads' ? `bins of ${binKb} kb` : 'bins of 16 kb'}</span></>, 'The chromosome of the view, in bins of 16 kb (BAM; a CRAM\'s follow its slices); the depth is normalised over the whole genome all the same', () => setScope('chrom'), !chrom)}
          {choice(sc === 'genome', <>All main chromosomes · chr1–22, X, Y <span className="text-slate-400">{source === 'reads' ? `bins of ${binKb} kb` : 'bins of ~100 kb'}</span></>, 'Every primary chromosome, in bins of 98 kb (about 30,000 bins): the whole-genome view of the CNVs page', () => setScope('genome'))}
        </div>
        <div>
          <div className="text-slate-500 mb-0.5">Depth from</div>
          {choice(source === 'index', <>The index <span className="text-slate-400">seconds, any depth</span></>, 'The bytes of the reads in each bin (BAI) or the CRAM slices per bp (CRAI): no read decoded, a 30× genome in seconds, even from a URL; multi-mapping reads counted too', () => setSource('index'))}
          {choice(source === 'reads', <>The reads, counted <span className="text-slate-400">shallow sequencing (0.1–2×)</span></>, 'Every read decoded and counted where it starts, in bins of the size given, with a mapping quality of the value given or more (duplicates, QC failures, secondary and supplementary records left out), as QDNAseq does for low-pass genomes: exact counts, independent bins, any bin size. Reads everything: for shallow sequencing, not a 30× genome', () => setSource('reads'))}
          {source === 'reads' && (
            <div className="ml-6 mt-1 space-y-1">
              <div className="flex items-center gap-3">
                <label className="flex items-center gap-1.5" title="The bins' size: reads counted in each (QDNAseq uses 15 to 1,000 kb; at 0.1×, 100 kb holds about 70 reads). Smaller bins see smaller events but are noisier">
                  <span className="text-slate-500">bins</span>
                  <input type="number" min={1} max={10000} step={1} value={binKb} onChange={e => setBinKb(Math.max(1, Math.min(10000, Math.round(Number(e.target.value) || 1))))} aria-label="Bin size in kb"
                    className="w-16 border border-slate-200 rounded-md px-1.5 py-0.5 bg-white text-[12px] tabular-nums" />
                  <span className="text-slate-500">kb</span>
                </label>
                <label className="flex items-center gap-1.5" title="Reads under this mapping quality are not counted (0: every read; 20: reads placed with confidence, multi-mapping ones left out)">
                  <span className="text-slate-500">MAPQ ≥</span>
                  <input type="number" min={0} max={60} step={1} value={minMapq} onChange={e => setMinMapq(Math.max(0, Math.min(60, Math.round(Number(e.target.value) || 0))))} aria-label="Minimum mapping quality"
                    className="w-12 border border-slate-200 rounded-md px-1.5 py-0.5 bg-white text-[12px] tabular-nums" />
                </label>
              </div>
              <div className={`text-[11px] ${estimate?.key === estKey && estimate.bytes > READS_MAX_BYTES ? 'text-red-600' : 'text-slate-500'}`} data-reads-estimate>
                {estimate?.key !== estKey ? 'reading the index for the size of the reads…'
                  : estimate.bytes > READS_MAX_BYTES ? `${gb(estimate.bytes)} of reads: not shallow sequencing; use the index`
                  : `${gb(estimate.bytes)} of reads to decode${refsOf.length ? ` (with ${refsOf.map(x => x.name).join(', ')})` : ''}${[sample, ...refsOf].some(x => isRemote(x.file)) ? ', from URLs' : ''}`}
              </div>
            </div>
          )}
        </div>
        <label className="flex items-center gap-2" title="A call needs this many consecutive bins in one segment (CBS) with a mean |log2| of 0.3 or more against a reference sample, 0.4 without. Fewer bins see smaller events and give more false calls; with the index, bins are not independent (GC and mappability waves span several), 5 by default">
          <span className="w-16 text-slate-500">Calls</span>
          <span className="text-slate-500">≥</span>
          <input type="number" min={2} max={100} step={1} value={minBinsText ?? minBins} onChange={e => setMinBinsText(e.target.value)} onBlur={() => { if (minBinsText != null) setMinBins(Number(minBinsText)); setMinBinsText(null); }}
            onKeyDown={e => { if (e.key === 'Enter') (e.target as HTMLInputElement).blur(); }} aria-label="Consecutive bins a call needs"
            className="w-12 border border-slate-200 rounded-md px-1.5 py-0.5 bg-white text-[12px] tabular-nums" />
          <span className="text-slate-500">consecutive bins</span>
          <span className="text-slate-400 tabular-nums" data-min-call-size>≈ {(() => { const b = source === 'reads' ? binKb * 1000 : sc === 'chrom' ? BIN_CHROM : BIN_GENOME, v = b * minBins; return v >= 1e6 ? `${(v / 1e6).toFixed(1)} Mb` : `${Math.round(v / 1000)} kb`; })()}{source === 'index' && sample.kind === 'cram' ? '+' : ''}</span>
        </label>
        <label className="flex items-center gap-2">
          <span className="w-16 text-slate-500">Normalise</span>
          <select value={norm} onChange={e => setNorm(e.target.value)} aria-label="Normalise by"
            title="The expected depth of each bin. The sample's own median leaves the waves of mappability and of the protocol (those of GC content are taken out by the GC correction below); other samples of the same protocol (same capture, same sequencer) take them out, as a CNV caller's reference does"
            className="flex-1 min-w-0 border border-slate-200 rounded-md px-1.5 py-1 bg-white text-[12px]">
            <option value="own">{all ? 'each sample\'s own genome median' : 'the sample\'s own genome median'}</option>
            {all ? <>
              <option value="others">each against the median of the others</option>
              {usable.map(s => <option key={s.id} value={String(s.id)}>each against {s.name}</option>)}
            </> : <>
              {others.length > 1 && <option value="others">the median of the {others.length} other samples</option>}
              {others.map(s => <option key={s.id} value={String(s.id)}>{s.name}</option>)}
            </>}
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
        <label className="flex items-start gap-2 text-[12px]" title="Each bin's depth is divided by the depth the sample's own autosomal bins show at that GC content (the median per 1 % GC class, a smooth curve; chrX and chrY use it too), before the normalisation; with reference samples, each is corrected by its own curve. Takes out the waves and the offsets of GC-rich chromosomes (16, 17, 19, 22) that follow GC content; not the other biases of a protocol, which a reference sample of the same protocol removes. One curve for the whole genome: a trisomy keeps its level. GC content: the reference sequence in cells of 16,384 bp, embedded (GRCh38, GRCh37)">
          <input type="checkbox" checked={gcOn} onChange={e => setGcOn(e.target.checked)} className="mt-0.5" aria-label="Correct for GC content" data-depth-scan-gc />
          <span>Correct for GC content <span className="text-slate-400">(per sample)</span></span>
        </label>
        <label className="flex items-start gap-2 text-[12px]" title="Once the calls are made, each is checked with its reads (MAPQ 20 or more, inside against its flanks, over the reference sample's): its verdict and z-score go in its note. Only against a reference sample, where the check stands on its own; at once for files of this computer, from URLs when that is 300 MB or less to download (else the button says how much)">
          <input type="checkbox" checked={autoCheck} onChange={e => setAutoCheck(e.target.checked)} className="mt-0.5" aria-label="Check the calls with their reads" />
          <span className={norm === 'own' ? 'text-slate-400' : ''}>Check the calls with their reads when done <span className="text-slate-400">(with a reference sample)</span></span>
        </label>
        <div className="text-[11px] text-slate-500 leading-snug">
          {source === 'index' ? <>An estimate from the index: the bytes of the reads in each bin (BAI, indexcov's method) or the CRAM slices of a fixed number of reads per bp (CRAI). No read is decoded, so a 30× genome takes seconds, even from a URL.</> : <>Every read is decoded and counted: exact depth for shallow sequencing. The whole genome is counted (the level of a chromosome shown alone, and the sex, come from the others).</>}
          {gcOn ? ' The depth is corrected for GC content: each bin over the depth the sample\'s own bins show at its GC content.' : ''} Calls need the bins given above and |log2| 0.3 with a reference sample (0.4 without). The CNVs page opens on them (annotation, ISCN, classification); a call clicked shows its bins and the reads at its ends, and each call can be checked with its reads (mapping quality).
        </div>
        {/* the error, the progress and the button stay in sight at the panel's foot when it scrolls */}
        <div className="sticky -bottom-2 -mx-2 -mb-2 px-2 pb-2 pt-1.5 bg-white border-t border-slate-100 space-y-1.5" data-depth-scan-foot>
        {error && <div className="text-[11.5px] text-red-600" role="alert">{error}</div>}
        <div className="flex items-center justify-end gap-2">
          {busy && <span className="text-[11px] text-slate-500">{busy}</span>}
          <button type="button" onClick={() => void run()} disabled={!!busy || (source === 'reads' && estimate?.key === estKey && estimate.bytes > READS_MAX_BYTES)}
            className="h-7 px-3 rounded-lg text-xs font-semibold bg-accent-600 text-white hover:bg-accent-700 disabled:opacity-40" data-depth-scan-run>{all ? `Scan ${dnaSamples.length}` : 'Scan'}</button>
        </div>
        </div>
      </div>
    </Popover>
  );
}
