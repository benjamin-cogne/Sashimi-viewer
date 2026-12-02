/**
 * The CNV screen, a tab of its own beside the views (main.tsx), shown in place of the viewer: the CNVs module's view of the scan's probes-only patient (its tab, the
 * calls' table with their annotation, band, copies, ISCN and classification, under it the whole-genome and chromosome plots),
 * the CNVs page's own components (CghFrame, CghGenomePanel, CghCallPlots). A call clicked stays here: its bins and, under
 * them, the reads at its ends (the module's reads track, fed by the scan's reads source: cnvReads.ts); "Open in the viewer"
 * goes to the view the scan was made from. Each call can be checked with its reads (judgeCall: the reads of mapping quality 20 or more inside
 * it against its flanks, over the same in the reference samples), the check the index cannot make; the verdict is
 * written in the call's note (kept with the classification and exported).
 */
import { useEffect, useRef, useState } from 'react';
import { Icon } from '../components/sashimi/controls';
import { Info, Warn } from '../components/sashimi/CghInfo';
import { GcCurvePlot, GcFigures } from './GcCurvePlot';
import { CghFrame } from '../components/sashimi/CghPanel';
import { CghGenomePanel } from '../components/sashimi/CghGenome';
import { CghCallPlots } from '../components/sashimi/CghReadsTrack';
import { chromLength } from './assembly';
import { cgh, noteOf, useCgh } from '../components/sashimi/cghStore';
import type { CghCnv } from '../components/sashimi/cghIntervals';
import type { SvGeneLoaders } from '../components/sashimi/SvGenomeBrowser';
import { CHECK_FLANK, CHECK_IN, CHECK_MAPQ, MASKED_STAINS, checkWindows, isHemi, judgeCall, type CallCheck } from '../components/sashimi/depthScan';
import type { GenomeBuild } from './ensembl';
import type { CnvScan } from './DepthScan';
import type { LocalDataSource } from './localSource';

/** the notes the check writes start so (a note of the user's own is never overwritten) */
const NOTE = `reads MAPQ≥${CHECK_MAPQ}:`;
const size = (bp: number) => (bp >= 1e6 ? `${(bp / 1e6).toFixed(2)} Mb` : `${(bp / 1e3).toFixed(0)} kb`);
const sign = (v: number, d = 2) => `${v > 0 ? '+' : ''}${v.toFixed(d)}`;
export const checkNote = (r: CallCheck, withRef: boolean) =>
  `${NOTE} ${r.verdict}${Number.isFinite(r.lrHq) ? ` (log2 ${sign(r.lrHq)} ± ${r.se.toFixed(2)}, z ${sign(r.z, 1)}, inside / flanks${withRef ? ' vs reference' : ''}; ${Math.round(r.hqInside * 100)} % of reads unique)` : ''}`;
/** windows read per call (inside and flanks), for the cost */
const WINDOWS = CHECK_IN + 2 * CHECK_FLANK;
/** from URLs, the check runs by itself up to this many bytes (else the button gives the cost) */
export const AUTO_REMOTE_MAX = 300e6;
const mb = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.max(1, Math.round(b / 1e6))} MB`);

export function CnvScanPanel({ scan, ds, onClose, onFullPage, loadersFor, from, onBack }: {
  scan: CnvScan; ds: LocalDataSource;
  /** the view the scan was made from (its tab's label; null: closed since), and the way back to it */
  from: string | null; onBack: () => void;
  onClose: () => void;
  /** the CNVs page itself (export, groups, lab benign list) */
  onFullPage: () => void;
  loadersFor: (b: GenomeBuild) => Omit<SvGeneLoaders, 'fallback'>;
}) {
  const s = useCgh();
  const [genome, setGenome] = useState(true);
  const [checking, setChecking] = useState<{ done: number; n: number } | null>(null);
  /** calls whose reads could not be read (not written in their note: checked again next time) */
  const [failed, setFailed] = useState<string[]>([]);
  const abort = useRef<AbortController | null>(null);
  const a = scan.about;
  const patient = s.files.flatMap(f => f.samples).find(x => x.key === scan.cghKey);
  const calls = patient?.cnvs ?? [];
  const busy = !cgh.probeCallsOf(scan.cghKey) && !cgh.probeErrorOf(scan.cghKey);
  // the scan's tab chosen when it comes (another patient's may be open)
  useEffect(() => { cgh.setSample(scan.cghKey); abort.current?.abort(); setChecking(null); }, [scan.cghKey]);
  useEffect(() => () => abort.current?.abort(), []);

  /** the call clicked (its row, or its bar in a plot): its view opens under the plots, in this screen */
  const callBox = useRef<HTMLDivElement>(null);
  const open = (_c: CghCnv) => { requestAnimationFrame(() => requestAnimationFrame(() => callBox.current?.scrollIntoView({ block: 'nearest', behavior: 'smooth' }))); };
  // the call shown: the one selected in the store (kept when the screen is left and shown again, and on the CNVs page)
  const shown = calls.find(c => c.id === s.shown) ?? null;
  const masked = (chrom: string) => (st: number, e: number) =>
    (scan.bands.get(chrom) ?? []).some(b => MASKED_STAINS.has(b.stain) && st < b.end && e > b.start) || (scan.difficult.get(chrom) ?? []).some(b => st < b.end && e > b.start);
  const unchecked = calls.filter(c => !noteOf(s, c).startsWith(NOTE));
  const check = async () => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    const todo = unchecked.filter(c => !noteOf(cgh.get(), c));
    setChecking({ done: 0, n: todo.length }); setFailed([]);
    for (const [k, c] of todo.entries()) {
      if (ac.signal.aborted) return;
      try {
        const wins = checkWindows(c, scan.lengths.get(c.chrom) ?? c.end, masked(c.chrom));
        const ws = [...wins.inside, ...wins.flanks], ni = wins.inside.length;
        const counts = await ds.mapqCounts(scan.sample.id, c.chrom, ws, CHECK_MAPQ, ac.signal);
        // the reference samples' reads at the same windows, summed (the scan's normalisation, for the reads)
        const rc = await Promise.all(scan.refs.map(x => ds.mapqCounts(x.id, c.chrom, ws, CHECK_MAPQ, ac.signal)));
        const add = (j: number) => ({ all: rc.reduce((t, x) => t + x[j].all, 0), hq: rc.reduce((t, x) => t + x[j].hq, 0) });
        const ref = rc.length ? { inside: ws.slice(0, ni).map((_, j) => add(j)), flanks: ws.slice(ni).map((_, j) => add(ni + j)) } : undefined;
        const r = judgeCall(c.kind, isHemi(c.chrom, (c.start + c.end) / 2, scan.sex, scan.build), counts.slice(0, ni), counts.slice(ni), ref);
        if (!noteOf(cgh.get(), c)) cgh.setNote(c, checkNote(r, !!ref));
      } catch (e) {
        if (ac.signal.aborted) return;
        setFailed(f => [...f, `${c.chrom}:${c.start.toLocaleString('en-US')}-${c.end.toLocaleString('en-US')}: ${(e as Error).message}`]);
      }
      setChecking({ done: k + 1, n: todo.length });
    }
    setChecking(null);
  };
  // what the check costs from URLs (the windows of the files that are at a URL), for the calls not yet checked
  const remotePerCall = scan.cost.filter(x => x.remote).reduce((t, x) => t + x.windowBytes * WINDOWS, 0);
  const remoteCost = remotePerCall * unchecked.length;
  // run by itself once the calls are made, with a reference sample, when the files are here or it costs little
  const auto = useRef<string | null>(null);
  const [autoSkipped, setAutoSkipped] = useState(false);
  useEffect(() => {
    if (!scan.autoCheck || busy || !calls.length || auto.current === scan.cghKey) return;
    auto.current = scan.cghKey;
    if (remoteCost > AUTO_REMOTE_MAX) { setAutoSkipped(true); return; }
    setAutoSkipped(false);
    void check();
  }, [scan, busy, calls.length]); // eslint-disable-line react-hooks/exhaustive-deps
  const verdicts = calls.map(c => noteOf(s, c)).filter(n => n.startsWith(NOTE));
  const confirmed = verdicts.filter(n => n.startsWith(`${NOTE} confirmed`)).length;
  const btn = 'inline-flex items-center gap-1 h-[26px] px-2 rounded-[6px] border border-slate-200 bg-white text-[12px] text-slate-700 hover:bg-slate-50 disabled:opacity-40';

  return (
    <div className="mx-3 mb-3 rounded-lg border border-slate-200 bg-slate-50/60 pb-2" data-cnv-panel>
      <div className="flex flex-wrap items-center gap-2 px-3 pt-2 pb-1 text-[12px]">
        <span className="font-semibold text-slate-900">CNV screen · {scan.sample.name}</span>
        <span className="text-slate-500" title={`Read depth from ${a.src}; normalised by ${a.norm}; sex ${a.sex}; ${a.bins} bins of ${size(scan.bin)}, ${a.masked} left out (centromeres, heterochromatin, PARs, no reads${a.hard ? `, ${a.hard} in segmental duplications or the blacklist` : ''}); GC correction ${a.gcText}${a.gcLine ? `; GC curve: ${a.gcLine}` : ''}; calls: CBS, ${a.minProbes} bins or more, |log2| ${a.minLr} or more`}>
          {scan.chrom ?? 'chr1–22, X, Y'} · {size(scan.bin)} bins · vs {scan.refs.length ? scan.refs.map(x => x.name).join(', ') : 'own median'} · {scan.sex} · <span data-cnv-noise>noise {a.noise.toFixed(3)}{a.gc === 'on' && a.noiseBefore != null ? ` (${a.noiseBefore.toFixed(3)} before GC correction)` : ''}</span> ·{' '}
          {a.gc === 'on' ? <span data-cnv-gc="on">GC corrected{' '}
              <Info label="GC correction: applied" width={286}>
                {a.gcInfo?.quality && <GcFigures g={a.gcInfo} build={scan.build} />}
                {a.gcInfo?.curve && <GcCurvePlot curve={a.gcInfo.curve} />}
                <div className="text-slate-500">The sample's own curve: the median log2 depth of its bins per 1 % GC class. Figures to read, not thresholds.{scan.refs.length ? ' Each reference sample is corrected by its own curve (not drawn).' : ''}</div>
              </Info></span>
            : a.gc === 'off' ? <span data-cnv-gc="off" title="The GC correction was switched off for this scan (CNV screen, Correct for GC content)">no GC correction</span>
            : <span data-cnv-gc="not applied"><Warn title={`GC correction asked, not applied: ${a.gcInfo?.why ?? a.gcText}. The log ratios are the uncorrected ones.`}>GC correction not applied</Warn>{' '}
              <Info label="GC correction: not applied"><div>Asked, but nothing was corrected: {a.gcInfo?.why ?? a.gcText}.</div><div>The log ratios and the calls are those of a scan without the correction.</div></Info></span>}{a.hard ? ` · ${a.hard} difficult bins out` : ''} · ≥{a.minProbes} bins, |log2| ≥{a.minLr} ·{' '}
          <b className="text-slate-700">{busy ? 'calling…' : `${calls.length} call${calls.length === 1 ? '' : 's'}`}</b>
          {verdicts.length > 0 && <> · <span className="text-emerald-700">{confirmed} confirmed by reads</span> / {verdicts.length} checked</>}
          {verdicts.length > 0 && !scan.refs.length && <> · <span className="text-amber-700" title="Without a reference sample, the check compares the call with its own flanks in the same sample: it tells that the reads of good mapping quality show the same depth change as the index (not an artefact of compression or of multi-mapping reads), not that the copies changed. In segmental duplications and pericentromeric stretches the depth itself differs from the flanks in every sample. Scan against another sample of the same protocol for a check that stands on its own">no reference: confirms the depth, not the copies</span></>}
          {failed.length > 0 && <> · <span className="text-red-600" title={failed.join('\n')}>{failed.length} not read</span></>}
          {autoSkipped && !verdicts.length && !checking && <> · <span className="text-slate-500" title={`The read check runs by itself up to ${mb(AUTO_REMOTE_MAX)} to download from URLs`}>read check not run by itself: ≈ {mb(remoteCost)} to download</span></>}
        </span>
        <span className="ml-auto flex flex-wrap items-center gap-1.5">
          <button className={btn} onClick={onBack} data-cnv-back title={from ? `Back to the view ${from}, as it was left` : 'Back to the viewer'}>← {from ?? 'viewer'}</button>
          {scan.source === 'reads'
            ? <span className="text-[11px] text-slate-500" title="The depth was counted from the reads themselves, with their mapping quality: no read check to make (its 2 kb windows of a shallow genome would hold a read or two)">reads counted, MAPQ ≥ {scan.minMapq}</span>
            : checking
            ? <button className={btn} onClick={() => { abort.current?.abort(); setChecking(null); }} title="Stop the check">checking {checking.done}/{checking.n} · stop</button>
            : <button className={btn} onClick={() => void check()} disabled={busy || !unchecked.length} data-cnv-check
                title={`Check each call with its reads: the reads of mapping quality ${CHECK_MAPQ} or more in 8 windows of 2 kb inside it against 4 on each side${scan.refs.length ? `, over the same in ${scan.refs.map(x => x.name).join(', ')}` : ''} (the index counts every read, multi-mapping ones too). Confirmed when the change reaches half a copy and stands 3 standard errors from none (the windows' spread). The verdict goes in the call's note (a note of yours is kept). Seconds per call from disk${remotePerCall ? `; from URLs ≈ ${mb(remotePerCall)} to download per call (${scan.cost.filter(x => x.remote).map(x => `${x.name} ${mb(x.windowBytes * WINDOWS)}`).join(', ')}), ≈ ${mb(remoteCost)} to download for the ${unchecked.length} calls left` : ''}`}>
                <Icon name="reads" size={13} />Check with reads (MAPQ ≥ {CHECK_MAPQ}){remoteCost > 0 && unchecked.length ? ` (≈ ${mb(remoteCost)} to download)` : ''}</button>}
          <button className={btn} onClick={onFullPage} title="The CNVs page: the same patient and call view, with export, CNV groups, the lab's benign list, the SV browser's call window" data-cnv-full>CNVs page ›</button>
          <button className="w-[26px] h-[26px] grid place-items-center rounded-[6px] text-slate-500 hover:bg-slate-100" onClick={() => { abort.current?.abort(); onClose(); }} title="Close the CNV screen (its patient stays on the CNVs page)" aria-label="Close this CNV screen"><Icon name="x" size={14} /></button>
        </span>
      </div>
      <div className="text-slate-900 [&_.mx-4]:mx-2" data-cnv-cgh>
        <CghFrame onShow={c => open(c)} loadersFor={loadersFor} />
        <CghGenomePanel open={genome} onToggle={() => setGenome(g => !g)} onOpen={c => open(c)} loadersFor={loadersFor} />
        {shown && (
          <div ref={callBox} className="mx-2 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2" data-cnv-call>
            <div className="px-5 pt-2 flex flex-wrap items-center gap-x-2 gap-y-0.5 text-xs">
              <span className="text-sm font-bold">Call</span>
              <span className="font-mono text-[12px] text-slate-800">{shown.chrom}:{shown.start.toLocaleString('en-US')}-{shown.end.toLocaleString('en-US')}</span>
              <span className={shown.kind === 'loss' ? 'font-semibold text-red-700' : 'font-semibold text-blue-700'}>{shown.kind}</span>
              <span className="text-slate-600 tabular-nums">· {size(shown.sizeKb * 1000)}{shown.probes != null ? ` · ${shown.probes} bins` : ''}{shown.logRatio != null ? ` · log2 ${shown.logRatio.toFixed(2)}` : ''}</span>
              <span className="ml-auto flex items-center gap-1.5">
                <button className="w-[26px] h-[26px] grid place-items-center rounded-[6px] text-slate-500 hover:bg-slate-100" onClick={() => cgh.setShown(null)} title="Close this call's view" aria-label="Close the call's view"><Icon name="x" size={14} /></button>
              </span>
            </div>
            <CghCallPlots key={shown.id} c={shown} chromLen={chromLength(scan.build, shown.chrom) ?? scan.lengths.get(shown.chrom) ?? 0} segs={cgh.probeCallsOf(scan.cghKey)?.segs.get(shown.chrom)} getBands={loadersFor(scan.build).getCytobands} />
          </div>
        )}
      </div>
    </div>
  );
}
