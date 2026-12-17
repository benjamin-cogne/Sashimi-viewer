/**
 * What a CNV screen adds to its patient on the CNVs page (the only place a scan is shown): a strip on the patient's tab,
 * given to the module through its registry (cnvScanExtras.ts), with the scan's summary (region, bins, normalisation,
 * sex, noise, difficult bins, minimums, calls), the state of the GC correction with its switch (the same scan's bins
 * with / without it, from the raw depth bins kept: no new scan), and the check of the calls with their reads
 * (judgeCall: the reads of mapping quality 20 or more inside a call against its flanks, over the same in the reference
 * samples; the verdict is written in the call's note, kept with the classification and exported). The scans' state lives
 * here, outside the components: a check goes on while the page is left. Also the scan's shortcut in the views bar.
 */
import { cghReads } from '../components/sashimi/cnvReads';
import { useSyncExternalStore } from 'react';
import { Icon } from '../components/sashimi/controls';
import { Info, Warn } from '../components/sashimi/CnvInfo';
import { GcCurvePlot, GcFigures } from './GcCurvePlot';
import { cgh, noteOf, useCgh, type ComputedSnap } from '../components/sashimi/cnvStore';
import { cghScanExtras } from '../components/sashimi/cnvScanExtras';
import { CHECK_FLANK, CHECK_IN, CHECK_MAPQ, MASKED_STAINS, checkWindows, isHemi, judgeCall, type CallCheck } from '../components/sashimi/depthScan';
import { CHECK_NOTE as NOTE, type CnvScan, type ScanVariant } from './DepthScan';
import type { LocalDataSource } from './localSource';

const size = (bp: number) => (bp >= 1e6 ? `${(bp / 1e6).toFixed(2)} Mb` : `${(bp / 1e3).toFixed(0)} kb`);
const sign = (v: number, d = 2) => `${v > 0 ? '+' : ''}${v.toFixed(d)}`;
export const checkNote = (r: CallCheck, withRef: boolean) =>
  `${NOTE} ${r.verdict}${Number.isFinite(r.lrHq) ? ` (log2 ${sign(r.lrHq)} ± ${r.se.toFixed(2)}, z ${sign(r.z, 1)}, inside / flanks${withRef ? ' vs reference' : ''}; ${Math.round(r.hqInside * 100)} % of reads unique)` : ''}`;
/** windows read per call (inside and flanks), for the cost */
const WINDOWS = CHECK_IN + 2 * CHECK_FLANK;
/** from URLs, the check runs by itself up to this many bytes (else the button gives the cost) */
export const AUTO_REMOTE_MAX = 300e6;
const mb = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.max(1, Math.round(b / 1e6))} MB`);

/** a scan's state on the page, by its patient's key */
interface Entry {
  scan: CnvScan; ds: LocalDataSource;
  /** the GC correction of the bins shown; why it cannot be applied (the switch is then off and disabled) */
  gc: boolean; gcWhy: string | null; /** the correction was asked (by the scan, or by the switch) and could not be applied */ gcAsked: boolean;
  /** the two states' bins once made, and what the page read and detected from them (put back at once) */
  vars: { on?: { v: ScanVariant; snap: ComputedSnap | null }; off?: { v: ScanVariant; snap: ComputedSnap | null } };
  switching: boolean; switchMs: number | null;
  checking: { done: number; n: number } | null; failed: string[]; autoSkipped: boolean; autoDone: boolean;
  abort: AbortController | null;
}
const entries = new Map<string, Entry>(), subs = new Set<() => void>();
let version = 0;
const notify = () => { version++; subs.forEach(f => f()); };
const subscribe = (f: () => void) => { subs.add(f); return () => { subs.delete(f); }; };
const patientOf = (key: string) => cgh.get().files.flatMap(f => f.samples).find(x => x.key === key);
const ready = (key: string) => !!cgh.probeCallsOf(key) || !!cgh.probeErrorOf(key);

/** a scan done: its strip on its patient's tab; the scans whose patient is gone (scanned again, removed) are forgotten */
export function registerScan(scan: CnvScan, ds: LocalDataSource) {
  sweep();
  const a = scan.about;
  entries.set(scan.cghKey, { scan, ds, gc: a.gc === 'on', gcWhy: a.gc === 'not applied' ? a.gcInfo?.why ?? a.gcText : scan.gcBlocked ?? null, gcAsked: a.gc === 'not applied', vars: {},
    switching: false, switchMs: null, checking: null, failed: [], autoSkipped: false, autoDone: false, abort: null });
  cghScanExtras.register(scan.cghKey, { strip: () => <CnvScanStrip k={scan.cghKey} /> });
  notify();
}
function sweep() {
  for (const [k, e] of entries) if (!patientOf(k)) { e.abort?.abort(); entries.delete(k); cghScanExtras.drop(k); cghReads.drop(k); }
}
// the store's changes: a patient gone, and the read check run by itself once the calls are made
cgh.subscribe(() => {
  if (!entries.size) return;
  const n = entries.size; sweep();
  for (const [k, e] of entries) {
    if (e.autoDone || !e.scan.autoCheck || !ready(k)) continue;
    const calls = patientOf(k)?.cnvs ?? []; if (!calls.length) continue;
    e.autoDone = true;
    if (costOf(e, calls.length).total > AUTO_REMOTE_MAX) { e.autoSkipped = true; notify(); continue; }
    void check(k);
  }
  if (entries.size !== n) notify();
});

/** what the check costs from URLs (the windows of the files that are at a URL), per call and for `n` calls */
const costOf = (e: Entry, n: number) => { const perCall = e.scan.cost.filter(x => x.remote).reduce((t, x) => t + x.windowBytes * WINDOWS, 0); return { perCall, total: perCall * n }; };

async function check(key: string) {
  const e = entries.get(key); if (!e) return;
  const { scan, ds } = e;
  e.abort?.abort();
  const ac = new AbortController(); e.abort = ac;
  const masked = (chrom: string) => (st: number, en: number) =>
    (scan.bands.get(chrom) ?? []).some(b => MASKED_STAINS.has(b.stain) && st < b.end && en > b.start) || (scan.difficult.get(chrom) ?? []).some(b => st < b.end && en > b.start);
  // the calls without a note (a note of the user's own is kept, a verdict is not made twice)
  const todo = (patientOf(key)?.cnvs ?? []).filter(c => !noteOf(cgh.get(), c));
  e.checking = { done: 0, n: todo.length }; e.failed = []; e.autoSkipped = false; notify();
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
      if (ac.signal.aborted) return;
      if (!noteOf(cgh.get(), c)) cgh.setNote(c, checkNote(r, !!ref));
    } catch (x) {
      if (ac.signal.aborted) return;
      e.failed = [...e.failed, `${c.chrom}:${c.start.toLocaleString('en-US')}-${c.end.toLocaleString('en-US')}: ${(x as Error).message}`];
    }
    e.checking = { done: k + 1, n: todo.length }; notify();
  }
  e.checking = null; notify();
}
function stopCheck(key: string) { const e = entries.get(key); if (!e) return; e.abort?.abort(); e.checking = null; notify(); }

/**
 * The patient's bins with or without the GC correction, without scanning again: the scan's raw depth bins are kept, the
 * profile is made again (depthProfile) and the calls detected again; a state seen before comes back at once. The
 * patient keeps its key: the classes and notes stay on the calls whose coordinates do not change.
 */
function setGc(key: string, on: boolean) {
  const e = entries.get(key); if (!e || e.switching || e.gc === on || (on && e.gcWhy)) return;
  e.switching = true; notify();
  // the strip says "switching…" first
  setTimeout(() => {
    if (entries.get(key) !== e || !patientOf(key)) return;
    try {
    const t0 = performance.now(), from = e.gc ? 'on' : 'off', to = on ? 'on' : 'off';
    const snap = cgh.computedSnapshot(key);
    if (snap) e.vars[from] = { v: e.vars[from]?.v ?? e.scan.variant(e.gc), snap };
    const next = e.vars[to] ?? { v: e.scan.variant(on), snap: null };
    if (on && next.v.about.gc !== 'on') {
      // asked, not applied (too few bins for a curve): nothing changes, the switch says why
      e.gcWhy = next.v.about.gcInfo?.why ?? next.v.about.gcText; e.gcAsked = true; e.switching = false; notify(); return;
    }
    e.vars[to] = next;
    e.abort?.abort(); e.checking = null;
    cgh.replaceComputed(key, { text: next.v.text, meta: next.v.meta, snap: next.snap });
    e.scan = { ...e.scan, about: next.v.about, lengths: next.v.lengths }; e.gc = on; notify();
    const done = () => { if (entries.get(key) !== e) return true; if (!ready(key)) return false; e.switching = false; e.switchMs = Math.round(performance.now() - t0); notify(); return true; };
    if (!done()) { const off = cgh.subscribe(() => { if (done()) off(); }); }
    } catch (err) { e.switching = false; e.gcWhy = `not switched: ${err instanceof Error ? err.message : String(err)}`; notify(); } // never left on "switching…"
  }, 0);
}

const useScans = () => useSyncExternalStore(subscribe, () => version);
const BTN = 'inline-flex items-center gap-1 h-[24px] px-2 rounded-[6px] border border-slate-200 bg-white text-[11.5px] text-slate-700 hover:bg-slate-50 disabled:opacity-40 disabled:pointer-events-none whitespace-nowrap';

/** the strip of a scan patient, on its tab of the CNVs page */
function CnvScanStrip({ k }: { k: string }) {
  useScans();
  const s = useCgh(), e = entries.get(k), patient = s.files.flatMap(f => f.samples).find(x => x.key === k);
  if (!e || !patient) return null;
  const { scan } = e, a = scan.about, calls = patient.cnvs, busy = !ready(k);
  const unchecked = calls.filter(c => !noteOf(s, c)), // as the check does: a call with a note of the user's own is not checked
     cost = costOf(e, unchecked.length);
  const verdicts = calls.map(c => noteOf(s, c)).filter(n => n.startsWith(NOTE));
  const confirmed = verdicts.filter(n => n.startsWith(`${NOTE} confirmed`)).length;
  const seg = (on: boolean) => `h-[22px] px-2 text-[11.5px] ${e.gc === on ? 'bg-accent-50 text-accent-700 font-semibold' : 'bg-white text-slate-600 hover:bg-slate-50'} disabled:pointer-events-none`;
  const gcTitle = e.gcWhy ? `GC correction ${e.gcAsked ? 'not applied' : 'not available for this scan'}: ${e.gcWhy}`
    : `The log ratios, the noise and the calls with or without the GC correction, from the same scan (its raw depth bins are kept: nothing is read again). The classes and notes stay on the calls whose coordinates do not change. The export follows the state shown${e.switchMs != null ? `. Last switch: ${e.switchMs} ms` : ''}`;
  return (
    <div className="flex flex-wrap items-center gap-x-3 gap-y-1 rounded-lg border border-slate-200 bg-slate-50/70 px-2.5 py-1 text-[11.5px] text-slate-600" data-cnv-strip={k}>
      <span className="min-w-0" data-cnv-summary title={`Read depth from ${a.src}; normalised by ${a.norm}; sex ${a.sex}; ${a.bins} bins of ${size(scan.bin)}, ${a.masked} left out (centromeres, heterochromatin, PARs, no reads${a.hard ? `, ${a.hard} in segmental duplications or the blacklist` : ''}); GC correction ${a.gcText}${a.gcLine ? `; GC curve: ${a.gcLine}` : ''}; calls: CBS, ${a.minProbes} bins or more, |log2| ${a.minLr} or more`}>
        <span className="font-semibold text-slate-800">CNV screen</span> · {scan.chrom ?? 'chr1–22, X, Y'} · {size(scan.bin)} bins · vs {scan.refs.length ? scan.refs.map(x => x.name).join(', ') : 'own median'} · {scan.sex} · <span data-cnv-noise>noise {a.noise.toFixed(3)}{a.gc === 'on' && a.noiseBefore != null ? ` (${a.noiseBefore.toFixed(3)} before GC correction)` : ''}</span>
        {a.hard ? ` · ${a.hard} difficult bins out` : ''} · ≥{a.minProbes} bins, |log2| ≥{a.minLr} ·{' '}
        <b className="text-slate-800" data-cnv-calls>{busy ? 'calling…' : `${calls.length} call${calls.length === 1 ? '' : 's'}`}</b>
        {verdicts.length > 0 && <> · <span data-cnv-verdicts><span className="text-emerald-700">{confirmed} confirmed by reads</span> / {verdicts.length} checked</span></>}
        {verdicts.length > 0 && !scan.refs.length && <> · <span className="text-amber-700" data-cnv-noref title="Without a reference sample, the check compares the call with its own flanks in the same sample: it tells that the reads of good mapping quality show the same depth change as the index (not an artefact of compression or of multi-mapping reads), not that the copies changed. In segmental duplications and pericentromeric stretches the depth itself differs from the flanks in every sample. Scan against another sample of the same protocol for a check that stands on its own">no reference: confirms the depth, not the copies</span></>}
        {e.failed.length > 0 && <> · <span className="text-red-600" data-cnv-failed title={e.failed.join('\n')}>{e.failed.length} not read</span></>}
        {e.autoSkipped && !verdicts.length && !e.checking && <> · <span className="text-slate-500" title={`The read check runs by itself up to ${mb(AUTO_REMOTE_MAX)} to download from URLs`}>read check not run by itself: ≈ {mb(costOf(e, calls.length).total)} to download</span></>}
      </span>
      <span className="ml-auto flex flex-wrap items-center gap-x-2 gap-y-1">
        <span className="inline-flex items-center gap-1.5" data-cnv-gc={e.gcWhy ? 'not applied' : e.gc ? 'on' : 'off'} data-cnv-gc-ms={e.switchMs ?? ''}>
          <span title={gcTitle}>GC correction</span>
          <span className={`inline-flex rounded border border-slate-200 overflow-hidden ${e.gcWhy ? 'opacity-50' : ''}`} role="group" aria-label="GC correction" title={gcTitle}>
            <button className={seg(true)} aria-pressed={e.gc} disabled={!!e.gcWhy || e.switching || busy} onClick={() => setGc(k, true)} data-cnv-gc-on>on</button>
            <button className={`${seg(false)} border-l border-slate-200`} aria-pressed={!e.gc} disabled={!!e.gcWhy || e.switching || busy} onClick={() => setGc(k, false)} data-cnv-gc-off>off</button>
          </span>
          {e.switching && <span className="text-slate-500" data-cnv-gc-switching>switching…</span>}
          {e.gcWhy ? <>{e.gcAsked ? <Warn title={`GC correction not applied: ${e.gcWhy}. The log ratios are the uncorrected ones.`} data-cnv-gc-warn>not applied</Warn> : <span className="text-slate-500" title={gcTitle} data-cnv-gc-na>not available</span>}
              <Info label={`GC correction: ${e.gcAsked ? 'not applied' : 'not available'}`}><div>{e.gcAsked ? 'Nothing was corrected' : 'It cannot be applied to this scan'}: {e.gcWhy}.</div><div>The log ratios and the calls are those of a scan without the correction.</div></Info></>
            : a.gc === 'on' ? <Info label="GC correction: applied" width={286}>
                {a.gcInfo?.quality && <GcFigures g={a.gcInfo} build={scan.build} />}
                {a.gcInfo?.curve && <GcCurvePlot curve={a.gcInfo.curve} />}
                <div className="text-slate-500">The sample's own curve: the median log2 depth of its bins per 1 % GC class. Figures to read, not thresholds.{scan.refs.length ? ' Each reference sample is corrected by its own curve (not drawn).' : ''}</div>
              </Info>
            : <Info label="GC correction: off"><div>The log ratios are the uncorrected ones. <i>on</i> divides each bin's depth by the depth the sample's own bins show at its GC content, and detects the calls again.</div><div>The scan is not run again: its depth bins are kept.</div></Info>}
        </span>
        {scan.source === 'reads'
          ? <span className="text-[11px] text-slate-500" title="The depth was counted from the reads themselves, with their mapping quality: no read check to make (its 2 kb windows of a shallow genome would hold a read or two)">reads counted, MAPQ ≥ {scan.minMapq}</span>
          : e.checking
          ? <button className={BTN} onClick={() => stopCheck(k)} title="Stop the check" data-cnv-check-stop>checking {e.checking.done}/{e.checking.n} · stop</button>
          : <button className={BTN} onClick={() => void check(k)} disabled={busy || e.switching || !unchecked.length} data-cnv-check
              title={`Check each call with its reads: the reads of mapping quality ${CHECK_MAPQ} or more in 8 windows of 2 kb inside it against 4 on each side${scan.refs.length ? `, over the same in ${scan.refs.map(x => x.name).join(', ')}` : ''} (the index counts every read, multi-mapping ones too). Confirmed when the change reaches half a copy and stands 3 standard errors from none (the windows' spread). The verdict goes in the call's note (a note of yours is kept). Seconds per call from disk${cost.perCall ? `; from URLs ≈ ${mb(cost.perCall)} to download per call (${scan.cost.filter(x => x.remote).map(x => `${x.name} ${mb(x.windowBytes * WINDOWS)}`).join(', ')}), ≈ ${mb(cost.total)} to download for the ${unchecked.length} calls left` : ''}`}>
              <Icon name="reads" size={13} />Check with reads (MAPQ ≥ {CHECK_MAPQ}){cost.total > 0 && unchecked.length ? ` (≈ ${mb(cost.total)} to download)` : ''}</button>}
      </span>
    </div>
  );
}

/**
 * The scan's shortcut in the views bar: a click opens the CNVs page on its patient, without scanning again; × removes
 * the shortcut (the patient stays on the page). Gone with its patient (removed on the page).
 */
export function CnvScanShortcut({ scan, from, onOpen, onClose }: { scan: CnvScan; /** the view the scan was made from (its label; null: closed since) */ from: string | null; onOpen: () => void; onClose: () => void }) {
  const s = useCgh();
  if (!s.files.some(f => f.samples.some(x => x.key === scan.cghKey))) return null;
  // no sample's name on the shortcut: they are in its tooltip and on the CNVs page (several after "All DNA samples")
  const scanned = s.files.filter(f => f.scan).flatMap(f => f.samples.map(x => x.name.replace(/ · depth$/, '')));
  return (
    <span onClick={onOpen} data-cnv-tab role="button"
      className="inline-flex items-center gap-1.5 h-7 pl-2.5 pr-1.5 rounded-lg text-xs font-medium border cursor-pointer whitespace-nowrap bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300"
      title={`CNV screen: ${scanned.length > 1 ? `${scanned.length} samples scanned (${scanned.join(', ')})` : `${scan.sample.name} (${scan.chrom ?? 'whole genome'})`}, made from the view ${from ?? '(closed)'}: opens the CNVs page on ${scanned.length > 1 ? `the last (${scan.sample.name})` : 'its patient'}, without scanning again`}>
      <Icon name="depth" size={12} />CNV screen ›
      <button onClick={e => { e.stopPropagation(); onClose(); }} className="w-4 h-4 grid place-items-center rounded text-bar-muted hover:text-red-400" title="Remove this shortcut (its patient stays on the CNVs page)" aria-label="Remove the CNV screen's shortcut"><Icon name="x" size={12} /></button>
    </span>
  );
}
