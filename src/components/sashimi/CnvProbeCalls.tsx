/**
 * The probe calls under the filters: events detected from each patient's probes (cnvSegment.ts) that the file does not
 * call, a second opinion listed per patient on demand, drawn like a call when clicked, never exported. Their settings
 * (fewest probes, |mean log ratio|, sensitivity) in one popover.
 */
import { useState } from 'react';
import { cgh, useCgh, probeCnv, probeOptsOf, entriesOf } from './cnvStore';
import { agrees, coverageText, SENSITIVITY, SEG_DEFAULTS, INCLUDE_Y_LABEL, type ProbeCalls, type Sensitivity, type SegOpts } from './cnvSegment';
import { estCopies, estTip, estWhyNot } from './cnvMosaic';
import { Stepper, Popover } from './controls';
import { fmtBp as fmt, sizeText, type CghCnv, type CghFile, type CghSample } from './cnvIntervals';
import type { GenomeBuild } from '../../standalone/ensembl';
import { isProbeOnly, isScan, pageCalls, unitWords } from './cnvProbeOnly';
import { BIN_NOISE_TIP } from './CnvWcxLines';
import { DLRS_TIP, dlrsNum, dlrsWord } from './cnvProbes';
import { Info, Warn } from './CnvInfo';
import { wcxSegText, wcxSegUnder } from './cnvWisecondor';

const DLRS_CHIP: Record<string, string> = { excellent: 'border-emerald-300 bg-emerald-50 text-emerald-800', good: 'border-amber-300 bg-amber-50 text-amber-800 font-semibold', poor: 'border-red-300 bg-red-50 text-red-700 font-semibold', '': 'border-slate-200 bg-white text-slate-700' };

const sensOf = (t: number): Sensitivity => (t <= SENSITIVITY.high ? 'high' : t >= SENSITIVITY.low ? 'low' : 'normal');
const TUNED = 'The defaults (probes, |log ratio|, sensitivity) were tuned on Agilent 60K arrays; denser formats (180K, 400K, 1M) may need others.';
const HOW = 'Circular binary segmentation of the probes (Olshen et al. 2004) with a fixed threshold, the segments called by their probes and mean log ratio, adjacent ones of one direction merged; chrY only for a patient said male. A second opinion beside the file\'s calls.';

/** the detected events the file does not call (same type, reciprocal overlap ≥ 50 %) */
export const extrasOf = (r: ProbeCalls, x: CghSample, build: GenomeBuild | null = 'GRCh37') => r.events.filter(e => !x.cnvs.some(c => agrees(e, c, build)));
/** the only words for an analysis that ended with no event: said for a completed one, never for one not performed, partial or failed */
export const NO_CNV = 'No CNV detected within current settings';
/** a segmentation that did not complete, in words (null: completed, or still being computed) */
export const segWords = (r: Pick<ProbeCalls, 'status' | 'reason'> | null, err?: string | null): string | null =>
  err ? `Segmentation failed: ${err.slice(0, 120)}` : !r ? null : r.status === 'notPerformed' ? `Segmentation not performed: ${r.reason ?? 'no reason given'}`
    : r.status === 'partial' ? `Partial analysis: ${r.reason ?? 'a chromosome was not analysed'}` : r.status === 'failed' ? `Segmentation failed: ${r.reason ?? ''}` : null;
/** why a patient's probe calls give no result to conclude from (failed, not performed, partial, or not computed yet); null when completed */
/** the status alone, for a chip (the reason goes in its tooltip) */
export const segShort = (r: Pick<ProbeCalls, 'status'> | null, err?: string | null): string | null =>
  err || r?.status === 'failed' ? 'Segmentation failed' : r?.status === 'notPerformed' ? 'Segmentation not performed' : r?.status === 'partial' ? 'Partial analysis' : null;
export const segProblem = (key: string): string | null => { const r = cgh.probeCallsOf(key); return segWords(r, cgh.probeErrorOf(key)) ?? (r ? null : 'segmentation being computed'); };


export function ProbeSettings({ how = HOW, files }: { /** the method in the listed patients' words (a scan's bins) */ how?: string;
  /** the patients it is opened for (the tab's, the window's): what it shows depends on them, not on every file loaded */
  files?: CghFile[] }) {
  // the settings are edited as a draft: the calls are computed again only on Run, or when the panel closes (each run is costly)
  const st = useCgh(), saved = st.probeOpts, [draft, setDraft] = useState<SegOpts | null>(null), o = draft ?? saved, sens = sensOf(o.t);
  const edit = (p: Partial<SegOpts>) => setDraft({ ...o, ...p });
  const changed = !!draft && (Object.keys(draft) as (keyof SegOpts)[]).some(k => draft[k] !== saved[k]);
  const run = () => { if (changed) cgh.setProbeOpts(draft!); setDraft(null); };
  // read-depth scans keep their own bins and log2 (cnvStore optsOver): said here, where the page's values are set
  const fs = files ?? st.files;
  const scans = fs.filter(isScan).flatMap(f => f.samples.map(x => ({ x, o: probeOptsOf(x.key) })));
  const owns = fs.filter(f => pageCalls(f) && !isScan(f)).flatMap(f => f.samples.map(x => ({ x, o: probeOptsOf(x.key) })));
  // the page's minimums reach no one when every patient is a scan: not shown
  // its minimum count reaches only the patients with a call table (the others keep their own, set in Filters): else not shown
  const mins = fs.some(f => !isScan(f)), tableMin = fs.some(f => !isScan(f) && !pageCalls(f)), U = unitWords(fs.filter(f => !isScan(f))), bins = U.one === 'bin';
  // one probes-only patient's tab: its probes can be given to a patient loaded from a table under another name
  const po = files?.length === 1 && isProbeOnly(files[0]) && !isScan(files[0]) && !files[0].wcx && !files[0].seq ? files[0].samples[0] : null, poBuild = files?.[0]?.build ?? 'GRCh37';
  const to = po ? entriesOf(st).filter(e => !isProbeOnly(e.f) && !e.f.wcx && !e.f.seq && !isScan(e.f) && !cgh.hasProbes(e.x.key) && (e.f.build ?? 'GRCh37') === poBuild) : [];
  const isDef = (x: SegOpts) => x.minProbes === SEG_DEFAULTS.minProbes && x.minLr === SEG_DEFAULTS.minLr && x.t === SEG_DEFAULTS.t && !x.includeY, def = isDef(saved);
  return (
    <Popover width={300} title={how} label="Probe calls settings" onOpenChange={v => { if (!v) run(); }}
      buttonClass="inline-flex items-center gap-1 h-6 px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300"
      button={<>settings{def ? '' : ' •'} ▾</>}>
      {close => <div className="flex flex-col items-start gap-2 p-1 text-xs" data-cgh-probe-settings>
        {mins && <>{tableMin && <span className="[&>span]:!h-[24px]"><Stepper value={o.minProbes} onChange={v => edit({ minProbes: v })} min={1} max={100} label={`${U.many} ≥`} title="Fewest probes of an event (3 by default: events of 1-2 probes are mostly noise)" /></span>}
        <span className="[&>span]:!h-[24px]"><Stepper value={o.minLr} onChange={v => edit({ minLr: v })} min={0.1} max={2} step={0.05} width={44} label={bins ? '|log2| ≥' : '|log ratio| ≥'} title="Smallest |mean log ratio| of an event (0.25 by default: a one-copy change in about 35 % of cells). A laboratory-adjustable setting, not a published value: chosen locally on Agilent 60K arrays (0.2 added small low-amplitude extras)" /></span></>}
        <label className="inline-flex items-center gap-1 text-slate-600" title="How easily a run of probes is cut off from its neighbours (the threshold on the segmentation statistic: high 6, normal 8, low 10). The defaults were tuned on Agilent 60K arrays: denser arrays (180K, 400K, 1M) may want other values">sensitivity
          <select value={sens} onChange={e => edit({ t: SENSITIVITY[e.target.value as Sensitivity] })} className="h-6 rounded border border-slate-200 bg-white text-[11px] outline-none cursor-pointer">
            {(Object.keys(SENSITIVITY) as Sensitivity[]).map(k => <option key={k} value={k}>{k}</option>)}</select></label>
        <label className="inline-flex items-start gap-1.5 text-slate-600 cursor-pointer" data-cgh-include-y title="Off by default: chrY is read only for a patient declared male (elsewhere its probes give many false events). On: chrY is also segmented for a patient not declared male, by the same path, to see Y material in an atypical constitution; its events are listed with no copy number and no mosaic estimate (no Y baseline is assumed for the declared sex).">
          <input type="checkbox" className="mt-0.5" checked={!!o.includeY} onChange={e => edit({ includeY: e.target.checked })} />{INCLUDE_Y_LABEL}</label>
        {!isDef(o) && <button className="text-accent-700 hover:underline" onClick={() => edit(SEG_DEFAULTS)}>back to the defaults</button>}
        <span className="inline-flex items-center gap-2"><button type="button" data-cgh-probe-run disabled={!changed} onClick={() => { run(); close(); }}
          className="h-[24px] px-2 rounded border border-accent-300 bg-accent-50 text-accent-800 font-semibold hover:bg-accent-100 disabled:border-slate-200 disabled:bg-white disabled:text-slate-500 disabled:font-normal">Run</button>
          {changed && <span className="text-[11px] text-amber-700">not applied</span>}</span>
        {scans.length > 0 && <span className="text-[11px] text-amber-800 leading-4" data-cgh-scan-settings-note>Read-depth scans keep their own minimums, set when scanning ({scans.map(y => `${y.x.name}: bins ≥ ${y.o.minProbes}, |log2| ≥ ${y.o.minLr}`).join('; ')}): <i>probes ≥</i> and <i>|log ratio| ≥</i> here do not change them; the sensitivity and the chrY option do.</span>}
        {tableMin && owns.length > 0 && <span className="text-[11px] text-amber-800 leading-4" data-cgh-own-min-note>Patients whose calls this page detects keep their own minimum of {unitWords(owns.map(y => st.files.find(f => f.samples.includes(y.x)))).many}, set in Filters ({owns.map(y => `${y.x.name}: ≥ ${y.o.minProbes}`).join('; ')}): <i>probes ≥</i> here does not change it.</span>}
        {po && to.length > 0 && <label className="inline-flex items-center gap-1 text-slate-600" title={`The probes of ${po.name} given to a patient loaded from a table (same build, no probes yet): its plots and copy numbers come from them, and ${po.name} closes (its probe calls with it). For a table whose sample name differs from the probe file's.`}>
          attach its probes to <select value="" aria-label="Attach these probes to a patient's table" data-cgh-attach-probes className="h-6 rounded border border-slate-200 bg-white text-[11px] outline-none cursor-pointer"
            onChange={e => { const k = e.target.value; if (!k) return; const lost = st.dirtyKeys[po.key] ? `\nThe classes and notes given to ${po.name}'s probe calls are not exported and will be lost.` : '';
              if (confirm(`Attach the probes of ${po.name} to ${to.find(x => x.x.key === k)!.x.name}?${lost}`)) { close(); cgh.attachProbes(po.key, k); } }}>
            <option value="">…</option>{to.map(e => <option key={e.x.key} value={e.x.key}>{e.x.name}</option>)}</select></label>}
        <span className="text-[11px] text-slate-500 leading-4" data-cgh-tuned>{TUNED}</span>
      </div>}
    </Popover>
  );
}

/** the line under the filters: per patient with probes, its probe calls not in the file, listed on demand */
export function ProbeCallsBar({ listed, shown, onShow, lead }: { listed: { x: CghSample; f: CghFile }[]; shown: string | null; onShow: (c: CghCnv, f: CghFile) => void;
  /** what opens the line (the count of calls, the page-calls warning): the line is drawn for it even without probes */
  lead?: React.ReactNode }) {
  const s = useCgh();
  const withProbes = listed.filter(({ x }) => cgh.hasProbes(x.key));
  if (!withProbes.length) return lead ? <div className="px-5 pb-1.5 flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600">{lead}</div> : null;
  const many = withProbes.length > 1;
  // an array's probes, a read-depth scan's bins (both listed: "probes / bins")
  const U = unitWords(withProbes.map(e => e.f)), scan = U.one === 'bin', Calls = `${U.one[0].toUpperCase()}${U.one.slice(1)} calls`;
  // WisecondorX patients: their calls are the tool's; the page's own segmentation of their bins runs as for an array's probes, and its events can be added to the calls
  const wx = withProbes.some(e => e.f.wcx && !pageCalls(e.f));
  const how = wx ? HOW.replace('of the probes', 'of the bins').replace('by their probes', 'by their bins').replace("A second opinion beside the file's calls.", "A second opinion beside WisecondorX's calls, computed for every WisecondorX patient (it can be switched off); its settings were tuned on arrays, not on sequencing bins. An event can be added to the patient's calls: it is then listed, annotated, classified and exported as the tool's, marked from CBS.")
    : scan ? HOW.replace('of the probes', 'of the bins').replace('by their probes', 'by their bins').replace("A second opinion beside the file's calls.", "A scan's bins and |log2| minimums are its own, set when scanning.") : HOW;
  return (
    <div className="px-5 pb-1.5 text-[11px] text-slate-600" data-cgh-probe-calls>
      {/* three columns: the line's content, the DLRS centred on the page's width, an empty match for the left */}
      <div className="grid grid-cols-[1fr_auto_1fr] items-center gap-x-2">
        <div className="min-w-0 flex flex-wrap items-center gap-x-2 gap-y-1">
        {lead}
        <span className="font-semibold text-slate-800" title={how}>{Calls}</span>
        {withProbes.map(({ x, f }) => {
          if (f.wcx && s.binOff[x.key]) return <button key={x.key} onClick={() => cgh.setBinCalls(x.key, true)} data-cgh-bin-calls-run={x.key}
            className="h-6 px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300"
            title={"Switched off for this patient. Run: the page's segmentation (CBS) of the bins again, computed in the background; its events not in the aberrations file are listed here, and each can be added to the calls (from CBS). Its settings were tuned on arrays, not on sequencing bins."}>
            {many ? `${x.name}: ` : ''}own segmentation off · run</button>;
          const err = cgh.probeErrorOf(x.key);
          if (err) return <Warn key={x.key} level="block" data-cgh-probe-error={x.key}
            title={`${segWords(null, err)}\nThe ${U.one} calls could not be computed for these ${U.many} and settings (no result, not a normal one); changing a setting or the sex tries again`}>{many ? `${x.name}: ` : ''}{segShort(null, err)}</Warn>;
          // a probes-only patient: its probe calls are its table's rows
          const r = cgh.probeCallsOf(x.key), bad = segWords(r);
          // not performed (no noise estimate): said as such, with its reason; never "0 call"
          if (r?.status === 'notPerformed') return <Warn key={x.key} level="block" data-cgh-seg-status="notPerformed"
            title={`${bad}\nThe ${U.many} could not be segmented: no result, and not a normal one.${scan ? '' : " The file's own calls, if any, are untouched."}`}>{many ? `${x.name}: ` : ''}{segShort(r)}</Warn>;
          const part = bad && <Warn key={x.key + 'part'} data-cgh-seg-status="partial" title={`${bad}${r ? `\n${coverageText(r)}` : ''}`}>{many ? `${x.name}: ` : ''}{segShort(r)}</Warn>;
          // a probes-only patient: its probe calls are its table's rows
          // its calls already counted at the line's start: only a status (computing, no CNV) is said here
          if (pageCalls(f) && !isScan(f) && r?.events.length) return <span key={x.key} className="contents">{part}</span>;
          if (pageCalls(f)) return <span key={x.key} className="contents">{part}<span className="h-6 inline-flex items-center px-1.5 rounded border border-amber-200 bg-amber-50 text-amber-800" data-cgh-probe-toggle={x.key}
            title={`${isScan(f) ? `A read-depth scan: its calls are detected from its bins (bins ≥ ${probeOptsOf(x.key).minProbes}, |log2| ≥ ${probeOptsOf(x.key).minLr}: the scan's own, not the settings' probes ≥ and |log ratio| ≥), listed in the table` : 'No call table: the probe calls are this patient\'s calls, listed in the table'}${r ? `\n${coverageText(r)}` : ''}`}>{many ? `${x.name}: ` : ''}{!r ? 'computing…' : r.events.length ? `${r.events.length} call${r.events.length === 1 ? '' : 's'} (the table)` : r.status === 'completed' ? NO_CNV : 'no call in the chromosomes analysed'}</span></span>;
          const n = r ? extrasOf(r, x, f.build).length : null, open = !!s.probeOpen[x.key];
          return <span key={x.key} className="contents">{part}<button disabled={n == null} onClick={() => cgh.setProbeOpen(x.key, !open)} data-cgh-probe-toggle={x.key}
            className={`h-6 px-1.5 rounded border text-[11px] ${open ? 'border-accent-300 bg-accent-50 text-accent-800' : 'border-slate-200 bg-white text-slate-700 hover:border-slate-300'} disabled:text-slate-500`}
            title={r ? `${r.events.length} events found in ${x.name}'s ${f.wcx ? 'bins' : 'probes'} (${Math.round(r.ms)} ms; noise ${r.sigma.toFixed(2)}), ${n} not in the file\n${coverageText(r)}` : f.wcx ? 'Being computed from the bins…' : 'Being computed from the probes…'}>
            {open ? '▾' : '▸'} {many ? `${x.name}: ` : ''}{n == null ? 'computing…' : !r!.events.length && r!.status === 'completed' ? NO_CNV : `${n} not in the file`}</button>{f.wcx && <button onClick={() => cgh.setBinCalls(x.key, false)} data-cgh-bin-calls-off={x.key} className="h-6 px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-500 hover:border-slate-300" title="Switch off the page's own segmentation of this patient's bins (WisecondorX's calls, and those added from CBS, stay)">off</button>}</span>;
        })}
        <ProbeSettings how={how} files={withProbes.map(e => e.f)} />
        <Info label={Calls} section="probe-calls"><div>{how}</div>{(!scan || wx) && <div><b>n not in the file</b> lists the events the file does not call; a click draws one below. They are not exported unless added to the calls with <b>+ calls</b> (marked <i>from CBS</i>).</div>}{(!scan || wx) && <div>{TUNED}</div>}</Info>
        </div>
        {withProbes.some(({ f }) => !f.wcx && !isScan(f)) && <span className="inline-flex items-center gap-1.5" data-cgh-dlrs-line>{withProbes.filter(({ f }) => !f.wcx && !isScan(f)).map(({ x, f }) => {
          // sequencing bins: the bin noise, as for WisecondorX (no DLRS: an array's measure, no quality word)
          if (f.seq) { const v = cgh.binStats(x.key)?.noise; return <span key={x.key} data-cgh-bin-noise-chip={x.key} title={BIN_NOISE_TIP} className="h-6 inline-flex items-center px-1.5 rounded border border-slate-300 bg-white text-[11px] tabular-nums text-slate-700">{many ? `${x.name}: ` : ''}bin noise {v != null ? v.toFixed(3) : 'N/A'}</span>; }
          const d = cgh.probes(x.key)?.dlrs;
          return <span key={x.key} data-cgh-dlrs-chip={x.key} title={`${DLRS_TIP}${d != null ? `\n${x.name}: ${dlrsNum(d)} (${dlrsWord(d)})` : ''}`}
            className={`h-6 inline-flex items-center px-1.5 rounded border text-[11px] tabular-nums ${DLRS_CHIP[d != null ? dlrsWord(d) : '']}`}>{many ? `${x.name}: ` : ''}DLRS {dlrsNum(d)}{d != null ? ` · ${dlrsWord(d)}` : ''}</span>;
        })}</span>}
        <span />
      </div>
      {withProbes.filter(({ x, f }) => s.probeOpen[x.key] && !pageCalls(f)).map(({ x, f }) => {
        const r = cgh.probeCallsOf(x.key); if (!r) return null;
        const ev = extrasOf(r, x, f.build);
        return <div key={x.key} className="mt-1 border border-slate-200 rounded-lg overflow-auto max-h-[180px]" data-cgh-probe-list={x.key}>
          <table className="w-full text-[11px] border-collapse italic text-slate-500">
            <thead className="sticky top-0 bg-slate-50 not-italic text-left whitespace-nowrap"><tr className="border-b border-slate-200">
              {many && <th className="px-1.5 py-0.5 font-medium">Sample</th>}
              <th className="px-1.5 py-0.5 font-medium">Position</th><th className="px-1.5 py-0.5 font-medium text-right">Size</th><th className="px-1.5 py-0.5 font-medium">Type</th>
              <th className="px-1.5 py-0.5 font-medium text-right">{U.Many}</th><th className="px-1.5 py-0.5 font-medium text-right">Mean LogR</th><th className="px-1.5 py-0.5 font-medium" title="Estimated from the mean log ratio">Copies</th>
              {f.wcx?.segs && <th className="px-1.5 py-0.5 font-medium" data-cgh-wcx-seg-head title="The segment of WisecondorX's own segmentation (its segments file) lying under the event: its ratio and its z-score against the tool's reference samples, as written in the file, and the share of the event it covers. A segment the tool did not call has a ratio or a z-score under the tool's cut-off.">WisecondorX segment</th>}
              <th className="px-1.5 py-0.5 font-medium w-full" /></tr></thead>
            <tbody>
              {ev.map(e => {
                const c = probeCnv(e, x.key, x.name), est = estCopies(c, s.sex[x.key], f.build), na = est ? null : estWhyNot(c, s.sex[x.key], f.build), on = shown === c.id;
                return <tr key={c.id} data-cgh-probe-row onClick={() => { cgh.setShown(c.id); onShow(c, f); }} title={`From the ${f.wcx ? 'bins' : 'probes'} (CBS), not in the file. Click: draw it below. + calls: add it to the calls (from CBS), to classify and export it.`}
                  className={`border-b border-slate-100 cursor-pointer ${on ? 'bg-accent-50 text-slate-700' : 'hover:bg-slate-50'}`}>
                  {many && <td className="px-1.5 py-0.5 whitespace-nowrap">{x.name}</td>}
                  <td className="px-1.5 py-0.5 font-mono text-[11px] whitespace-nowrap">{c.chrom}:{fmt(c.start)}-{fmt(c.end)}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap">{sizeText(c.sizeKb)}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap">{e.kind === 'loss' ? 'del' : 'dup'}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums">{e.n}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums">{e.mean.toFixed(2)}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap" title={est ? estTip(est, e.mean) : na ?? undefined}>{est?.text ?? (na ? 'N/A' : '')}</td>
                  {f.wcx?.segs && <td className="px-1.5 py-0.5 whitespace-nowrap not-italic tabular-nums" data-cgh-wcx-seg>{wcxSegText(wcxSegUnder(f.wcx.segs.get(c.chrom), c.start, c.end))}</td>}
                  <td className="px-1.5 py-0.5 whitespace-nowrap"><button type="button" data-cgh-cbs-add onClick={ev => { ev.stopPropagation(); const n = cgh.addCbsCall(e, x.key); if (n) { cgh.setShown(n.id); onShow(n, cgh.get().files.find(g => g.samples.some(y => y.key === x.key)) ?? f); } }}
                    className="mr-1.5 not-italic px-1 rounded border border-accent-300 bg-white text-accent-800 text-[11px] font-semibold hover:bg-accent-50" title="Add this event to the patient's calls, marked from CBS: listed in the calls table, annotated, classified and exported like the file's calls">+ calls</button>from {U.many}{e.noEst ? <span title="Not interpretable with the standard model (no Y expected for the declared sex): no copy number, no mosaic estimate"> · no estimate (chrY)</span> : ''}</td>
                </tr>;
              })}
              {!ev.length && <tr><td colSpan={9} className="px-2 py-1">{r.status !== 'completed' ? 'No event not in the file in the chromosomes analysed.' : r.events.length ? `Every event found in the ${U.many} is in the file.` : `${NO_CNV}.`}</td></tr>}
            </tbody>
          </table>
          <div className="px-2 py-0.5 not-italic text-[11px] text-slate-500 border-t border-slate-100" data-cgh-coverage>Coverage: {coverageText(r)}</div>
        </div>;
      })}
    </div>
  );
}
