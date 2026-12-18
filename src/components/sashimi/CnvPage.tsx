/**
 * The CNVs page (array-CGH and sequencing), a page of its own opened from the Apps menu: the calls of the samples added (interval tables, BED, zips), one
 * tab per patient, and under them the SV browser's own browser drawing the call clicked (DEL / DUP on the file's build,
 * GRCh37), with its tracks. Esc folds what is open (back to the list, the whole genome folded); on that base view, Esc or
 * the bar's ← back asks before going back to where the page was opened from (the viewer).
 */
import { CnvCompare, CmpHead, cmpColor } from './CnvCompare';
import { AppMark, APP_LOOK } from '../../standalone/AppsMenu';
import { useInertBelow, isTextField, ClearButton } from './controls';
import { memo, useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import SvGenomeBrowser, { SV_PLOT_BOX, type SvGeneLoaders, type SvViewApi } from './SvGenomeBrowser';
import { parseSv, type ParsedSv } from './svNomenclature';
import { segmentColors } from './svColors';
import { chromLength } from '../../standalone/assembly';
import type { GenomeBuild } from '../../standalone/ensembl';
import { CghFrame, CghProbeDialog, CghExamplesMenu, CghTechPills, CghAddMenu, ScanLauncher, SCAN_WHAT, SCAN_NEEDS, CGH_FORMATS, type CnvScreenLaunch } from './CnvPanel';
import { cgh, useCgh, refMismatch, displayed, compared, passes, type CghEntry, CGH_ACCEPT, CGH_FILES_TEXT } from './cnvStore';
import { MISMATCH_TIP } from './cnvGroups';
import type { CghCnv, CghFile } from './cnvIntervals';
import { bandOfCall } from './cnvAnnotate';
import ContactLink from '../ContactLink';
import { useCnvRegionTracks } from './PanelAppCnvTrack';
import { CghGuide, CghGuideButton } from './CnvGuide';
import { CghProbePanel, callMargin, callWindow, PLOT_L, PLOT_R, type CallLink } from './CnvProbePanel';
import { CghCallPlots } from './CnvReadsTrack';
import { DLRS_TIP, dlrsWord, dlrsNum } from './cnvProbes';
import { estCopies, estTip, estWhyNot, parOf } from './cnvMosaic';
import { subSegments } from './cnvSegment';
import { isScan, pageCalls, unitOfKey } from './cnvProbeOnly';
import { CghGenomePanel } from './CnvGenome';
import { CallIscnText, iscnOfCall } from './CnvIscnView';
import { Info, Warn } from './CnvInfo';
import { CghMethods } from './CnvMethods';
import { CghViewerFiles, type CnvViewerFiles } from './CnvViewerFiles';
import { copyText } from './cnvIntervals';
import { BIN_NOISE_TIP } from './CnvWcxLines';


const FONT = '"Inter Viewer", Inter, ui-sans-serif, system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';
type Loaders = Omit<SvGeneLoaders, 'fallback'>;
type Drawn = { cnv: CghCnv; build: GenomeBuild; parsed: ParsedSv };
/** a call as the SV browser reads it: DEL / DUP over its positions, on its file's build (GRCh37 when it states none) */
function drawOf(c: CghCnv, f: CghFile): Drawn {
  const b: GenomeBuild = f.build ?? 'GRCh37', len = chromLength(b, c.chrom) ?? c.end * 2;
  const parsed = parseSv(`${c.chrom}:g.${c.start}_${c.end}${c.kind === 'loss' ? 'del' : 'dup'}`, b, () => len);
  // centred on the call with M = max(50 % of its size, 100 kb) each side: the browser pads its window by 12 % more, so m + 0.12 (size + 2m) = M
  const size = c.end - c.start, m = Math.max(0, (callMargin(c) - 0.12 * size) / 1.24);
  const win = { start: Math.max(0, Math.round(c.start - m)), end: Math.min(len, Math.round(c.end + m)) };
  return { cnv: c, build: b, parsed: { ...parsed, window: win, rec: parsed.rebuild(win) } };
}
/** the browser redrawn only when its own props change, not at each answer of the annotations */
const Browser = memo(SvGenomeBrowser);
// one track object per build: the memoised browser redraws only when it changes

/**
 * The call view: the call's plots (probes / bins, reads) and the browser under them on ONE window. The window is held
 * here; the plots take it as `win` / `onWin`, the browser is told through its handle (it moves once per frame) and tells
 * back each view it draws (its own drags, flights, keys). The plots' margins are set so that their data area lies over
 * the browser's; the browser's own ideogram and position / zoom controls are left out (the plot's serve both). Without
 * probes there is no plot: the browser alone, with its own navigation.
 */
function CghCallView({ c, plots, chromLen, segs, browser, others }: { c: CghCnv; plots: boolean; chromLen: number; segs?: Parameters<typeof CghCallPlots>[0]['segs'];
  /** the Compare tab: the other patients compared, each its probe plot under the call's on the same window (a patient
   * without probes, the call's own included: its calls as bars) */
  others?: { e: CghEntry; color: string; calls: CghCnv[]; probes: boolean }[];
  browser: Omit<React.ComponentProps<typeof SvGenomeBrowser>, 'hideNavigation' | 'onView' | 'viewApi'> }) {
  const [win, setWin] = useState<[number, number]>(() => callWindow(c));
  const api = useRef<SvViewApi | null>(null);
  // the browser's view, as it draws it: kept unless it is the window already (a move that came from the plots)
  const onView = useCallback((s: number, e: number) => setWin(w => (Math.abs(w[0] - s) < 0.5 && Math.abs(w[1] - e) < 0.5 ? w : [s, e])), []);
  const onWin = useCallback((w: [number, number]) => { setWin(w); api.current?.set(w[0], w[1]); }, []);
  // the plots' side margins: the browser's drawing is its box less SV_PLOT_BOX.pad each side, scaled down under its smallest width
  const root = useRef<HTMLDivElement>(null), [inset, setInset] = useState({ l: SV_PLOT_BOX.left + SV_PLOT_BOX.pad - 20 - PLOT_L, r: SV_PLOT_BOX.right + SV_PLOT_BOX.pad - 20 - PLOT_R });
  useLayoutEffect(() => {
    const el = root.current; if (!el) return;
    const measure = () => {
      const bw = el.clientWidth - 2 * SV_PLOT_BOX.pad, k = Math.min(1, bw / SV_PLOT_BOX.minWidth);
      const l = SV_PLOT_BOX.pad + SV_PLOT_BOX.left * k - 20 - PLOT_L, r = SV_PLOT_BOX.pad + SV_PLOT_BOX.right * k - 20 - PLOT_R;
      setInset(i => (Math.abs(i.l - l) < 0.01 && Math.abs(i.r - r) < 0.01 ? i : { l, r }));
    };
    measure();
    const ro = new ResizeObserver(measure); ro.observe(el);
    return () => ro.disconnect();
  }, []);
  // the plots shown after the browser (their probes or bins read meanwhile): the browser comes to the plots' window
  useLayoutEffect(() => { if (plots) api.current?.set(win[0], win[1]); }, [plots]); // eslint-disable-line react-hooks/exhaustive-deps
  const link = useMemo<CallLink>(() => ({ home: () => { const e = api.current?.event(); return e ? [e.start, e.end] : callWindow(c); }, inset }), [c, inset]);
  return (
    <div ref={root} data-cgh-call-view data-win={`${win[0]}-${win[1]}`}>
      {plots && <CghCallPlots c={c} chromLen={chromLen} segs={segs} getBands={browser.loaders.getCytobands} win={win} onWin={onWin} link={link} />}
      {/* each frame drawn inside its box (no margin, no border): the plots keep the browser's x-axis */}
      {others?.map(o => <div key={o.e.x.key} className="mt-2 pb-1 rounded-lg" style={{ boxShadow: `inset 0 0 0 2px ${o.color}80` }} data-cgh-call-other={o.e.x.key}>
        {o.probes ? <CghProbePanel at={{ sampleKey: o.e.x.key, chrom: c.chrom }} chromLen={chromLen} win={win} onWin={onWin} link={link} calls={o.calls} compact={<CmpHead e={o.e} />} />
          : <CallBars head={<CmpHead e={o.e} />} calls={o.calls} win={win} inset={inset} shown={c.id} />}</div>)}
      <div className="[&>div:first-child]:mt-2" data-cgh-svb>
        {/* without the call's plot, the browser keeps its navigation; the other compared patients' plots follow its view */}
        {plots ? <Browser {...browser} hideNavigation onView={onView} viewApi={api} /> : <Browser {...browser} onView={others?.length ? onView : undefined} viewApi={api} />}
      </div>
    </div>
  );
}

/** a patient without probes in the call window (Compare): its head line, then its calls on the chromosome as bars on the window (the call opened outlined) */
function CallBars({ head, calls, win, inset, shown }: { head: React.ReactNode; calls: CghCnv[]; win: [number, number]; inset: { l: number; r: number }; shown: string }) {
  const span = Math.max(1, win[1] - win[0]), inWin = calls.filter(x => x.end > win[0] && x.start < win[1]);
  return <div data-cgh-call-bars>
    <div className="px-4 pt-1.5 text-[11px] text-slate-600">{head}{!inWin.length && <span className="ml-2 text-slate-500">no call in this window</span>}</div>
    <div className="relative h-3 mt-1.5 mb-1" style={{ marginLeft: inset.l + PLOT_L + 20, marginRight: inset.r + PLOT_R + 20 }}>
      <div className="absolute inset-x-0 top-1/2 h-px bg-slate-300" />
      {inWin.map(x => { const a = Math.max(x.start, win[0]), b = Math.min(x.end, win[1]);
        return <div key={x.id} className="absolute top-0 h-3 rounded-sm" title={`${x.chrom}:${x.start.toLocaleString('en-US')}-${x.end.toLocaleString('en-US')} ${x.kind}`}
          style={{ left: `${((a - win[0]) / span) * 100}%`, width: `max(2px, ${((b - a) / span) * 100}%)`, background: x.kind === 'loss' ? '#dc2626' : '#2563eb', outline: x.id === shown ? '2px solid #0f172a' : undefined }} />; })}
    </div>
  </div>;
}

export type { CnvScreenLaunch };
/** the page while the store says it is open: it listens to the CNVs state by itself, so that its host is not redrawn when the calls are annotated */
export function CghPageSlot({ loadersFor, screen, viewerFiles }: { loadersFor: (b: GenomeBuild) => Loaders; screen?: CnvScreenLaunch; viewerFiles?: CnvViewerFiles }) {
  const open = useCgh().open;
  return open ? <CghPage loadersFor={loadersFor} onBack={() => cgh.askLeave()} screen={screen} viewerFiles={viewerFiles} /> : null;
}

export default function CghPage({ loadersFor, onBack, screen, viewerFiles }: { loadersFor: (b: GenomeBuild) => Loaders; onBack: () => void; screen?: CnvScreenLaunch; /** the viewer's files the page can use, in its bar */ viewerFiles?: CnvViewerFiles }) {
  const pageRef = useInertBelow<HTMLDivElement>();
  useEffect(() => {
    // Esc goes up one level: the questions (they answer it themselves), an open menu, a field typed in, then the view, then the question to leave
    let menu = false, field: HTMLElement | null = null;
    const onCapture = (e: KeyboardEvent) => {
      if (e.key !== 'Escape') return;
      // seen before the menu closes itself
      menu = !!document.querySelector('[data-cgh-page] [aria-haspopup][aria-expanded="true"], [data-cgh-page] [data-category-card]:not([data-pinned])');
      const t = e.target as HTMLElement | null;
      field = isTextField(t) && t?.closest('[data-cgh-page]') ? t : null;
      // left here: some fields (the note, the minimum size) keep their keys from the page
      const g = cgh.get();
      if (field && !g.pending && !g.toMap.length && !g.help && !g.leaving) field.blur();
    };
    const onKey = (e: KeyboardEvent) => {
      if (e.key !== 'Escape') return;
      const g = cgh.get();
      if (g.pending || g.toMap.length || g.help || g.leaving || menu || field) return;
      cgh.escape();
    };
    window.addEventListener('keydown', onCapture, true); window.addEventListener('keydown', onKey);
    return () => { window.removeEventListener('keydown', onCapture, true); window.removeEventListener('keydown', onKey); };
  }, []);
  const s = useCgh();
  const backTo = s.back?.label === 'Sashimi viewer' ? 'the Sashimi viewer' : `the view ${s.back?.label}`;
  /** the call drawn: the one clicked, or, the page opened again, the one clicked before */
  const [drawn, setDrawn] = useState<Drawn | null>(() => {
    const id = cgh.get().shown, f = id ? s.files.find(fl => fl.samples.some(x => x.cnvs.some(c => c.id === id))) : undefined;
    const c = f?.samples.flatMap(x => x.cnvs).find(x => x.id === id);
    try { return c && f ? drawOf(c, f) : null; } catch { return null; }
  });
  // the whole genome stands where the call window does: open while no call is, folded to a strip once one is (and the other way round)
  const [genome, setGenome] = useState(() => !drawn);
  // the Compare tab opens its patients' whole genomes
  useEffect(() => { if (s.cmp.on) setGenome(true); }, [s.cmp.on]);
  const [error, setError] = useState<string | null>(null);
  const [over, setOver] = useState(false);
  // the ClinGen track folded by default: HI 3 / TS 3 regions only, the recurrent list and its LCRs on demand
  const cnvTracks = useCnvRegionTracks(drawn?.build ?? 'GRCh37', { clinGenOn: true });
  /** a call clicked: DEL / DUP over its positions, on the file's build (GRCh37 when it states none) */
  const show = (c: CghCnv, f: CghFile) => {
    // a sequencing patient (WisecondorX, a bedGraph / .cnr) keeps its whole genome above the call window (both are read together); any other folds it
    if (!f.wcx && !f.seq) setGenome(false);
    try { setDrawn(drawOf(c, f)); setError(null); } catch (e) { setError(`${c.chrom}:${c.start}-${c.end}: ${(e as Error).message}`); }
  };
  const loaders = useMemo(() => (drawn ? loadersFor(drawn.build) : null), [drawn?.build, loadersFor]); // eslint-disable-line react-hooks/exhaustive-deps
  const full = useMemo<SvGeneLoaders | null>(() => (loaders ? { ...loaders, fallback: [] } : null), [loaders]);
  const rec = drawn?.parsed.rec;
  const colors = useMemo(() => (rec ? segmentColors(rec) : new Map<number, string>()), [rec]);
  // the call window follows the tab: a patient's tab shows that patient's last call (or none); All patients keeps the call clicked
  const last = useRef(new Map<string, Drawn>());
  useEffect(() => { if (drawn) last.current.set(drawn.cnv.sampleKey, drawn); }, [drawn]);
  const tab0 = useRef(s.sample);
  useEffect(() => {
    if (tab0.current === s.sample) return;
    tab0.current = s.sample;
    if (s.sample == null || drawn?.cnv.sampleKey === s.sample) return;
    const k = last.current.get(s.sample), m = k && (k.cnv.fromProbes || s.files.some(f => f.samples.some(x => x.cnvs.some(y => y.id === k.cnv.id)))) ? k : undefined;
    setDrawn(m ?? null); setError(null); cgh.setShown(m?.cnv.id ?? null);
  }, [s.sample]); // eslint-disable-line react-hooks/exhaustive-deps
  // the call drawn, while its patient is on the list (and is the tab's, before the effect above has run)
  const c = drawn && (s.sample == null || drawn.cnv.sampleKey === s.sample) && (s.cmp.on ? compared(s) : displayed(s).list).some(e => e.x.key === drawn.cnv.sampleKey)
    // the call as the store holds it now (a WisecondorX call's bins are counted again when read or masked); a probe call is not in the files
    ? s.files.flatMap(f => f.samples).find(x => x.key === drawn.cnv.sampleKey)?.cnvs.find(x => x.id === drawn.cnv.id) ?? drawn.cnv : undefined;
  // a male's chrX and chrY outside the PARs (of the call's build): one copy, the call on it (no other homologue)
  const one = !!c && s.sex[c.sampleKey] === 'male' && (c.chrom === 'chrX' || c.chrom === 'chrY') && !(parOf(drawn?.build)[c.chrom] ?? []).some(([a, b]) => c.start >= a && c.end <= b);
  const hom = !one && c?.copies === 0;
  // the browser's legend and notes: folded behind one line, the choice kept in the page's view settings
  const legendFold = useMemo(() => ({ open: s.view.legendOpen, onToggle: (o: boolean) => cgh.setView({ legendOpen: o }) }), [s.view.legendOpen]);
  const browserProps = useMemo(() => (drawn && rec && full ? { rec, chrom: drawn.cnv.chrom, window: drawn.parsed.window, segColors: colors, flankCopies: one ? 1 : 2, zygosity: hom ? 'hom' as const : 'het' as const,
    build: drawn.build, loaders: full, rebuild: drawn.parsed.rebuild, strongEvent: true, extraTracks: cnvTracks, compactBar: true, legendFold } : null), [drawn, rec, full, colors, one, hom, cnvTracks, legendFold]);
  const band = c ? bandOfCall(c, s.ann[c.id]) : '', isc = c && drawn ? iscnOfCall(s, c, drawn.build) : null, iscn = isc?.text ?? isc?.file ?? null;
  // the probes of the call's patient (read on first view) and its copy number from the log ratio when the file gives none
  const probes = c && cgh.hasProbes(c.sampleKey) ? cgh.probes(c.sampleKey) : null, mm = c ? refMismatch(s, c) : null, est = c && !mm ? estCopies(c, s.sex[c.sampleKey], drawn?.build) : null;
  const estNa = c && !est && !mm ? estWhyNot(c, s.sex[c.sampleKey], drawn?.build) : null;
  // an array's probes, a read-depth scan's bins
  const U = unitOfKey(s.files, c?.sampleKey), scan = U.one === 'bin';
  // a WisecondorX patient: its bins' noise is not a DLRS (no quality word), its call has a z-score
  const wx = c ? s.files.some(f => f.wcx && f.samples.some(x => x.key === c.sampleKey)) : false;
  // bins of sequencing (WisecondorX, a bedGraph / .cnr, a CNV screen): their noise is the bin noise, never an array's DLRS and its quality word
  const binsN = c ? s.files.some(f => (f.wcx || f.seq || isScan(f)) && f.samples.some(x => x.key === c.sampleKey)) : false;
  // a probe event can be made one of the calls, except a probes-only patient's (its calls are those events)
  const addable = c ? s.files.some(f => !pageCalls(f) && f.samples.some(x => x.key === c.sampleKey)) : false;
  const noIscn = !c ? '' : c.fromProbes ? 'From probes: not in the file, not exported. No ISCN: the band and the copy number are both needed to write one.' : mm ? "No ISCN: a normal male's X / Y against a female reference?" : 'The file gives no ISCN, and not both the band and the copy number to write one.';
  // a probe call's elementary segments (before merging), for its card; a file's call has none
  const subs = c && (c.fromProbes || c.id.startsWith('pc|')) ? subSegments(cgh.probeCallsOf(c.sampleKey), c) : [];
  // Esc: what is open beyond the base view (told to the store), folded when the store says so
  const busy = useRef(false);
  busy.current = (genome && s.files.length > 0) || !!c || !!error;
  useEffect(() => { cgh.setViewBusy(() => busy.current); return () => cgh.setViewBusy(null); }, []);
  const reset0 = useRef(s.viewReset);
  useEffect(() => {
    if (s.viewReset === reset0.current) return;
    reset0.current = s.viewReset; setGenome(false); setDrawn(null); setError(null); last.current.clear();
  }, [s.viewReset]);
  return (
    <div ref={pageRef} className="fixed inset-0 z-[72] bg-page overflow-y-auto text-slate-900" style={{ fontFamily: FONT, scrollPaddingTop: 56 }} data-cgh-page
      onDragOver={e => { e.preventDefault(); e.stopPropagation(); if (!over) setOver(true); }}
      onDragLeave={e => { if (e.currentTarget === e.target) setOver(false); }}
      onDrop={e => { e.preventDefault(); e.stopPropagation(); setOver(false); if (e.dataTransfer.files.length) void cgh.add(e.dataTransfer.files); }}>
      <div className="w-full min-h-full pb-4">
        {/* the app bar */}
        <div className="sticky top-0 z-30 flex flex-wrap items-center gap-x-3 gap-y-1.5 px-4 py-2 min-h-12 bg-bar border-b border-bar-line">
          {s.back
            ? <button onClick={() => cgh.leave()} className="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300 max-w-[260px]" data-cgh-back title={`Back to ${backTo}, as it was left (the patients stay in this tab: their shortcut in the views bar brings this page back)`}><span className="truncate">← {s.back.label}</span></button>
            : <button onClick={onBack} className="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300" title="Back to the Sashimi viewer (asks first; the patients stay in this tab)">← Sashimi viewer</button>}
          <AppMark {...APP_LOOK.cnvs} />
          <span className="text-sm font-semibold text-bar-text">CNVs</span>
          {/* the CNV screen's panel, opened by its launchers (the empty page's, Add samples'): one place, so that a scan running survives the page filling */}
          {screen && <span className="inline-flex -ml-3">{screen.panel}</span>}
          {s.files.length > 0 && <CghTechPills />}
          {viewerFiles && <CghViewerFiles files={viewerFiles} />}
          {s.files.length > 0 && <CghAddMenu scan={screen ?? undefined} />}
          <span className="ml-auto flex items-center gap-3 whitespace-nowrap"><CghGuideButton /></span>
          <span className="text-[11px] text-bar-muted whitespace-nowrap">
            CNVs module implemented by Wallid Deb (CHU Nantes) · <ContactLink email="wallid.deb@chu-nantes.fr" subject="Sashimi viewer — CNVs" className="hover:text-bar-text" />
          </span>
          <span className="text-[11px] text-bar-muted">·</span>
          <span className="text-[11px] text-bar-muted whitespace-nowrap" data-cgh-esc-hint title={`Esc folds what is open (the call, its detail, the whole genome) back to the list; Esc again asks to go back to ${s.back ? `${backTo}` : 'the viewer'}`}>Esc: back to {!s.back || s.back.label === 'Sashimi viewer' ? 'the viewer' : s.back.label}</span>
          {(() => { const dirty = s.files.flatMap(f => f.samples).filter(x => s.dirtyKeys[x.key]).map(x => x.name);
            return <ClearButton onClear={cgh.clear} disabled={!s.files.length && !s.pending} lose={dirty.length ? `${dirty.join(', ')}: the classes and notes given here are not exported yet and will be lost.` : undefined} />; })()}
        </div>
        {!s.files.length && (
          <div className={`mx-4 mt-3 grid gap-3 ${screen ? 'md:grid-cols-2' : ''}`} data-cgh-empty>
            {screen && <section className="rounded-xl border border-slate-200 bg-white px-6 py-6 flex flex-col items-center justify-center text-center" data-cgh-empty-scan>
              <ScanLauncher scan={screen} big />
              <p className="mt-2 max-w-[64ch] text-xs leading-5 text-slate-600">{SCAN_WHAT}</p>
              <p className="max-w-[64ch] text-xs leading-5 text-slate-500">{SCAN_NEEDS}</p>
            </section>}
            <section className={`rounded-xl border-2 border-dashed ${over ? 'border-accent-400 bg-accent-50' : 'border-slate-300 bg-white'} px-6 py-6 flex flex-col items-center justify-center text-center`} data-cgh-empty-files>
              <div className="text-[14px] font-semibold leading-[30px] text-slate-900" data-cgh-empty-title>CNV samples</div>
              <p className="mt-1 text-xs leading-5 text-slate-600"><b className="font-semibold text-slate-800">Array-CGH</b>: CytoGenomics interval tables and probe files</p>
              <p className="text-xs leading-5 text-slate-600"><b className="font-semibold text-slate-800">Sequencing</b>: WisecondorX bins and aberrations files, bedGraph or CNVkit .cnr of log2 ratios</p>
              <div className="mt-3 flex flex-wrap justify-center gap-2"><AddInline /><CghExamplesMenu /></div>
              <p className="mt-2 text-[11px] text-slate-500 inline-flex items-center gap-1.5">Or drop them anywhere on this page. Read here, never uploaded.
                <Info label="Accepted files" section="inputs" width={380}><div>{CGH_FILES_TEXT[0].toUpperCase() + CGH_FILES_TEXT.slice(1)}.</div></Info></p>
            </section>
          </div>
        )}
        <CghFrame onShow={show} dropping={over} loadersFor={loadersFor} scan={screen} />
        {error && <div className="mx-4 mt-2 text-[12px] text-red-700">{error}</div>}
        {s.files.length > 0 && (s.cmp.on
          ? <CnvCompare open={genome} onToggle={() => setGenome(g => !g)} onShow={show} loadersFor={loadersFor} />
          : <CghGenomePanel open={genome} onToggle={() => setGenome(g => !g)} onOpen={show} loadersFor={loadersFor} />)}
        {genome && !wx && drawn && rec && full && c && <button onClick={() => setGenome(false)} data-cgh-call-strip className="mx-4 mt-3 block w-[calc(100%-2rem)] text-left px-5 py-1.5 bg-white border border-slate-200 rounded-xl shadow-sm text-xs font-semibold text-slate-800 hover:border-accent-300"
          title="Show the call window again (folds the whole genome)">▸ Call — {c.sample} · {c.chrom}:{c.start.toLocaleString('en-US')}-{c.end.toLocaleString('en-US')} ({c.kind})</button>}
        {(!genome || wx) && drawn && rec && full && c && (
          <div data-cgh-browser className="mx-4 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2 overflow-hidden">
            <div className="px-5 pt-2 flex flex-wrap items-center gap-x-2 gap-y-0.5 text-xs" data-cgh-card>
              <span className="text-sm font-bold">{c.sample}</span>
              {!iscn && band && <span className="font-semibold">{c.chrom.replace(/^chr/, '')}{band.replace(/\s+/g, '')}</span>}
              {iscn
                ? <span title="ISCN as in ISCN 2024 (arr for an array, seq for sequencing bins), written from the band (the cytogenetic bands at sub-band precision, else the file's), the positions and the copy number (the file's, else from the log ratio), with the mosaic fraction when the log ratio says mosaic; the file's own ISCN beside when it differs"><CallIscnText i={isc!} /></span>
                : <span className="font-mono text-[12px] text-slate-800" title={noIscn}>{c.chrom}:{c.start.toLocaleString('en-US')}-{c.end.toLocaleString('en-US')} <span className="font-sans text-slate-500">({c.kind})</span></span>}
              {c.fromProbes && <span className="px-1 rounded border border-fuchsia-200 bg-fuchsia-50 text-fuchsia-800 text-[11px] font-medium" title={`An event of the page's segmentation of the ${wx ? 'bins' : 'probes'} (CBS), not in the file: not exported unless added to the calls`} data-cgh-from-probes>{wx ? 'from bins (CBS)' : 'from probes'}</span>}
              {c.fromProbes && addable && <button type="button" data-cgh-cbs-add-card onClick={() => { const fl = s.files.find(g => g.samples.some(y => y.key === c.sampleKey)), n = c.logRatio != null && c.probes != null ? cgh.addCbsCall({ chrom: c.chrom, start: c.start, end: c.end, kind: c.kind, mean: c.logRatio, n: c.probes, noEst: c.noEst }, c.sampleKey) : null; if (n && fl) { cgh.setShown(n.id); show(n, cgh.get().files.find(g => g === fl || g.samples.some(y => y.key === c.sampleKey)) ?? fl); } }}
                className="px-1.5 rounded border border-accent-300 bg-white text-accent-800 text-[11px] font-semibold hover:bg-accent-50" title="Add this event to the patient's calls, marked from CBS: listed in the calls table, annotated, classified and exported like the file's calls">+ add to the calls</button>}
              {c.fromCbs && <span className="px-1 rounded border border-accent-200 bg-accent-50 text-accent-800 text-[11px] font-medium" title="Added by the reader from the page's segmentation (CBS): not in the file's calls; listed, classified and exported as a call, marked from CBS" data-cgh-from-cbs>from CBS</span>}
              {c.fromCbs && <button type="button" data-cgh-cbs-remove onClick={() => { cgh.removeCbsCall(c); setDrawn(null); setGenome(true); }} className="px-1.5 rounded border border-slate-200 bg-white text-slate-600 text-[11px] hover:border-slate-300" title="Take this call off the calls (its class and note are dropped); the event stays listed with the segmentation's own">remove from the calls</button>}
              <span className="text-slate-600 tabular-nums">· {c.sizeKb >= 1000 ? `${(c.sizeKb / 1000).toFixed(2)} Mb` : `${c.sizeKb.toFixed(1)} kb`}{c.probes != null ? ` · ${c.probes} ${U.many}` : ''}{c.logRatio != null ? ` · log R ${c.logRatio.toFixed(2)}` : ''}{c.z != null ? ` · z ${c.z > 0 ? '+' : ''}${c.z.toFixed(1)}` : ''}</span>
              {mm && <Warn title={MISMATCH_TIP} data-cgh-mismatch>{mm === 'top' ? 'Female reference? Copies x1?' : 'Female reference? No copy estimate'}</Warn>}
              {est ? <span className="font-semibold text-slate-700" title={estTip(est, c.logRatio!)} data-cgh-est>· copies {est.text}</span>
                : !mm && estNa ? <span className="font-semibold text-slate-500" title={`No copy number estimated from the log ratio: ${estNa}`} data-cgh-est-na>· copies N/A</span>
                : !mm && c.copies != null ? <span className="font-semibold text-slate-700" title="The copy number the file gives" data-cgh-copies>· copies {copyText(c)}</span> : null}
              {!binsN && probes?.dlrs != null && dlrsWord(probes.dlrs) === 'poor' && <Warn title={DLRS_TIP} data-cgh-dlrs-poor>DLRS {dlrsNum(probes.dlrs)} poor</Warn>}
              <Info label="This call" section="drawing">
                {c.pval != null && <div>p-value (the report's): <b>{c.pval.toExponential(1)}</b></div>}
                <div>Drawn as a {c.kind === 'loss' ? 'deletion' : `tandem duplication (${scan ? 'the read depth' : 'array-CGH'} gives the copy number, not where the extra copy lies)`}{one ? ', with one copy (male, chrX / chrY outside the PARs)' : c.copies === 0 ? ', homozygous (x0)' : ''}.</div>
                {est && <div>Copies estimated from the log ratio: {estTip(est, c.logRatio!)}</div>}
                {!est && !mm && estNa && <div>No copy number estimated from the log ratio: {estNa}.</div>}
                {!iscn && <div>{noIscn}</div>}
                {wx && c.z != null && <div>Ratio (log2) and z-score as WisecondorX gives them for this call; not recomputed.</div>}
                {binsN && probes && <div data-cgh-bin-noise title={BIN_NOISE_TIP}>Bin noise of the patient: <b>{cgh.binStats(c.sampleKey)?.noise?.toFixed(3) ?? 'N/A'}</b> (MAD of the differences between neighbouring bins × 1.4826 / √2).</div>}
                {!binsN && probes && <div data-cgh-dlrs title={DLRS_TIP}>DLRS of the patient: <b>{dlrsNum(probes.dlrs)}</b>{probes.dlrs != null ? ` (${dlrsWord(probes.dlrs)})` : ''}, the array's noise.</div>}
              </Info>
            </div>
            {/* a probe call made of several segments: listed (bounds, probes, mean), for the detail only */}
            {subs.length > 1 && <div className="px-5 pt-1 text-[11px] text-slate-600" data-cgh-subsegs title={`The segments the segmentation cut inside this ${scan ? '' : 'probe '}call, before adjacent segments of one direction were merged into it: a different amplitude inside the call shows here. For information only: not calls, not exported, no change to the call, its mean or its ISCN.`}>
              <span className="font-semibold text-slate-800">{subs.length} segments merged</span>
              {subs.map(g => <span key={g.i0} className="ml-2 whitespace-nowrap"><span className="font-mono text-[11px]">{g.start.toLocaleString('en-US')}-{g.end.toLocaleString('en-US')}</span> · {g.n} {g.n === 1 ? U.one : U.many} · mean <b className="text-slate-800">{g.mean.toFixed(2)}</b>;</span>)}
            </div>}
            <CghCallView key={`${drawn.build}|${c.id}`} c={c} plots={!!probes} chromLen={chromLength(drawn.build, c.chrom) ?? 0} segs={cgh.probeCallsOf(c.sampleKey)?.segs.get(c.chrom)} browser={browserProps!}
              others={s.cmp.on ? (l => [...l.filter(e => e.x.key === c.sampleKey && !cgh.hasProbes(c.sampleKey)), ...l.filter(e => e.x.key !== c.sampleKey)]
                .map(e => ({ e, color: cmpColor(l, e.x.key), calls: e.x.cnvs.filter(x => x.chrom === c.chrom && passes(s, x)), probes: cgh.hasProbes(e.x.key) })))(compared(s)) : undefined} />
          </div>
        )}
        <CghMethods probes={s.files.some(f => f.samples.some(x => cgh.hasProbes(x.key)))} />
      </div>
      <CghProbeDialog />
      <CghGuide />
      {s.leaving && <LeaveDialog />}
    </div>
  );
}

/** "Leave CNVs?": Cancel focused (Esc = Cancel, Enter = the focused button); the patients stay in the store */
function LeaveDialog() {
  const s = useCgh();
  const backTo = s.back?.label === 'Sashimi viewer' ? 'the Sashimi viewer' : `the view ${s.back?.label}`;
  const cancelBtn = useRef<HTMLButtonElement>(null);
  const n = Object.keys(s.dirtyKeys).length;
  const cancel = () => cgh.setLeaving(false);
  useEffect(() => {
    cancelBtn.current?.focus();
    // capture: before the page's own Esc, wherever the focus is
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') { e.stopPropagation(); e.preventDefault(); cancel(); } };
    window.addEventListener('keydown', onKey, true);
    return () => window.removeEventListener('keydown', onKey, true);
  }, []);
  const btn = 'h-[30px] px-4 rounded-[6px] text-[12.5px] font-semibold focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400 focus-visible:ring-offset-1';
  return (
    <div className="fixed inset-0 z-[90] bg-slate-900/30 flex items-center justify-center p-4" onClick={e => { if (e.target === e.currentTarget) cancel(); }} data-cgh-leave>
      <div role="alertdialog" aria-modal="true" aria-labelledby="cgh-leave-title" aria-describedby="cgh-leave-note" className="w-full max-w-[420px] bg-white rounded-xl shadow-xl border border-slate-200 px-5 py-4">
        <div id="cgh-leave-title" className="text-[14px] font-bold text-slate-900">Leave CNVs and go back to {s.back ? `${backTo}` : 'the viewer'}?</div>
        <div id="cgh-leave-note" className="mt-1.5 text-[12px] text-slate-600 leading-5">
          The loaded patients, their classes and notes stay in this tab (the CNVs app of the Apps menu, or the scan's shortcut in the views bar, brings them back) until the tab is closed or reloaded; export first to keep them in a file.
          {n > 0 && <div className="mt-1 font-semibold text-amber-700" data-cgh-leave-dirty>{n} patient{n > 1 ? 's' : ''} with unexported changes.</div>}
        </div>
        <div className="mt-4 flex justify-end gap-2">
          <button ref={cancelBtn} onClick={cancel} className={`${btn} border border-slate-300 bg-white text-slate-700 hover:bg-slate-50`} data-cgh-leave-cancel>Cancel</button>
          <button onClick={() => cgh.leave()} className={`${btn} bg-accent-600 text-white hover:bg-accent-700`} data-cgh-leave-ok>Leave</button>
        </div>
      </div>
    </div>
  );
}

/** the empty page's button */
function AddInline() {
  return (
    <label className="inline-flex items-center gap-1.5 h-[34px] px-4 rounded-[6px] bg-accent-600 text-white text-[12.5px] font-semibold hover:bg-accent-700 cursor-pointer">
      Add samples ({CGH_FORMATS})
      <input data-cgh-input type="file" multiple accept={CGH_ACCEPT} className="hidden"
        onChange={e => { const fs = e.target.files; if (fs?.length) void cgh.add(fs); e.target.value = ''; }} />
    </label>
  );
}
