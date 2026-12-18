/**
 * The CNVs page's frame: the button that adds samples, the questions asked once files are read (columns, minimum
 * number of probes), and the table of each patient's calls with their annotations. A call clicked is drawn by the page
 * in the SV browser's own browser, as a deletion or a duplication.
 */
import { useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import { labHits, parseLabBenign, LAB_COVER, type LabHit } from './cnvLabBenign';
import { topoLabel, topoWords, rearrangementHints } from './cnvTopo';
import { seriesOf, seriesSize, seriesGone, duplicateNames, SERIES_OVERLAP, type SeriesInfo } from './cnvSeries';
import { mosaicOf, MOSAIC_TAG_BELOW, estCopies, estTip, estWhyNot, NO_ESTIMATE } from './cnvMosaic';
import { DLRS_TIP, dlrsWord, dlrsNum } from './cnvProbes';
import { signalWord } from './cnvMapping';
import { arrayInfo, designOfMeta, CHIP_STYLE, type ArrayInfo } from './cghArray';
import { CghMapDialog } from './CnvMapDialog';
import { decodeText } from './cnvFormats';
import { Icon, Stepper, Segmented, Pill, Popover, CategoryBar, Category } from './controls';
import { CGH_EXAMPLES, WGS_EXAMPLE, loadExamples } from './cnvExamples';
import { PILL_TONES } from '../../standalone/FileGroups';
import { cgh, useCgh, SORT_DESC_FIRST, type CnvSortKey, displayed, entriesOf, compared, trioOf, CGH_TECHS, type CghTech, type CghEntry, probeOptsOf, passes, classOf, noteOf, isAnalysed, analysedBy, activeGroups, groupsOf, refMismatch, largestFirst, CGH_ACCEPT, CGH_FILES_TEXT, CGH_MIN_PROBES_DEFAULT, CGH_MAX_ANNOTATED, SERIES_OPS, type SeriesOp, type CghState } from './cnvStore';
import { CompareBar, cmpInk, VERDICT } from './CnvCompare';
import { fmtBp as fmt, sizeText, CGH_CLASSES, classColor, cnvHubUrl, copyText, exportCghFile, type CghCnv, type CghFile, type CghSample, type CghSex } from './cnvIntervals';
import { annotate, retry, viewOf, CGH_SOURCES, type CghSource, bandOfCall, PANEL_SOURCE, PANELAPP_MAX_GENES, DGV_COVER, type DgvRelation } from './cnvAnnotate';
import { LEVEL_RANK, LEVEL_STYLE, type CnvGene, type GeneView, type Level, type RegionHit } from './cnvScore';
import { type SvGeneLoaders } from './SvGenomeBrowser';
import { MOI } from './SvGeneSummary';
import { CghRecurrentDetail } from './CnvClinGenTrack';
import { ProbeCallsBar, ProbeSettings, segProblem, segShort, NO_CNV } from './CnvProbeCalls';
import { Info, Warn } from './CnvInfo';
import { DgvIcon, DGV_REL } from './CnvMethods';
import { coverageText } from './cnvSegment';
import { cghScanExtras } from './cnvScanExtras';
import { binsText, exportProbeCalls, iscnTechOfKey, isProbeOnly, isScan, pageCalls, optsText, unitOfKey, unitWords, PROBE_WORDS, SCAN_WARNING, onlyTag, onlyWarning, type UnitWords } from './cnvProbeOnly';
import { CallIscnText, CopyButton, PatientIscn, iscnOfCall, iscnOfGroup, iscnTip } from './CnvIscnView';
import { MISMATCH_TIP, type CnvGroup } from './cnvGroups';
import { bandSpan, callIscn, iscnBandOf } from './cnvIscn';
import type { GenomeBuild } from '../../standalone/ensembl';
import type { MoiClass } from '../../standalone/panelapp';
import { WcxChip, WcxLines, BIN_NOISE_TIP, buildFitText, binsLine } from './CnvWcxLines';
import { binSizeText, exportWcx, WCX, MASK_WORDS } from './cnvWisecondor';

/** The exported file's name, led by the sample names it does not already carry. */
const saveName = (fl: CghFile) => [...fl.samples.map(x => x.name.replace(/[\\/:*?"<>|]+/g, '_')).filter(n => n && !fl.saveAs.includes(n)), fl.saveAs].join('_');

/** the outline of a CNV group: its summary row on top, its calls inside */
const GRP_SIDE = '[&>td:first-child]:border-l-2 [&>td:first-child]:border-l-violet-500 [&>td:last-child]:border-r-2 [&>td:last-child]:border-r-violet-500';
const GRP_TOP = `${GRP_SIDE} [&>td]:border-t-2 [&>td]:border-t-violet-500`;
const GRP_BOTTOM = '[&>td]:border-b-2 [&>td]:border-b-violet-500';
// the tags' text a shade darker than the drawings' red and blue: AA contrast on their pale ground
const KIND = { loss: { color: '#b91c1c', bg: '#fee2e2', word: 'del' }, gain: { color: '#1d4ed8', bg: '#dbeafe', word: 'dup' } } as const;

/** the CNV screen's launcher (its Apps tile's icon): `need` greys it out and stills it (no BAM / CRAM), `panel` is the screen's own panel */
export type CnvScreenLaunch = { need?: string; title: string; run: () => void; panel: React.ReactNode };
export const SCAN_WHAT = 'Read-depth scan for deletions and duplications, added here as a patient.';
export const SCAN_NEEDS = 'Needs a BAM or CRAM with its index, loaded in the viewer (human build).';
export const CGH_FORMATS = '.txt, .csv, .xlsx, .bed, .bedgraph, .cnr, .vcf, .zip';
export function ScanLauncher({ scan, big, onRun }: { scan: CnvScreenLaunch; big?: boolean; onRun?: () => void }) {
  const on = !scan.need;
  return (
    <span className="inline-flex" data-app={on ? 'scan' : undefined}>
      <button type="button" onClick={() => { if (on) { onRun?.(); scan.run(); } }} aria-disabled={on ? undefined : true} title={scan.title} data-cgh-scan-launch
        className={`inline-flex items-center rounded-xl border border-transparent font-semibold focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400 ${big ? 'flex-col gap-1.5 px-5 pt-2.5 pb-2 text-[14px]' : 'gap-2 h-10 pl-1 pr-2.5 text-[12.5px]'} ${on ? 'text-slate-900 hover:bg-slate-50 hover:border-slate-200' : 'text-slate-500 cursor-default'}`}>
        <span aria-hidden="true" className={`grid place-items-center text-white shadow-sm ${big ? 'w-12 h-12 rounded-xl text-[23px]' : 'w-8 h-8 rounded-lg text-[16px]'} ${on ? '' : 'grayscale opacity-40'}`} style={{ background: 'linear-gradient(135deg, #f97316, #c2410c)' }}>
          <span className={on ? 'app-ink' : undefined}>≋</span></span>
        <span className="inline-flex items-center gap-1.5">CNV screen
          {scan.need && <span className="text-[11px] font-bold rounded px-1.5 py-px bg-amber-50 text-amber-700">{scan.need}</span>}</span>
      </button>
    </span>
  );
}

/** "Add samples ▾": the two ways in, as on the empty page: a CNV screen of a loaded BAM / CRAM, or files (picked, or dropped on the page) and the examples */
/** the Add samples menu: in the app bar, an icon right of the patients */
export function CghAddMenu({ scan }: { scan?: CnvScreenLaunch }) {
  const input = useRef<HTMLInputElement>(null);
  const note = 'text-[11px] leading-4 text-slate-600';
  return (
    <>
      <input ref={input} data-cgh-input type="file" multiple accept={CGH_ACCEPT} className="hidden"
        onChange={e => { const fs = e.target.files; if (fs?.length) void cgh.add(fs); e.target.value = ''; }} />
      <Popover width={Math.min(scan ? 620 : 300, (typeof window !== 'undefined' ? window.innerWidth : 1200) - 16)} label="Add samples" title="Add patients: a CNV screen of a loaded BAM / CRAM, or files of CNV calls (files can also be dropped on the page)"
        buttonClass="inline-flex items-center justify-center w-7 h-7 rounded-full border border-bar-line bg-bar-ctrl text-bar-text hover:border-accent-300"
        button={<span className="relative" data-cgh-add-btn><Icon name="upload" size={14} /><span className="sr-only">Add samples</span></span>}>
        {close => <div className={`grid gap-2 ${scan ? 'sm:grid-cols-2' : ''}`} data-cgh-add-menu>
          {scan && <section className="rounded-lg border border-slate-200 px-3 py-2.5 flex flex-col items-center text-center gap-1" data-cgh-add-scan>
            <ScanLauncher scan={scan} onRun={close} />
            <p className={note}>{SCAN_WHAT}</p>
            <p className="text-[11px] leading-4 text-slate-500">{SCAN_NEEDS}</p>
          </section>}
          <section className="rounded-lg border border-slate-200 px-3 py-2.5 flex flex-col items-center text-center gap-1" data-cgh-add-files>
            <div className="text-[12.5px] font-semibold text-slate-900 leading-10">CNV samples</div>
            <p className={note}><b className="font-semibold text-slate-800">Array-CGH</b>: CytoGenomics tables and probe files</p>
            <p className={note}><b className="font-semibold text-slate-800">Sequencing</b>: WisecondorX bins and aberrations, log2 bedGraph, CNVkit .cnr</p>
            <span className="mt-1.5 flex flex-wrap justify-center gap-1.5">
              <button type="button" onClick={() => { close(); input.current?.click(); }} data-cgh-add-files-btn title={`${CGH_FILES_TEXT[0].toUpperCase() + CGH_FILES_TEXT.slice(1)}.`}
                className="inline-flex items-center gap-1.5 h-[26px] px-2.5 rounded-lg bg-accent-600 text-white text-xs font-semibold hover:bg-accent-700 focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400 focus-visible:ring-offset-1">
                <Icon name="upload" size={13} />Add files…</button>
              <CghExamplesMenu compact onPick={close} />
            </span>
            <p className="text-[11px] text-slate-500">{CGH_FORMATS} · or drop on the page</p>
          </section>
        </div>}
      </Popover>
    </>
  );
}

/** "Examples ▾": invented patients (cnvExamples.ts) added through the import question, as the SV browser offers its examples */
export function CghExamplesMenu({ compact, onPick }: { compact?: boolean; onPick?: () => void }) {
  const [open, setOpen] = useState(false);
  const pick = (id: string) => { setOpen(false); onPick?.(); void loadExamples(id); };
  return (
    <Popover width={330} open={open} onOpenChange={setOpen} label="Examples" title="Invented patients (GRCh37) to try the page: added beside any patient loaded, × on a tab takes one off"
      buttonClass={`inline-flex items-center gap-1.5 rounded-[6px] border font-medium whitespace-nowrap bg-white border-slate-200 text-slate-700 hover:border-accent-300 hover:bg-accent-50 ${compact ? 'h-[26px] px-2 text-xs rounded-lg' : 'h-[34px] px-3 text-[12.5px]'}`}
      button={<>Examples ▾</>}>
      <div className="text-xs p-1" data-cgh-examples>
        <div className="text-[11px] text-slate-500 mb-1">Invented patients, GRCh37 (no real data)</div>
        {CGH_EXAMPLES.map(x => <button key={x.id} data-cgh-example={x.id} onClick={() => pick(x.id)} className="block w-full text-left px-1.5 py-1 rounded hover:bg-slate-50">
          <span className="text-accent-700 font-medium">{x.name}</span> <span className="text-slate-700">{x.label}</span>
          <span className="block text-[11px] text-slate-500">{x.hint}</span></button>)}
        {/* the arrays together, right under them; the sequencing example stays apart */}
        <button data-cgh-example="all" onClick={() => pick('all')} className="block w-full text-left px-1.5 py-1 rounded hover:bg-slate-50 text-accent-700 font-semibold">All {CGH_EXAMPLES.length} arrays</button>
        <button data-cgh-example={WGS_EXAMPLE.id} onClick={() => pick(WGS_EXAMPLE.id)} className="block w-full text-left px-1.5 py-1 rounded hover:bg-slate-50 border-t border-slate-100 mt-0.5">
          <span className="text-accent-700 font-medium">{WGS_EXAMPLE.name}</span> <span className="text-slate-700">{WGS_EXAMPLE.label}</span>
          <span className="block text-[11px] text-slate-500">{WGS_EXAMPLE.hint}</span></button>
      </div>
    </Popover>
  );
}

/** The question asked once the files are read: the minimum number of probes, with what it keeps of each sample. */
export function CghProbeDialog() {
  const s = useCgh();
  if (s.toMap.length) return <CghMapDialog key={s.toMap[0].name} item={s.toMap[0]} />;
  return s.pending ? <ProbeQuestion p={s.pending} init={s.filter.minProbes} initKb={s.filter.minKb} loaded={s.files} /> : null;
}
/** the patient's sex: changes the priority of X-linked recessive genes and the copies drawn for chrX / chrY */
const SEX_MARK: Record<CghSex, string> = { male: '♂', female: '♀' };
function SexSelect({ value, onChange, title }: { value: CghSex | null; onChange: (v: CghSex | null) => void; title?: string }) {
  return <select value={value ?? ''} onChange={e => onChange((e.target.value || null) as CghSex | null)} aria-label="Sex of the patient"
    title={title ?? "The patient's sex: a male's chrX loss is hemizygous (a green X-linked recessive gene is then HIGH), and his chrX / chrY are drawn with one copy"}
    className={`h-[24px] px-1 rounded border border-slate-200 bg-white text-[11.5px] outline-none cursor-pointer ${value ? 'text-slate-800 font-medium' : 'text-slate-500'}`}>
    <option value="">sex not given</option><option value="male">♂ male</option><option value="female">♀ female</option>
  </select>;
}
/** a size in kb as the user reads it: 500 bp, 250 kb, 1.5 Mb (3 significant digits at most) */
const sig3 = (x: number) => Number(x.toPrecision(3));
const sizeWord = (v: number) => (v <= 0 ? 'any' : v >= 1000 ? `${sig3(v / 1000)} Mb` : v < 1 ? `${sig3(v * 1000)} bp` : `${sig3(v)} kb`);
/** the slider's span, kb, on a log scale; position 0 is "any" (no minimum) */
const SLIDE_LO = 10, SLIDE_HI = 5000, SLIDE_STEPS = 300;
const SIZE_UNITS = { bp: 0.001, kb: 1, Mb: 1000 } as const;
type SizeUnit = keyof typeof SIZE_UNITS;
const kbToPos = (kb: number) => (kb <= 0 ? 0 : 1 + Math.round(Math.min(1, Math.max(0, Math.log(kb / SLIDE_LO) / Math.log(SLIDE_HI / SLIDE_LO))) * (SLIDE_STEPS - 1)));
// rounded to 2 significant digits so that the slider lands on readable values (250 kb, 1.2 Mb)
const posToKb = (p: number) => (p <= 0 ? 0 : Number((SLIDE_LO * (SLIDE_HI / SLIDE_LO) ** ((p - 1) / (SLIDE_STEPS - 1))).toPrecision(2)));
const unitOf = (kb: number): SizeUnit => (kb >= 1000 ? 'Mb' : kb > 0 && kb < 1 ? 'bp' : 'kb');
/**
 * The minimum size: a log slider (any, 10 kb to 5 Mb) and the value typed with its unit, kept in sync; a typed value may
 * lie outside the slider's span (500 bp, 8 Mb). The value is committed on release, or `delay` ms after the last move,
 * so that the calls are not re-annotated at every pixel.
 */
function SizeSlider({ value, onChange, delay = 300, className = '' }: { value: number; onChange: (kb: number) => void; delay?: number; className?: string }) {
  const [kb, setKb] = useState(value);
  const [unit, setUnit] = useState<SizeUnit>(unitOf(value));
  const [text, setText] = useState(value > 0 ? String(sig3(value / SIZE_UNITS[unitOf(value)])) : '');
  const timer = useRef<number | undefined>(undefined);
  const sent = useRef(value);
  const show = (v: number) => { const u = unitOf(v); setUnit(u); setText(v > 0 ? String(sig3(v / SIZE_UNITS[u])) : ''); };
  // a value changed elsewhere (the other control, a stored filter)
  useEffect(() => { if (value !== sent.current) { sent.current = value; setKb(value); show(value); } }, [value]);
  useEffect(() => () => window.clearTimeout(timer.current), []);
  const commit = (v: number) => { window.clearTimeout(timer.current); if (v !== sent.current) { sent.current = v; onChange(v); } };
  const later = (v: number) => { setKb(v); window.clearTimeout(timer.current); if (delay <= 0) commit(v); else timer.current = window.setTimeout(() => commit(v), delay); };
  const typed = (t: string, u: SizeUnit) => { setText(t); setUnit(u); const n = Number(t.replace(',', '.')); if (t.trim() === '') later(0); else if (Number.isFinite(n) && n >= 0) later(n * SIZE_UNITS[u]); };
  return (
    <span className={`inline-flex items-center gap-1 h-[26px] pl-2 pr-1 rounded-lg border border-slate-200 bg-white text-xs text-slate-500 ${className}`}
      title={'Smaller calls are not analysed: neither listed nor annotated.\nSlider: any (left end), then 10 kb to 5 Mb on a log scale; a value outside can be typed (500 bp, 8 Mb).'}>
      size
      <input type="range" min={0} max={SLIDE_STEPS} step={1} value={kbToPos(kb)} aria-label="Minimum size (slider)" aria-valuetext={sizeWord(kb)}
        onChange={e => { const v = posToKb(Number(e.target.value)); show(v); later(v); }}
        onPointerUp={() => commit(kb)} onKeyUp={() => commit(kb)} onBlur={() => commit(kb)}
        className="w-[110px] h-[14px] accent-accent-600 cursor-pointer" />
      <span className="w-[62px] text-right font-medium text-slate-800 tabular-nums whitespace-nowrap">{kb > 0 ? `≥ ${sizeWord(kb)}` : 'any'}</span>
      <input type="text" inputMode="decimal" value={text} placeholder="–" aria-label="Minimum size" onKeyDown={e => { e.stopPropagation(); if (e.key === 'Enter') commit(kb); }}
        onChange={e => typed(e.target.value, unit)} onBlur={() => commit(kb)}
        className="w-[42px] h-6 px-1 rounded border border-slate-200 bg-white font-medium text-slate-800 outline-none focus:border-accent-300 tabular-nums" />
      <select value={unit} onChange={e => typed(text, e.target.value as SizeUnit)} aria-label="Unit of the minimum size" className="bg-transparent font-medium text-slate-800 outline-none cursor-pointer">
        {(Object.keys(SIZE_UNITS) as SizeUnit[]).map(u => <option key={u} value={u}>{u}</option>)}
      </select>
    </span>
  );
}
const EXPORT_GAP_MS = 600;
const EXPORT_TITLE = 'Each file of the tab written back as it came, with the classes given here in its Classification column and the notes in a Comment column (added when the file has none; a BED gets them and the ISCN as three last columns, a VCF in INFO CGH_CLASS / CGH_NOTE / CGH_ISCN; an ISCN column, named ISCN (Sashimi viewer), is added when the file has none; an .xlsx is written as tab-separated text, .classified.txt).\nClasses and notes are kept in this tab only: export them to keep them.\nA probes-only patient (a CGH_Log_Ratio.txt without its table) is written as a new tab-separated file, <name>.probe-calls.txt (source, build, detection settings, date; one row per probe call with its band, copies, ISCN, class and note).\nSeveral files: one download each, and the browser may ask to allow several downloads.';
/** the import question's mark: a two-colour array slide (array-CGH / SNP array), or log-ratio bins around 0 with a loss and a gain (sequencing) */
function SampleIcon({ seq }: { seq: boolean }) {
  const dots = [['#16a34a', '#facc15', '#dc2626', '#16a34a'], ['#dc2626', '#16a34a', '#facc15', '#facc15'], ['#facc15', '#dc2626', '#16a34a', '#dc2626']];
  return <svg width="40" height="32" viewBox="0 0 40 32" aria-hidden="true" className="shrink-0 mt-0.5" data-cgh-question-icon={seq ? 'seq' : 'array'}>
    <rect x="1.5" y="3.5" width="37" height="25" rx="3" fill="#f8fafc" stroke="#94a3b8" strokeWidth="1.2" />
    {seq ? <>
      <line x1="4.5" y1="16" x2="35.5" y2="16" stroke="#cbd5e1" strokeWidth="1" />
      {[[6, 15.2], [9, 16.8], [12, 15.6], [15, 16.4]].map(([x, y]) => <circle key={x} cx={x} cy={y} r="1.5" fill="#475569" />)}
      <line x1="17.5" y1="22" x2="25.5" y2="22" stroke="#dc2626" strokeWidth="2" strokeLinecap="round" />
      {[[18.5, 21.2], [21.5, 22.8], [24.5, 21.6]].map(([x, y]) => <circle key={x} cx={x} cy={y} r="1.5" fill="#fca5a5" />)}
      <circle cx="28" cy="15.6" r="1.5" fill="#475569" />
      <line x1="30" y1="10" x2="35.5" y2="10" stroke="#2563eb" strokeWidth="2" strokeLinecap="round" />
      {[[31, 10.8], [34, 9.2]].map(([x, y]) => <circle key={x} cx={x} cy={y} r="1.5" fill="#93c5fd" />)}
    </> : <>
      <rect x="4.5" y="6.5" width="5" height="19" rx="1" fill="#e2e8f0" />
      {dots.flatMap((row, r) => row.map((c, j) => <circle key={`${r}${j}`} cx={15.5 + j * 6} cy={10 + r * 6} r="2.1" fill={c} />))}
    </>}
  </svg>;
}
function ProbeQuestion({ p, init, initKb, loaded }: { p: NonNullable<CghState['pending']>; init: number; initKb: number; loaded: CghFile[] }) {
  const [n, setN] = useState<number>(init);
  const [kb, setKb] = useState<number>(initKb);
  // every call of the tab (loaded and added): past the cap, the largest are annotated now and the others on demand
  const every = [...loaded, ...p.files].flatMap(f => f.samples.flatMap(x => x.cnvs));
  const kept = every.filter(c => isAnalysed(c, n, kb)).length;
  const over = kept > CGH_MAX_ANNOTATED;
  const [sexes, setSexes] = useState<Record<string, CghSex | null>>(() => Object.fromEntries(p.files.flatMap(f => f.samples.map(x => [x.key, x.sex]))));
  const samples = p.files.flatMap(f => f.samples.map(x => ({ x, f })));
  const noCount = p.files.some(f => f.format === 'bed' || f.format === 'vcf' || f.warnings.some(w => /no #Probes/.test(w)));
  // no file of the question gives a probe count (BED, VCF): no minimum to ask
  const counted = samples.some(({ x, f }) => pageCalls(f) || x.cnvs.some(c => c.probes != null));
  // probes-only patients: their calls computed now, again when the detection settings change
  const s = useCgh(), probeOnly = samples.filter(({ f }) => pageCalls(f)).map(({ x }) => x.key);
  useEffect(() => { cgh.runProbeCalls(probeOnly); }, [s.probeOpts, probeOnly.join()]); // eslint-disable-line react-hooks/exhaustive-deps
  // WisecondorX patients: bins, their noise (no DLRS), and a build to choose (their files state none)
  const QU = unitWords(p.files), anyWcx = p.files.some(f => f.wcx), allWcx = anyWcx && p.files.every(f => f.wcx), needBuild = p.files.some(f => (f.wcx || f.seq) && !f.build), anyBins = p.files.some(f => f.wcx || f.seq), allBins = anyBins && p.files.every(f => f.wcx || f.seq);
  // the files whose build is chosen here: one choice for all of them when there are several
  const pickable = p.files.filter(f => !(f.build && !f.buildPicked));
  // the one line under the title: what blocks, else what will be analysed
  const noBuild = samples.filter(e => (e.f.wcx || e.f.seq) && !e.f.build).length, detecting = samples.some(e => pageCalls(e.f) && !cgh.probeCallsOf(e.x.key) && !cgh.probeErrorOf(e.x.key));
  const ours = samples.flatMap(e => e.x.cnvs), oursKept = ours.filter(c => isAnalysed(c, n, kb)).length;
  return (
    <div className="fixed inset-0 z-[80] bg-black/40 flex items-start justify-center p-6" role="dialog" aria-modal="true" aria-label="Minimum number of probes"
      onKeyDown={e => { if (e.key === 'Escape') { e.stopPropagation(); cgh.cancel(); } if (e.key === 'Enter' && samples.length && !/^(SELECT|BUTTON|A)$/.test((e.target as HTMLElement).tagName)) cgh.accept(n, sexes, kb); }}>
      <div data-cgh-question className="bg-white rounded-xl shadow-2xl border border-slate-200 w-full max-w-[760px] text-slate-900 text-xs mt-16 outline-none flex flex-col max-h-[calc(100vh-112px)]" tabIndex={-1} ref={el => { if (el && !el.contains(document.activeElement)) el.focus(); }}>
        <div className="px-4 pt-3 pb-2 border-b border-slate-200 flex items-start gap-3">
          <div className="min-w-0 flex-1">
          <div className="font-bold text-sm">{allWcx ? `Shallow WGS samples (${WCX} files)` : samples.length && samples.every(e => e.f.wcx || e.f.seq) ? 'Sequencing samples' : !samples.length && p.notes.some(n => n.includes(WCX)) ? `${WCX} files` : samples.some(e => e.f.wcx || e.f.seq) ? 'Samples (arrays and sequencing)' : 'Array-CGH samples'}</div>
          <div className={`text-[12px] mt-0.5 ${noBuild ? 'text-amber-800 font-semibold' : 'text-slate-600'}`} data-cgh-question-status>{!samples.length ? 'No new sample: see below.'
            : noBuild ? `Choose the genome build of ${noBuild > 1 ? `${noBuild} samples` : 'the sequencing sample'}: ${p.files.some(f => f.wcx && !f.build) ? 'WisecondorX files state' : noBuild > 1 ? 'their files state' : 'its file states'} none.`
            : <>{samples.length} sample{samples.length > 1 ? 's' : ''} · {detecting ? 'calls being detected…' : <><b className="tabular-nums">{oursKept.toLocaleString('en-US')}</b> of {ours.length.toLocaleString('en-US')} call{ours.length === 1 ? '' : 's'} will be analysed</>}
              {over && <span title={`${every.length.toLocaleString('en-US')} calls in this tab's patients and these; ${kept.toLocaleString('en-US')} pass the minimums: the ${CGH_MAX_ANNOTATED} largest are annotated now (genes, PanelApp, ClinGen, gnomAD, DGV Gold), the others on demand.`} data-cgh-count> · the {CGH_MAX_ANNOTATED} largest annotated now, the others on demand</span>}</>}</div>
          </div>
          {(() => { const sq = (e: { f: CghFile }) => !!(e.f.wcx || e.f.seq || isScan(e.f)), anySeq = samples.some(sq), anyArr = !samples.length || samples.some(e => !sq(e));
            // both kinds added at once: both marks
            return <span className="inline-flex gap-1.5 shrink-0">{anyArr && <SampleIcon seq={false} />}{anySeq && <SampleIcon seq />}</span>; })()}
        </div>
        {/* the notes may be long (five examples, a zip): the body scrolls, the buttons stay in view */}
        <div className="px-4 py-3 space-y-3 overflow-y-auto min-h-0" data-cgh-question-body>
          {p.errors.map(e => <Warn key={e} wide wrap level="block">{e}</Warn>)}
          {samples.length > 0 && <table className="w-full text-[11.5px]">
            <thead><tr className="text-left text-slate-500 border-b border-slate-200 [&>th]:pr-2 [&>th:last-child]:pr-0"><th className="py-1 font-medium">Sample</th><th className="font-medium">File</th><th className="font-medium">Build{pickable.length > 1 && <select value="" onChange={e => { const b = e.target.value as GenomeBuild; if (b) pickable.forEach(f => cgh.setPendingBuild(f.id, b)); }} aria-label="Genome build of every file" title="One build for every file below whose build is chosen here" data-cgh-build-all
                className="ml-1.5 h-6 rounded border border-slate-300 bg-white text-[11px] font-normal text-slate-700 outline-none cursor-pointer"><option value="">all…</option><option value="GRCh37">GRCh37</option><option value="GRCh38">GRCh38</option></select>}</th><th className="font-medium">Sex</th><th className="font-medium" title={allBins ? 'Sequencing: the bin size (read from the WisecondorX bins file; for a bedGraph / .cnr, the median width of its bins)' : 'The array format deduced from the probe file (its probes), and the design ids the files give'}>{allBins ? 'Source' : 'Array'}</th><th className="font-medium text-right" title={allBins ? BIN_NOISE_TIP : DLRS_TIP}>{allBins ? 'Bin noise' : anyBins ? 'DLRS / bin noise' : 'DLRS'}</th><th className="font-medium text-right">Calls</th><th className="font-medium text-right">Analysed</th></tr></thead>
            <tbody>{samples.map(({ x, f }) => {
              const kept = x.cnvs.filter(c => isAnalysed(c, n, kb)).length;
              const has = cgh.hasProbes(x.key), pr = has ? cgh.probes(x.key) : null, d = pr?.dlrs, bad = pr?.badCoords ?? 0, ai = f.wcx || f.seq ? null : arrayOfSample(x, f);
              return <tr key={x.key} className="border-b border-slate-100 align-middle [&>td]:py-1 [&>td]:pr-2 [&>td:last-child]:pr-0">
                <td className="font-semibold [overflow-wrap:anywhere] min-w-[110px]">{x.name}
                  {(pr?.signal || bad > 0) && <span className="mt-0.5 flex flex-wrap gap-1 font-normal">
                    {pr?.signal && <Warn data-cgh-signal title={`Values given as ${signalWord(pr.signal)}, converted to log2 at reading`}>{signalWord(pr.signal)} → log2</Warn>}
                    {bad > 0 && <Warn data-cgh-bad-coords title="Rows whose start or end is empty, not a whole number, negative, after its end, or beyond the chromosome's end for the file's build: left out, never repaired">{bad.toLocaleString('en-US')} row{bad > 1 ? 's' : ''} ignored</Warn>}</span>}</td>
                <td className="text-slate-500 truncate max-w-[130px]" title={f.name}>{f.name}</td>
                <td className={f.build && !f.buildPicked ? '' : 'text-amber-700'} title={f.seq && !f.build ? 'The file states no genome build (no hg19 / hg38 in its track line): choose it. Nothing is assumed, nothing is lifted over.' : f.wcx ? (f.build && !f.buildPicked ? `the exported table says ${f.build}` : 'WisecondorX files do not state the genome build: choose the build of the reference set the sample was run against. Nothing is assumed, nothing is lifted over.') : f.buildText ? `the file says Genome ${f.buildText}` : f.buildFrom === 'probes' ? `The table states no build: ${f.build} is taken from its probe file, which states it. Change it here if it is wrong (nothing is lifted over; probes of another build are not attached: they are kept as a separate probes-only patient).` : 'The file states no build: GRCh37 is assumed, not known. Choose the build here if you know it (nothing is lifted over; a probe file of another build is not attached: it is kept as a separate probes-only patient).'}>
                  {f.build && !f.buildPicked ? f.build : <select value={f.build ?? ''} onChange={e => cgh.setPendingBuild(f.id, (e.target.value || null) as GenomeBuild | null)} aria-label={`Genome build of ${f.name}`} data-cgh-build-select
                    className="h-6 w-[116px] rounded border border-amber-300 bg-amber-50 text-[11px] text-amber-900 outline-none cursor-pointer"><option value="">{f.wcx || f.seq ? 'choose the build…' : f.samples.some(x => cgh.probeBuildOf(x.key)) ? 'as the probe file' : 'GRCh37 assumed'}</option><option value="GRCh37">GRCh37</option><option value="GRCh38">GRCh38</option></select>}
                  {f.buildFrom === 'probes' && <div className="text-[11px] leading-tight text-amber-800 whitespace-nowrap" data-cgh-build-from>build taken from the probe file</div>}
                  {(() => { const fit = f.wcx || f.seq ? buildFitText(f, x.key) : null; return fit && <div className={`mt-0.5 max-w-[116px] text-[11px] leading-tight ${fit.bad ? 'text-amber-800 font-semibold' : 'text-slate-500'}`} title={fit.text} data-cgh-build-fit={fit.bad ? 'bad' : 'hint'}>{fit.bad ? 'beyond chromosome ends: other build?' : `bins fit ${fit.fits} only`}</div>; })()}</td>
                <td><SexSelect value={sexes[x.key] ?? null} onChange={v => setSexes(m => ({ ...m, [x.key]: v }))} title={x.sex ? `the file says ${x.sex}` : undefined} /></td>
                <td className="whitespace-nowrap" title={f.wcx ? undefined : f.seq ? 'Sequencing bins: no array' : ai ? `${ai.text}\n${ai.how}` : 'No probe file and no design id: nothing to deduce the format from'} data-cgh-array-line>{f.wcx ? <WcxChip f={f} /> : ai?.chip ? <ArrayChipTag info={ai} /> : <span className="text-slate-500">{ai ? 'design only' : '–'}</span>}</td>
                {f.wcx || f.seq ? <td className="text-right tabular-nums whitespace-nowrap" title={has ? `${pr ? `${binsLine(f, cgh.binStats(x.key))}\n` : ''}${BIN_NOISE_TIP}` : 'No bins file: no bin noise'} data-cgh-bin-noise>{!has ? <span className="text-slate-500">–</span> : pr ? <b>{cgh.binStats(x.key)?.noise?.toFixed(3) ?? 'N/A'}</b> : cgh.probesReading(x.key) ? <span className="text-slate-500">…</span> : <span className="text-amber-700" title="The bins file could not be read">unreadable</span>}</td> :
                isScan(f) ? <td className="text-right text-slate-500" title="A read-depth scan: no DLRS (a measure of array probes)">–</td> :
                <td className="text-right tabular-nums whitespace-nowrap" title={has ? `${DLRS_TIP}${d != null ? `\n${dlrsNum(d)}: ${dlrsWord(d)}` : ''}` : 'No probe file: no DLRS'} data-cgh-dlrs={has ? '' : undefined}>{!has ? <span className="text-slate-500">–</span> : pr ? <><b className={d != null && dlrsWord(d) === 'poor' ? 'text-amber-700' : ''}>{dlrsNum(d)}</b>{d != null && dlrsWord(d) === 'poor' ? ' poor' : ''}</> : cgh.probesReading(x.key) ? <span className="text-slate-500">…</span> : <span className="text-amber-700" title="The probe file could not be read">unreadable</span>}</td>}
                {pageCalls(f) && !cgh.probeCallsOf(x.key) && !cgh.probeErrorOf(x.key) ? <td colSpan={2} className="text-right text-slate-500">detecting…</td>
                  : pageCalls(f) && cgh.probeCallsOf(x.key)?.status !== 'completed' ? <td colSpan={2} className="text-right text-amber-800 font-semibold" title={segProblem(x.key) ?? undefined} data-cgh-seg-status="question">{cgh.probeErrorOf(x.key) ? 'failed' : cgh.probeCallsOf(x.key)?.status === 'partial' ? `partial: ${x.cnvs.length}` : 'not segmented'}</td>
                  : <><td className="text-right tabular-nums">{x.cnvs.length}</td><td className="text-right tabular-nums font-semibold">{kept}</td></>}
              </tr>;
            })}</tbody>
          </table>}
          {samples.length > 0 && <div className="flex flex-wrap items-center gap-x-2 gap-y-1.5" data-cgh-minimums>
            <span className="font-semibold">Analyse calls of</span>
            {counted && <><Stepper value={n} onChange={setN} min={1} max={500} label={`${QU.many} ≥`} title={`Calls with fewer ${QU.many} are not analysed`} ariaLabel={`Minimum number of ${QU.many}`} />
              {n !== CGH_MIN_PROBES_DEFAULT && <button className="text-accent-700 hover:underline" onClick={() => setN(CGH_MIN_PROBES_DEFAULT)}>back to {CGH_MIN_PROBES_DEFAULT}</button>}</>}
            <SizeSlider value={kb} onChange={setKb} delay={120} />
            <Info label="Minimums">{counted ? <div>Calls with fewer {QU.many}, or smaller, than this are not analysed: neither listed nor annotated (both can be changed in the list afterwards).</div> : <div>Calls smaller than this are not analysed: neither listed nor annotated (can be changed in the list afterwards). The file gives no probe count: no minimum of probes.</div>}<div>The sex changes the priority of X-linked genes and the copies read on chrX / chrY.</div><div>More in the page's Methods panel (Inputs).</div></Info>
          </div>}
          {probeOnly.length > 0 && <div className="flex flex-wrap items-center gap-x-2 gap-y-1" data-cgh-probeonly-question>
            {(() => { const fs = samples.filter(e => pageCalls(e.f)).map(e => e.f), U = unitWords(fs), ws = [...new Set(fs.map(onlyWarning))]; return <>
              <Warn title={`${ws.join('\n')}\nNo call table; the calls are detected from the ${U.many} by this page (CBS) with these settings, again when they or the sex change.`}>{U.Many}: calls detected by this page only</Warn>
              <ProbeSettings files={fs} />
              <Info label={`${U.Many} only`}><div>No call table: the calls are detected from the {U.many} by this page (CBS) with these settings, again when they or the sex change.</div>{ws.map(w => <div key={w}>{w}</div>)}</Info></>; })()}</div>}
          {(() => {
            const warns = [...(noCount && counted ? [{ k: 'nocount', t: 'A file gives no probe count (BED, VCF): its calls are all kept.' }] : []),
              ...p.files.flatMap(f => f.warnings.filter(w => !/^(BED|VCF): no probe/.test(w)).map(w => ({ k: f.id + w, t: `${f.name}: ${w}` }))),
              ...duplicateNames([...loaded.filter(f => !f.samples.some(x => p.replaces?.includes(x.key))), ...p.files]).map(e => ({ k: `dup${e}`, t: e, dup: true }))];
            return warns.length > 0 && <div className="space-y-1" data-cgh-question-warnings>{warns.map(w => <Warn key={w.k} wide title={w.t} {...('dup' in w ? { 'data-cgh-dup': '' } : {})}>{w.t}</Warn>)}</div>;
          })()}
          {p.files.some(f => f.spec) && <div className="text-[11px] text-slate-500 flex flex-wrap items-center gap-x-2" data-cgh-columns><span title="Read the table again with other columns">Columns:</span>
            {p.files.filter(f => f.spec).map(f => <button key={f.id + 'cols'} className="text-accent-700 hover:underline" onClick={() => cgh.remap(f)} title={f.remembered ? 'Columns as mapped before: change…' : 'Choose the columns…'}>{f.name.split(/[›/\\]/).pop()}{f.remembered ? ' (as mapped before)' : ''}</button>)}</div>}
          {p.notes.length > 0 && <details className="text-[11px] text-slate-500" data-cgh-question-notes open={!samples.length || undefined}>
            <summary className="cursor-pointer select-none text-accent-700">details ({p.notes.length})</summary>
            {p.notes.map(e => <div key={e} className="mt-0.5">{e}</div>)}</details>}
        </div>
        <div className="px-4 py-2.5 border-t border-slate-200 flex justify-end gap-2">
          <button onClick={() => cgh.cancel()} className="h-[30px] px-3 rounded-[6px] border border-slate-200 text-slate-700 hover:bg-slate-50">{samples.length ? 'Cancel' : 'OK'}</button>
          {samples.length > 0 && <button data-cgh-analyse autoFocus disabled={needBuild} title={needBuild ? 'Choose the genome build first (Build column)' : undefined} onClick={() => cgh.accept(n, sexes, kb)} className="h-[30px] px-4 rounded-[6px] bg-accent-600 text-white font-semibold hover:bg-accent-700 disabled:opacity-40 disabled:cursor-not-allowed">Analyse {samples.length} sample{samples.length > 1 ? 's' : ''}</button>}
        </div>
      </div>
    </div>
  );
}

/**
 * The frame of the CNV calls: one sample at a time (or all), filtered (probes, type, size, class, a gene or a
 * band), each call a row: clicked, it is drawn in the browser below; its class is chosen in the row; its CNV-Hub page
 * opens from it. ↑ ↓ go from one call to the next.
 */
/** a patient as the tabs and the pills' menus show it: its name and tags (`who`), its file's details (`tip`), its × (asks first when not exported); the calls listed of several */
function patientBits(s: CghState) {
  const callsOf = (es: CghEntry[]) => es.reduce((n, e) => n + e.x.cnvs.filter(c => passes(s, c)).length, 0);
  const drop = (x: CghSample) => { if (!s.dirtyKeys[x.key] || confirm(`${x.name}: the classes and notes given here are not exported yet and will be lost.`)) cgh.remove(x.key); };
  const tip = (x: CghSample, fl: CghFile) => `${fl.name}${fl.wcx || fl.seq ? (cgh.hasProbes(x.key) && cgh.probes(x.key) ? `\nBin noise: ${cgh.binStats(x.key)?.noise?.toFixed(3) ?? 'N/A'}` : '') : cgh.hasProbes(x.key) && cgh.probes(x.key) ? `\nDLRS: ${dlrsNum(cgh.probes(x.key)!.dlrs)}${cgh.probes(x.key)!.dlrs != null ? ` (${dlrsWord(cgh.probes(x.key)!.dlrs!)})` : ''}` : ''}${fl.meta.length ? `\n${fl.meta.map(([k, v]) => `${k}: ${v}`).join('\n')}` : ''}`;
  /** a patient's name, sex, chip, probes-only tag and calls listed / in all */
  const who = (x: CghSample, fl: CghFile) => { const n = x.cnvs.filter(c => passes(s, c)).length; return <>{x.name}{s.sex[x.key] ? <span className="ml-0.5 text-slate-500" title={s.sex[x.key]}>{SEX_MARK[s.sex[x.key]]}</span> : null}{isScan(fl) ? (fl.scan!.bin ? <span data-cgh-scan-bins title={`Read-depth scan of an alignment: bins of ${fl.scan!.bin.toLocaleString('en-US')} bp (not an array)`} className={`ml-1 px-1 rounded border text-[11px] font-bold align-[1px] whitespace-nowrap ${CHIP_STYLE.other}`}>{binsText(fl.scan!.bin)}</span> : null) : fl.wcx ? <WcxChip f={fl} /> : fl.seq ? null : <ArrayChipTag info={arrayOfSample(x, fl)} />}{isProbeOnly(fl) && (isScan(fl)
              ? <span className="ml-1 px-1 rounded bg-amber-100 text-amber-800 text-[11px] font-semibold align-[1px]" title={SCAN_WARNING} data-cgh-scan-tag>depth scan</span>
              : <span className="ml-1 px-1 rounded bg-amber-100 text-amber-800 text-[11px] font-semibold align-[1px]" title={onlyWarning(fl)} data-cgh-probeonly-tag>{onlyTag(fl)}</span>)} <span className="text-slate-500 font-normal tabular-nums">{n}/{x.cnvs.length}</span></>; };
  const rm = (x: CghSample) => <button type="button" className="w-6 h-6 grid place-items-center rounded text-slate-500 hover:text-red-600 hover:bg-red-50" title="Take this patient off the list" aria-label={`Remove ${x.name}`} onClick={() => drop(x)}><Icon name="x" size={12} /></button>;
  return { who, tip, rm, callsOf };
}

/** each technique's pill tone, as the viewer's file pills */
const TECH_TONE: Record<CghTech, keyof typeof PILL_TONES> = { all: 'accent', cgh: 'sky', wgs: 'violet', scan: 'emerald' };
/**
 * The pills of the CNVs page's bar, as the viewer's file pills: All and each technique loaded, with its count. A pill
 * shows its technique's patients; its menu picks patients, of any technique, to show together (a click picks, another
 * unpicks; none picked: the pill's own).
 */
export function CghTechPills() {
  const s = useCgh();
  const { tech } = displayed(s), all = entriesOf(s), { who, tip, rm, callsOf } = patientBits(s);
  const nAll = s.picked.length;
  return (
    <div className="flex items-center gap-1.5" data-cgh-techs>
      {CGH_TECHS.filter(([t]) => t === 'all' || entriesOf(s, t).length).map(([t, name]) => {
        const ps = entriesOf(s, t), on = tech === t, tone = PILL_TONES[TECH_TONE[t]], nPicked = ps.filter(e => s.picked.includes(e.x.key)).length;
        const many = `${ps.length} patient${ps.length > 1 ? 's' : ''}`;
        return <span key={t} data-cgh-tech={t} className={`inline-flex items-center h-7 rounded-full border text-[12.5px] whitespace-nowrap transition-colors ${tone.pill} ${on ? 'ring-2 ring-white/85 ring-offset-1 ring-offset-bar' : ''}`}>
          <button type="button" aria-pressed={on} onClick={() => cgh.pickTech(t)} className="inline-flex items-center gap-1.5 h-full pl-1 pr-0.5 rounded-l-full focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400"
            title={t === 'all' ? 'Every patient, the sample as a column (drops the patients picked)' : `The ${name} patients (drops the patients picked)`}>
            <span className={`px-1.5 rounded-full text-[11px] font-bold tracking-wide leading-5 ${tone.tag}`}>{name}</span>
            <span className="font-semibold tabular-nums">{t === 'all' ? many : ps.length}</span>
            {t === 'all' && <span className="opacity-70 tabular-nums">· {callsOf(ps)} calls</span>}
            {nPicked > 0 && <span className="inline-flex items-center gap-0.5 px-1.5 rounded-full bg-slate-800 text-white text-[11px] font-bold leading-5 tabular-nums" title={`${nPicked} picked`} data-cgh-tech-picked><Icon name="check" size={10} />{nPicked}</span>}
          </button>
          <Popover width={440} title={`Pick ${name === 'All' ? '' : `${name} `}patients to show`} label={`${name} patients`} buttonClass={`h-full pl-0.5 rounded-r-full focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400 ${t === 'all' ? 'pr-1' : 'pr-2'}`}
            button={<span className="text-[11px] opacity-60" aria-hidden="true">▾</span>}>
            {() => <div className="whitespace-normal" data-cgh-tech-list={t}>
              <div className="px-2 pt-1 pb-2 border-b border-slate-100 mb-1">
                <div className="flex items-center gap-2 text-[12.5px] font-semibold text-slate-900">{name} · {many}
                  {nAll > 0 && <button type="button" onClick={() => cgh.pickTech(s.tech)} data-cgh-pick-clear className="ml-auto text-[11.5px] font-medium text-accent-700 hover:underline" title="Unpick every patient: the chosen pill's patients again">clear {nAll} picked</button>}</div>
                <div className="text-[11px] text-slate-500 mt-0.5">Click to pick or unpick, across pills. None picked: all.</div>
              </div>
              <div className="max-h-[60vh] overflow-y-auto space-y-0.5">{ps.map(({ x, f: fl }) => {
                const p = s.picked.includes(x.key);
                return <div key={x.key} className={`flex items-center gap-1.5 px-2 py-1 rounded-lg text-[12.5px] ${p ? 'bg-accent-50 text-accent-900 font-semibold' : 'text-slate-800 hover:bg-slate-50'}`}>
                  <button type="button" aria-pressed={p} className="flex-1 min-w-0 flex items-center gap-2 text-left rounded focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400" title={tip(x, fl)} onClick={() => cgh.togglePick(x.key)} data-cgh-pick={x.key}>
                    <span aria-hidden="true" className={`shrink-0 w-3.5 h-3.5 rounded border grid place-items-center ${p ? 'bg-accent-600 border-accent-600 text-white' : 'bg-white border-slate-300'}`}>{p && <Icon name="check" size={10} />}</span>
                    <span className="min-w-0 truncate">{who(x, fl)}</span></button>
                  {rm(x)}
                </div>;
              })}</div>
            </div>}
          </Popover>
          {t === 'all' && <button type="button" className="h-full ml-1.5 pl-2 pr-2 border-l border-slate-400/50 rounded-r-full opacity-60 hover:opacity-100 hover:text-red-600 focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400" title="Take every patient off the list" aria-label="Close all patients" data-cgh-close-all
            onClick={() => { const dirty = all.filter(e => s.dirtyKeys[e.x.key]).map(e => e.x.name);
              if (confirm(`Close all ${all.length} patients?${dirty.length ? `\n${dirty.join(', ')}: the classes and notes given here are not exported yet and will be lost.` : ''}`)) for (const e of all) cgh.remove(e.x.key); }}><Icon name="x" size={12} /></button>}
        </span>;
      })}
    </div>
  );
}

const MASK_CHROMS = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), 'chrX', 'chrY'];
export function CghFrame({ onShow, dropping, loadersFor, scan }: { onShow: (c: CghCnv, f: CghFile) => void; dropping?: boolean; loadersFor?: (b: GenomeBuild) => Omit<SvGeneLoaders, 'fallback'>; scan?: CnvScreenLaunch }) {
  const s = useCgh();
  /** the Filters card pinned under the bar, as the viewer's categories (this page's session only) */
  const [pinnedF, setPinnedF] = useState<string[]>([]);
  /** a note opened from its row's ✎: its box takes the focus */
  const [noteFocus, setNoteFocus] = useState<string | null>(null);
  /** the detail under the call clicked folded (a second click on its row) */
  const [folded, setFolded] = useState(false);
  /** the CNV group whose note box is open */
  const [groupNote, setGroupNote] = useState<string | null>(null);
  // Esc back to the base view: the next call clicked opens with its detail
  useEffect(() => { setFolded(false); setNoteFocus(null); }, [s.viewReset]);
  // the analysed calls of every patient, the CGH_MAX_ANNOTATED largest: their genes (RefSeq), dosage, constraint, PanelApp, AChro-Puce
  const buildOf = useMemo(() => new Map(s.files.flatMap(fl => fl.samples.flatMap(x => x.cnvs.map(c => [c.id, fl.build ?? 'GRCh37'] as const)))), [s.files]);
  const auto = useMemo(() => new Set(largestFirst(s.files.flatMap(fl => fl.samples.flatMap(x => x.cnvs.filter(c => analysedBy(c, s.filter)))))
    .slice(0, CGH_MAX_ANNOTATED).map(c => c.id)), [s.files, s.filter.minProbes, s.filter.minKb]);
  useEffect(() => {
    if (!loadersFor) return;
    annotate(s.files.flatMap(fl => fl.samples.flatMap(x => x.cnvs.filter(c => auto.has(c.id)).map(c => ({ c, build: fl.build ?? 'GRCh37' })))), loadersFor);
  }, [auto, loadersFor]); // eslint-disable-line react-hooks/exhaustive-deps
  // WisecondorX patients, the mask on: the cytobands of their builds, read once per build (the mask's bands; not read: said on the patient's line)
  const wcxBuilds = [...new Set([...s.files, ...(s.pending?.files ?? [])].filter(fl => (fl.wcx || fl.seq) && fl.build).map(fl => fl.build!))].sort().join();
  useEffect(() => {
    if (!s.view.cenMask) return;
    for (const b of wcxBuilds.split(',').filter(Boolean) as GenomeBuild[]) {
      if (cgh.get().cenBands[b]) continue;
      const get = loadersFor?.(b).getCytobands;
      if (!get) { cgh.setMaskBands(b, null); continue; }
      cgh.setMaskBands(b, 'reading');
      // every chromosome or none: a mask over a part of the genome only would not be what the line says
      Promise.all(MASK_CHROMS.map(async c => [c, await get(c)] as const)).then(rs => cgh.setMaskBands(b, rs.every(r => r[1].length) ? new Map(rs) : null), () => cgh.setMaskBands(b, null));
    }
  }, [wcxBuilds, s.view.cenMask, s.cenBands, loadersFor]);
  /** on demand: up to CGH_MAX_ANNOTATED of these, the largest first (the queue skips those annotated or queued) */
  const annotateNow = (cs: CghCnv[]) => { if (loadersFor) annotate(largestFirst(cs.filter(c => !s.ann[c.id])).slice(0, CGH_MAX_ANNOTATED).map(c => ({ c, build: buildOf.get(c.id) ?? 'GRCh37' })), loadersFor); };
  /** ask again, for these calls, only the sources given that failed (the queue skips the others) */
  const retryNow = (cs: CghCnv[], srcs: (CghSource | 'panelapp')[]) => { if (loadersFor) retry(cs.map(c => ({ c, build: buildOf.get(c.id) ?? 'GRCh37' })), srcs, loadersFor); };
  // the call clicked kept in the table's view (the table only, never the page), when it changes
  const tableBox = useRef<HTMLDivElement>(null);
  const cols = useColWidths(tableBox);
  useEffect(() => {
    const box = tableBox.current, row = box?.querySelector<HTMLElement>('tr[data-shown]');
    if (!box || !row) return;
    const r = row.getBoundingClientRect(), bb = box.getBoundingClientRect(), head = 26;
    if (r.top < bb.top + head) box.scrollTop -= bb.top + head - r.top;
    else if (r.bottom > bb.bottom) box.scrollTop += r.bottom - bb.bottom;
  }, [s.shown]);
  // each call's genes and priority, recomputed when an answer comes, not at each keystroke (viewOf reads ann, modes, sex)
  const views = useMemo(() => new Map(s.files.flatMap(fl => fl.samples.flatMap(x => x.cnvs)).map(c => [c.id, viewOf(s, c)])), [s.files, s.ann, s.modes, s.sex]); // eslint-disable-line react-hooks/exhaustive-deps
  const hints = useMemo(() => rearrangementHints(s), [s.files, s.ann]); // eslint-disable-line react-hooks/exhaustive-deps
  // each patient's probe calls, in the background (about half a second per 60k probes)
  useEffect(() => { cgh.runProbeCalls(s.files.flatMap(fl => fl.samples.map(x => x.key))); }, [s.files, s.probeOpts, s.sex]);
  if (!s.files.length) return null;
  const samples = entriesOf(s);
  // the patients shown (picked, else the technique's) as tabs; the table lists the tab's patient, or all of them
  const { list: shown, cur } = displayed(s);
  // the Compare tab: the compared patients' calls; a trio, the index's alone, each with its inheritance
  const cmpOn = s.cmp.on && samples.length > 1, cmpList = cmpOn ? compared(s) : [], trio = cmpOn ? trioOf(s) : null;
  const listed = cmpOn ? (s.cmp.trio ? cmpList.filter(e => e.x.key === s.cmp.roles.index) : cmpList) : cur && shown.includes(cur) ? [cur] : shown;
  const all = listed.flatMap(({ x, f }) => x.cnvs.map(c => ({ c, f })));
  const series = seriesOf(s.files, s.sex), nSeries = seriesSize(), inSeries = nSeries > 1, goneN = seriesGone(s.files);
  const lab = labHits(s.files, s.lab);
  const rank = (id: string) => { const v = views.get(id)?.score; return v ? LEVEL_RANK[v.level] : -1; };
  // the column sorted by (its header's triangle); genomic order ascending keeps the file's order
  const sortVal: Record<CnvSortKey, (c: CghCnv) => number | string> = {
    position: c => chromRank(c.chrom) * 1e10 + c.start, size: c => c.sizeKb, type: c => c.kind, probes: c => c.probes ?? -1,
    logr: c => c.logRatio ?? 0, series: c => series.get(c.id)?.hits.length ?? 0, priority: c => rank(c.id), class: c => CLASS_RANK.get(classOf(s, c) ?? '') ?? 0,
  };
  const byRank = (l: typeof all) => {
    const k = s.filter.sort, d = s.filter.sortDesc ? -1 : 1, v = sortVal[k] ?? sortVal.position, pos = sortVal.position;
    if (k === 'position' && d === 1) return l;
    return l.sort((a, b) => { const x = v(a.c), y = v(b.c); return (x < y ? -1 : x > y ? 1 : 0) * d || (pos(a.c) as number) - (pos(b.c) as number); });
  };
  /** a sortable header: its label, then a small triangle (solid on the column sorted by, ▲ ascending / ▼ descending) */
  const sortBtn = (k: CnvSortKey, label: React.ReactNode) => {
    const on = s.filter.sort === k, desc = on ? !!s.filter.sortDesc : SORT_DESC_FIRST[k];
    return <button type="button" data-cgh-sort={k} aria-label={`Sort by ${typeof label === 'string' ? label : k}`} title={on ? 'Sorted by this column: click for the other way' : 'Sort by this column'}
      onClick={() => cgh.setFilter(on ? { sortDesc: !s.filter.sortDesc } : { sort: k, sortDesc: SORT_DESC_FIRST[k] })} className="inline-flex items-center gap-1 hover:text-white">
      {label}<span aria-hidden="true" className={`text-[11px] leading-none ${on ? 'text-white' : 'text-[#9fb3cc] opacity-60'}`}>{desc ? '▼' : '▲'}</span></button>;
  };
  const ariaSort = (k: CnvSortKey): 'ascending' | 'descending' | undefined => s.filter.sort === k ? (s.filter.sortDesc ? 'descending' : 'ascending') : undefined;
  const isBelow = (c: CghCnv) => !analysedBy(c, s.filter);
  // each patient's calls under the minimums (the other filters applied), listed after its own when revealed
  const below = new Map(listed.map(({ x, f }) => [x.key, byRank(x.cnvs.filter(c => isBelow(c) && passes(s, c, true)).map(c => ({ c, f })))]));
  /** a patient's line under its calls: N more under the minimums (to reveal), or hide them */
  type Row = { c: CghCnv; f: CghFile; grp?: { g: CnvGroup; last: boolean } };
  type Item = { row: Row } | { more: { key: string; name: string; n: number; open: boolean } } | { group: CnvGroup; f: CghFile } | { regroup: CnvGroup };
  const blockOf = (x: (typeof listed)[number]['x']): Item[] => {
    const b = below.get(x.key) ?? [], open = !!s.revealed[x.key];
    if (!b.length) return [];
    return open ? [{ more: { key: x.key, name: x.name, n: b.length, open } }, ...b.map(row => ({ row })), { more: { key: x.key, name: x.name, n: -1, open } }] : [{ more: { key: x.key, name: x.name, n: b.length, open } }];
  };
  // in genomic order the rows stay grouped by patient (each patient's line ends its block); by priority they mix, the lines at the bottom
  const grouped = (s.filter.sort === 'position' && !s.filter.sortDesc) || listed.length === 1;
  const flatItems: Item[] = grouped
    ? listed.flatMap(({ x, f }) => [...byRank(x.cnvs.filter(c => passes(s, c)).map(c => ({ c, f }))).map(row => ({ row })), ...blockOf(x)])
    : [...byRank(all.filter(({ c }) => passes(s, c))).map(row => ({ row })), ...listed.flatMap(({ x }) => blockOf(x))];
  // a CNV group: its summary row, then all its calls, where its first call listed comes (it passes the filters when one of them does);
  // a group split back: a line before its first call to make it again
  const act = activeGroups(s), split = new Map([...groupsOf(s).values()].flat().filter(g => s.ungrouped[g.id]).flatMap(g => g.members.map(c => [c.id, g] as const)));
  const done = new Set<string>(), items: Item[] = [];
  for (const it of flatItems) {
    if (!('row' in it)) { items.push(it); continue; }
    const g = act.byCall.get(it.row.c.id), u = split.get(it.row.c.id);
    if (g) {
      if (done.has(g.id)) continue;
      done.add(g.id);
      // folded: the summary row alone
      items.push({ group: g, f: it.row.f }, ...(s.collapsed[g.id] ? [] : g.members.map((c, k) => ({ row: { c, f: it.row.f, grp: { g, last: k === g.members.length - 1 } } }))));
      continue;
    }
    if (u && !done.has(u.id)) { done.add(u.id); items.push({ regroup: u }); }
    items.push(it);
  }
  const rows = items.flatMap(it => ('row' in it ? [it.row] : []));
  const fewProbes = all.filter(({ c }) => isBelow(c)).length;
  // listed and not annotated: past the automatic set (or revealed under the minimums), never asked yet
  const notAnn = rows.filter(({ c }) => !s.ann[c.id] && !auto.has(c.id)).map(({ c }) => c);
  // an array's probes, a read-depth scan's bins (both kinds listed together: "probes / bins")
  const U = unitWords(listed.map(e => e.f));
  const minWords = `fewer than ${s.filter.minProbes} ${s.filter.minProbes > 1 ? U.many : U.one}${s.filter.minKb ? ` or smaller than ${sizeWord(s.filter.minKb)}` : ''}`;
  const anySuppressed = all.some(({ c }) => c.suppressed);
  // a column the files leave empty (a BED: no probe count, no log ratio) is not shown
  const hasProbeCol = all.some(({ c }) => c.probes != null), hasLrCol = all.some(({ c }) => c.logRatio != null);
  const withSample = listed.length > 1 || (cmpOn && s.cmp.trio);
  // WisecondorX patients listed: the calls' z-score and their source as two more columns; the ratio's own header when no other patient is listed
  const hasWcx = listed.some(e => e.f.wcx), onlyWcx = hasWcx && listed.every(e => e.f.wcx), SPAN = hasWcx ? 16 : 14;
  const nCols = 10 + (withSample ? 1 : 0) + (hasProbeCol ? 1 : 0) + (hasLrCol ? 1 : 0) + (inSeries ? 1 : 0) + (hasWcx ? 2 : 0);
  // per column, each listed patient's calls (PanelApp: genes) to ask again; the control is hidden when none failed
  const retryOf = (col: RetryCol): RetryGroup[] => listed.map(({ x }) => {
    const cs = rows.filter(r => r.c.sampleKey === x.key).map(r => r.c), src = RETRY_SRC[col];
    const n = col === 'panelapp'
      ? new Set(cs.flatMap(c => (s.ann[c.id]?.genes ?? []).slice(0, PANELAPP_MAX_GENES).map(g => g.symbol).filter(g => s.modes[g] === 'error'))).size
      : cs.filter(c => src.some(k => s.ann[c.id]?.failed[k as CghSource] && !s.ann[c.id]!.asking.includes(k as CghSource))).length;
    const asking = col === 'panelapp' ? 0 : cs.filter(c => src.some(k => s.ann[c.id]?.asking.includes(k as CghSource))).length;
    return { key: x.key, name: x.name, n, asking, run: () => retryNow(cs, src) };
  });
  const rc = (col: RetryCol) => <RetryCtl col={col} groups={retryOf(col)} />;
  const f = s.filter;
  const own = listed.length === 1 && pageCalls(listed[0].f) ? listed[0] : null;
  // the Filters chip says what differs from the defaults, nothing when nothing does (as the viewer's chips)
  const filterSummary = [
    hasProbeCol && listed.some(e => !pageCalls(e.f)) && f.minProbes !== CGH_MIN_PROBES_DEFAULT && `${U.many} ≥ ${f.minProbes}`,
    own && probeOptsOf(own.x.key).minProbes !== CGH_MIN_PROBES_DEFAULT && `${unitOfKey(s.files, own.x.key).many} ≥ ${probeOptsOf(own.x.key).minProbes}`,
    f.kind !== 'all' && (f.kind === 'loss' ? 'losses' : 'gains'),
    f.minKb > 0 && `≥ ${sizeText(f.minKb)}`,
    f.classed !== 'all' && (f.classed === 'classified' ? 'classified' : 'not classified'),
    s.lab && f.lab !== 'any' && (f.lab === 'in' ? 'in lab list' : 'not in lab list'),
    inSeries && f.series !== 'any' && `series ${f.series} ${f.seriesN}`,
    anySuppressed && f.hideSuppressed && 'no suppressed',
  ].filter(Boolean).join(' · ');
  /** a call clicked: drawn below with its detail under its row; clicked again, its detail folds or unfolds */
  const show = (i: number, click = false) => {
    const r = rows[i]; if (!r) return;
    if (click && r.c.id === s.shown) { setFolded(x => !x); return; }
    cgh.setShown(r.c.id); onShow(r.c, r.f);
  };
  const at = rows.findIndex(r => r.c.id === s.shown);
  const exportFiles = [...new Set(listed.map(e => e.f))];
  /** one file written back; a file holds every sample it was read with: all of them are marked exported, only once its download is triggered */
  /** the bands of a probes-only patient's calls not annotated yet: the UCSC cytobands read per chromosome (the loader caches them) */
  const bandsOf = async (fl: CghFile) => {
    const m = new Map<string, string>(), get = loadersFor?.(fl.build ?? 'GRCh37').getCytobands;
    const need = fl.samples.flatMap(x => x.cnvs).filter(c => !s.ann[c.id]?.band && !c.cytoband);
    if (get) for (const ch of new Set(need.map(c => c.chrom))) {
      try { const b = await get(ch); for (const c of need) if (c.chrom === ch) { const v = bandSpan(b, c.start - 1, c.end); if (v) m.set(c.id, v); } } catch { /* left blank, counted in the header */ }
    }
    return m;
  };
  /** a call's CNV group as exported (a column of its own): label, suggestion, the group's class when given */
  const groupText = (c: CghCnv) => { const g = act.byCall.get(c.id); if (!g) return ''; const k = (s.classes[g.id] ?? '').trim(); return `${g.label}: ${g.suggestion}${k ? ` [${k}]` : ''}`; };
  const exportOne = async (fl: CghFile) => {
    // a class given here, else the file's own cell as written (not translated into the list's words)
    const iscn = (c: CghCnv) => iscnOfCall(s, c, fl.build ?? 'GRCh37').text ?? '';
    let text: string;
    if (isProbeOnly(fl)) {
      const bands = await bandsOf(fl), band = (c: CghCnv) => s.ann[c.id]?.band ?? bands.get(c.id);
      // the settings its calls were detected with (a scan's own bins and log2 over the page's)
      text = exportProbeCalls(fl, fl.samples[0] ? probeOptsOf(fl.samples[0].key) : s.probeOpts, new Date(), { band: c => band(c) || bandOfCall(c, s.ann[c.id]), copies: c => (refMismatch(s, c) ? (refMismatch(s, c) === 'top' ? 'x1 = normal male (female reference?)' : '') : estCopies(c, s.sex[c.sampleKey], fl.build)?.text ?? (w => (w ? `N/A (${w})` : ''))(estWhyNot(c, s.sex[c.sampleKey], fl.build))),
        iscn: c => callIscn(c, fl.build ?? 'GRCh37', iscnBandOf(c, band(c)), s.sex[c.sampleKey], s.ann[c.id]?.topo?.span === 'chr', iscnTechOfKey(s.files, c.sampleKey)).text ?? '', cls: c => s.classes[c.id] ?? '', note: c => noteOf(s, c), group: groupText },
        fl.samples.map(x => { const r = cgh.probeCallsOf(x.key), bad = segProblem(x.key); return bad ? `${bad}${r ? `; ${coverageText(r)}` : ''} (an empty table is not a normal result)` : r ? `completed; ${coverageText(r)}${r.events.length ? '' : `; ${NO_CNV}`}` : ''; }).join(' | '));
    } else if (fl.wcx) {
      const bands = await bandsOf(fl), band = (c: CghCnv) => s.ann[c.id]?.band ?? bands.get(c.id), k0 = fl.samples[0]?.key ?? '';
      text = exportWcx(fl, new Date(), { stats: cgh.hasProbes(k0) && cgh.probes(k0) ? cgh.binStats(k0) : null, sex: s.sex[k0] ?? null, mask: cgh.maskOf(k0), cbs: optsText(probeOptsOf(k0), true) }, { band: c => band(c) || bandOfCall(c, s.ann[c.id]),
        copies: c => (refMismatch(s, c) ? '' : estCopies(c, s.sex[c.sampleKey], fl.build)?.text ?? (w => (w ? `N/A (${w})` : ''))(estWhyNot(c, s.sex[c.sampleKey], fl.build))),
        iscn: c => callIscn(c, fl.build ?? 'GRCh37', iscnBandOf(c, band(c)), s.sex[c.sampleKey], s.ann[c.id]?.topo?.span === 'chr', iscnTechOfKey(s.files, c.sampleKey)).text ?? '', cls: c => classOf(s, c), note: c => noteOf(s, c), group: groupText });
    } else text = exportCghFile(fl, c => s.classes[c.id] ?? c.classification, c => noteOf(s, c), iscn, groupText);
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([text], { type: 'text/plain;charset=utf-8' }));
    a.download = saveName(fl);
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    cgh.exported(fl.samples.map(x => x.key));
  };
  // browsers block or ask before several downloads at once: one after another, each file marked as its own starts
  const exportAll = () => exportFiles.forEach((fl, i) => setTimeout(() => void exportOne(fl), i * EXPORT_GAP_MS));
  /** classes or notes of the patients listed not exported yet */
  const listedDirty = listed.some(e => s.dirtyKeys[e.x.key]);
  /** a CNV group's summary row (its own metrics, suggestion, ISCN, class and note), and its note box when open */
  const groupRows = (g: CnvGroup, fl: CghFile) => {
    const build = fl.build ?? 'GRCh37', k = KIND[g.kind], cls = (s.classes[g.id] ?? '').trim(), col = classColor(cls), note = s.notes[g.id] ?? '';
    const iscn = iscnOfGroup(s, g, build), nested = g.nested.size, memberCls = g.members.map(c => classOf(s, c).trim());
    const applied = !!cls && memberCls.every(x => x === cls);
    const sx = s.sex[g.sampleKey], folded = !!s.collapsed[g.id];
    return [
      <tr key={g.id} data-cgh-group={g.id} data-cgh-group-folded={folded || undefined} className={`bg-violet-50 ${GRP_TOP} ${folded && groupNote !== g.id ? GRP_BOTTOM : ''}`}>
        {withSample && <td className="px-1.5 py-1 text-slate-600 whitespace-nowrap">{cmpOn && s.cmp.trio ? '' : g.sample}{sx && !(cmpOn && s.cmp.trio) ? ` ${SEX_MARK[sx]}` : ''}</td>}
        <td className="px-1.5 py-1 whitespace-nowrap font-semibold text-violet-800" title="CNV group: calls of one direction covering a whole arm or chromosome"><button onClick={() => cgh.setCollapsed(g.id, !folded)} data-cgh-group-toggle aria-expanded={!folded}
            aria-label={folded ? `Show the ${g.members.length} calls of the group` : 'Fold the group to this row'} title={folded ? `Show the ${g.members.length} calls of the group` : 'Fold the group to this row (this session)'}
            className="mr-1 w-4 text-violet-700 hover:text-violet-900 font-bold">{folded ? '▸' : '▾'}</button><span className="mr-1 px-1 rounded bg-violet-600 text-white text-[11px] font-bold align-middle">GROUP</span>{g.chrom.replace(/^chr/, '')}{g.scope === 'chr' ? '' : g.scope}</td>
        <td className="px-1.5 py-1 font-mono text-[11px] text-slate-700 whitespace-nowrap" title="From the first call's start to the last call's end">{g.chrom}:{fmt(g.start)}-{fmt(g.end)}</td>
        <td className="px-1.5 py-1 text-right tabular-nums whitespace-nowrap" title="Span of the group">{sizeText(g.spanKb)}</td>
        <td className="px-1.5 py-1 whitespace-nowrap"><span className="inline-flex items-center gap-[3px] rounded px-1.5 text-[11px] font-bold whitespace-nowrap" style={{ color: k.color, background: k.bg }}
          title="Copies of the group: the calls' own when they agree, else from its weighted log ratio (nearest log2(n/2)); mosaic fraction by the AChro-Puce formula when a one-copy change is below 80 %">{k.word} {g.copiesText}</span></td>
        {hasProbeCol && <td className="px-1.5 py-1 text-right tabular-nums whitespace-nowrap" title={`${U.Many} of the group${nested ? `, the ${nested} nested call${nested > 1 ? 's' : ''} not counted again` : ''}`}>{g.probes ?? '?'}</td>}
        {hasLrCol && <td className="px-1.5 py-1 text-right tabular-nums whitespace-nowrap" title={`Mean log ratio of the calls weighted by their ${U.many}${nested ? ' (nested calls left out)' : ''}`}><span className="block text-[11px] leading-[11px] font-semibold text-violet-700">weighted</span>{g.logRatio != null ? g.logRatio.toFixed(2) : '–'}</td>}
        {hasWcx && <td />}
        {inSeries && <td />}
        <td colSpan={hasWcx ? 5 : 4} className="px-1.5 py-1 text-[11.5px] text-slate-700 leading-[16px]" data-cgh-group-suggestion
          title={`Suggestion (a hint, never a class): ${g.suggestion}\n${g.label} · ${g.arms.map(a => `${a.arm} ${Math.round(a.cover * 100)} %`).join(', ')} covered · ${g.members.length} calls${nested ? ` (${nested} nested)` : ''}${g.manual.size ? ` (${g.manual.size} added by hand)` : ''}${folded ? ' · folded' : ''}`}><div className="max-w-[460px] min-w-[260px] whitespace-normal">
          <b className="text-violet-800">{g.suggestion}</b>
          <span className="text-slate-500"> · {g.members.length} calls{folded ? ' (folded)' : ''}</span>
          {iscn.text && <span className="ml-1.5 font-mono text-[11px] text-slate-800" data-cgh-group-iscn>{iscn.text}<CopyButton text={iscn.text} what="the group's ISCN" /></span>}
        </div></td>
        <td data-cgh-class className="px-1.5 py-1 whitespace-nowrap sticky right-[72px] z-[1] bg-inherit shadow-[-6px_0_6px_-6px_rgba(15,23,42,0.18)]">
          <select value={cls} aria-label={`Classification of the CNV group ${g.label}`} style={{ borderLeftColor: col ?? '#d3dbe5' }} title="The group's own class: shown here and in the patient's ISCN (in place of its calls'); its calls keep theirs unless applied"
            onChange={e => cgh.setGroupClass(g, e.target.value)}
            className={`h-6 w-[128px] pl-1 pr-0.5 rounded border border-slate-200 border-l-[4px] bg-white text-[11px] outline-none cursor-pointer ${cls ? 'font-medium text-slate-800' : 'text-slate-500'}`}>
            <option value="">— not classified</option>
            {CGH_CLASSES.map(o => <option key={o.value} value={o.value}>{o.value}</option>)}
          </select>
          {cls && !applied && <button onClick={() => cgh.applyGroupClass(g)} data-cgh-group-apply className="ml-1 px-1 rounded border border-slate-300 bg-white text-[11px] font-semibold text-slate-600 hover:bg-slate-50" title={`Give the class ${cls} to each of the ${g.members.length} calls of the group (exported with them)`}>→ calls</button>}
          <button onClick={() => setGroupNote(x => (x === g.id ? null : g.id))} className={`ml-1 px-1 rounded ${note ? 'text-accent-700 bg-accent-50 font-bold' : 'text-slate-300 hover:text-slate-600'}`}
            title={note ? `Note: ${note}` : 'A note on the group (kept in the page; exported calls carry the group in their CNV group column)'} aria-label="Group note">✎</button>
        </td>
        <td className="px-1.5 py-1 whitespace-nowrap sticky right-0 z-[1] bg-inherit w-[72px] min-w-[72px]">
          <button onClick={() => cgh.setUngrouped(g.id, true)} data-cgh-ungroup className="text-violet-700 font-medium hover:underline" title="Split the group back into its calls (this session); “group” makes it again">ungroup</button>
        </td>
      </tr>,
      groupNote === g.id && <tr key={`${g.id}-note`} className={`bg-violet-50 ${GRP_SIDE}`}><td colSpan={nCols} className="px-2 py-1">
        <textarea autoFocus value={note} onChange={e => cgh.setGroupNote(g, e.target.value)} rows={1} placeholder="Note on the CNV group" className="w-full max-w-[640px] rounded border border-slate-200 px-1.5 py-0.5 text-[11.5px] outline-none focus:border-accent-300" /></td></tr>,
    ];
  };
  // browser-like tabs: the current one white and joined to the table below (over the strip's bottom line), the others darker
  const tab = (on: boolean) => `inline-flex items-center gap-1 h-8 pl-3 rounded-t-lg border border-b-0 text-xs whitespace-nowrap transition-colors ${on ? 'relative top-px bg-white border-slate-300 text-slate-900 font-semibold' : 'bg-slate-200/80 border-transparent text-slate-600 hover:bg-slate-200 hover:text-slate-900'}`;
  const filesBuilds = [...new Set(listed.map(e => e.f.build ?? 'GRCh37'))];
  const { who, tip, rm, callsOf } = patientBits(s);
  return (
    <div className={`mx-4 mt-3 bg-white border rounded-xl shadow-sm ${dropping ? 'border-accent-400 ring-2 ring-accent-100' : 'border-slate-200'}`} data-cgh-frame>
      {/* the title and its actions; under them, the patients shown (the bar's pills choose them) as tabs */}
      <div className="px-5 py-2 flex flex-wrap items-center gap-x-1.5 gap-y-2 border-b border-slate-200">
        <div className="text-base font-bold mr-2">CNVs</div>
        <span className="ml-auto self-center flex flex-wrap items-center justify-end gap-x-2 gap-y-1 py-1">
          <CghExamplesMenu compact />
          <LabBenignButton />
          <span className="text-[11px] text-slate-500 inline-flex items-center gap-1" title="The build the interval table states (Genome hg19); the calls are drawn on it" data-cgh-build>{filesBuilds.join(', ')}{listed.some(e => !e.f.build) && <Warn title={`No build stated in ${listed.filter(e => !e.f.build).map(e => e.f.name).filter((v, i, a) => a.indexOf(v) === i).join(', ')}: GRCh37 assumed, not known (nothing is lifted over)`} data-cgh-build-assumed>Build assumed</Warn>}</span>
{exportFiles.length > 1
            ? <span data-cgh-export-btn><Popover width={340} title={EXPORT_TITLE} label="Export classified tables"
                buttonClass={`inline-flex items-center gap-1.5 h-[26px] px-2 rounded-lg border text-xs font-medium ${listedDirty ? 'bg-amber-50 border-amber-300 text-amber-800' : 'bg-white border-slate-200 text-slate-700 hover:border-slate-300'}`}
                button={<><Icon name="download" size={13} />Export classified tables{listedDirty ? ' •' : ''} ▾</>}>
                <div className="text-xs" data-cgh-export>
                  {exportFiles.map(fl => <div key={fl.id} className="flex items-center gap-2 py-1 border-b border-slate-100">
                    <span className="flex-1 min-w-0 truncate" title={fl.name}>{fl.name}{fl.samples.some(x => s.dirtyKeys[x.key]) ? <span className="text-amber-700"> •</span> : null}
                      <span className="block text-[11px] text-slate-500 truncate">{fl.samples.map(x => x.name).join(', ')} → {saveName(fl)}</span></span>
                    <button className="h-[24px] px-2 rounded border border-slate-200 hover:border-slate-300 font-medium" onClick={() => void exportOne(fl)}>export</button>
                  </div>)}
                  <div className="flex items-center gap-2 pt-1.5">
                    <span className="flex-1 text-[11px] text-slate-500">The browser may ask to allow several downloads.</span>
                    <button className="h-[24px] px-2 rounded bg-accent-600 text-white font-semibold hover:bg-accent-700" title="Each file in turn, a moment apart; the browser may ask to allow several downloads" onClick={exportAll}>export all ({exportFiles.length})</button>
                  </div>
                </div>
              </Popover></span>
            : <button data-cgh-export-btn onClick={() => { if (exportFiles[0]) void exportOne(exportFiles[0]); }} className={`inline-flex items-center gap-1.5 h-[26px] px-2 rounded-lg border text-xs font-medium ${listedDirty ? 'bg-amber-50 border-amber-300 text-amber-800' : 'bg-white border-slate-200 text-slate-700 hover:border-slate-300'}`}
                title={EXPORT_TITLE}>
                <Icon name="download" size={13} />Export classified table{listedDirty ? ' •' : ''}</button>}
        </span>
        <div className="basis-[calc(100%+2.5rem)] -mx-5 -mb-2 px-5 pt-1.5 flex flex-wrap items-end gap-1 bg-slate-100 border-t border-slate-200" role="tablist" aria-label="Patients">
          {shown.length > 1 && <span role="tab" aria-selected={!cmpOn && listed.length > 1} className={`${tab(!cmpOn && listed.length > 1)} pr-2.5`}>
            <button onClick={() => cgh.setSample(null)} title="These patients in one table, the sample as a column">All <span className="text-slate-500 font-normal tabular-nums">· {callsOf(shown)} calls</span></button>
          </span>}
          {samples.length > 1 && <span role="tab" aria-selected={cmpOn} className={`${tab(cmpOn)} pr-2.5`} data-cgh-compare-tab>
            <button onClick={() => cgh.setCmp({ on: true })} title="Several patients compared: their calls here (a trio: the index's, with their inheritance), their whole genomes one under the other">Compare <span className="text-slate-500 font-normal">· {s.cmp.trio ? 'trio' : 'stacked'}</span></button>
          </span>}
          {shown.map(({ x, f: fl }) => {
            const on = !cmpOn && listed.length === 1 && listed[0].x.key === x.key;
            return <span key={x.key} role="tab" aria-selected={on} className={tab(on)}>
              <button onClick={() => cgh.setSample(x.key)} title={tip(x, fl)}>{who(x, fl)}</button>
              {rm(x)}
            </span>;
          })}
        </div>
      </div>
      <div className="pt-2" />
      {cmpOn && <CompareBar />}
      <div className="px-5 pb-2 text-xs" data-cgh-filters>
        {/* as the viewer's bar: the patient's sex, then one Filters chip (what differs from the defaults), its card holding every filter; the search and the order at the end */}
        <CategoryBar pinned={pinnedF} onPinned={setPinnedF} end={<>
        <input value={f.query} onChange={e => cgh.setFilter({ query: e.target.value })} placeholder="gene, band (16p11), chromosome" aria-label="Filter the calls by gene, band or chromosome"
          className="h-[26px] w-[210px] px-2 rounded-lg border border-slate-200 text-xs placeholder:text-slate-500 focus:outline-none focus:border-accent-300" />
        </>}>
        {listed.length === 1 && <SexSelect value={s.sex[listed[0].x.key] ?? null} onChange={v => cgh.setSex(listed[0].x.key, v)} />}
        <Category k="cnv-filters" label="Filters" tone="filters" width={360} summary={filterSummary} title="The calls listed: minimums, losses or gains, size, class, lab list, series, suppressed calls">
        {/* the filter's minimum for the calls of a table; a patient whose calls the page detects (its tab shown) has its own box: the detection's minimum */}
        {hasProbeCol && listed.some(e => !pageCalls(e.f)) && <span className="[&>span]:!h-[26px] [&>span]:!rounded-lg [&>span]:!text-xs"><Stepper value={f.minProbes} onChange={v => cgh.setFilter({ minProbes: v })} min={1} max={500} label={`${U.many} ≥`} title={`Calls of a file with fewer ${U.many} are not analysed (3 by default)${listed.some(e => pageCalls(e.f)) ? `. The calls detected by this page have their patient's own minimum (its tab)` : ''}`} ariaLabel={`Minimum number of ${U.many}`} /></span>}
        {(() => {
          const e = listed.length === 1 && pageCalls(listed[0].f) ? listed[0] : null; if (!e) return null;
          const o = probeOptsOf(e.x.key), W = unitOfKey(s.files, e.x.key), bin = e.f.scan?.bin ?? e.f.wcx?.bin ?? null; // a bedGraph / .cnr: bins of varying size, no size said
          return <span className="inline-flex items-center gap-1.5 [&>span]:!h-[26px] [&>span]:!rounded-lg [&>span]:!text-xs" data-cgh-own-min>
            <Stepper value={o.minProbes} onChange={v => cgh.setOwnMin(e.x.key, v)} min={1} max={500} label={`${W.many} ≥`} title={`${e.x.name}'s calls are detected by this page with at least this many ${W.many}: a change detects them again, from the ${W.many} already read (this patient only)`} ariaLabel={`Minimum number of ${W.many} of ${e.x.name}'s calls`} />
            {bin ? <span className="text-slate-500 tabular-nums" title={`${o.minProbes} ${W.many} of ${binSizeText(bin)}`} data-cgh-own-min-size>≈ {sizeText(o.minProbes * bin / 1000)}</span> : null}</span>;
        })()}
        <Segmented size="sm" label="Type" title="Losses, gains or both" value={f.kind} onChange={v => cgh.setFilter({ kind: v })}
          options={[{ value: 'all', label: 'all', hint: 'Losses and gains' }, { value: 'loss', label: 'losses', hint: 'Deletions only' }, { value: 'gain', label: 'gains', hint: 'Gains and amplifications only' }]} />
        <SizeSlider value={f.minKb} onChange={v => cgh.setFilter({ minKb: v })} />
        <label className="inline-flex items-center gap-1 h-[26px] pl-2 pr-1 rounded-lg border border-slate-200 bg-white text-slate-500" title="Classified or not (a class from the file counts)">class
          <select value={f.classed} onChange={e => cgh.setFilter({ classed: e.target.value as typeof f.classed })} className="bg-transparent font-medium text-slate-800 outline-none cursor-pointer">
            <option value="all">any</option><option value="unclassified">not classified</option><option value="classified">classified</option>
          </select></label>
        {s.lab && <label className="inline-flex items-center gap-1 h-[26px] pl-2 pr-1 rounded-lg border border-slate-200 bg-white text-slate-500" title={`The laboratory's benign list (${s.lab.fileName}): calls sharing ${Math.round(LAB_COVER * 100)} % of the call or more with an entry of the same type`}>lab list
          <select value={f.lab} onChange={e => cgh.setFilter({ lab: e.target.value as typeof f.lab })} className="bg-transparent font-medium text-slate-800 outline-none cursor-pointer">
            <option value="any">any</option><option value="not">not in the list</option><option value="in">in the list</option>
          </select></label>}
        {inSeries && <label className="inline-flex items-center gap-1 h-[26px] pl-2 pr-1 rounded-lg border border-slate-200 bg-white text-slate-500" title={`Recurrence in the loaded series: the number of OTHER patients carrying the call, as the Series column counts it (same type, same chromosome, reciprocal overlap ≥ ${Math.round(SERIES_OVERLAP * 100)} %)`}>series
          <select value={f.series} onChange={e => cgh.setFilter({ series: e.target.value as SeriesOp })} aria-label="Series: comparison" className="bg-transparent font-medium text-slate-800 outline-none cursor-pointer">
            {SERIES_OPS.map(o => <option key={o} value={o}>{o}</option>)}
          </select>
          {f.series !== 'any' && <><input type="number" min={0} max={Math.max(0, nSeries - 1)} step={1} value={f.seriesN} aria-label="Series: number of other patients" onKeyDown={e => e.stopPropagation()}
            onChange={e => { const v = Math.max(0, Math.round(Number(e.target.value) || 0)); cgh.setFilter({ seriesN: v }); }} className="w-[40px] bg-transparent font-medium text-slate-800 outline-none tabular-nums" />
            <span>other{f.seriesN === 1 ? '' : 's'}</span></>}</label>}
        {anySuppressed && <Pill size="sm" label="hide suppressed" on={f.hideSuppressed} onChange={v => cgh.setFilter({ hideSuppressed: v })} title="Calls marked Suppress = true in CytoGenomics" />}
        </Category>
        </CategoryBar>
      </div>
      {/* a read-depth scan's warning: its tab's tag, its export's header and the CNV screen's methods (no line here) */}
      {/* a scan patient's own tab: its strip (summary, GC correction, read check), drawn by who made the scan */}
      {s.sample && cghScanExtras.of(s.sample) && listed.some(e => e.x.key === s.sample) && <div className="mx-5 mb-1.5" data-cgh-scan-strip>{cghScanExtras.of(s.sample)!.strip()}</div>}
      {/* one line: the count, the page-calls warning, then the probe calls (as the viewer's single status line) */}
      <ProbeCallsBar listed={listed} shown={s.shown} onShow={onShow} lead={<>
        <span className="text-slate-500 tabular-nums" data-cgh-count-line><span title="Calls listed, of the tab's calls">{rows.length} of {all.length} call{all.length > 1 ? 's' : ''}</span>{fewProbes > 0 && <span title={`${fewProbes} call${fewProbes > 1 ? 's' : ''} with ${minWords}: not analysed (listed on demand, per patient)`}> · {fewProbes} under minimums</span>}
          {notAnn.length > 0 && <span data-cgh-notann> · {notAnn.length} not annotated · <button className="text-accent-700 hover:underline font-medium" onClick={() => annotateNow(notAnn)}
            title={`Annotate the listed calls not annotated yet (up to ${CGH_MAX_ANNOTATED} a click, the largest first)`}>annotate</button></span>}</span>
        {(() => { const po = listed.filter(e => pageCalls(e.f) && !isScan(e.f)), fs = po.map(e => e.f), U = unitWords(fs); return po.length > 0 && <span data-cgh-probeonly-banner>
          <Warn title={`${listed.length > 1 ? `${po.map(e => e.x.name).join(', ')}\n` : ''}${[...new Set(fs.map(onlyWarning))].join('\n')}\nA ${U.one === 'bin' ? 'log-ratio' : 'probe'} file added without its table: its calls are the page's ${U.one} calls, with the current settings and sex. Exported as a new .probe-calls.txt.`}>{U.Many}{listed.length > 1 ? ` (${po.length} patient${po.length > 1 ? 's' : ''})` : ''}: calls detected by this page only{po.some(e => !cgh.probeCallsOf(e.x.key)) ? ' · detecting…' : ''}</Warn></span>; })()}
        {(() => { // a probes-only patient whose table is loaded under another name: its probes given to that table's patient by the reader
          const po = listed.length === 1 && isProbeOnly(listed[0].f) && !isScan(listed[0].f) && !listed[0].f.wcx && !listed[0].f.seq ? listed[0] : null; if (!po) return null;
          const b = po.f.build ?? 'GRCh37', to = samples.filter(e => !isProbeOnly(e.f) && !e.f.wcx && !e.f.seq && !isScan(e.f) && !cgh.hasProbes(e.x.key) && (e.f.build ?? 'GRCh37') === b);
          return to.length > 0 && <select value="" aria-label="Attach these probes to a patient's table" data-cgh-attach-probes title={`The probes of ${po.x.name} given to a patient loaded from a table (same build, no probes yet): its plots and copy numbers come from them, and ${po.x.name} closes (its probe calls with it). For a table whose sample name differs from the probe file's.`}
            onChange={e => { const k = e.target.value; if (!k) return; const lost = s.dirtyKeys[po.x.key] ? `\nThe classes and notes given to ${po.x.name}'s probe calls are not exported and will be lost.` : '';
              if (confirm(`Attach the probes of ${po.x.name} to ${to.find(x => x.x.key === k)!.x.name}?${lost}`)) cgh.attachProbes(po.x.key, k); }}
            className="h-6 rounded border border-slate-200 bg-white text-[11px] text-slate-700 outline-none cursor-pointer">
            <option value="">attach its probes to…</option>{to.map(e => <option key={e.x.key} value={e.x.key}>{e.x.name}</option>)}</select>;
        })()}
      </>} />
      <WcxLines listed={listed} />
      {(() => { const one = s.sample ? s.files.flatMap(fl => fl.samples.map(x => ({ x, fl }))).find(y => y.x.key === s.sample) : null; return one ? <PatientIscn x={one.x} build={one.fl.build ?? 'GRCh37'} /> : null; })()}
      <div ref={tableBox} style={{ maxHeight: 'max(250px, 40vh)' }} className="mx-5 mb-1.5 border border-[#9db6d6] rounded-lg overflow-auto outline-none focus:ring-2 focus:ring-accent-100 bg-[#eef4fb]" tabIndex={0} aria-label="CNV calls (↑ ↓ to go from one to the next)"
        onKeyDown={e => { if ((e.key === 'ArrowDown' || e.key === 'ArrowUp') && !/^(SELECT|INPUT|TEXTAREA)$/.test((e.target as HTMLElement).tagName)) { e.preventDefault(); e.stopPropagation(); show(Math.max(0, Math.min(rows.length - 1, at < 0 ? 0 : at + (e.key === 'ArrowDown' ? 1 : -1)))); } }}>
        <table className={`text-[11.5px] border-collapse [&_th]:border-r [&_th]:border-r-[#3d5f8a] [&_td]:border-r [&_td]:border-r-[#d3deec] ${cols.fixed ? '[&_td]:overflow-hidden [&_td]:text-ellipsis' : 'w-full'}`} style={cols.tableStyle([...(withSample ? ['sample'] : []), 'band', 'pos', 'size', 'type', ...(hasProbeCol ? ['probes'] : []), ...(hasLrCol ? ['logr'] : []), ...(hasWcx ? ['zscore'] : []), ...(samples.length > 1 ? ['series'] : []), 'genes', 'panelapp', 'dosage', ...(hasWcx ? ['source'] : []), 'priority', 'class', 'links'])} data-cgh-table>
          <thead data-cgh-thead className="sticky top-0 z-10 bg-[#24456f] text-[#f1f5f9] text-left whitespace-nowrap">
            <tr className="border-b border-[#13253b]">
              {withSample && <th {...cols.th('sample')} className="relative px-1.5 py-0.5 font-medium">{cmpOn && s.cmp.trio ? 'Inheritance' : 'Sample'}{cols.grip('sample')}</th>}
              <th {...cols.th('band')} className="relative px-1.5 py-0.5 font-medium">Band{rc('bands')}{cols.grip('band')}</th><th aria-sort={ariaSort('position')} {...cols.th('pos')} className="relative px-1.5 py-0.5 font-medium">{sortBtn('position', `Position (${filesBuilds.join(' / ') || 'GRCh37'})`)}{cols.grip('pos')}</th>
              <th aria-sort={ariaSort('size')} {...cols.th('size')} className="relative px-1.5 py-0.5 font-medium text-right">{sortBtn('size', 'Size')}{cols.grip('size')}</th><th aria-sort={ariaSort('type')} {...cols.th('type')} className="relative px-1.5 py-0.5 font-medium">{sortBtn('type', 'Type')}{rc('dgv')}{cols.grip('type')}</th>
              {hasProbeCol && <th aria-sort={ariaSort('probes')} {...cols.th('probes')} className="relative px-1.5 py-0.5 font-medium text-right" title={`Number of ${U.many} of the call`} data-cgh-th-probes>{sortBtn('probes', U.Many)}{cols.grip('probes')}</th>}
              {hasLrCol && <th aria-sort={ariaSort('logr')} {...cols.th('logr')} className="relative px-1.5 py-0.5 font-medium text-right" title={onlyWcx ? "The call's ratio (log2) as WisecondorX gives it; a mosaic estimate beside it (indicative)" : "Mean log ratio of the call (the file's); a mosaic estimate beside it"}>{sortBtn('logr', onlyWcx ? 'Ratio (log2)' : 'Log R')}{cols.grip('logr')}</th>}
              {hasWcx && <th {...cols.th('zscore')} className="relative px-1.5 py-0.5 font-medium text-right" title="The call's z-score as WisecondorX gives it (its aberrations file); not recomputed" data-cgh-th-z>z-score{cols.grip('zscore')}</th>}
              {inSeries && <th aria-sort={ariaSort('series')} {...cols.th('series')} className="relative px-1.5 py-0.5 font-medium text-right" title={`Recurrence in the series: patients with a call of the same type on the same chromosome (reciprocal overlap ≥ ${Math.round(SERIES_OVERLAP * 100)} %), this one included / patients of the series. Every call counts, those under the minimums too. A patient closed stays in the series${goneN ? ` (${goneN} now)` : ''}: the count does not fall; Clear, or recount in a call's detail, counts again from the patients loaded.`}>{sortBtn('series', 'Series')}{cols.grip('series')}</th>}
              <th {...cols.th('genes')} className="relative px-1.5 py-0.5 font-medium" title="RefSeq NM_ genes of the interval (UCSC, the file's build); the file's Gene Name only when they cannot be read">Genes{rc('genes')}{cols.grip('genes')}</th>
              <th {...cols.th('panelapp')} className="relative px-1.5 py-0.5 font-medium" title={`${PANEL_SOURCE.label}, every panel: the genes by their best rating, green first (with their mode of inheritance), then amber, then red`}>PanelApp{rc('panelapp')}{cols.grip('panelapp')}</th>
              <th {...cols.th('dosage')} className="relative px-1.5 py-0.5 font-medium" title="ClinGen dosage scores (haploinsufficiency for a loss, triplosensitivity for a gain; 3 sufficient, 2 some evidence) and the lowest gnomAD LOEUF">Dosage{rc('dosage')}{cols.grip('dosage')}</th>
              {hasWcx && <th {...cols.th('source')} className="relative px-1.5 py-0.5 font-medium" title="Where the call comes from" data-cgh-th-source>Source{cols.grip('source')}</th>}
              <th aria-sort={ariaSort('priority')} {...cols.th('priority')} className="relative px-1.5 py-0.5 font-medium sticky z-[1] bg-[#24456f] shadow-[-6px_0_6px_-6px_rgba(15,23,42,0.18)]" style={{ ...cols.th('priority').style, right: cols.prioRight }} title="A priority for the review from the genes' scores (the rules are listed under the table); not a classification">{sortBtn('priority', 'Priority')}{cols.grip('priority')}</th>
              <th aria-sort={ariaSort('class')} {...cols.th('class')} className="px-1.5 py-0.5 font-medium sticky right-[72px] z-[1] bg-[#24456f]">{sortBtn('class', 'Classification')}</th><th {...cols.th('links')} className="px-1.5 py-0.5 font-medium sticky right-0 z-[1] bg-[#24456f] w-[72px] min-w-[72px]">Links</th>
            </tr>
          </thead>
          <tbody>
            {items.map(it => {
              if ('regroup' in it) {
                const g = it.regroup;
                return <tr key={`regroup-${g.id}`} data-cgh-regroup={g.id} className="border-b border-[#d3e0f0] bg-violet-50"><td colSpan={nCols} className="px-2 py-0.5 text-[11px] text-slate-500" title={`CNV group ${g.label}, split into its ${g.members.length} calls below (${g.suggestion.split(' — ')[0]})`}>
                  CNV group {g.label} split · <button className="text-violet-700 font-semibold hover:underline" onClick={() => cgh.setUngrouped(g.id, false)} title="Show these calls as one CNV group again">group</button>
                </td></tr>;
              }
              if ('group' in it) return groupRows(it.group, it.f);
              if ('more' in it) {
                const m = it.more;
                return <tr key={`more-${m.key}-${m.n}`} data-cgh-more className="border-b border-[#d3e0f0] bg-[#e3ecf7]"><td colSpan={SPAN} className="px-2 py-0.5 text-[11px]">
                  {m.n < 0 ? <button className="text-accent-700 hover:underline" onClick={() => cgh.setRevealed(m.key, false)}>− hide</button>
                    : m.open ? <span className="text-slate-500" title={`Under the minimums: ${minWords}. Annotated on demand.`}>{m.n} call{m.n > 1 ? 's' : ''} of {m.name} under minimums</span>
                    : <button className="text-accent-700 hover:underline" title={`Under the minimums (${minWords}): list them, and annotate up to ${CGH_MAX_ANNOTATED} (the largest first)`}
                        onClick={() => { cgh.setRevealed(m.key, true); annotateNow((below.get(m.key) ?? []).map(r => r.c)); }}>+ {m.n} call{m.n > 1 ? 's' : ''} of {m.name} under minimums</button>}
                </td></tr>;
              }
              const { c, f: fl, grp } = it.row, i = rows.indexOf(it.row);
              const low = isBelow(c), na = !s.ann[c.id] && !auto.has(c.id);
              const cls = classOf(s, c), col = classColor(cls), on = s.shown === c.id, k = KIND[c.kind];
              const inList = CGH_CLASSES.some(o => o.value === cls), note = noteOf(s, c);
              const hub = cnvHubUrl(c, fl.build ?? 'GRCh37');
              const v = views.get(c.id)!;
              return [
                <tr key={c.id} data-cgh-row data-cgh-call={c.id} data-cgh-below={low || undefined} data-shown={on || undefined} onClick={() => show(i, true)} title={`${iscnTip(iscnOfCall(s, c, fl.build ?? 'GRCh37'))}${c.suppressed ? '\nSuppressed in CytoGenomics' : ''}\nClick: draw it in the browser below`}
                  className={`border-b border-[#d3e0f0] cursor-pointer ${on ? 'bg-accent-50 [&>td]:border-t-2 [&>td]:border-t-accent-600 [&>td:first-child]:border-l-2 [&>td:first-child]:border-l-accent-600 [&>td:last-child]:border-r-2 [&>td:last-child]:border-r-accent-600' : 'bg-[#eef4fb] hover:bg-[#d9e6f5]'} ${c.suppressed ? 'opacity-60' : ''} ${low ? 'text-slate-500' : ''} ${grp ? `${GRP_SIDE} ${grp.last ? GRP_BOTTOM : ''}` : ''}`} data-cgh-member={grp?.g.id}>
                  {withSample && (cmpOn && s.cmp.trio ? (r => <td className={`px-1.5 py-0.5 whitespace-nowrap ${r ? VERDICT[r.v].cls : 'text-slate-500'}`} data-cgh-trio-cell={r?.v}
                      title={r ? `Mother: ${trio!.mo ? (r.m != null ? `${Math.round(r.m * 100)} % reciprocal overlap` : 'not in her calls') : 'not chosen'} · Father: ${trio!.fa ? (r.f != null ? `${Math.round(r.f * 100)} % reciprocal overlap` : 'not in his calls') : 'not chosen'}` : 'Choose at least one parent above'}>{r ? VERDICT[r.v].word : '—'}</td>)(trio?.rows.get(c.id))
                    : <td className="px-1.5 py-0.5 text-slate-600 whitespace-nowrap" style={cmpOn ? { color: cmpInk(cmpList, c.sampleKey), fontWeight: 600 } : undefined}>{c.sample}{s.sex[c.sampleKey] ? ` ${SEX_MARK[s.sex[c.sampleKey]]}` : ''}</td>)}
                  <td className="px-1.5 py-0.5 font-semibold whitespace-nowrap" title={!c.cytoband && v.ann?.band ? 'Band read from the cytogenetic bands (the file gives none)' : undefined}>{grp && <span className={`mr-1 font-normal ${grp.g.nested.has(c.id) ? 'text-violet-400' : 'text-violet-600'}`} title={grp.g.nested.has(c.id) ? `Nested in a larger call of the group: not counted in its ${U.many} nor weighted in its log ratio` : 'A call of the CNV group above'}>{grp.g.nested.has(c.id) ? '└╴' : '│'}</span>}{c.chrom.replace(/^chr/, '')}{bandOfCall(c, v.ann).replace(/\s+/g, '')}{grp?.g.manual.has(c.id) && <span data-cgh-manual className="ml-1 px-1 rounded border border-violet-300 bg-violet-50 text-violet-700 text-[11px] font-semibold align-middle" title="Added to the group by hand (this session); “remove from group” in its detail takes it out">manual</span>}<TopoTag c={c} v={v} hints={hints.get(c.id)} />{c.maskShare != null && <span data-cgh-cen-chip className="ml-1 px-1 rounded border border-amber-300 bg-amber-50 text-amber-800 text-[11px] font-semibold align-middle" title={`${Math.round(c.maskShare * 100)} % of this call lies in centromere / heterochromatin bands (${MASK_WORDS}). Such a band is wider than the centromere itself: the tool may measure and call normally there. While these bands are masked, the call's bins are left out (Bins counts those left); the switch “Centromeres / heterochromatin: shown” gives them back.`}>centromeric band</span>}</td>
                  <td className="px-1.5 py-0.5 font-mono text-[11px] text-slate-700 whitespace-nowrap">{c.chrom}:{fmt(c.start)}-{fmt(c.end)}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap">{sizeText(c.sizeKb)}{low && !hasProbeCol && <BelowTag c={c} minProbes={f.minProbes} minKb={f.minKb} U={isScan(fl) || fl.wcx || fl.seq ? unitWords([fl]) : PROBE_WORDS} />}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap"><span className="inline-flex items-center gap-[3px] rounded px-1.5 text-[11px] font-bold whitespace-nowrap" style={{ color: k.color, background: k.bg }} title={c.typeText}>{k.word}{' '}<EstCn c={c} sex={s.sex[c.sampleKey]} build={fl.build} mm={refMismatch(s, c)} /></span>{c.fromCbs && <span className="ml-1 px-1 rounded border border-accent-200 bg-accent-50 text-accent-800 text-[11px] font-medium whitespace-nowrap" data-cgh-cbs-chip title="Added by the reader from the page's segmentation of the bins (CBS): not called by WisecondorX">from CBS</span>}<DgvMedal v={v} /><LabTag hit={lab.get(c.id)} /></td>
                  {hasProbeCol && <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap"><span className={c.probes == null ? 'text-slate-500' : ''}>{c.probes ?? '?'}</span>{low && <BelowTag c={c} minProbes={f.minProbes} minKb={f.minKb} U={isScan(fl) || fl.wcx || fl.seq ? unitWords([fl]) : PROBE_WORDS} />}</td>}
                  {hasLrCol && <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap">{c.logRatio != null ? <span className="text-slate-600">{c.logRatio.toFixed(2)}</span> : <span className="text-slate-500">–</span>}<MosaicTag c={c} sex={s.sex[c.sampleKey]} build={fl.build} mm={refMismatch(s, c)} /></td>}
                  {hasWcx && <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap" data-cgh-z>{c.z != null ? <span className="text-slate-600">{c.z > 0 ? '+' : ''}{c.z.toFixed(1)}</span> : <span className="text-slate-500">–</span>}</td>}
                  {inSeries && <SeriesCell info={series.get(c.id)} />}
                  {na ? <><NotAnnCell /><NotAnnCell /><NotAnnCell /></>
                  : <><GenesCell c={c} v={v} />
                  <PanelCell v={v} />
                  <DosageCell c={c} v={v} /></>}
                  {hasWcx && <td className="px-1.5 py-0.5 whitespace-nowrap text-[11px] text-slate-600" data-cgh-source title={fl.wcx ? `${WCX} aberrations file: ${fl.wcx.calls ?? ''}` : fl.name}>{pageCalls(fl) ? 'this page' : fl.wcx ? `${WCX} aberrations` : 'file'}</td>}
                  <td className={`px-1.5 py-0.5 whitespace-nowrap ${STICKY_PRIO}`} style={{ right: cols.prioRight }} data-cgh-priority>{na ? <button className="px-1 rounded border border-slate-300 bg-white text-[11px] font-semibold text-slate-600 hover:bg-slate-50" onClick={e => { e.stopPropagation(); annotateNow([c]); }} title="Annotate this call (genes, PanelApp, ClinGen, gnomAD, DGV Gold)">annotate</button> : <PriorityBadge v={v} />}</td>
                  <td data-cgh-class className="px-1.5 py-0.5 whitespace-nowrap sticky right-[72px] z-[1] bg-inherit" onClick={e => e.stopPropagation()}>
                    <select value={inList ? cls : ''} aria-label={`Classification of ${c.chrom}:${c.start}-${c.end}`} style={{ borderLeftColor: inList ? col ?? '#d3dbe5' : '#d3dbe5' }}
                      title={!inList && cls ? `The file says “${cls}”: kept in the export unless a class is chosen` : 'The class written in the export'}
                      onChange={e => cgh.setClass(c, e.target.value)}
                      className={`h-6 w-[128px] pl-1 pr-0.5 rounded border border-slate-200 border-l-[4px] bg-white text-[11px] outline-none cursor-pointer ${inList ? 'font-medium text-slate-800' : 'text-slate-500'}`}>
                      <option value="">— not classified</option>
                      {CGH_CLASSES.map(o => <option key={o.value} value={o.value}>{o.hint && o.value === 'NS' ? `NS (${o.hint})` : o.value}</option>)}
                    </select>
                    {!cls.trim() && lab.has(c.id) && <button onClick={() => cgh.setClass(c, 'Benign')} className="ml-1 px-1 rounded border border-slate-300 bg-white text-[11px] font-semibold text-slate-600 hover:bg-slate-50" title="Suggestion only, from the laboratory's benign list: sets the class Benign on this call. Nothing is classified by itself.">→ Benign?</button>}
                    <button onClick={() => { setNoteFocus(c.id); setFolded(false); if (!on) show(i); }} className={`ml-1 px-1 rounded ${note ? 'text-accent-700 bg-accent-50 font-bold' : 'text-slate-300 hover:text-slate-600'}`}
                      title={note ? `Note: ${note}` : 'Add a note on this call (exported in the Comment column)'} aria-label="Note">✎</button>
                  </td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap sticky right-0 z-[1] bg-inherit w-[72px] min-w-[72px]" onClick={e => e.stopPropagation()}>
                    {hub ? <a href={hub} target="_blank" rel="noopener noreferrer" className="text-accent-700 hover:underline font-medium" title={`CNV-Hub (cnvhub.net, Dijon University Hospital): this call's page, ${hub}. Opens in a new tab; the call's position and type are in the address.`}>CNV-Hub ↗</a>
                      : <span className="text-slate-300" title="CNV-Hub pages are known for hg19 (GRCh37) only">CNV-Hub</span>}
                  </td>
                </tr>,
                on && !folded && <tr key={`${c.id}-detail`}><td colSpan={SPAN} className="p-0 border-x-2 border-b-2 border-accent-600"><CnvDetail c={c} v={v} build={buildOf.get(c.id) ?? 'GRCh37'} onRetry={srcs => retryNow([c], srcs)} lab={lab.get(c.id)} hints={hints.get(c.id) ?? []} sex={s.sex[c.sampleKey]} series={series.get(c.id)} note={note} focusNote={noteFocus === c.id} onNoteFocused={() => setNoteFocus(null)} /></td></tr>,
              ];
            })}
            {!rows.length && (() => {
              // probes-only patients: an empty table is a result only when their segmentation completed
              const po = listed.filter(e => pageCalls(e.f)), bad = po.map(e => ({ e, why: segProblem(e.x.key) })).filter(y => y.why);
              if (bad.length) return <tr><td colSpan={SPAN} className="px-3 py-3" data-cgh-empty="not-performed"><div className="space-y-1">{bad.map(y => /being computed/.test(y.why!) ? <div key={y.e.x.key} className="text-slate-500">{listed.length > 1 ? `${y.e.x.name}: ` : ''}computing…</div>
                : <Warn key={y.e.x.key} wide wrap level={segShort(cgh.probeCallsOf(y.e.x.key), cgh.probeErrorOf(y.e.x.key)) === 'Partial analysis' ? 'caution' : 'block'}>{listed.length > 1 ? `${y.e.x.name}: ` : ''}{y.why} — no result, not a normal one.</Warn>)}</div></td></tr>;
              return <tr><td colSpan={SPAN} className="px-3 py-3 text-slate-500" data-cgh-empty>{po.length === listed.length && po.length > 0 && !all.length ? `${NO_CNV}.` : onlyWcx && !all.length ? (listed.some(e => !e.f.wcx!.calls) ? 'No call: no WisecondorX aberrations file was given for this patient and this page detected none in its bins (drawn below).' : 'The WisecondorX aberrations file lists no call.') : 'No call passes the filter.'}</td></tr>;
            })()}
          </tbody>
        </table>
      </div>
      <FileWarnings list={s.files.flatMap(fl => fl.warnings.filter(w => !/^(BED|VCF): no probe/.test(w)).map(w => `${fl.name}: ${w}`))} />
    </div>
  );
}

/** the files' warnings under the table: one line each (cut, whole in its tooltip), the first three, the others on demand */
function FileWarnings({ list }: { list: string[] }) {
  const [all, setAll] = useState(false);
  if (!list.length) return null;
  return <div className="px-5 pb-1 space-y-0.5" data-cgh-file-warnings>
    {(all ? list : list.slice(0, 3)).map(w => <Warn key={w} wide title={w}>{w}</Warn>)}
    {list.length > 3 && <button className="text-[11px] text-accent-700 hover:underline" onClick={() => setAll(a => !a)} aria-expanded={all}>{all ? 'fewer warnings' : `+${list.length - 3} more warning${list.length - 3 > 1 ? 's' : ''}`}</button>}
  </div>;
}

// ---- the columns of the genes' evidence ----
const MoiBadge = ({ m }: { m: MoiClass }) => <span className="inline-flex items-center rounded-full px-1 text-[11px] font-bold border leading-[13px]" style={{ color: MOI[m].color, borderColor: `${MOI[m].color}88`, background: `${MOI[m].color}1a` }} title={MOI[m].label}>{MOI[m].short}</span>;
 /** a listed call never asked (past the automatic set, or under the minimums): grey, annotated on demand */
const NotAnnCell = () => <td className="px-1.5 py-0.5 text-slate-500 whitespace-nowrap" data-cgh-notann-cell>not annotated</td>;
/** the subtle mark of a call under the minimums, shown on demand: what it lacks */
function BelowTag({ c, minProbes, minKb, U }: { c: CghCnv; minProbes: number; minKb: number; U: UnitWords }) {
  const few = c.probes != null && c.probes < minProbes;
  return <span className="ml-1 inline-flex items-center rounded px-1 text-[11px] border border-slate-200 bg-slate-50 text-slate-500 leading-[14px] align-middle" title="Under the minimums: listed on demand">{few ? `${c.probes} ${c.probes === 1 ? U.one : U.many}` : `< ${sizeWord(minKb)}`}</span>;
}
const waitingDot = (n: number) => (n ? <span className="text-slate-500" title={`PanelApp: ${n} gene${n > 1 ? 's' : ''} still asked`}> …</span> : null);
type View = ReturnType<typeof viewOf>;

// ---- manual retry: per column, per patient, only what failed ----
type RetryCol = 'genes' | 'panelapp' | 'dosage' | 'dgv' | 'bands';
/** the sources each column asks again: Dosage holds ClinGen genes + gnomAD and the ClinGen regions; Type the DGV Gold medallion */
const RETRY_SRC: Record<RetryCol, (CghSource | 'panelapp')[]> = { genes: ['genes'], panelapp: ['panelapp'], dosage: ['dosage', 'regions'], dgv: ['dgv'], bands: ['bands'] };
const RETRY_WORD: Record<RetryCol, string> = { genes: 'RefSeq genes', panelapp: 'PanelApp', dosage: 'ClinGen dosage (genes and regions) and gnomAD constraint', dgv: 'DGV Gold', bands: 'cytogenetic bands' };
const SOURCE_WORD: Record<CghSource, string> = { genes: 'RefSeq genes', dosage: 'ClinGen dosage and gnomAD constraint', regions: 'ClinGen dosage regions', dgv: 'DGV Gold', bands: 'cytogenetic bands' };
interface RetryGroup { key: string; name: string; n: number; asking: number; run: () => void }
const RetryLink = ({ onClick }: { onClick: () => void }) => <button className="text-accent-700 hover:underline font-medium" onClick={onClick} title="Ask this source again for this call">retry</button>;
const RETRY_BTN = 'ml-1 px-1 rounded border border-amber-300 bg-amber-50 text-[11px] font-semibold text-amber-800 hover:bg-amber-100 align-middle';
/**
 * A column's retry: one patient listed, a button; several, a small menu with one button per patient (and all of them),
 * so that only that patient's failed calls (or genes) are asked again. Hidden when nothing failed.
 */
function RetryCtl({ col, groups }: { col: RetryCol; groups: RetryGroup[] }) {
  const [at, setAt] = useState<{ x: number; y: number } | null>(null);
  const failed = groups.filter(g => g.n > 0), n = failed.reduce((k, g) => k + g.n, 0), asking = groups.reduce((k, g) => k + g.asking, 0);
  useEffect(() => {
    if (!at) return;
    const off = (e: Event) => { if (!(e.target as HTMLElement).closest?.('[data-cgh-retry-menu]')) setAt(null); };
    document.addEventListener('mousedown', off); return () => document.removeEventListener('mousedown', off);
  }, [at]);
  if (!n) return asking ? <span className="ml-1 text-[11px] text-slate-500 font-normal" title={`${RETRY_WORD[col]}: asked again`}>↻ …</span> : null;
  const what = col === 'panelapp' ? `gene${n > 1 ? 's' : ''}` : `call${n > 1 ? 's' : ''}`;
  const title = `${RETRY_WORD[col]} did not answer for ${n} ${what}${groups.length > 1 ? ` (${failed.length} patient${failed.length > 1 ? 's' : ''})` : ''}: ask again only those`;
  if (groups.length === 1) return <button className={RETRY_BTN} data-cgh-retry={col} title={title} onClick={e => { e.stopPropagation(); failed[0].run(); }}>↻ retry ({n})</button>;
  return <>
    <button className={RETRY_BTN} data-cgh-retry={col} title={title} aria-haspopup="true" aria-expanded={!!at}
      onClick={e => { e.stopPropagation(); const r = e.currentTarget.getBoundingClientRect(); setAt(at ? null : { x: Math.min(r.left, window.innerWidth - 270), y: r.bottom + 4 }); }}>↻ retry ({n}) ▾</button>
    {/* fixed: the table's box scrolls and would clip it */}
    {at && <div data-cgh-retry-menu={col} role="dialog" className="fixed z-50 w-[260px] bg-white border border-slate-200 rounded-lg shadow-lg p-1.5 text-[11px] font-normal text-slate-700 whitespace-normal" style={{ left: at.x, top: at.y }}>
      <div className="px-1 pb-1 text-slate-500">{RETRY_WORD[col]}: ask again</div>
      {failed.map(g => <div key={g.key} className="flex items-center gap-2 px-1 py-0.5">
        <span className="flex-1 truncate font-semibold">{g.name}</span><span className="text-slate-500 tabular-nums">{g.n} {col === 'panelapp' ? `gene${g.n > 1 ? 's' : ''}` : `call${g.n > 1 ? 's' : ''}`}</span>
        <button className={RETRY_BTN} onClick={() => { g.run(); if (failed.length === 1) setAt(null); }}>↻ retry</button></div>)}
      {failed.length > 1 && <div className="flex justify-end px-1 pt-1 border-t border-slate-100 mt-1"><button className={RETRY_BTN} onClick={() => { failed.forEach(g => g.run()); setAt(null); }}>↻ all ({n})</button></div>}
    </div>}
  </>;
}

/** the small amber tag of a call whose log ratio says a share of the cells only carries it */
function MosaicTag({ c, sex, build, mm }: { c: CghCnv; sex: CghSex | undefined; build: GenomeBuild | null; mm?: 'top' | 'nested' | null }) {
  if (mm) return <span className="ml-1 inline-flex items-center rounded-full px-1.5 text-[11px] font-bold border border-violet-300 bg-white text-violet-700 leading-[15px] align-middle" title={MISMATCH_TIP} data-cgh-mismatch>female ref.?</span>;
  const m = mosaicOf(c, sex, build);
  if (!m?.ok || m.f >= MOSAIC_TAG_BELOW) return null;
  return <span className="ml-1 inline-flex items-center rounded-full px-1.5 text-[11px] font-bold border border-slate-300 bg-white text-slate-600 leading-[15px] align-middle" title="Fraction of cells estimated from the mean log ratio (AChro-Puce calculator, July 2025): indicative, see the call's detail">mosaic ~{Math.round(m.f * 100)}%</span>;
}
/** the copy number of the table's Type cell: the file's, else the one from the log ratio (tooltip), else the type */
function EstCn({ c, sex, build, mm }: { c: CghCnv; sex: CghSex | undefined; build: GenomeBuild | null; mm?: 'top' | 'nested' | null }) {
  // a nested call of a reference-mismatch group: no copy number (its log ratio is read against a female reference)
  if (mm && c.copies == null) return mm === 'top' ? <span title={MISMATCH_TIP} data-cgh-est>x1?</span> : null;
  const e = estCopies(c, sex, build);
  const na = e ? null : estWhyNot(c, sex, build);
  return e ? <span title={estTip(e, c.logRatio!)} data-cgh-est>x{e.n}{e.text.includes('+') ? '+' : ''}</span>
    : na ? <span className="text-slate-500" title={`No copy number estimated from the log ratio: ${na}. The call is unchanged.`} data-cgh-est-na>N/A</span> : <>{copyText(c)}</>;
}
/** the call's detail line: expected and observed log ratio, and the fraction of cells it gives */
function MosaicLine({ c, sex, build, mm }: { c: CghCnv; sex: CghSex | undefined; build: GenomeBuild; mm?: 'top' | 'nested' | null }) {
  const head = <span className="font-semibold text-slate-900">Log ratio</span>;
  if (mm && c.logRatio != null) return <div className="mb-1 text-[11px]" data-cgh-mismatch-line>{head} <b>{c.logRatio.toFixed(2)}</b> · <Warn title={`${MISMATCH_TIP}${mm === 'nested' ? ' This call is nested in the group: no copy number is estimated for it.' : ''}`}>Female reference?{mm === 'nested' ? ' No copy estimate' : ' Copies x1 = normal male'}</Warn></div>;
  const m = mosaicOf(c, sex, build), e = estCopies(c, sex, build), na = e ? null : estWhyNot(c, sex, build);
  if (!m && !na) return null;
  if (!m) return <div className="mb-1 text-[11px]" data-cgh-est-na>{head} <b>{c.logRatio!.toFixed(2)}</b> · <Warn title={`No copy number estimated from the log ratio: ${na}. The call is unchanged.`}>Copies N/A</Warn></div>;
  const pc = (x: number) => `${Math.round(x * 100)} %`;
  return <div className="mb-1 text-[11px]">{head}{' '}
    {m.ok ? <><b>{c.logRatio!.toFixed(2)}</b> <span title={`Expected for a one-copy ${c.kind}`}>· expected (one-copy {c.kind}) <b>{Number.isFinite(m.expected) ? `${m.expected > 0 ? '+' : ''}${m.expected.toFixed(2)}` : 'not finite'}</b></span> <span title="Fraction of the cells carrying the call, from the log ratio">· cells <b>{pc(m.f)}</b></span></>
      : <><b>{c.logRatio!.toFixed(2)}</b> · <Warn data-cgh-mosaic-na title={`Fraction of cells: N/A — ${NO_ESTIMATE[m.why]}`}>Cells N/A</Warn></>}
    {e ? <span title={estTip(e, c.logRatio!)}> · copies <b>{e.text}</b></span> : na && m.ok ? <span title={na}> · copies <b>N/A</b></span> : null}{' '}
    <Info label="Log ratio, cells and copies" section="copies"><div>Observed mean log ratio of the call, the one expected for a one-copy change, and the fraction of cells it gives.</div><div>Indicative (AChro-Puce calculator, July 2025): no biological variability.</div></Info></div>;
}
/** chromosomes in karyotype order (1-22, X, Y, then the rest) */
const chromRank = (ch: string) => { const k = ch.replace(/^chr/i, '').toUpperCase(); return k === 'X' ? 23 : k === 'Y' ? 24 : Number(k) || 25; };
/** the classes sorted, the most pathogenic first (descending) */
const CLASS_RANK = new Map(['NS', 'Female Reference', 'Male Reference', 'Benign', 'Likely benign', 'Uncertain significance', 'PIEV', 'Likely pathogenic', 'Pathogenic'].map((v, i) => [v, i + 1]));
const seriesTip = (i: SeriesInfo) => `${i.hits.length + 1} of ${i.others + 1} patients of the series carry this call (this one included)${i.hits.length ? `:\n${i.hits.map(h => `${h.name}${h.gone ? ' (closed, kept in the series)' : ''}: ${Math.round(h.pct * 100)} % overlap`).join('\n')}` : ': no other patient'}`;
/** other patients carrying the call / other patients loaded; empty when only one patient is loaded */
function SeriesCell({ info }: { info: SeriesInfo | undefined }) {
  if (!info || !info.others) return <td />;
  return <td className={`px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap ${info.hits.length ? 'font-semibold text-slate-800' : 'text-slate-500'}`} title={seriesTip(info)}>{info.hits.length + 1}/{info.others + 1}</td>;
}
function GenesCell({ c, v }: { c: CghCnv; v: View }) {
  if (!v.ann || v.ann.state === 'loading') return <td className="px-1.5 py-0.5 text-slate-500">…</td>;
  const gs = v.ann.genes, file = v.ann.source === 'file';
  return (
    <td className="px-1.5 py-0.5 max-w-[120px] truncate" title={`${file ? `From the file (RefSeq not read): ${c.genes.join(', ')}` : `${gs.length} RefSeq gene${gs.length > 1 ? 's' : ''}: ${gs.map(g => `${g.symbol}${g.whole ? '' : ' (cut)'}`).join(', ')}`}`}>
      {file && <span className="text-amber-800 font-semibold mr-1">file</span>}
      {gs.length ? <><span className="tabular-nums text-slate-500 mr-1">{gs.length}</span><i>{gs.slice(0, 4).map(g => g.symbol).join(', ')}</i>{gs.length > 4 ? <span className="text-slate-500"> +{gs.length - 4}</span> : null}</>
        : <span className="text-slate-500">{file ? '—' : 'no gene'}</span>}
    </td>
  );
}
/** PanelApp's genes of the call, green first, then amber, then red (each with the modes of its best-rated entries) */
// text colours, dark enough to read at 10 px on the table's white (green-700, amber-700, red-700)
const RATING = { 3: { word: 'green', color: '#15803d' }, 2: { word: 'amber', color: '#b45309' }, 1: { word: 'red', color: '#b91c1c' } } as const;
const modesAt = (x: GeneView) => (x.pa!.best === 3 ? x.pa!.green : x.pa!.best === 2 ? x.pa!.amber : []).filter(m => m !== '?');
function PanelCell({ v }: { v: View }) {
  if (!v.ann || v.ann.state === 'loading') return <td className="px-1.5 py-0.5 text-slate-500">…</td>;
  const by = (r: 1 | 2 | 3) => v.genes.filter(x => x.pa?.best === r);
  const green = by(3), amber = by(2), red = by(1);
  const title = ([3, 2, 1] as const).flatMap(r => by(r).map(x => `${RATING[r].word}: ${x.g.symbol}${modesAt(x).length ? ` (${modesAt(x).map(m => MOI[m].short).join(', ')})` : ''}${x.pa!.diseases.length ? ` · ${x.pa!.diseases.slice(0, 2).join('; ')}` : ''}`)).join('\n');
  return (
    <td className="px-1.5 py-0.5 max-w-[150px]" title={title || undefined}>
      {/* the genes, then the counts: on a second line when they do not fit (never cut) */}
      <span className="flex flex-wrap items-center gap-x-1.5 leading-tight [&>*]:whitespace-nowrap">
        {green.slice(0, 2).map(x => <span key={x.g.symbol} className="inline-flex items-center gap-0.5"><i>{x.g.symbol}</i>{modesAt(x).map(m => <MoiBadge key={m} m={m} />)}</span>)}
        {green.length > 2 && <span className="text-[11px] font-semibold" style={{ color: RATING[3].color }} title={`${green.length - 2} more green genes`}>+{green.length - 2}</span>}
        {amber.length > 0 && <span className="text-[11px] font-semibold" style={{ color: RATING[2].color }}>{green.length ? '' : <i className="font-normal">{amber[0].g.symbol} </i>}{amber.length} amber</span>}
        {red.length > 0 && <span className="text-[11px] font-semibold" style={{ color: RATING[1].color }}>{red.length} red</span>}
        {!green.length && !amber.length && !red.length && !v.waiting && <span className="text-slate-300">—</span>}
        {waitingDot(v.waiting)}
      </span>
    </td>
  );
}
/** the regions whose score for the call's type (HI for a loss, TS for a gain) is a grade, 1-3: not 0, 30 (AR) or 40 (unlikely), which is noise here */
const regionsScored = (c: CghCnv, regs: RegionHit[]) => regs.filter(r => { const x = c.kind === 'loss' ? r.hi : r.ts; return x === 1 || x === 2 || x === 3; });
const labText = (h: LabHit) => `${h.entry.name || 'unnamed entry'} · ${h.entry.chrom}:${h.entry.start.toLocaleString('en-US')}-${h.entry.end.toLocaleString('en-US')} (${h.entry.type === 'both' ? 'both types' : h.entry.type}) · ${Math.round(h.pct * 100)} % of the call`;
/** violet-grey tag: the call lies in the laboratory's benign list (distinct from DGV's violet pill) */
function LabTag({ hit }: { hit: LabHit | undefined }) {
  if (!hit) return null;
  return <span className="ml-1 inline-flex items-center rounded px-1 text-[11px] font-semibold align-middle bg-white text-slate-600 border border-slate-300" title={`Laboratory's benign list: ${labText(hit)}`}>lab benign</span>;
}
/** "Lab benign CNVs (BED)…": loads the laboratory's list; kept in this browser (localStorage), × removes it */
function LabBenignButton() {
  const s = useCgh(), lab = s.lab;
  const [msg, setMsg] = useState('');
  const load = async (f: File) => {
    try {
      const r = parseLabBenign(decodeText(new Uint8Array(await f.arrayBuffer())), f.name);
      if (!r.entries.length) { setMsg(`${f.name}: no interval read (${r.skipped} line${r.skipped === 1 ? '' : 's'} skipped)`); return; }
      setMsg(''); cgh.setLab(r);
    } catch (e) { setMsg(`${f.name}: ${(e as Error).message}`); }
  };
  return (
    <span className="inline-flex items-center gap-1">
      <label data-cgh-lab className="inline-flex items-center gap-1.5 h-[26px] px-2 rounded-lg border border-slate-200 bg-white text-xs font-medium text-slate-700 cursor-pointer whitespace-nowrap hover:border-slate-300 hover:bg-slate-50"
        title={"The laboratory's list of benign CNVs: a BED (chrom, start 0-based, end, optional name that may say del / dup / loss / gain; without it the entry applies to both types). A call sharing " + Math.round(LAB_COVER * 100) + " % of itself with an entry of its type is marked and can be suggested as Benign.\nA laboratory reference, not patient data: kept in this browser for the next sessions."}>
        <Icon name="upload" size={13} />Lab benign CNVs (BED)…
        <input data-lab-input type="file" accept=".bed,.txt,.tsv,text/plain" className="hidden" onChange={e => { const f = e.target.files?.[0]; if (f) void load(f); e.target.value = ''; }} />
      </label>
      {lab && <span className="inline-flex items-center gap-1 h-[26px] px-2 rounded-lg bg-slate-100 border border-slate-300 text-[11px] text-slate-700" data-lab-chip
        title={`${lab.fileName}: ${lab.read} interval${lab.read === 1 ? '' : 's'} read, ${lab.skipped} line${lab.skipped === 1 ? '' : 's'} skipped${s.labStored ? '. Kept in this browser.' : '. Too large to keep: it is lost when the page closes.'}`}>
        {lab.fileName} · {lab.read} read{lab.skipped ? `, ${lab.skipped} skipped` : ''}{s.labStored ? '' : ' (not kept)'}
        <button onClick={() => cgh.setLab(null)} className="text-slate-500 hover:text-red-600" aria-label="Remove the lab benign list" title="Remove the list (also from this browser)">×</button></span>}
      {msg && <span className="text-[11px] text-amber-700">{msg}</span>}
    </span>
  );
}
/** a neutral tag in the Band cell: terminal, whole arm, whole chromosome; the rearrangement hints in its tooltip */
function TopoTag({ c, v, hints }: { c: CghCnv; v: View; hints: string[] | undefined }) {
  const t = v.ann?.topo, w = topoLabel(t);
  if (!w) return null;
  return <span data-cgh-topo className="ml-1 inline-flex items-center rounded border border-slate-300 px-1 text-[11px] font-medium text-slate-500" title={[...topoWords(t, c.chrom), ...(hints ?? [])].join('\n')}>{w}{hints?.length ? ' ⚠' : ''}</span>;
}
function DosageCell({ c, v }: { c: CghCnv; v: View }) {
  if (!v.ann || v.ann.state === 'loading') return <td className="px-1.5 py-0.5 text-slate-500">…</td>;
  const key = c.kind === 'loss' ? 'hi' : 'ts', word = c.kind === 'loss' ? 'HI' : 'TS';
  const scored = v.genes.filter(x => x[key] === 3 || x[key] === 2).sort((a, b) => (b[key] ?? 0) - (a[key] ?? 0));
  const regs = regionsScored(c, v.ann.regions);
  const low = v.genes.filter(x => x.loeuf != null).sort((a, b) => a.loeuf! - b.loeuf!)[0];
  return (
    <td className="px-1.5 py-0.5 whitespace-nowrap">
      {scored.slice(0, 1).map(x => <span key={x.g.symbol} className="mr-1.5 font-semibold" style={{ color: x[key] === 3 ? '#b91c1c' : '#c2410c' }} title={`ClinGen ${c.kind === 'loss' ? 'haploinsufficiency' : 'triplosensitivity'} score ${x[key]} (${x[key] === 3 ? 'sufficient' : 'some'} evidence)`}>{word}{x[key]} <i className="font-normal">{x.g.symbol}</i></span>)}
      {scored.length > 1 && <span className="text-slate-500 mr-1.5" title={scored.slice(1).map(x => `${word}${x[key]} ${x.g.symbol}`).join(', ')}>+{scored.length - 1}</span>}
      {regs.map(r => <span key={r.id} className="mr-1.5 font-semibold" style={{ color: r[key] === 3 ? '#b91c1c' : '#c2410c' }} title={`${r.label} (${r.id}): ClinGen region, ${word} ${r[key]}, ${Math.round(r.covered * 100)} % of it in the call`}>{word}{r[key]} region{r.covered < 0.999 ? ` ${Math.min(99, Math.round(r.covered * 100))} %` : ''}</span>)}
      {low && <span className="text-slate-600" title={`Lowest gnomAD LOEUF of the call (${low.version ?? ''}): ${low.g.symbol} ${low.loeuf!.toFixed(2)}${low.pli != null ? `, pLI ${low.pli.toFixed(2)}` : ''}`}>LOEUF {low.loeuf!.toFixed(2)}</span>}
      {!scored.length && !regs.length && !low && <span className="text-slate-300">—</span>}
    </td>
  );
}
function PriorityBadge({ v }: { v: View }) {
  if (!v.score) return <span className="text-slate-500">…</span>;
  const st = LEVEL_STYLE[v.score.level], incomplete = v.missing.length > 0 || v.waiting > 0 || v.asking > 0;
  const title = [...v.score.reasons.map(r => `${LEVEL_STYLE[r.level].label}: ${r.text}`), ...(v.waiting ? [`PanelApp still asked for ${v.waiting} gene${v.waiting > 1 ? 's' : ''}`] : []), ...v.missing.map(m => `Not available: ${m}`)].join('\n') || 'No protein-coding gene in the call';
  return <span className={`inline-flex items-center rounded px-1.5 text-[11px] font-bold ${incomplete && v.score.level !== 'high' ? 'border border-dashed' : ''}`} style={{ color: st.color, background: st.bg, borderColor: st.color }} title={title}>{st.label}{incomplete && v.score.level !== 'high' ? ' ?' : ''}</span>;
}

/** under the call's row: why its priority, the AChro-Puce regions, and each gene with its scores */
/** a patient's array: its design ids (report, probe file) and the format deduced from its probes (cghArray.ts) */
const arrayOfSample = (x: CghSample, fl: CghFile): ArrayInfo | null => {
  const pr = cgh.hasProbes(x.key) ? cgh.probes(x.key) : null;
  return arrayInfo({ designs: [{ id: designOfMeta(fl.meta), from: 'the report (Array Design Info)' }, { id: pr?.design, from: "the probe file's AMADID line" }], probes: pr });
};
/** the tab's chip: the short format only (nothing without a probe file), the details in its tooltip */
function ArrayChipTag({ info }: { info: ArrayInfo | null }) {
  if (!info?.chip) return null;
  return <span data-cgh-array-chip={info.chip} title={info.how} className={`ml-1 px-1 rounded border text-[11px] font-bold align-[1px] whitespace-nowrap ${CHIP_STYLE[info.chip]}`}>{info.chip}</span>;
}

/** the call's CNV group in its detail: a call added by hand can be taken out; a call of no group can be added to one of
 * this patient's groups on its chromosome (of its direction: a gain group takes gains) */
function GroupLine({ c }: { c: CghCnv }) {
  const st = useCgh();
  if (c.fromProbes) return null;
  const gs = (groupsOf(st).get(c.sampleKey) ?? []).filter(g => g.chrom === c.chrom && !st.ungrouped[g.id]);
  if (!gs.length) return null;
  const mine = gs.find(g => g.members.some(m => m.id === c.id)), word = (g: CnvGroup) => `${g.label}, ${g.kind}`;
  return <div className="mb-1 text-[11px]" data-cgh-group-line><span className="font-semibold text-slate-900">CNV group</span>{' '}
    {mine ? <>{mine.manual.has(c.id) ? 'added by hand to' : 'in'} <b className="text-violet-800">{word(mine)}</b>
      {mine.manual.has(c.id) && <> · <button className="text-violet-700 font-semibold hover:underline" data-cgh-group-remove onClick={() => cgh.setManual(c, null)} title="Take this call out of the group: its metrics, suggestion and ISCN are computed again without it">remove from group</button></>}</>
      : <select value="" aria-label="Add this call to a CNV group" data-cgh-group-add onChange={e => e.target.value && cgh.setManual(c, e.target.value)}
          title="Add this call to one of this patient's CNV groups on its chromosome (this session): the group's metrics, suggestion and ISCN are computed again with it"
          className="h-6 px-1 rounded border border-violet-300 bg-white text-[11px] text-violet-800 outline-none cursor-pointer">
          <option value="">add to group…</option>
          {gs.map(g => <option key={g.id} value={g.id} disabled={g.kind !== c.kind}>{word(g)}{g.kind !== c.kind ? ` (${g.kind === 'gain' ? 'gains' : 'losses'} only)` : ''}</option>)}
        </select>}
  </div>;
}

function CnvDetail({ c, v, build, onRetry, lab, hints, sex, series, note, focusNote, onNoteFocused }: { c: CghCnv; v: View; build: GenomeBuild; onRetry: (srcs: (CghSource | 'panelapp')[]) => void; lab: LabHit | undefined; hints: string[]; sex: CghSex | undefined; series: SeriesInfo | undefined; note: string; focusNote: boolean; onNoteFocused: () => void }) {
  const [allGenes, setAllGenes] = useState(false);
  const noteBox = <textarea value={note} onChange={e => cgh.setNote(c, e.target.value)} rows={1} placeholder="Note on this call (exported in the Comment column)"
    ref={el => { if (el && focusNote) { el.focus(); onNoteFocused(); } }}
    onKeyDown={e => e.stopPropagation()} aria-label="Note on this call"
    className="w-full mb-1 px-2 py-1 rounded border border-slate-300 bg-white text-[11.5px] text-slate-800 resize-y outline-none focus:border-accent-400 focus:ring-2 focus:ring-accent-100" />;
  const goneN = seriesGone(cgh.get().files);
  const seen = series && series.others > 0 ? <div className="mb-1 text-[11px]" data-cgh-series-line title={`Patients of the series with a call of the same type, reciprocal overlap ≥ ${Math.round(SERIES_OVERLAP * 100)} %; a patient closed stays in the series`}><span className="font-semibold text-slate-900">Series</span> {series.hits.length + 1} of {series.others + 1} patients (this one included){series.hits.length ? <>: also {series.hits.map(h => `${h.name}${h.gone ? ' (closed)' : ''} (${Math.round(h.pct * 100)} %)`).join(', ')}</> : <>: no other patient</>}
    {goneN > 0 && <> · <button type="button" className="text-accent-700 hover:underline" data-cgh-series-recount onClick={() => cgh.recountSeries()}
      title={`${goneN} patient${goneN > 1 ? 's' : ''} closed but kept in the series: count again from the patients loaded only`}>recount from the loaded patients</button></>}</div> : null;
  const st = useCgh(), iscn = iscnOfCall(st, c, build);
  const mosaic = <>{seen}{(iscn.text || iscn.file) && <div className="mb-1 text-[11px]"><span className="font-semibold text-slate-900">ISCN</span> <CallIscnText i={iscn} /></div>}<MosaicLine c={c} sex={sex} build={build} mm={refMismatch(st, c)} /><GroupLine c={c} /></>;
  if (!v.ann || v.ann.state === 'loading' || !v.score) return <div className="px-4 py-2 bg-slate-50 text-slate-500 text-[11px]" onClick={e => e.stopPropagation()}>{noteBox}{mosaic}Reading the genes of the call…</div>;
  const ann = v.ann, key = c.kind === 'loss' ? 'hi' : 'ts';
  // PanelApp green first, then amber, then red, then the others; within each, the dosage score, then the position
  const genes = v.genes.slice().sort((a, b) => (b.pa?.best ?? 0) - (a.pa?.best ?? 0) || (b[key] ?? 0) % 10 - (a[key] ?? 0) % 10 || a.g.start - b.g.start);
  const shownGenes = allGenes ? genes : genes.slice(0, 8);
  // one line: the level and the first rule of that level; the other rules (same level, then lower) on demand, the choice kept for the next call
  const moreRules = st.view.rulesOpen, setMoreRules = (f: (x: boolean) => boolean) => cgh.setView({ rulesOpen: f(moreRules) });
  const ordered = [...v.score.reasons.filter(r => r.level === v.score!.level), ...v.score.reasons.filter(r => r.level !== v.score!.level)], firstReason = ordered[0], otherReasons = ordered.slice(1);
  const dot = (l: Level) => <span className="inline-block w-2 h-2 rounded-full mr-1.5 align-middle" style={{ background: LEVEL_STYLE[l].color }} />;
  return (
    <div className="sticky left-0 w-[calc(100vw-5.5rem)] max-w-full px-3 py-1.5 bg-slate-50 text-[11px] leading-4 text-slate-700 cursor-default" onClick={e => e.stopPropagation()}>
      {noteBox}
      {mosaic}
      {lab && <div className="mb-1 text-[11px]"><span className="font-semibold text-slate-900">Lab benign list</span> <span className="text-violet-800" title="A suggestion: the class is yours to give">{labText(lab)}</span></div>}
      {(topoWords(v.ann.topo, c.chrom).length > 0 || hints.length > 0) && <div className="mb-1 text-[11px]"><span className="font-semibold text-slate-900">Position</span> {topoWords(v.ann.topo, c.chrom).join(' · ')}{hints.map(h => <div key={h} className="text-violet-800">{h}</div>)}</div>}
      <div className="grid gap-x-6 gap-y-1 grid-cols-1 min-[1100px]:grid-cols-2">
        <div data-cgh-reasons>
          <div className={`flex gap-1.5 min-w-0 ${moreRules ? 'items-start' : 'items-center'}`} data-cgh-reasons-line>
            <span className="font-semibold text-slate-900 whitespace-nowrap shrink-0">Priority: <span style={{ color: LEVEL_STYLE[v.score.level].color }}>{LEVEL_STYLE[v.score.level].label}</span></span>
            <span className="shrink-0 inline-flex"><Info label="Priority" section="priority"><div>A proposal for the review, not a class: the highest level among the rules the call meets.</div><div>The first rule of the call's level is on the line (its full text in its tooltip); <b>+n more</b> lists the other rules it meets, those of lower levels last. Every rule is in the Methods.</div></Info></span>
            {firstReason ? <span className={moreRules ? 'min-w-0' : 'min-w-0 truncate'} title={moreRules ? undefined : firstReason.text} data-cgh-reason-first>{dot(firstReason.level)}{firstReason.text}</span>
              : <span className="text-slate-500">No protein-coding gene in the call.</span>}
            {otherReasons.length > 0 && <button className="text-accent-700 hover:underline whitespace-nowrap shrink-0" data-cgh-reasons-more aria-expanded={moreRules} title={moreRules ? 'Back to one line' : otherReasons.map(r => r.text).join('\n')} onClick={() => setMoreRules(x => !x)}>{moreRules ? 'fewer rules' : `+${otherReasons.length} more`}</button>}
          </div>
          {moreRules && otherReasons.map(r => <div key={r.id} data-cgh-reason-more>{dot(r.level)}{r.text}</div>)}
          {v.waiting > 0 && <div className="text-slate-500">PanelApp: {v.waiting} gene{v.waiting > 1 ? 's' : ''} still asked…</div>}
          {CGH_SOURCES.filter(x => x !== 'dgv' && (ann.failed[x] || ann.asking.includes(x))).map(x => <div key={x} className="text-amber-700" data-cgh-failed={x}>
            {ann.asking.includes(x) ? <span className="text-slate-500">{SOURCE_WORD[x]}: asked again…</span> : <>Not available: {ann.failed[x]} · <RetryLink onClick={() => onRetry([x])} /></>}</div>)}
          {v.paFailed > 0 && <div className="text-amber-700" data-cgh-failed="panelapp">Not available: PanelApp ({v.paFailed} gene{v.paFailed > 1 ? 's' : ''} not answered) · <RetryLink onClick={() => onRetry(['panelapp'])} /></div>}
          {v.missing.filter(m => /^PanelApp asked for/.test(m)).map(m => <div key={m} className="text-amber-700">Not available: {m}</div>)}
        </div>
        {(v.ann.dgv.length > 0 || v.ann.dgvError) && <div>
          <div className="font-semibold text-slate-900" title={`DGV Gold CNVs of the same type: ≥ ${Math.round(DGV_COVER * 100)} % of the call shared, or inside the call whatever its share. The percentage is the share of the call.`}>DGV Gold</div>
          {dgvShown(v.ann.dgv).map(x => <div key={x.id} className="flex flex-wrap items-center gap-x-1" title={`${DGV_REL[x.rel].word}: ${pctText(x.cover)} of the call`}><DgvIcon rel={x.rel} />{x.id} <span className="text-slate-500">({x.type})</span> <b>{pctText(x.cover)}</b>{x.freq ? ` · freq ${x.freq}` : ''}{x.samples != null ? ` · ${x.samples} samples` : ''}</div>)}
          {v.ann.dgv.length > dgvShown(v.ann.dgv).length && <div className="text-slate-500" title="More DGV Gold CNVs inside the call: listed in the medallion's tooltip (Type column)">+{v.ann.dgv.length - dgvShown(v.ann.dgv).length} more</div>}
          {v.ann.asking.includes('dgv') ? <div className="text-slate-500">asked again…</div>
            : v.ann.dgvError && <div className="text-amber-700" data-cgh-failed="dgv">not available ({v.ann.dgvError}) · <RetryLink onClick={() => onRetry(['dgv'])} /></div>}
        </div>}
        {regionsScored(c, v.ann.regions).length > 0 && <div>
          <div className="font-semibold text-slate-900">ClinGen dosage regions</div>
          {regionsScored(c, v.ann.regions).map(r => <div key={r.id}>{r.label} <span className="text-slate-500">({r.id})</span>: HI <b>{r.hi ?? '–'}</b>, TS <b>{r.ts ?? '–'}</b> <span className="text-slate-500" title="Share of the region lying in the call">({Math.round(r.covered * 100)} % in the call)</span></div>)}
        </div>}
        <CghRecurrentDetail chrom={c.chrom} start={c.start} end={c.end} kind={c.kind} build={build} />
        {v.ann.achro.length > 0 && <div data-cgh-achro>
          <div className="font-semibold text-slate-900">AChro-Puce</div>
          {v.ann.achro.map(a => <div key={a.id}>{a.name}: <b>{a.cls.join(' / ')}</b> <span className="text-slate-500">({a.how})</span></div>)}
        </div>}
      </div>
      {genes.length > 0 && <table className="mt-1.5 w-full border-collapse bg-white border border-slate-200 rounded">
        <thead className="text-slate-500 text-left"><tr className="border-b border-slate-200">
          <th className="px-1.5 py-0.5 font-medium">Gene</th><th className="px-1.5 py-0.5 font-medium">In the call</th>
          <th className="px-1.5 py-0.5 font-medium" title="ClinGen haploinsufficiency score">HI</th><th className="px-1.5 py-0.5 font-medium" title="ClinGen triplosensitivity score">TS</th>
          <th className="px-1.5 py-0.5 font-medium">LOEUF (pLI)</th><th className="px-1.5 py-0.5 font-medium">PanelApp</th><th className="px-1.5 py-0.5 font-medium">Diseases (PanelApp)</th>
        </tr></thead>
        <tbody>{shownGenes.map(x => (
          <tr key={x.g.symbol} data-cgh-gene={x.g.symbol} className="border-b border-slate-100">
            <td className="px-1.5 py-0.5"><i className="font-semibold">{x.g.symbol}</i> <span className="text-slate-500">{x.g.tx}</span></td>
            <td className="px-1.5 py-0.5">{v.ann!.source === 'file' ? <span className="text-amber-700" title="RefSeq could not be read: the file names the gene, its extent is not known here">from the file</span> : <InCall g={x.g} />}</td>
            <td className="px-1.5 py-0.5 font-semibold" style={{ color: x.hi === 3 ? '#b91c1c' : x.hi === 2 ? '#c2410c' : undefined }}>{dosageText(x.hi)}</td>
            <td className="px-1.5 py-0.5 font-semibold" style={{ color: x.ts === 3 ? '#b91c1c' : x.ts === 2 ? '#c2410c' : undefined }}>{dosageText(x.ts)}</td>
            <td className="px-1.5 py-0.5 tabular-nums">{x.loeuf != null ? x.loeuf.toFixed(2) : ''}{x.pli != null ? <span className="text-slate-500"> ({x.pli.toFixed(2)})</span> : null}</td>
            <td className="px-1.5 py-0.5 whitespace-nowrap">{!x.pa ? <span className={x.paState === 'failed' ? 'text-amber-700' : 'text-slate-500'}>{x.paState === 'failed' ? 'not answered' : x.paState === 'not asked' ? `not asked (over ${PANELAPP_MAX_GENES} genes)` : '…'}</span>
              : x.pa.best === 0 ? <span className="text-slate-500">in no panel</span>
              : <span className="inline-flex items-center gap-1"><span className="font-semibold" style={{ color: RATING[x.pa.best].color }}>{RATING[x.pa.best].word}</span>
                {modesAt(x).map(m => <MoiBadge key={m} m={m} />)}</span>}</td>
            <td className="px-1.5 py-0.5 text-slate-600 max-w-[380px] truncate" title={x.pa?.diseases.join('\n')}>{x.pa?.diseases.slice(0, 2).join(' · ')}</td>
          </tr>))}</tbody>
      </table>}
      {genes.length > 8 && <button className="mt-1 text-accent-700 hover:underline" onClick={() => setAllGenes(!allGenes)}>{allGenes ? 'fewer genes' : `all ${genes.length} genes`}</button>}
    </div>
  );
}

/** the DGV CNVs listed under a call: those holding or crossing it, then the 8 sharing most of those inside it */
const dgvShown = <T extends { rel: DgvRelation }>(d: T[]): T[] => [...d.filter(x => x.rel !== 'contains'), ...d.filter(x => x.rel === 'contains').slice(0, 4)];
/** a ClinGen dosage score: 30 and 40 are not grades (30: autosomal recessive gene, 40: dosage sensitivity unlikely) */
const dosageText = (v: number | null) => (v == null ? '' : v === 30 ? '30 (AR)' : v === 40 ? '40 (unlikely)' : String(v));
/** a share: under 1 % said so rather than 0 % */
const pctText = (f: number) => (f > 0 && f < 0.005 ? '<1%' : `${Math.round(f * 100)}%`);
/** the DGV Gold CNVs sharing 80 % of the call or more: one medallion per way they lie against it, with the best share */
function DgvMedal({ v }: { v: View }) {
  const d = v.ann?.dgv;
  if (!d?.length) return null;
  const rels = (['within', 'contains', 'overlaps'] as DgvRelation[]).map(rel => ({ rel, hs: d.filter(x => x.rel === rel) })).filter(r => r.hs.length);
  const title = rels.map(({ rel, hs }) => `${DGV_REL[rel].word} (${rel === 'contains' ? 'whatever its share of the call' : `≥ ${Math.round(DGV_COVER * 100)} % of the call shared`}): ${hs.length}\n${hs.slice(0, 12).map(x => `  ${x.id} (${x.type}): ${pctText(x.cover)} of the call${x.freq ? `, frequency ${x.freq}` : ''}${x.samples != null ? `, ${x.samples} samples` : ''}`).join('\n')}${hs.length > 12 ? `\n  +${hs.length - 12} more` : ''}`).join('\n');
  // one pill: each way they lie, with its best share
  return <span className="ml-1 whitespace-nowrap inline-flex items-center gap-1 rounded-full px-1.5 text-[11px] font-bold border border-slate-300 bg-slate-50 text-slate-600 leading-[15px] align-middle" title={`DGV Gold, same type:\n${title}`}>
    DGV {rels.map(({ rel, hs }) => <span key={rel} className="inline-flex items-center gap-0.5"><DgvIcon rel={rel} />{pctText(Math.max(...hs.map(x => x.cover)))}</span>)}
  </span>;
}

const THEORETICAL = "theoretical: the call's first and last probes, the true breakpoints lie between probes";
/** what the call holds of a gene: whole, or the exons of its principal transcript it cuts and the frame */
function InCall({ g }: { g: CnvGene }) {
  if (g.whole) return <>whole</>;
  const c = g.cut;
  if (c?.effect === 'intronic' && c.intron) return <span className="text-slate-500" title={`${c.tx}\n${THEORETICAL}`}>intronic (between exons {c.intron[0]} and {c.intron[1]})</span>;
  if (!c || !c.text) return <>{g.exons ? 'cut (exons in)' : 'cut (no exon)'}</>;
  const tip = [`${c.tx} (${c.strand > 0 ? '+' : '−'} strand, ${c.n} exons)`,
    c.coding == null ? 'non-coding transcript' : `coding bases in the exons wholly inside: ${c.coding} (${c.coding % 3 === 0 ? 'a multiple of 3' : `${c.coding % 3} past a multiple of 3`})`,
    THEORETICAL].join('\n');
  return <span className={c.severe ? 'text-red-700' : 'text-slate-500'} title={tip}>{c.text}</span>;
}

/** the calls table's column widths, by column id (only ids and pixels kept, localStorage): automatic until a header
 * border is dragged; then every column fixed at its width (the others measured at that moment); double-click: automatic again */
const COLS_KEY = 'sashimi.cghColumns', COL_MIN = 36;
/** the Priority cell kept in view with Classification and Links when the table scrolls sideways */
const STICKY_PRIO = 'sticky z-[1] bg-inherit shadow-[-8px_0_8px_-6px_rgba(15,23,42,0.3)]';
/** the least each column may take (its header or content badge stays readable); Genes keeps room so the row does not reflow when the genes arrive */
const COL_MINS: Record<string, number> = { sample: 70, band: 56, pos: 150, size: 56, type: 70, probes: 52, logr: 52, series: 52, genes: 130, panelapp: 84, dosage: 76, priority: 64, class: 150, links: 72, zscore: 56, source: 178 };
const minOf = (id: string) => COL_MINS[id] ?? COL_MIN;
function useColWidths(box: React.RefObject<HTMLDivElement | null>) {
  const [widths, setWidths] = useState<Record<string, number> | null>(() => { try { return JSON.parse(localStorage.getItem(COLS_KEY) ?? 'null') as Record<string, number> | null; } catch { return null; } });
  const save = (v: Record<string, number> | null) => { setWidths(v); try { if (v) localStorage.setItem(COLS_KEY, JSON.stringify(v)); else localStorage.removeItem(COLS_KEY); } catch { /* storage blocked */ } };
  const ths = () => [...(box.current?.querySelectorAll<HTMLTableCellElement>('thead th[data-col]') ?? [])];
  // a column not seen when the widths were taken (Sample, Series): 90 px until dragged
  const fixed = !!widths;
  // the Classification column's drawn width, for the sticky Priority beside it (its select sets it, not its minimum)
  const [clsW, setClsW] = useState(minOf('class'));
  useLayoutEffect(() => { const th = box.current?.querySelector<HTMLElement>('thead th[data-col="class"]'); const w = th ? Math.round(th.getBoundingClientRect().width) : clsW; if (w !== clsW) setClsW(w); });
  const wOf = (id: string) => id === 'links' ? 72 : Math.max(minOf(id), widths?.[id] ?? 90);
  return {
    fixed,
    /** where the sticky Priority stops from the right: beside Classification (its width) and Links (72 px) */
    prioRight: 72 + clsW,
    /** `ids`: the columns shown */
    tableStyle: (ids: string[]) => (fixed ? { tableLayout: 'fixed' as const, width: ids.reduce((a, id) => a + wOf(id), 0), minWidth: '100%' } : undefined),
    th: (id: string) => ({ 'data-col': id, style: fixed ? { width: wOf(id), minWidth: wOf(id) } : { minWidth: minOf(id) } }),
    grip: (id: string) => <span aria-hidden data-col-grip={id} title="Drag: column width · double-click: automatic widths" onClick={e => e.stopPropagation()}
      onDoubleClick={e => { e.stopPropagation(); save(null); }}
      onPointerDown={e => {
        e.preventDefault(); e.stopPropagation();
        const base: Record<string, number> = { ...(widths ?? {}) };
        for (const t of ths()) if (!widths || !(t.dataset.col! in widths)) base[t.dataset.col!] = Math.max(minOf(t.dataset.col!), Math.round(t.getBoundingClientRect().width));
        base.links = 72; // the sticky Classification sits 72 px from the right
        const x0 = e.clientX, w0 = base[id] ?? 90, el = e.currentTarget; el.setPointerCapture(e.pointerId);
        let cur = base;
        const move = (ev: PointerEvent) => { cur = { ...base, [id]: Math.max(minOf(id), Math.round(w0 + ev.clientX - x0)) }; setWidths(cur); };
        const up = () => { el.removeEventListener('pointermove', move); el.removeEventListener('pointerup', up); save(cur); };
        el.addEventListener('pointermove', move); el.addEventListener('pointerup', up);
        setWidths(base);
      }}
      className="absolute top-0 right-0 h-full w-[5px] cursor-col-resize hover:bg-accent-300/60 active:bg-accent-400/70 select-none touch-none" />,
  };
}
