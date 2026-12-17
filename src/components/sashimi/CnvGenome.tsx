/**
 * The *Whole genome* panel of the CNVs page: one patient's probes (CGH_Log_Ratio.txt) over chromosomes 1-22, X, Y
 * side by side, with its calls as bars above; a chromosome clicked opens it in the same panel, a call bar clicked there
 * opens the call. It stands where the call window does: expanded while no call is open, a strip once one is. A patient
 * without a probe file: its calls only, as bars over the chromosomes drawn to scale (no log-ratio axis, no chromosome view).
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { cgh, useCgh, displayed, entriesOf, classOf, passes, activeGroups, refMismatch, probeCnv, buildOfKey, LR_SCALES, LR_PRESETS, SCAN_CHROM_SCALES, SCAN_CHROM_PRESETS, type CghState } from './cnvStore';
import { fmtBp as fmt, sizeText, type CghCnv, type CghFile } from './cnvIntervals';
import { lowerBound } from './cnvProbes';
import { chromLength } from '../../standalone/assembly';
import { estCopies } from './cnvMosaic';
import { viewOf } from './cnvAnnotate';
import { isScan, pageCalls, unitOfKey, unitWords, PROBE_WORDS, type UnitWords } from './cnvProbeOnly';
import { CghProbePanel } from './CnvProbePanel';
import { LEVEL_STYLE } from './cnvScore';
import type { SvGeneLoaders } from './SvGenomeBrowser';
import type { GenomeBuild } from '../../standalone/ensembl';
import { Info, Legend, Swatch } from './CnvInfo';
import { POOL_GENOME, poolWidth, binSizeText, type PooledChrom } from './cnvWisecondor';

export const CHROMS = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), 'chrX', 'chrY'];
/** L: the left margin, holding the log-ratio range buttons (`LrScale`, LRS_W wide) and the axis labels; L0 without probes (no axis) */
export const LRS_W = 24;
const L = 60, L0 = 34, R = 8, PT = 24, PH = 170, PB = PT + PH, HH = PB + 18, THR = 0.2, GAP = 2;
/** vertical layout: a row's label band, its tallest column (chr1), the axis labels under it; the call bars beside each column */
const VT = 16, VB = 16, VBARS = 12, VL = LRS_W + 6;
/** calls only (no probe file): the bars, the chromosomes as blocks under them, their names */
const CT = 18, CB = 26, CH = 42;
export const BTN = 'h-6 min-w-[24px] px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-accent-300 hover:bg-accent-50 disabled:opacity-40 disabled:pointer-events-none';
/** a chromosome's plot: its position axis p0 → p1 (x, or y going down in the vertical layout), its log-ratio axis q0 → q1
 * (y from +S down to −S; vertical: x from −S to +S) */
type Seg = { ch: string; to: number; vert: boolean; p0: number; p1: number; q0: number; q1: number };
type Bar = { x: number; y: number; w: number; h: number; c: CghCnv };
const posOf = (sg: Seg, bp: number) => sg.p0 + (bp / sg.to) * (sg.p1 - sg.p0);
const clampLr = (v: number, S: number) => Math.max(-S, Math.min(S, v));
const lrOf = (sg: Seg, v: number, S: number) => sg.q0 + ((sg.vert ? clampLr(v, S) + S : S - clampLr(v, S)) / (2 * S)) * (sg.q1 - sg.q0);
const xyOf = (sg: Seg, bp: number, v: number, S: number): [number, number] => (sg.vert ? [lrOf(sg, v, S), posOf(sg, bp)] : [posOf(sg, bp), lrOf(sg, v, S)]);

/** the log-ratio axis at ±S: the values labelled, the guide lines (0 included) */
export function lrAxis(S: number) {
  const step = S <= 0.5 ? 0.25 : S <= 1 ? 0.5 : S <= 3 ? 1 : S <= 4 ? 2 : 4, set = new Set([0, S, -S]);
  for (let v = step; v < S - 1e-9; v += step) { set.add(Math.round(v * 100) / 100); set.add(-Math.round(v * 100) / 100); }
  const labels = [...set].sort((a, b) => a - b);
  return { labels, lines: [...new Set([...labels, ...(S <= 2 ? [0.25, -0.25] : [])])].filter(v => Math.abs(v) < S) };
}
export const lrLabel = (v: number) => (v > 0 ? `+${v}` : String(v));
/** a small triangle at the edge for a point beyond the range, pointing out (u / d / l / r) */
export function clipMark(g: CanvasRenderingContext2D, x: number, y: number, dir: 'u' | 'd' | 'l' | 'r') {
  const [a, b] = dir === 'u' ? [0, 1] : dir === 'd' ? [0, -1] : dir === 'l' ? [1, 0] : [-1, 0];
  g.moveTo(x, y); g.lineTo(x + a * 4 - b * 2.5, y + b * 4 - a * 2.5); g.lineTo(x + a * 4 + b * 2.5, y + b * 4 + a * 2.5); g.closePath();
}
const SB = 'w-full h-[15px] leading-[13px] rounded border text-[11px] tabular-nums disabled:opacity-40 disabled:pointer-events-none';
/** the log-ratio range (±), shared by the whole genome, chromosome and probe panels, kept as a setting: small buttons
 * stacked beside the log-ratio axis (in the plot's left margin), ⊕ narrower on top, the presets, ⊖ wider below */
export function LrScale({ left = 2, top, U = PROBE_WORDS, own = false, wgs = false }: { left?: number; top: number; U?: UnitWords; /** the chromosome view of a read-depth scan made from the index: its own range, with ±0.2 */ own?: boolean; /** a WisecondorX patient's whole genome and chromosome views (pools of bins): their own range, ±0.5 by default */ wgs?: boolean }) {
  const v = useCgh().view, S = own ? v.scanChromScale : wgs ? v.wgsScale : v.scale, scales = own ? SCAN_CHROM_SCALES : LR_SCALES, presets = own ? SCAN_CHROM_PRESETS : LR_PRESETS, i = scales.indexOf(S);
  const put = (x: number) => cgh.setView(own ? { scanChromScale: x } : wgs ? { wgsScale: x } : { scale: x });
  const pre = (v: number) => `${SB} ${S === v ? 'border-accent-300 bg-accent-50 text-accent-700 font-semibold' : 'border-slate-200 bg-white text-slate-600 hover:bg-slate-50'}`;
  return <div className="absolute z-[5] flex flex-col gap-[2px]" style={{ left, top, width: LRS_W }} data-cgh-scale role="group" aria-label="Log-ratio range"
    title={wgs ? 'Log-ratio axis range of the whole genome and chromosome views of a sequencing patient (WisecondorX, bedGraph), whose points are pools of bins (their own, ±0.5 by default, kept as a setting; the call window keeps the shared range); points beyond it are drawn at the edge as small triangles; the colours stay at ±0.2'
      : own ? `Log-ratio axis range of the chromosome view of a read-depth scan (its own, ±0.2 by default, kept as a setting; the whole genome and the call's ${U.one} panel keep theirs); points beyond it are drawn at the edge as small triangles; the colours stay at ±0.2`
      : `Log-ratio axis range, shared by the whole genome, the chromosome and the call's ${U.one} panel (kept as a setting); points beyond it are drawn at the edge as small triangles; the colours stay at ±0.2`}
    onMouseDown={e => e.stopPropagation()} onClick={e => e.stopPropagation()} onMouseMove={e => e.stopPropagation()}>
    <button className={pre(NaN)} disabled={i <= 0} onClick={() => put(scales[i - 1])} title="Narrower log-ratio range (zoom in)" aria-label="Zoom in on the log ratio">⊕</button>
    {[...presets].reverse().map(v => <button key={v} onClick={() => put(v)} aria-pressed={S === v} data-scale={v} title={`Log ratio ±${v}`} className={pre(v)}>±{v}</button>)}
    {!presets.includes(S) && <span className={`${SB} block text-center border-accent-300 bg-accent-50 text-accent-700 font-semibold`}>±{S}</span>}
    <button className={pre(NaN)} disabled={i >= scales.length - 1} onClick={() => put(scales[i + 1])} title="Wider log-ratio range (zoom out: ±3, ±4, ±6, ±8)" aria-label="Zoom out on the log ratio">⊖</button></div>;
}
/** the stack's height (⊕, the presets, the current range when not a preset, ⊖) */
export const lrScaleH = (S: number, own = false) => ((own ? SCAN_CHROM_PRESETS : LR_PRESETS).length + 2 + ((own ? SCAN_CHROM_PRESETS : LR_PRESETS).includes(S) ? 0 : 1)) * 17;
/** show / hide the probes' dots (the median line, segments, call shading and bars stay), kept as a setting */
export function DotsToggle({ U = PROBE_WORDS }: { /** a read-depth scan's: bins */ U?: UnitWords }) {
  const on = useCgh().view.dots;
  return <label className="inline-flex items-center gap-1 cursor-pointer" title={`Show the ${U.many} as dots; off, only the median line, the segments and the calls are drawn (kept as a setting, shared by the three views)`} data-cgh-dots>
    <input type="checkbox" checked={on} onChange={e => cgh.setView({ dots: e.target.checked })} className="accent-slate-600" />show {U.many}</label>;
}

/** the legend's dots (probes by their log ratio) and call bars, shared by the three plots */
export const DotSwatches = ({ wgs, pooled }: { /** a WisecondorX patient: blue above, red below (an array: green above, red below) */ wgs?: boolean; /** the points are pools of bins of this width */ pooled?: string }) => <><Swatch color="#111827" label={`${pooled ? `pooled ${pooled}: ` : ''}within ±0.2`} /><Swatch color={wgs ? '#2563eb' : '#16a34a'} label="above" /><Swatch color="#dc2626" label="below" /></>;
export const BarSwatches = ({ probeCalls, U = PROBE_WORDS }: { probeCalls?: boolean; U?: UnitWords }) => <><Swatch kind="bar" color="#dc2626" label="loss" /><Swatch kind="bar" color="#2563eb" label="gain" />{probeCalls && <Swatch kind="bar" color="#a21caf" label={`${U.one} calls`} title={`Events found in the ${U.many} by this page`} />}</>;
/** a call's characteristics, for the hover tips (here and in the probe panel) */
export function callLines(s: CghState, c: CghCnv): string[] {
  const gr = activeGroups(s).byCall.get(c.id);
  const mm = refMismatch(s, c), est = c.copies == null && !mm ? estCopies(c, s.sex[c.sampleKey], buildOfKey(s, c.sampleKey)) : null, lv = c.fromProbes ? null : viewOf(s, c).score?.level;
  return [
    `${c.chrom}:${fmt(c.start)}-${fmt(c.end)} · ${sizeText(c.sizeKb)} · ${c.kind}`,
    `${c.probes ?? '?'} ${unitOfKey(s.files, c.sampleKey).many}${c.logRatio != null ? ` · mean log ratio ${c.logRatio.toFixed(2)}` : ''}`,
    mm ? (mm === 'top' ? 'copies x1? — a normal male against a female reference?' : 'no copy estimate (nested; female reference?)') : c.copies != null ? `copies x${c.copies}${c.copiesHi != null ? `~${c.copiesHi}` : ''} (file)` : est ? `copies ${est.text}` : 'copies not given',
    c.fromProbes ? 'from probes: not in the file, not exported' : `class: ${classOf(s, c).trim() || 'none'} · priority: ${lv ? LEVEL_STYLE[lv].label : 'not read yet'}`,
    ...(gr ? [`CNV group ${gr.label}: ${gr.suggestion}`] : []),
  ];
}
/** a small tip beside the pointer, kept inside the panel's width */
export function CghTip({ x, y, w, title, lines }: { x: number; y: number; w: number; title: string; lines: string[] }) {
  return <div className="absolute z-10 pointer-events-none rounded border border-slate-300 bg-white/95 shadow px-1.5 py-0.5 text-[11px] text-slate-800 whitespace-nowrap tabular-nums"
    style={{ left: Math.max(0, Math.min(x + 10, w - 280)), top: Math.max(0, y - 34) }} data-cgh-tip>
    <div className="font-semibold">{title}</div>{lines.map((l, i) => <div key={i}>{l}</div>)}</div>;
}

/** the median of a few values (sorted in place) */
/** numeric sort of a typed copy (native, no comparator: 1M probes' pixel medians in tens of ms, not hundreds) */
const median = (v: number[]) => { const a = Float64Array.from(v).sort(), h = a.length >> 1; return a.length % 2 ? a[h] : (a[h - 1] + a[h]) / 2; };
/** a pixel's median line point: over 201 evenly spaced probes of it when it holds more (1M-probe arrays; a 60k array has under 100 a pixel) */
const cellMedian = (v: number[]) => (v.length <= 201 ? median(v) : median(Array.from({ length: 201 }, (_, k) => v[Math.floor((k * (v.length - 1)) / 200)])));

export function CghGenomePanel({ open, onToggle, onOpen, loadersFor, only, cmp }: { open: boolean; onToggle: () => void; onOpen: (c: CghCnv, f: CghFile) => void; loadersFor: (b: GenomeBuild) => Pick<SvGeneLoaders, 'getCytobands'>;
  /** the Compare tab: this patient, in a frame of its colour under its head line; the chromosome opened and its window shared by every patient compared */
  only?: string; cmp?: { color: string; head: React.ReactNode; chrom: string | null; onChrom: React.Dispatch<React.SetStateAction<string | null>>; win: [number, number] | undefined; onWin: (w: [number, number]) => void } }) {
  const s = useCgh();
  // the patients shown by the bar's pills (picked, else the technique's)
  const all = useMemo(() => displayed(s).list, [s.files, s.picked, s.tech, s.sample]); // eslint-disable-line react-hooks/exhaustive-deps
  const [pick, setPick] = useState<string | null>(null);
  // the active tab's patient; in All patients, the one picked here
  const cur = only ? entriesOf(s).find(a => a.x.key === only) : all.find(a => a.x.key === s.sample) ?? all.find(a => a.x.key === pick) ?? all[0];
  // the patient drawn: an array's probes, a read-depth scan's bins
  const U = unitWords([cur?.f]);
  const key = cur?.x.key ?? '', build = cur?.f.build ?? 'GRCh37';
  const probesOk = !!key && cgh.hasProbes(key);
  const [chromOwn, setChromOwn] = useState<string | null>(null), chromSel = cmp ? cmp.chrom : chromOwn, setChrom = cmp ? cmp.onChrom : setChromOwn, chrom = probesOk ? chromSel : null;
  const [w, setW] = useState(0);
  const [hover, setHover] = useState<{ x: number; y: number; title: string; lines: string[]; dot?: [number, number] } | null>(null);
  // Esc back to the page's base view: the whole genome again, not a chromosome, when it is next opened
  // (not on mount: a Compare panel opened on the shared chromosome keeps it)
  const reset0 = useRef(s.viewReset);
  useEffect(() => { if (reset0.current === s.viewReset) return; reset0.current = s.viewReset; setChrom(null); setHover(null); }, [s.viewReset]); // eslint-disable-line react-hooks/exhaustive-deps
  // a scan of one chromosome (cgh.addComputed) opens on it, after the reset above
  useEffect(() => { const c = cgh.takeChrom(); if (c) setChrom(c); }, []);
  // a chromosome opened from outside as a click would (event `cgh-chrom`, detail chr…: the former tour's step, kept for scripts)
  useEffect(() => { const on = (e: Event) => setChrom((e as CustomEvent<string>).detail); window.addEventListener('cgh-chrom', on); return () => window.removeEventListener('cgh-chrom', on); }, []);
  const box = useRef<HTMLDivElement>(null), base = useRef<HTMLCanvasElement>(null), top = useRef<HTMLCanvasElement>(null), bars = useRef<Bar[]>([]);
  // a WisecondorX patient: its bins pooled per 1 Mb for this view (the mean of each block's bins), on its own range (±0.5 by default)
  const wx = cur?.f.wcx ?? null, wl = !!wx || !!cur?.f.seq, gw = wl && !s.view.wgsRaw ? poolWidth(POOL_GENOME, wx ? wx.bin : cgh.binSize(key)) : 0;
  const S = wl ? s.view.wgsScale : s.view.scale, dots = s.view.dots, vert = s.view.layout === 'vertical' && !chrom && probesOk;
  const chromPanel = !!chrom && open;
  useEffect(() => {
    const el = box.current; if (!el) return;
    const ro = new ResizeObserver(() => setW(el.clientWidth)); ro.observe(el); setW(el.clientWidth);
    return () => ro.disconnect();
  }, [open, !!cur, chromPanel]); // eslint-disable-line react-hooks/exhaustive-deps
  // read on first view only (some tens of ms for 61k probes)
  const pr = useMemo(() => {
    if (!open || !key || !cgh.hasProbes(key)) return null;
    const t = performance.now(), p0 = cgh.probes(key), pooled = p0 && gw ? cgh.pooled(key, gw) : null;
    const p = p0 && pooled ? { ...p0, byChrom: pooled } : p0;
    return p ? { p, ms: performance.now() - t, noY: !p0!.byChrom.has('chrY') } : null;
  }, [open, key, cgh.probeGen(key), gw]); // eslint-disable-line react-hooks/exhaustive-deps
  // a WisecondorX patient without chrY bins (and without a call there): no empty chrY column
  const CHS = useMemo(() => (wx && pr?.noY && !cur?.x.cnvs.some(c => c.chrom === 'chrY') ? CHROMS.filter(c => c !== 'chrY') : CHROMS), [wx, pr, cur]);
  /** the chromosomes' plots and the canvas height: side by side, one chromosome, or columns (one row, two when narrow) */
  const { segs, H, rows } = useMemo<{ segs: Seg[]; H: number; rows: number }>(() => {
    if (!w) return { segs: [], H: HH, rows: 1 };
    const lens = CHS.map(ch => chromLength(build, ch) ?? 1);
    if (chrom) return { segs: [{ ch: chrom, to: chromLength(build, chrom) ?? 1, vert: false, p0: L, p1: w - R, q0: PT, q1: PB }], H: HH, rows: 1 };
    if (vert) {
      const rows = w < 1000 ? 2 : 1, n = Math.ceil(CHS.length / rows), colW = (w - 8 - VL) / n, ph = rows === 1 ? 400 : 290, k = ph / Math.max(...lens);
      // each row as tall as its longest chromosome
      const tops = [0]; for (let r = 0; r < rows; r++) tops.push(tops[r] + VT + Math.max(...lens.slice(r * n, (r + 1) * n)) * k + VB);
      return {
        rows, H: Math.ceil(tops[rows]) + 2,
        segs: CHS.map((ch, i) => {
          const r = Math.floor(i / n), x = 4 + VL + (i % n) * colW + 2, y = tops[r] + VT;
          return { ch, to: lens[i], vert: true, p0: y, p1: y + lens[i] * k, q0: x, q1: x + colW - 4 - VBARS };
        }),
      };
    }
    const l0 = probesOk ? L : L0, tot = lens.reduce((a, b) => a + b, 0), k = (w - l0 - R - GAP * (CHS.length - 1)) / tot;
    let x = l0;
    const [q0, q1] = probesOk ? [PT, PB] : [CT, CB];
    return { H: probesOk ? HH : CH, rows: 1, segs: CHS.map((ch, i) => { const sg = { ch, to: lens[i], vert: false, p0: x, p1: x + lens[i] * k, q0, q1 }; x = sg.p1 + GAP; return sg; }) };
  }, [w, chrom, build, vert, probesOk, CHS]);
  const calls = cur ? cur.x.cnvs.filter(c => passes(s, c)) : [];
  // a probes-only patient's calls are its probe calls: drawn once, as its calls
  const events = cur && !pageCalls(cur.f) ? (cgh.probeCallsOf(key)?.events ?? []).map(e => probeCnv(e, key, cur.x.name)) : [];

  // the probes: one mark per pixel cell (the same picture, bounded by the pixels), a median line; redrawn only on resize / view / scale
  useEffect(() => {
    const el = base.current; if (!el || !w || !open) return;
    const t0 = performance.now(), dpr = window.devicePixelRatio || 1;
    el.width = Math.round(w * dpr); el.height = Math.round(H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, H);
    g.font = '10px Inter, ui-sans-serif, system-ui, sans-serif'; g.textBaseline = 'middle';
    if (!probesOk) {
      // calls only: the chromosomes as blocks, their names under them
      g.textAlign = 'center';
      for (const sg of segs) {
        g.fillStyle = '#e2e8f0'; g.fillRect(sg.p0, CT, sg.p1 - sg.p0, CB - CT);
        g.fillStyle = '#64748b'; g.fillText(sg.ch.slice(3), (sg.p0 + sg.p1) / 2, CB + 8);
      }
      el.setAttribute('data-ms', (performance.now() - t0).toFixed(0)); el.setAttribute('data-drawn', '0');
      return;
    }
    const ax = lrAxis(S);
    if (vert) {
      g.textAlign = 'center';
      segs.forEach((sg, i) => {
        g.fillStyle = '#f8fafc'; g.fillRect(sg.q0, sg.p0, sg.q1 - sg.q0, sg.p1 - sg.p0);
        for (const v of ax.lines) { const x = Math.round(lrOf(sg, v, S)) + 0.5; g.strokeStyle = v === 0 ? '#94a3b8' : '#e2e8f0'; g.lineWidth = 1; g.beginPath(); g.moveTo(x, sg.p0); g.lineTo(x, sg.p1); g.stroke(); }
        g.strokeStyle = '#cbd5e1'; g.strokeRect(Math.round(sg.q0) + 0.5, Math.round(sg.p0) + 0.5, Math.round(sg.q1 - sg.q0) - 1, Math.round(sg.p1 - sg.p0) - 1);
        g.fillStyle = '#334155'; g.fillText(sg.ch.slice(3), (sg.q0 + sg.q1) / 2, sg.p0 - 8);
        // the axis under the first column of each row
        if (i % Math.ceil(CHS.length / rows) === 0) {
          g.fillStyle = '#64748b'; g.font = '9px Inter, ui-sans-serif, system-ui, sans-serif';
          g.textAlign = 'left'; g.fillText(lrLabel(-S), sg.q0, sg.p1 + 8); g.textAlign = 'right'; g.fillText(lrLabel(S), sg.q1, sg.p1 + 8);
          g.textAlign = 'center'; g.font = '10px Inter, ui-sans-serif, system-ui, sans-serif';
        }
      });
    } else {
      segs.forEach((sg, i) => { if (i % 2) { g.fillStyle = '#f1f5f9'; g.fillRect(sg.p0, PT, sg.p1 - sg.p0, PH); } });
      for (const v of ax.lines) { const y = Math.round(lrOf(segs[0], v, S)) + 0.5; g.strokeStyle = v === 0 ? '#94a3b8' : '#e2e8f0'; g.lineWidth = 1; g.beginPath(); g.moveTo(L, y); g.lineTo(w - R, y); g.stroke(); }
      g.fillStyle = '#64748b'; g.textAlign = 'right';
      for (const v of ax.labels) g.fillText(lrLabel(v), L - 4, Math.min(PB - 4, Math.max(PT + 4, lrOf(segs[0], v, S))));
      g.textAlign = 'center';
      if (chrom) {
        const sg = segs[0], step = [1e6, 2e6, 5e6, 1e7, 2e7, 5e7].find(st => sg.to / st <= 14) ?? 5e7;
        g.strokeStyle = '#cbd5e1';
        for (let t = 0; t <= sg.to; t += step) { const x = Math.round(posOf(sg, t)) + 0.5; g.beginPath(); g.moveTo(x, PB); g.lineTo(x, PB + 3); g.stroke(); g.fillText(`${t / 1e6} Mb`, x, PB + 10); }
      } else for (const sg of segs) g.fillText(sg.ch.slice(3), (sg.p0 + sg.p1) / 2, PB + 10);
      g.strokeStyle = '#cbd5e1'; g.strokeRect(L + 0.5, PT + 0.5, w - L - R - 1, PH - 1);
    }
    let n = 0, clipped = 0, timer = 0;
    const done = () => { el.setAttribute('data-ms', (performance.now() - t0).toFixed(0)); el.setAttribute('data-drawn', String(n)); el.setAttribute('data-clipped', String(clipped)); el.setAttribute('data-dots', String(dots)); };
    if (!pr) { done(); return; }
    const rws = H, cols = Math.ceil(w) + 1, grid = new Uint8Array(cols * rws), med: [number, number][][] = [];
    const clip: { sg: Seg; at: number; hi: boolean }[] = [], seen = new Set<string>();
    const one = (sg: Seg) => {
      const q = pr.p.byChrom.get(sg.ch); if (!q) return;
      const pts: [number, number][] = [], buf: number[] = [];
      let cell = -1;
      // the median line: per pixel along the position (whole genome), or over 15 probes (one chromosome)
      const flush = () => { if (buf.length) { const m = lrOf(sg, cellMedian(buf), S); pts.push(vert ? [m, cell + 0.5] : [cell + 0.5, m]); buf.length = 0; } };
      const lo = Math.min(sg.p0, sg.p1), hi = Math.max(sg.p0, sg.p1);
      for (let i = 0; i < q.lr.length; i++) {
        const v = q.lr[i]; if (Number.isNaN(v)) continue;
        const at = posOf(sg, (q.start[i] + q.end[i]) / 2); if (at < lo || at > hi) continue;
        // no tuple per probe (1M probes): the position and the log ratio's pixel
        const l = lrOf(sg, v, S), x = sg.vert ? l : at, y = sg.vert ? at : l; n++;
        if (Math.abs(v) > S) {
          // beyond the range: one triangle per 3 px along the chromosome and side
          clipped++; const k = `${sg.ch}|${(at / 3) | 0}|${v > 0}`; if (!seen.has(k)) { seen.add(k); clip.push({ sg, at, hi: v > 0 }); }
        } else grid[(x | 0) * rws + (y | 0)] |= v > THR ? 2 : v < -THR ? 4 : 1;
        const c = at | 0;
        if (chrom) { buf.push(v); if (buf.length === 15) { pts.push([x, lrOf(sg, median(buf.slice()), S)]); buf.shift(); } } else { if (c !== cell) { flush(); cell = c; } buf.push(v); }
      }
      if (!chrom) flush();
      med.push(pts);
    };
    const paint = () => {
      // pools of bins (a WisecondorX patient): larger dots, blue above and red below as its calls, and no median line (each dot is already a mean)
      const d = gw ? 3 : chrom ? 2 : 1.5;
      // each colour present in a cell drawn (a red probe is not hidden by a black one of the same cell); off: the median line only
      if (dots) for (const [cls, col] of (wl ? [[1, '#334155'], [2, '#2563eb'], [4, '#dc2626']] : [[1, '#111827'], [2, '#16a34a'], [4, '#dc2626']]) as [number, string][]) {
        g.fillStyle = col; g.beginPath();
        for (let k = 0; k < grid.length; k++) if (grid[k] & cls) { const x = Math.floor(k / rws), y = k % rws; if (gw) { g.moveTo(x + 1.6, y); g.arc(x, y, 1.6, 0, 2 * Math.PI); } else g.rect(x - d / 4, y - d / 4, d, d); }
        g.fill();
      }
      if (dots) for (const up of [true, false]) {
        g.fillStyle = up ? (wl ? '#2563eb' : '#16a34a') : '#dc2626'; g.beginPath();
        for (const c of clip) if (c.hi === up) {
          const e = lrOf(c.sg, up ? 1e9 : -1e9, S);
          if (c.sg.vert) clipMark(g, e, c.at, up ? 'r' : 'l'); else clipMark(g, c.at, e, up ? 'u' : 'd');
        }
        g.fill();
      }
      g.strokeStyle = '#1e3a8a'; g.lineWidth = dots ? (vert ? 1 : 1.2) : 1.6;
      if (!gw || !dots) for (const pts of med) { g.beginPath(); pts.forEach(([x, y], j) => (j ? g.lineTo(x, y) : g.moveTo(x, y))); g.stroke(); }
      done();
    };
    // a large array (1M probes) is read a few chromosomes a task (under ~60 ms each), so the page keeps answering; 61k probes: at once
    let k = 0;
    const run = () => {
      const t1 = performance.now();
      while (k < segs.length && (performance.now() - t1 < 60 || pr.p.n < 300_000)) one(segs[k++]);
      if (k < segs.length) timer = window.setTimeout(run, 0); else paint();
    };
    run();
    return () => clearTimeout(timer);
  }, [w, segs, H, pr, open, S, probesOk, dots, gw]); // eslint-disable-line react-hooks/exhaustive-deps

  // the calls: file calls (loss red, gain blue) and probe calls (purple), cheap, redrawn with the state
  // the CNV groups of the patient (not split back) whose calls are drawn: an outline around their bars
  const groups = activeGroups(s).list.filter(g => g.sampleKey === key && g.members.some(c => calls.includes(c)));
  const barKey = `${calls.map(c => c.id).join()}|${events.length}|${s.shown}|${groups.map(g => g.id).join()}`;
  useEffect(() => {
    const el = top.current; if (!el || !w || !open) return;
    const dpr = window.devicePixelRatio || 1;
    el.width = Math.round(w * dpr); el.height = Math.round(H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, H);
    const out: Bar[] = [];
    // above the plot (horizontal), beside each column (vertical): file calls, then probe calls
    for (const [list, o, t] of [[calls, 3, 9], [events, 14, 7]] as const) for (const c of list) {
      const sg = segs.find(x => x.ch === c.chrom); if (!sg) continue;
      const a = posOf(sg, c.start), b = Math.max(a + 2, posOf(sg, c.end));
      const bar = sg.vert ? { x: sg.q1 + 2 + (o === 3 ? 0 : 6), y: a, w: o === 3 ? 5 : 4, h: b - a, c } : { x: a, y: o, w: b - a, h: t, c };
      g.fillStyle = c.fromProbes ? '#a21caf' : c.kind === 'loss' ? '#dc2626' : '#2563eb'; g.fillRect(bar.x, bar.y, bar.w, bar.h);
      if (c.id === s.shown) { g.strokeStyle = '#0f172a'; g.lineWidth = 1.5; g.strokeRect(bar.x - 1, bar.y - 1, bar.w + 2, bar.h + 2); }
      out.push(bar);
    }
    g.strokeStyle = '#7c3aed'; g.lineWidth = 1.5;
    for (const gr of groups) {
      const sg = segs.find(x => x.ch === gr.chrom); if (!sg) continue;
      const a = posOf(sg, gr.start), b = Math.max(a + 2, posOf(sg, gr.end));
      if (sg.vert) g.strokeRect(sg.q1 + 0.5, a - 2.5, 7, b - a + 5); else g.strokeRect(a - 2.5, 0.75, b - a + 5, 13.5);
    }
    el.setAttribute('data-groups', String(groups.length));
    bars.current = out;
  }, [w, segs, H, open, barKey]); // eslint-disable-line react-hooks/exhaustive-deps

  // a read-depth scan's whole genome: Ctrl / ⌘ + wheel or a pinch over it does not zoom the page (nothing to zoom here: a click opens a chromosome)
  const scanPatient = !!cur && (isScan(cur.f) || !!cur.f.wcx || !!cur.f.seq);
  useEffect(() => {
    const el = box.current; if (!el || !scanPatient) return;
    const f = (e: WheelEvent) => { if (e.ctrlKey || e.metaKey) e.preventDefault(); };
    el.addEventListener('wheel', f, { passive: false });
    return () => el.removeEventListener('wheel', f);
  }, [open, !!cur, chromPanel, scanPatient]); // eslint-disable-line react-hooks/exhaustive-deps

  if (!cur) return null;
  const name = cur.x.name, male = s.sex[key] === 'male';
  if (!open) return (
    <button onClick={onToggle} data-cgh-genome-strip className="mx-4 mt-3 block w-[calc(100%-2rem)] text-left px-5 py-1.5 bg-white border border-slate-200 rounded-xl shadow-sm text-xs font-semibold text-slate-800 hover:border-accent-300"
      title="Show the whole genome of this patient (folds the call window)">▸ Whole genome — {name}</button>
  );
  /** the chromosome under the pointer: along its position axis (and, vertical, across its column and bars) */
  const segAt = (x: number, y: number) => segs.find(sg => sg.vert
    ? x >= sg.q0 - 3 && x <= sg.q1 + VBARS + 3 && y >= sg.p0 - 3 && y <= sg.p1 + 3
    : x >= sg.p0 - GAP / 2 && x <= sg.p1 + GAP / 2);
  const barAt = (x: number, y: number) => bars.current.find(b => x >= b.x - 1 && x <= b.x + b.w + 1 && y >= b.y - 1 && y <= b.y + b.h + 1);
  const onMove = (e: React.MouseEvent) => {
    const rc = e.currentTarget.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    const b = barAt(x, y);
    if (b) { setHover({ x, y, title: `${b.c.sample}${b.c.fromProbes ? ' · probe call' : ''}`, lines: callLines(s, b.c) }); return; }
    const sg = segAt(x, y), q = sg && pr?.p.byChrom.get(sg.ch);
    const across = sg ? (sg.vert ? x : y) : 0, along = sg ? (sg.vert ? y : x) : 0;
    if (!sg || !q || !dots || across < Math.min(sg.q0, sg.q1) - 2 || across > Math.max(sg.q0, sg.q1) + 2) { setHover(null); return; }
    // the nearest probe drawn within 6 px (the probes of ± 3 px of the pointer along the chromosome)
    const bpx = sg.to / (sg.p1 - sg.p0), bp = (along - sg.p0) * bpx;
    let best = -1, bd = 36;
    for (let i = lowerBound(q.start, bp - 3 * bpx); i < q.start.length && q.start[i] <= bp + 3 * bpx; i++) {
      const v = q.lr[i]; if (Number.isNaN(v)) continue;
      const [px, py] = xyOf(sg, (q.start[i] + q.end[i]) / 2, v, S), d2 = (px - x) ** 2 + (py - y) ** 2;
      if (d2 < bd) { bd = d2; best = i; }
    }
    if (best < 0) { setHover(null); return; }
    const [px, py] = xyOf(sg, (q.start[best] + q.end[best]) / 2, q.lr[best], S);
    setHover({ x: px, y: py, dot: [px, py], title: gw ? `pool of ${(q as PooledChrom).n[best]} bins` : q.name[best] || 'probe', lines: [`${sg.ch}:${fmt(q.start[best])}-${fmt(q.end[best])} · ${gw ? 'mean ratio (log2)' : 'log ratio'} ${q.lr[best].toFixed(3)}${Math.abs(q.lr[best]) > S ? ` (beyond ±${S})` : ''}`] });
  };
  const onClick = (e: React.MouseEvent) => {
    const rc = e.currentTarget.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    const b = barAt(x, y);
    // a call's bar (its tip shows on hover) opens the call, in every view; elsewhere a chromosome opens its view
    if (b) { cgh.setShown(b.c.id); onOpen(b.c, cur.f); return; }
    if (chrom || !probesOk) return;
    const sg = segAt(x, y); if (sg) { setChrom(sg.ch); setHover(null); }
  };
  const step = (d: number) => setChrom(c => CHS[(CHS.indexOf(c!) + d + CHS.length) % CHS.length]);
  const lay = s.view.layout;
  return (
    <div className={cmp ? 'mx-3 mt-2 pb-1 bg-white border-2 rounded-lg' : 'mx-4 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2'} style={cmp ? { borderColor: `${cmp.color}80` } : undefined} data-cgh-genome={only ?? ''}>
      <div className={`${cmp ? 'px-2' : 'px-5'} pt-2 flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600`}>
        {cmp ? cmp.head : <button onClick={onToggle} className="text-xs font-semibold text-slate-900 hover:text-accent-700" title="Fold the whole genome">▾ Whole genome</button>}
        {cmp ? null : !s.sample && all.length > 1
          ? <select value={key} onChange={e => setPick(e.target.value)} aria-label="Patient" data-cgh-genome-pick className="h-6 rounded border border-slate-200 bg-white text-[12px] font-semibold outline-none cursor-pointer">{all.map(a => <option key={a.x.key} value={a.x.key}>{a.x.name}</option>)}</select>
          : <span className="text-sm font-bold text-slate-900">{name}</span>}
        {chrom && <span className="inline-flex items-center gap-1">
          <button className={BTN} onClick={() => setChrom(null)} title="Back to all chromosomes">whole genome</button>
          <button className={BTN} onClick={() => step(-1)} title="Previous chromosome" aria-label="Previous chromosome">←</button>
          <span className="font-semibold text-slate-900 text-xs">{chrom}</span>
          <button className={BTN} onClick={() => step(1)} title="Next chromosome" aria-label="Next chromosome">→</button></span>}
        {!chrom && probesOk && !cmp && <span className="inline-flex rounded border border-slate-200 overflow-hidden" role="group" aria-label="Layout" data-cgh-layout title="Chromosomes side by side (position across), or as columns (position down from pter, log ratio across); kept as a setting. A chromosome's own view stays horizontal.">
          {(['horizontal', 'vertical'] as const).map(v => <button key={v} onClick={() => cgh.setView({ layout: v })} aria-pressed={lay === v} className={`h-6 px-1.5 text-[11px] ${lay === v ? 'bg-accent-50 text-accent-700 font-semibold' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>{v}</button>)}</span>}
        {probesOk && !(chromPanel && pr) && <DotsToggle U={U} />}
        {!(chromPanel && pr) && (!probesOk
          ? <Legend data-cgh-calls-only><span>calls only</span><BarSwatches />
              <Info label="Whole genome: calls only" section="drawing"><div>No probe file for this patient: its calls (as listed) are drawn as bars over the chromosomes, to scale.</div><div>Click a bar to open the call.</div></Info></Legend>
          : <Legend data-cgh-genome-legend>{gw ? <span data-cgh-pool title={`For the drawing only: bins pooled in fixed blocks of ${binSizeText(gw)}, each point the mean of its bins with a value ${wx ? ' (a block with under a fifth of its bins valued is left out). The calls are WisecondorX\'s and use every bin.' : ' (bins of varying size: a block with one valued bin is kept). The calls use every bin.'}`}>bins pooled per {binSizeText(gw)}</span> : null}<DotSwatches wgs={wl} /><BarSwatches probeCalls={!wx || events.length > 0} U={U} />{!gw && <Swatch kind="line" color="#1e3a8a" label="median" title="The median of each pixel line" />}{groups.length > 0 && <Swatch kind="box" color="#7c3aed" label="CNV group" />}
              <Info label="Whole genome" section="drawing">
                <div>Click a chromosome: its {U.many}. Click a call bar: the call.</div>
                {wl ? <div>Dots: {gw ? `pools of bins (${binSizeText(gw)}, the mean of each block; for the drawing only), ` : ''}black within ±0.2, blue above, red below. Bars: {wx ? <>WisecondorX's calls as listed (loss / gain){events.length ? ', and the page\'s own bin calls' : ''}</> : 'the bin calls (the page\'s, loss / gain)'}.</div>
                  : <div>Dots: black within ±0.2, green above, red below. Bars: the calls listed (loss / gain) and the {U.one} calls.</div>}
                <div>Clipped at ±{S}: a {U.one} beyond is a triangle at the edge (▲▼). The range buttons are left of the axis.</div>
                {vert && <div>Vertical: position down from pter, log ratio across.</div>}
                {male && <div>Male: X and Y near −1 (one copy against a reference of two), not normalised.</div>}
              </Info></Legend>)}
      </div>
      {chromPanel && pr ? <CghProbePanel key={`${key}|${chrom}`} at={{ sampleKey: key, chrom }} chromLen={chromLength(build, chrom) ?? 0} win={cmp?.win} onWin={cmp?.onWin} segs={cgh.probeCallsOf(key)?.segs.get(chrom)} getBands={loadersFor(build).getCytobands}
        calls={[...calls, ...events].filter(c => c.chrom === chrom)} onCall={c => { cgh.setShown(c.id); onOpen(c, cur.f); }} />
      : <div ref={box} className="relative mt-1 mx-1 select-none cursor-pointer" onMouseMove={onMove} onMouseLeave={() => setHover(null)} onClick={onClick}>
        <canvas ref={base} role="img" aria-label={`${cur?.x.name ?? ''}: ${chrom ?? 'whole genome'} log ratios, ${calls.length} calls listed`} style={{ width: '100%', height: H, display: 'block' }} data-cgh-genome-probes data-layout={vert ? 'vertical' : 'horizontal'} />
        <canvas ref={top} aria-hidden="true" style={{ width: '100%', height: H, display: 'block', position: 'absolute', inset: 0 }} />
        {probesOk && segs.length > 0 && <LrScale U={U} wgs={wl} top={vert ? Math.max(0, segs[0].p1 - lrScaleH(S)) : PT + Math.max(0, (PH - lrScaleH(S)) / 2)} />}
        {hover?.dot && <div className="absolute pointer-events-none rounded-full border-2 border-slate-900" style={{ left: hover.dot[0] - 4, top: hover.dot[1] - 4, width: 8, height: 8 }} />}
        {hover && <CghTip x={hover.x} y={hover.y} w={w} title={hover.title} lines={hover.lines} />}
      </div>}
    </div>
  );
}
