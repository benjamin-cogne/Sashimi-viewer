/**
 * The probes' log ratios around the call drawn (CGH_Log_Ratio.txt of its patient), above the browser: one dot per probe
 * of the visible window (black within ±0.2, green above, red below), a moving median, the call shaded with its mean log
 * ratio. Its window (zoom / pan buttons, slider, drag, Ctrl / ⌘ + wheel) is the call view's: held by the page and shared
 * with the browser below (`link`), whose tracks lie on the same x-axis under the plot (CghCallView in CnvReadsTrack.tsx);
 * this panel carries the only ideogram and the only position / zoom controls. Without a call (`at`), the same drawing is
 * the whole genome panel's chromosome view, with its own window and the
 * chromosome's call bars above (`calls`, a click opens one through `onCall`). Under the plot, the chromosome's ideogram
 * (`getBands`: the cytogenetic bands of the build, drawn with the SV browser's stains) with the window boxed; a click or a
 * drag on it moves the window.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { cgh, useCgh } from './cnvStore';
import { STAIN } from './SvGenomeBrowser';
import type { Cytoband } from './svNomenclature';
import { callLines, CghTip, clipMark, lrAxis, lrLabel, LrScale, lrScaleH, DotsToggle, BTN, DotSwatches, BarSwatches } from './CnvGenome';
import { Info, Legend, Swatch } from './CnvInfo';
import type { CghCnv } from './cnvIntervals';
import { meanIn, visible, runningMedian, lowerBound } from './cnvProbes';
import type { ProbeSeg } from './cnvSegment';
import { isScan, unitOfKey } from './cnvProbeOnly';
import { POOL_CALL, POOL_CHROM, POOL_MEDIAN, poolWidth, wcxWindow, binSizeText, WCX, type PooledChrom } from './cnvWisecondor';

/** L: the left margin, holding the log-ratio range buttons and the axis labels (as the whole genome's) */
const H0 = 190, H_COMPACT = 118, L = 60, R = 8, T0 = 8, B = 20, THR = 0.2, MIN_SPAN = 20_000;
/** a tick's label; under 1 kb per tick (reached from the browser's zoom) the kb keep the decimals that tell the ticks apart */
export const fmtPos = (bp: number, step: number) => (step >= 1e6 ? `${(bp / 1e6).toFixed(0)} Mb` : step >= 1e5 ? `${(bp / 1e6).toFixed(1)} Mb` : step >= 1e4 ? `${(bp / 1e6).toFixed(2)} Mb` : `${(bp / 1e3).toFixed(step >= 1e3 ? 0 : step >= 100 ? 1 : step >= 10 ? 2 : 3)} kb`);

/** the margin each side of a call: half its size, at least 100 kb (this panel and the browser below open on it) */
export const callMargin = (c: CghCnv) => Math.max((c.end - c.start) / 2, 100_000);
const around = (c: CghCnv): [number, number] => { const pad = callMargin(c); return [Math.max(0, c.start - pad), c.end + pad]; };

/** `segs`: the chromosome's segments from the probe calls (cnvSegment.ts), drawn as a thin purple line */
type Bar = { x: number; y: number; w: number; h: number; c: CghCnv };
/** the plot's left and right margins, and the window a call opens on: for a track drawn under it on the same x-axis (CnvReadsTrack.tsx) */
export const PLOT_L = L, PLOT_R = R;
export const callWindow = (c: CghCnv): [number, number] => around(c);
/**
 * The wheel over a plot of this x-axis (`el`: the plot's box). Ctrl / ⌘ + wheel (a pinch on a trackpad comes so) zooms
 * around the pointer and is kept from the page. `gestures` (a read-depth scan's plots): the zoom follows the wheel's
 * amount (a notch of 100 is the ×1.25 of an array's panel) and a sideways swipe or Shift + wheel moves the window, as
 * in the SV browser's call window. A plain vertical wheel is left to the page.
 */
export function plotWheel(e: WheelEvent, el: HTMLElement, v: { from: number; to: number; len: number; w: number; setWin: (w: [number, number]) => void }, gestures: boolean) {
  const { from, to, len, w } = v, unit = e.deltaMode === 1 ? 33 : e.deltaMode === 2 ? 400 : 1;
  if (!w) return;
  if (e.ctrlKey || e.metaKey) {
    e.preventDefault();
    const x = e.clientX - el.getBoundingClientRect().left;
    const bp = from + ((Math.max(L, Math.min(w - R, x)) - L) / (w - L - R)) * (to - from), k = gestures ? Math.exp(Math.max(-300, Math.min(300, e.deltaY * unit)) * 0.0022) : e.deltaY > 0 ? 1.25 : 0.8;
    let a = bp - (bp - from) * k, b = bp + (to - bp) * k;
    if (b - a < MIN_SPAN) return; if (b - a > len) { a = 0; b = len; }
    const sh = a < 0 ? -a : b > len ? len - b : 0; v.setWin([Math.round(a + sh), Math.round(b + sh)]);
  } else if (gestures && (Math.abs(e.deltaX) > Math.abs(e.deltaY) || e.shiftKey)) {
    e.preventDefault();
    const dx = (e.shiftKey && !e.deltaX ? e.deltaY : e.deltaX) * unit, span = to - from;
    const a = Math.max(0, Math.min(len - span, from + (dx / (w - L - R)) * span));
    v.setWin([Math.round(a), Math.round(a + span)]);
  }
}
/** a window kept on the chromosome (`len`), at least the plot's smallest span wide */
export function clampWindow(a: number, b: number, len: number): [number, number] {
  let s = Math.max(MIN_SPAN, b - a); s = Math.min(s, len);
  const x = Math.round(Math.max(0, Math.min(len - s, (a + b) / 2 - s / 2)));
  return [x, x + Math.round(s)];
}
/** the call view's shared window, as the page hands it to its plots: the window the "call" button returns to, and the
 * plots' side margins (px, beyond the panel's own) that put their data area over the browser's */
export type CallLink = { home: () => [number, number]; inset: { l: number; r: number } };
/** `win`, `onWin`: the window held by the parent (a track under the plot follows it); without them the panel keeps its own.
 * `link`: the window is also the browser's below */
export function CghProbePanel({ c, at, chromLen, segs, calls, onCall, getBands, win: winProp, onWin, link, compact }: { c?: CghCnv; at?: { sampleKey: string; chrom: string }; chromLen: number; segs?: ProbeSeg[]; calls?: CghCnv[]; onCall?: (c: CghCnv) => void; getBands?: (chrom: string) => Promise<Cytoband[]>; win?: [number, number]; onWin?: (w: [number, number]) => void; link?: CallLink;
  /** one track of the stacked comparison (CnvCompare.tsx): this line instead of the controls and the legend, a lower plot */
  compact?: React.ReactNode }) {
  const sk = c?.sampleKey ?? at?.sampleKey ?? '', chrom = c?.chrom ?? at?.chrom ?? '';
  // call bars above the plot: file calls (loss red, gain blue), then probe calls (purple)
  const T = calls ? T0 + 22 : T0, H = (compact ? H_COMPACT : H0) + T - T0;
  // a WisecondorX patient (its file as the store holds it: a segments file can be added meanwhile): its bins pooled in fixed blocks for the
  // drawing (50 kb around a call, 100 kb on a chromosome), the raw bins kept for the grey dots, the z-score lane and the means
  const s0 = useCgh(), wx = s0.files.find(f => f.wcx && f.samples.some(x => x.key === sk)), wl = wx ?? s0.files.find(f => f.seq && f.samples.some(x => x.key === sk)), pw = wl && !s0.view.wgsRaw ? poolWidth(c ? POOL_CALL : POOL_CHROM, wx ? wx.wcx!.bin : cgh.binSize(sk)) : 0;
  // read on first view (61k probes: some tens of ms), then kept
  const gen = cgh.probeGen(sk), raw = useMemo(() => cgh.probes(sk)?.byChrom.get(chrom) ?? null, [sk, chrom, gen]); // eslint-disable-line react-hooks/exhaustive-deps
  const p = useMemo(() => (pw && raw ? cgh.pooled(sk, pw)?.get(chrom) ?? null : raw), [sk, chrom, gen, raw, pw]); // eslint-disable-line react-hooks/exhaustive-deps
  // the wide window of a WisecondorX call (10 Mb on whole megabases): the "context" button
  const context = c && wl ? wcxWindow(c, chromLen) : null;
  const home = (): [number, number] => (c ? link?.home() ?? around(c) : [0, chromLen]);
  const [ownWin, setOwnWin] = useState<[number, number]>(() => (c ? around(c) : [0, chromLen]));
  const win = winProp ?? ownWin, setWin = onWin ?? setOwnWin;
  const bars = useRef<Bar[]>([]), drag = useRef<{ x: number; from: number; to: number; moved: boolean } | null>(null);
  const [w, setW] = useState(0);
  const [hover, setHover] = useState<{ x: number; y: number; i: number } | null>(null);
  const [callTip, setCallTip] = useState<{ x: number; y: number } | null>(null);
  const [barTip, setBarTip] = useState<{ x: number; y: number; c: CghCnv } | null>(null);
  const s = useCgh(), dots = s.view.dots, k = pw ? POOL_MEDIAN : s.view.median;
  // a read-depth scan's patient (bins): the plot takes the call window's gestures; its chromosome view, when the depth
  // comes from the index, has its own log-ratio range (±0.2 by default). An array's panel is as it was
  const scanFile = s.files.find(f => isScan(f) && f.samples.some(x => x.key === sk)), isScanPatient = !!scanFile;
  const ownScale = !c && scanFile?.scan?.source === 'index', wgsScale = !!wl && !c, CLIP = ownScale ? s.view.scanChromScale : wgsScale ? s.view.wgsScale : s.view.scale;
  // the plots of a patient whose points are bins take the call window's gestures; a WisecondorX patient's points are blue above, red below (as its calls)
  // so do the plots that share the browser's window (its gestures)
  const gest = isScanPatient || !!wl || !!link, UP = wl ? '#2563eb' : '#16a34a', DOWN = '#dc2626';
  // the z-score lane under the call window (the raw bins' z-scores, as the bins file gives them)
  const zl = !!wx && !!c && !!raw?.z, ZH = 64, ZG = 8, HC = H + (zl ? ZG + ZH : 0);
  const box = useRef<HTMLDivElement>(null), cv = useRef<HTMLCanvasElement>(null), zone = useRef<HTMLDivElement>(null);
  const bands = useBands(getBands, chrom);
  useEffect(() => {
    const el = box.current; if (!el) return;
    const ro = new ResizeObserver(() => setW(el.clientWidth)); ro.observe(el); setW(el.clientWidth);
    return () => ro.disconnect();
  }, []);
  const len = Math.max(chromLen, p ? p.end[p.end.length - 1] ?? 0 : 0);
  const [from, to] = win, span = to - from;
  const xOf = (bp: number) => L + ((bp - from) / span) * (w - L - R);
  const yOf = (v: number) => T + ((CLIP - Math.max(-CLIP, Math.min(CLIP, v))) / (2 * CLIP)) * (H - T - B);
  const cs = c?.start ?? 0, ce = c?.end ?? 0;
  const fileMean = c?.logRatio ?? null, probeMean = useMemo(() => ((raw ?? p) && c ? meanIn((raw ?? p)!, cs, ce) : { mean: null, n: 0 }), [p, raw, cs, ce]); // eslint-disable-line react-hooks/exhaustive-deps
  const idx = useMemo(() => (p ? visible(p, from, to, k) : []), [p, from, to, k]);
  // a WisecondorX patient: the window's bins left out by the mask of the centromeres and heterochromatin (said above the plot: an empty stretch is explained)
  const maskedN = useMemo(() => (wx ? cgh.maskedIn(sk, chrom, Math.floor(from) + 1, Math.ceil(to)) : 0), [wx, sk, chrom, gen, from, to]); // eslint-disable-line react-hooks/exhaustive-deps
  const med = useMemo(() => (p ? runningMedian(idx.map(i => p.lr[i]), k) : []), [p, idx, k]);

  useEffect(() => {
    const el = cv.current; if (!el || !w || !p) return;
    const t0 = performance.now(), dpr = window.devicePixelRatio || 1;
    el.width = Math.round(w * dpr); el.height = Math.round(HC * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, HC);
    g.font = '10px Inter, ui-sans-serif, system-ui, sans-serif'; g.textBaseline = 'middle';
    // the call: shaded, its mean log ratio a segment
    const a = c ? Math.max(L, xOf(cs)) : 0, b = c ? Math.min(w - R, xOf(ce)) : 0;
    if (b > a) { g.fillStyle = 'rgba(250, 204, 21, 0.16)'; g.fillRect(a, T, Math.max(1, b - a), H - T - B); }
    // grid: 0 and the axis' lines; the thresholds ±0.2 dashed
    const ax = lrAxis(CLIP);
    for (const v of ax.lines) {
      g.strokeStyle = v === 0 ? '#94a3b8' : '#e2e8f0'; g.lineWidth = 1; g.beginPath(); g.moveTo(L, Math.round(yOf(v)) + 0.5); g.lineTo(w - R, Math.round(yOf(v)) + 0.5); g.stroke();
    }
    g.setLineDash([4, 3]); g.strokeStyle = '#64748b';
    for (const v of [THR, -THR]) { g.beginPath(); g.moveTo(L, Math.round(yOf(v)) + 0.5); g.lineTo(w - R, Math.round(yOf(v)) + 0.5); g.stroke(); }
    g.setLineDash([]);
    g.fillStyle = '#64748b'; g.textAlign = 'right';
    for (const v of ax.labels) g.fillText(lrLabel(v), L - 4, Math.min(H - B - 4, Math.max(T + 4, yOf(v))));
    // x ticks: a round step giving 4 to 10 ticks
    const tick = span / 6, mag = 10 ** Math.floor(Math.log10(tick)), step = [1, 2, 5, 10].map(m => m * mag).find(s => span / s <= 8) ?? 10 * mag;
    g.textAlign = 'center'; g.fillStyle = '#64748b'; g.strokeStyle = '#cbd5e1';
    for (let t = Math.ceil(from / step) * step; t <= to; t += step) {
      const x = Math.round(xOf(t)) + 0.5; g.beginPath(); g.moveTo(x, H - B); g.lineTo(x, H - B + 3); g.stroke(); g.fillText(fmtPos(t, step), x, H - B + 10);
    }
    g.strokeStyle = '#cbd5e1'; g.strokeRect(L + 0.5, T + 0.5, w - L - R - 1, H - T - B - 1);
    g.save(); g.beginPath(); g.rect(L, T, w - L - R, H - T - B); g.clip();
    // probes: smaller dots when dense
    const inside = idx.filter(i => p.start[i] >= from && p.start[i] <= to).length, r = inside > (w - L - R) * 1.5 ? 1.2 : inside > (w - L - R) / 3 ? 1.8 : 2.4;
    // a WisecondorX call window: every raw bin of the window in light grey, under the pooled points
    let rawN = 0;
    if (dots && pw && c && raw) {
      g.fillStyle = '#cbd5e1';
      for (let i = lowerBound(raw.start, from - (raw.end[0] - raw.start[0])); i < raw.start.length && raw.start[i] <= to; i++) {
        const v = raw.lr[i]; if (Number.isNaN(v)) continue;
        g.fillRect(xOf((raw.start[i] + raw.end[i]) / 2) - 1, yOf(v) - 1, 2, 2); rawN++;
      }
    }
    if (dots) for (const i of idx) {
      const v = p.lr[i], x = xOf((p.start[i] + p.end[i]) / 2);
      g.fillStyle = v > THR ? UP : v < -THR ? DOWN : '#111827';
      g.beginPath();
      // beyond the range: a triangle at the edge, pointing out
      if (v > CLIP) clipMark(g, x, T + 0.5, 'u'); else if (v < -CLIP) clipMark(g, x, H - B - 0.5, 'd'); else g.arc(x, yOf(v), r, 0, 2 * Math.PI);
      g.fill();
    }
    // the moving median (dark blue), then the call's mean on top
    g.strokeStyle = '#1e3a8a'; g.lineWidth = 1.6; g.beginPath();
    idx.forEach((i, j) => { const x = xOf((p.start[i] + p.end[i]) / 2), y = yOf(med[j]); if (j) g.lineTo(x, y); else g.moveTo(x, y); });
    g.stroke();
    const m = fileMean ?? probeMean.mean;
    if (m != null && b > a) { g.strokeStyle = '#ea580c'; g.lineWidth = 3; g.beginPath(); g.moveTo(a, yOf(m)); g.lineTo(b, yOf(m)); g.stroke(); }
    // WisecondorX's own segments, when its segments file was given: a thin teal line
    const wsegs = wx?.wcx?.segs?.get(chrom);
    if (wsegs) {
      g.strokeStyle = '#0f766e'; g.lineWidth = 1.5; g.beginPath();
      for (const sg of wsegs) { if (sg.end < from || sg.start > to) continue; const y = yOf(sg.mean); g.moveTo(Math.max(L, xOf(sg.start)), y); g.lineTo(Math.min(w - R, xOf(sg.end)), y); }
      g.stroke();
    }
    // the segments' means on top (over the median and the call's mean): a step where the probe calls cut
    if (segs) {
      g.strokeStyle = '#a21caf'; g.lineWidth = 1.5; g.beginPath();
      for (const sg of segs) { if (sg.end < from || sg.start > to) continue; const y = yOf(sg.mean); g.moveTo(Math.max(L, xOf(sg.start)), y); g.lineTo(Math.min(w - R, xOf(sg.end)), y); }
      g.stroke();
    }
    g.restore();
    // the call bars (chromosome view)
    const out: Bar[] = [];
    if (calls) for (const x of calls) {
      if (x.end < from || x.start > to) continue;
      const a0 = Math.max(L, xOf(x.start)), b0 = Math.min(w - R, Math.max(xOf(x.start) + 2, xOf(x.end)));
      const bar = x.fromProbes ? { x: a0, y: 16, w: b0 - a0, h: 7, c: x } : { x: a0, y: 4, w: b0 - a0, h: 9, c: x };
      g.fillStyle = x.fromProbes ? '#a21caf' : x.kind === 'loss' ? '#dc2626' : '#2563eb'; g.fillRect(bar.x, bar.y, bar.w, bar.h);
      if (x.id === s.shown) { g.strokeStyle = '#0f172a'; g.lineWidth = 1.5; g.strokeRect(bar.x - 1, bar.y - 1, bar.w + 2, bar.h + 2); }
      out.push(bar);
    }
    bars.current = out;
    // the z-score lane: one bar per raw bin (blue z ≥ 3, red z ≤ −3, grey between), clipped at −8 and +20
    if (zl && raw?.z) {
      const z0 = H + ZG, zb = z0 + ZH * 0.68, k = (ZH * 0.68 - 2) / 20, bw = Math.max(1.2, Math.min(4, ((raw.end[0] - raw.start[0] + 1) / span) * (w - L - R) - 0.5));
      g.strokeStyle = '#cbd5e1'; g.lineWidth = 1; g.strokeRect(L + 0.5, z0 + 0.5, w - L - R - 1, ZH - 1);
      g.fillStyle = '#64748b'; g.textAlign = 'right'; g.fillText('z', L - 4, z0 + ZH / 2);
      g.strokeStyle = '#94a3b8'; g.beginPath(); g.moveTo(L, Math.round(zb) + 0.5); g.lineTo(w - R, Math.round(zb) + 0.5); g.stroke();
      g.setLineDash([3, 4]); for (const v of [3, -3]) { const y = Math.round(zb - v * k) + 0.5; g.beginPath(); g.moveTo(L, y); g.lineTo(w - R, y); g.stroke(); } g.setLineDash([]);
      g.save(); g.beginPath(); g.rect(L, z0, w - L - R, ZH); g.clip();
      for (let i = lowerBound(raw.start, from - (raw.end[0] - raw.start[0])); i < raw.start.length && raw.start[i] <= to; i++) {
        const z = raw.z[i]; if (Number.isNaN(z)) continue;
        const h = Math.max(-8, Math.min(20, z)) * k;
        g.fillStyle = z >= 3 ? '#2563eb' : z <= -3 ? '#dc2626' : '#cbd5e1';
        g.fillRect(xOf((raw.start[i] + raw.end[i]) / 2) - bw / 2, Math.min(zb, zb - h), bw, Math.abs(h));
      }
      g.restore();
    }
    el.setAttribute('data-raw', String(rawN));
    el.setAttribute('data-drawn', String(inside)); el.setAttribute('data-dots', String(dots)); el.setAttribute('data-ms', (performance.now() - t0).toFixed(0));
  }, [w, p, raw, from, to, idx, med, cs, ce, fileMean, probeMean.mean, segs, CLIP, calls, s.shown, dots, zl, wx]); // eslint-disable-line react-hooks/exhaustive-deps

  // Ctrl / ⌘ + wheel: zoom around the pointer (a plain wheel still scrolls the page). A read-depth scan's plot takes the
  // gestures of the call window (the SV browser's): Ctrl / ⌘ + wheel or a pinch zooms in proportion, a sideways swipe or
  // Shift + wheel moves, over the plot and its ideogram; these do not reach the page, a plain vertical wheel does
  const live = useRef({ from, to, len, w, setWin }); live.current = { from, to, len, w, setWin };
  useEffect(() => {
    const el = box.current, on = gest ? zone.current ?? el : el; if (!el || !on) return;
    const f = (e: WheelEvent) => plotWheel(e, el, live.current, gest);
    on.addEventListener('wheel', f, { passive: false });
    return () => on.removeEventListener('wheel', f);
  }, [!!p, gest]); // eslint-disable-line react-hooks/exhaustive-deps

  // an array's probes, a read-depth scan's bins
  const U = unitOfKey(s.files, sk), scan = U.one === 'bin';
  if (!p) return <div className="mx-5 mt-2 text-[11px] text-slate-500">{wx ? `Log ratio (bins): no bin on ${chrom} in this patient's bins file.` : scan ? `Log ratio (bins): no bin on ${chrom} in this patient's scan.` : `Log ratio (probes): no probe on ${chrom} in this patient's probe file.`}</div>;
  /** a window kept on the chromosome, at least MIN_SPAN wide */
  const go = (a: number, b: number) => { let s = Math.max(MIN_SPAN, b - a); s = Math.min(s, len); let x = Math.max(0, Math.min(len - s, (a + b) / 2 - s / 2)); x = Math.round(x); setWin([x, x + Math.round(s)]); };
  const mid = (from + to) / 2;
  const barAt = (x: number, y: number) => bars.current.find(b => x >= b.x - 1 && x <= b.x + b.w + 1 && y >= b.y - 1 && y <= b.y + b.h + 1);
  const onMove = (e: React.MouseEvent) => {
    const rc = e.currentTarget.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    setHover(null); setCallTip(null); setBarTip(null);
    // dragging: the window follows the pointer
    const d = drag.current;
    if (d && e.buttons & 1) { const dx = x - d.x; if (Math.abs(dx) > 3) d.moved = true; if (d.moved) { const sh = -dx * (d.to - d.from) / (w - L - R); go(d.from + sh, d.to + sh); } return; }
    const bb = barAt(x, y);
    if (bb) { setBarTip({ x, y, c: bb.c }); return; }
    if (x < L || x > w - R || y < T || y > H - B) return;
    if (!dots) { if (c && x >= xOf(cs) && x <= Math.max(xOf(cs) + 2, xOf(ce))) setCallTip({ x, y }); return; }
    // the nearest probe within 8 px (those of ± 8 px across); else, inside the call's shading, the call's tip
    const bpx = span / (w - L - R), bp = from + (x - L) * bpx;
    let lo = 0, hi = idx.length;
    while (lo < hi) { const m = (lo + hi) >> 1; if (p.start[idx[m]] < bp - 8 * bpx) lo = m + 1; else hi = m; }
    let best = -1, bd = 64;
    for (let j = lo; j < idx.length && p.start[idx[j]] <= bp + 8 * bpx; j++) {
      const i = idx[j], dx = xOf((p.start[i] + p.end[i]) / 2) - x, dy = yOf(p.lr[i]) - y;
      if (dx * dx + dy * dy < bd) { bd = dx * dx + dy * dy; best = i; }
    }
    if (best >= 0) setHover({ x: xOf((p.start[best] + p.end[best]) / 2), y: yOf(p.lr[best]), i: best });
    else if (c && x >= xOf(cs) && x <= Math.max(xOf(cs) + 2, xOf(ce))) setCallTip({ x, y });
  };
  const onDown = (e: React.MouseEvent) => { const rc = e.currentTarget.getBoundingClientRect(); drag.current = { x: e.clientX - rc.left, from, to, moved: false }; };
  const onClick = (e: React.MouseEvent) => {
    const moved = drag.current?.moved; drag.current = null; if (moved) return;
    const rc = e.currentTarget.getBoundingClientRect(), bb = barAt(e.clientX - rc.left, e.clientY - rc.top);
    if (bb && onCall) onCall(bb.c);
  };
  return (
    <div className="mx-5 mt-2" {...(c ? { 'data-cgh-probes': '' } : { 'data-cgh-chrom-probes': '' })}>
      {compact ? <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600" data-cgh-compact-head>{compact}</div>
      : <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600">
        {c && <span className="font-semibold text-slate-900 text-xs">Log ratio ({U.many})</span>}
        <span className="tabular-nums">{chrom}:{Math.round(from).toLocaleString('en-US')}-{Math.round(to).toLocaleString('en-US')}</span>
        <span className="inline-flex gap-1">
          <button className={BTN} title="Zoom out" aria-label="Zoom out" onClick={() => go(mid - span, mid + span)}>⊖</button>
          <button className={BTN} title="Zoom in" aria-label="Zoom in" onClick={() => go(mid - span / 4, mid + span / 4)}>⊕</button>
          <button className={BTN} title="Left by half the window" aria-label="Pan left" onClick={() => go(from - span / 2, to - span / 2)}>←</button>
          <button className={BTN} title="Right by half the window" aria-label="Pan right" onClick={() => go(from + span / 2, to + span / 2)}>→</button>
          <button className={BTN} onClick={() => setWin([0, len])}>whole chromosome</button>
          {c && <button className={BTN} title="Back to the call, centred, ± half its size (at least ± 100 kb; a gain a little wider, for its rebuilt chromosome): the window it opens on" onClick={() => setWin(home())} data-cgh-win-call>call</button>}
          {context && <button className={BTN} title="The call in its context: 10 Mb around it, on whole megabases (twice its size for a call over 5 Mb)" onClick={() => setWin(context)} data-cgh-win-context>context</button>}
        </span>
        <input type="range" min={0} max={Math.max(0, Math.round(len - span))} step={Math.max(1, Math.round(span / 50))} value={Math.round(from)} disabled={span >= len} onChange={e => { const a = Number(e.target.value); go(a, a + span); }}
          aria-label="Move along the chromosome" title="Move the window along the chromosome (also: drag the plot; Ctrl / ⌘ + wheel zooms)" className="w-32 accent-slate-500" data-cgh-pan />
        {pw ? <span data-cgh-pool title={`For the drawing only: the bins are pooled in fixed blocks of ${binSizeText(pw)} (each point the mean of its bins with a value; a block with under a fifth of its bins valued is left out). The dark blue line is the moving median of ${POOL_MEDIAN} pools. The calls, their ratio and z-score are WisecondorX's and use every bin.`}>pooled per {binSizeText(pw)} · median of {POOL_MEDIAN} pools</span> :
        <label className="inline-flex items-center gap-1" title={`Moving median over this many ${U.many} (dark blue line); 3 by default, shared by every ${U.one} plot of the page (kept as a setting)`}>median of
          <select value={k} onChange={e => cgh.setView({ median: Number(e.target.value) })} aria-label={`${U.Many} in the moving median`} className="h-6 rounded border border-slate-200 bg-white text-[11px] outline-none cursor-pointer">{[3, 7, 15].map(n => <option key={n}>{n}</option>)}</select> {U.many}</label>}
        <DotsToggle U={U} />
        {c && <span className="text-slate-500 tabular-nums" title={`The call's mean log ratio as ${scan ? 'its segment' : 'the file'} gives it (orange segment), and the mean of the ${U.many} it spans (their number in brackets)`} data-cgh-means>
          mean: {fileMean != null ? <>{c.fromProbes || c.id.startsWith('pc|') ? 'segment' : wx ? WCX : 'file'} <b className="text-slate-800">{fileMean.toFixed(2)}</b></> : 'none in the file'}{probeMean.mean != null ? <> · {U.many} <b className="text-slate-800">{probeMean.mean.toFixed(2)}</b> ({probeMean.n})</> : ''}</span>}
      </div>}
      {maskedN > 0 && <div className="mt-1 flex flex-wrap items-center gap-x-1.5 text-[11px] text-amber-900" data-cgh-cen-note>
        <span className="px-1.5 rounded border border-amber-300 bg-amber-50">{c && c.maskShare != null && !probeMean.n ? `The bins of this call are masked (centromere / heterochromatin bands): none is drawn nor counted here.` : `${maskedN.toLocaleString('en-US')} bin${maskedN > 1 ? 's' : ''} of this window ${maskedN > 1 ? 'are' : 'is'} masked (centromere / heterochromatin bands): not drawn.`}</span>
        <button type="button" className="text-accent-700 font-semibold hover:underline" data-cgh-cen-note-show title="Sets “Centromeres / heterochromatin” to shown, for every WisecondorX patient: every bin as the file gives it" onClick={() => cgh.setCenMask(false)}>show them</button>
      </div>}
      {!compact && <div className="mt-1"><Legend data-cgh-probe-legend>
        {pw && c ? <Swatch color="#cbd5e1" label={`${wx?.wcx?.bin ? binSizeText(wx.wcx.bin) : 'raw'} bins`} title="Every bin of the window, as the bins file gives it" /> : null}<DotSwatches wgs={!!wl} pooled={pw ? binSizeText(pw) : undefined} />{calls && <BarSwatches probeCalls={!wx || !!segs} U={U} />}<Swatch kind="line" color="#1e3a8a" label="median" title={pw ? `Moving median of ${k} pools` : `Moving median of ${k} ${U.many}`} />
        {c && <Swatch kind="area" color="rgba(250, 204, 21, 0.3)" label="call" title="The call, shaded" />}{c && <Swatch kind="line" color="#ea580c" label="call mean" title={`The call's mean log ratio (${scan ? "its segment's" : "the file's, else the probes'"})`} />}
        {segs && <Swatch kind="line" color="#a21caf" label="segments" title={`The segments of the ${U.one} calls (the page's segmentation)`} />}{wx?.wcx?.segs && <Swatch kind="line" color="#0f766e" label={`${WCX} segments`} title="The segments of WisecondorX's segments file, at their ratio" />}{zl && <Swatch kind="bar" color="#2563eb" label="z ≥ 3" title="z-score lane under the plot: one bar per bin, blue at 3 and above, red at −3 and below, grey between (dashed lines at ±3; clipped at −8 and +20)" />}{zl && <Swatch kind="bar" color="#dc2626" label="z ≤ −3" />}<Swatch kind="dash" color="#64748b" label="±0.2" />
        <Info label={c ? `Log ratio (${U.many})` : 'Chromosome view'} section="drawing">
          {wl ? <div>{pw ? `Each point is a pool of bins (fixed blocks of ${binSizeText(pw)}, the mean of the bins with a value; for the drawing only)` : 'Each bin of the window a dot'}: black within ±0.2 (dashed), blue above, red below{pw && c ? '; the raw bins in light grey' : ''}; the dark blue line is the moving median{pw ? ` of ${POOL_MEDIAN} pools` : ''}.{zl ? ' Under the plot, the z-score of each bin as WisecondorX gives it.' : ''}</div>
            : <div>Each {U.one} of the window a dot: black within ±0.2 (dashed), green above, red below; the dark blue line is the moving median.</div>}
          {c ? <div>The call is shaded, its mean log ratio an orange segment. {link ? ' One window with the genes below: moving or zooming either moves both, and a gene lies under its ' + U.many + '.' : ''}</div> : <div>Click a call bar to open the call.</div>}
          {segs && <div>Purple: the {U.one}-call segments.</div>}
          <div>Clipped at ±{CLIP}: a {U.one} beyond is a triangle at the edge (▲▼). Drag the plot or the ideogram to move; Ctrl / ⌘ + wheel zooms{gest ? ' (a pinch too); a sideways swipe or Shift + wheel moves' : ''}.</div>
        </Info></Legend></div>}
      <div ref={zone} style={link ? { marginLeft: link.inset.l, marginRight: link.inset.r } : undefined}>
      <div ref={box} className={`relative mt-1 select-none ${barTip ? 'cursor-pointer' : 'cursor-grab'}`} onMouseMove={onMove} onMouseDown={onDown} onClick={onClick} onMouseLeave={() => { setHover(null); setCallTip(null); setBarTip(null); drag.current = null; }} data-cgh-probe-plot>
        <canvas ref={cv} role="img" aria-label={`${chrom}:${Math.round(from).toLocaleString('en-US')}-${Math.round(to).toLocaleString('en-US')}, log ratios of the ${U.many}${c ? `, the call shaded (mean ${c.logRatio?.toFixed(2) ?? 'not given'})` : ''}`} style={{ width: '100%', height: HC, display: 'block' }} />
        <LrScale U={U} own={ownScale} wgs={wgsScale} top={T + Math.max(0, (H - T - B - lrScaleH(CLIP, ownScale)) / 2)} />
        {hover && <div className="absolute z-10 pointer-events-none rounded border border-slate-300 bg-white/95 shadow px-1.5 py-0.5 text-[11px] text-slate-800 whitespace-nowrap"
          style={{ left: Math.min(hover.x + 8, Math.max(0, w - 210)), top: Math.max(0, Math.min(hover.y - 30, H - 44)) }} data-cgh-probe-tip>
          <div className="font-semibold">{pw ? `pool of ${(p as PooledChrom).n[hover.i]} bins` : p.name[hover.i] || U.one}</div>
          <div className="tabular-nums">{chrom}:{p.start[hover.i].toLocaleString('en-US')}-{p.end[hover.i].toLocaleString('en-US')} · {pw ? 'mean ratio (log2)' : 'log ratio'} <b>{p.lr[hover.i].toFixed(3)}</b>{Math.abs(p.lr[hover.i]) > CLIP ? ` (beyond ±${CLIP})` : ''}</div>
        </div>}
        {barTip && <CghTip x={barTip.x} y={barTip.y} w={w} title={`${barTip.c.sample}${barTip.c.fromProbes ? ' · probe call' : ''}`} lines={callLines(s, barTip.c)} />}
        {callTip && c && <CghTip x={callTip.x} y={callTip.y} w={w} title={`${c.sample} · ${c.fromProbes ? 'probe call (from probes)' : 'call'}`} lines={callLines(s, c)} />}
        {hover && <div className="absolute pointer-events-none rounded-full border-2 border-slate-900" style={{ left: hover.x - 4, top: hover.y - 4, width: 8, height: 8 }} />}
      </div>
      {bands && w > 0 && <Ideogram bands={bands} chrom={chrom} len={len} w={w} from={from} to={to} onGo={(a, b) => go(a, b)} call={c} />}
      </div>
    </div>
  );
}

/** the chromosome's cytogenetic bands, read once per chromosome (the loader caches them); undefined until read or when they cannot be */
function useBands(get: ((chrom: string) => Promise<Cytoband[]>) | undefined, chrom: string) {
  const [got, setGot] = useState<{ chrom: string; bands: Cytoband[] } | null>(null);
  const ref = useRef(get); ref.current = get;
  useEffect(() => {
    let alive = true;
    ref.current?.(chrom).then(b => { if (alive && b.length) setGot({ chrom, bands: b }); }).catch(() => { /* no ideogram */ });
    return () => { alive = false; };
  }, [chrom]);
  return got?.chrom === chrom ? got.bands : undefined;
}

const IY = 11, IH = 12;
/** the ideogram under the plot, drawn as the SV browser's (stains, centromere triangles, band names where they fit), the
 * window boxed in grey and, in the call window, the call itself inside it in its colour, a mark above it (the window,
 * with its margins, is not the call); a click centres the window there, a drag moves it */
function Ideogram({ bands, chrom, len, w, from, to, onGo, call }: { bands: Cytoband[]; chrom: string; len: number; w: number; from: number; to: number; onGo: (a: number, b: number) => void; call?: CghCnv }) {
  const PW = w - L - R, ix = (bp: number) => L + (bp / len) * PW, span = to - from;
  const drag = useRef<{ x: number; from: number } | null>(null);
  const bpAt = (e: React.PointerEvent) => ((e.clientX - e.currentTarget.getBoundingClientRect().left - L) / PW) * len;
  const a = ix(from), b = Math.max(a + 3, ix(to)), clip = `cgh-ideo-${chrom}`;
  const cen = bands.filter(x => x.stain === 'acen');
  return (
    <svg width={w} height={IY + IH + 3} className="block cursor-pointer select-none" data-cgh-ideogram aria-label={`${chrom} ideogram: click or drag to move the window`}
      onPointerDown={e => {
        const bp = bpAt(e), inside = bp >= from && bp <= to;
        e.currentTarget.setPointerCapture(e.pointerId);
        drag.current = { x: e.clientX, from: inside ? from : bp - span / 2 };
        if (!inside) onGo(bp - span / 2, bp + span / 2);
      }}
      onPointerMove={e => { const d = drag.current; if (!d || !(e.buttons & 1)) return; const sh = ((e.clientX - d.x) / PW) * len; onGo(d.from + sh, d.from + sh + span); }}
      onPointerUp={() => { drag.current = null; }}>
      <title>{`${chrom}: cytogenetic bands (UCSC), the window boxed in grey${call ? ', the call in it (red: loss, blue: gain)' : ''}. Click or drag to move it.`}</title>
      <defs><clipPath id={clip}><rect x={L} y={IY} width={PW} height={IH} rx={IH / 2} /></clipPath></defs>
      <text x={L - 4} y={IY + IH - 2} fontSize={9} textAnchor="end" fill="#64748b">{chrom.replace(/^chr/, '')}</text>
      <g clipPath={`url(#${clip})`}>
        <rect x={L} y={IY} width={PW} height={IH} fill={STAIN.gneg} />
        {bands.map(x => x.stain === 'acen'
          ? <path key={x.name + x.start} d={x.name.startsWith('p') ? `M${ix(x.start)},${IY} L${ix(x.end)},${IY + IH / 2} L${ix(x.start)},${IY + IH} Z` : `M${ix(x.end)},${IY} L${ix(x.start)},${IY + IH / 2} L${ix(x.end)},${IY + IH} Z`} fill={STAIN.acen} />
          : <rect key={x.name + x.start} x={ix(x.start)} y={IY} width={Math.max(0.5, ix(x.end) - ix(x.start))} height={IH} fill={STAIN[x.stain] ?? STAIN.gneg} />)}
      </g>
      <rect x={L} y={IY} width={PW} height={IH} rx={IH / 2} fill="none" stroke="#94a3b8" strokeWidth={0.8} />
      {cen.length > 0 && <text x={ix((cen[0].start + cen[cen.length - 1].end) / 2)} y={IY - 2} fontSize={8} textAnchor="middle" fill="#be123c">cen</text>}
      {bands.filter(x => x.stain !== 'acen' && ix(x.end) - ix(x.start) > x.name.length * 4.6 + 6).map(x => <text key={`n${x.name}${x.start}`} x={(ix(x.start) + ix(x.end)) / 2} y={IY - 2} fontSize={8} textAnchor="middle" fill="#94a3b8">{x.name}</text>)}
      <rect x={a} y={IY - 1.5} width={b - a} height={IH + 3} fill="rgba(51, 65, 85, 0.10)" stroke="#334155" strokeWidth={1.2} rx={2} data-cgh-ideo-window><title>The window shown (the call and its margins)</title></rect>
      {call && (() => { const ca = ix(call.start), cb = Math.max(ca + 2, ix(call.end)), col = call.kind === 'loss' ? '#dc2626' : '#2563eb', m = (ca + cb) / 2; return <g data-cgh-ideo-call>
        <title>{`The call: ${chrom}:${call.start.toLocaleString('en-US')}-${call.end.toLocaleString('en-US')} (${call.kind})`}</title>
        <rect x={ca} y={IY + 1} width={cb - ca} height={IH - 2} fill={col} />
        <path d={`M${m - 3.5},${IY - 7} L${m + 3.5},${IY - 7} L${m},${IY - 2} Z`} fill={col} />
      </g>; })()}
    </svg>
  );
}
