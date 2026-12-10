/**
 * The reads behind a call, under its bins (CghProbePanel) and on the same window and x-axis: the depth where the reads
 * were loaded (the call whole when short, else its two ends: cnvReads.ts), the junctions the reads show as arcs
 * (deletion-type, tandem duplication-type, inversion: split reads and discordant pairs, an arc may run from one window
 * to the other), marks for clipped reads and links to other chromosomes, and under it the junction that rebuilds the
 * call, when one is seen. Where the reads were not loaded the depth comes from the index (an estimate, lighter),
 * scaled on the windows read; "Load all reads" reads the call whole. Under the track: the call rebuilt from its
 * junctions (CnvRebuild.tsx) and the reads themselves at each end (the source's panels: the reads viewer's display).
 * Only for a patient with a reads source (a read-depth scan); display only.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { BTN, CghTip } from './CnvGenome';
import { Info, Legend, Swatch } from './CnvInfo';
import { CopyButton } from './CnvIscnView';
import { CghProbePanel, PLOT_L as L, PLOT_R as R, callMargin, clampWindow, plotWheel, fmtPos, type CallLink } from './CnvProbePanel';
import type { CghCnv } from './cnvIntervals';
import type { ProbeSeg } from './cnvSegment';
import type { Cytoband } from './svNomenclature';
import { KIND_COLOR } from './svColors';
import { arcLocus, arcsOfEvidence, bpText, cghReads, coversCall, indexBytes, indexScale, loadAllRule, loadAllWindow, mbText as mb, nearJunction, readWindows, rebuildJunction, supportText,
  LOAD_ALL_MARGIN_MAX, LOAD_ALL_MAX_BP, LOAD_ALL_MAX_BYTES, REBUILD_BINS, type ArcClass, type CghReadsSource, type IndexBins, type ReadArc, type ReadsWindowData } from './cnvReads';
import { CghRebuild } from './CnvRebuild';

/** the bins around a call and, for a patient with a reads source, the reads track under them, on the call view's window
 * (`win`, `onWin`, `link`: held by the page and shared with the browser below) */
export function CghCallPlots({ c, chromLen, segs, getBands, win, onWin, link }: { c: CghCnv; chromLen: number; segs?: ProbeSeg[]; getBands?: (chrom: string) => Promise<Cytoband[]>; win: [number, number]; onWin: (w: [number, number]) => void; link: CallLink }) {
  const src = cghReads.of(c.sampleKey);
  return <>
    <CghProbePanel c={c} chromLen={chromLen} segs={segs} getBands={getBands} win={win} onWin={onWin} link={link} />
    {src && <CghReadsTrack c={c} src={src} win={win} onWin={onWin} chromLen={chromLen} inset={link.inset} />}
  </>;
}

const H = 150, AT = 8, AB = 70, MB = 80, DT = 84, DB = 132;
/** reads and pairs an arc or a mark needs: the viewer's default; one at shallow depth */
const MIN_SUPPORT = 3;
const CLS_TEXT: Record<ArcClass, string> = { deletion: 'deletion-type', duplication: 'tandem duplication-type', inversion: 'inversion' };
const CLIP_COLOR = '#0f766e', ELSE_COLOR = '#6d28d9';
/** the exact depth (reads counted) and, lighter, the depth by the index */
const DEPTH_COLOR = '#8696ab', INDEX_COLOR = '#d3dbe6';
/** the reads at each end: this much on each side of the breakpoint at first */
const END_HALF = 1500;
const ENDS_KEY = 'sashimi.cghEndReads';
let panelSeq = 0;

type Geo = { a: ReadArc; x1: number; x2: number; h: number };
type Mark = { x: number; kind: 'clip' | 'else'; text: string };

/** `win`, `onWin`: the window shared with the bins above; a drag, a wheel on either moves both */
export function CghReadsTrack({ c, src, win, onWin, chromLen, inset }: { c: CghCnv; src: CghReadsSource; win: [number, number]; onWin?: (w: [number, number]) => void; chromLen: number; /** side margins that put the data area over the browser's (px) */ inset?: { l: number; r: number } }) {
  const wins = useMemo(() => readWindows(c, src.bin, callMargin(c), chromLen), [c, src, chromLen]);
  const bp = wins.reduce((t, x) => t + x.end - x.start, 0);
  // the whole call: its window, what it holds by the index, and whether it may be read
  const allWin = useMemo(() => loadAllWindow(c, callMargin(c), chromLen), [c, chromLen]);
  const [data, setData] = useState<ReadsWindowData[] | null>(() => cghReads.cached(c.sampleKey, c) ?? null);
  const [busy, setBusy] = useState<{ i: number; n: number; all: boolean } | null>(null);
  const [error, setError] = useState<string | null>(null);
  /** the chromosome's depth by the index: undefined while it is read, null when the index gives none */
  const [idx, setIdx] = useState<IndexBins | null | undefined>(undefined);
  const abort = useRef<AbortController | null>(null);
  const load = async (all = false) => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    const list = all ? [allWin] : wins;
    setError(null); setBusy({ i: 0, n: list.length, all });
    try {
      const out: ReadsWindowData[] = [];
      for (const [i, x] of list.entries()) { setBusy({ i, n: list.length, all }); out.push(await src.load(c.chrom, x.start, x.end, ac.signal)); if (ac.signal.aborted) return; }
      cghReads.keep(c.sampleKey, c, out); setData(out); setBusy(null);
    } catch (e) { if (ac.signal.aborted) return; setBusy(null); setError((e as Error).message || 'the reads could not be read'); }
  };
  // files of this computer: read when the call is shown; at a URL: on demand (the bytes to download said first). Another call: this one's reading stops
  useEffect(() => { if (!data && !src.remote) void load(); return () => abort.current?.abort(); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  // the index's depth of the chromosome: no read decoded (the source keeps it)
  useEffect(() => {
    let off = false;
    if (!src.indexDepth) { setIdx(null); return; }
    void src.indexDepth(c.chrom).then(d => { if (!off) setIdx(d); }, () => { if (!off) setIdx(null); });
    return () => { off = true; };
  }, [src, c.chrom]);
  const whole = !!data && coversCall(c, data);
  const cal = useMemo(() => (idx && data ? indexScale(idx, data) : null), [idx, data]);
  const allBp = allWin.end - allWin.start, allBytes = idx && !src.indexNotBytes ? indexBytes(idx, allWin.start, allWin.end) : src.cost(c.chrom, allBp) || null;
  const allRule = loadAllRule(allBp, allBytes);

  const minSupport = src.shallow ? 1 : MIN_SUPPORT;
  const arcs = useMemo(() => (data ? arcsOfEvidence(data.map(d => d.structural), minSupport) : []), [data, minSupport]);
  const best = useMemo(() => (data ? rebuildJunction(c, src.bin, arcs) : null), [data, arcs, c, src.bin]);
  const near = useMemo(() => (data && !best ? nearJunction(c, src.bin, arcs) : null), [data, best, arcs, c, src.bin]);
  const reads = data?.reduce((t, d) => t + (d.structural?.reads ?? 0), 0) ?? 0;

  const box = useRef<HTMLDivElement>(null), cv = useRef<HTMLCanvasElement>(null);
  const [w, setW] = useState(0);
  const geo = useRef<Geo[]>([]), marks = useRef<Mark[]>([]);
  const [tip, setTip] = useState<{ x: number; y: number; title: string; lines: string[] } | null>(null);
  useEffect(() => {
    const el = box.current; if (!el) return;
    const ro = new ResizeObserver(() => setW(el.clientWidth)); ro.observe(el); setW(el.clientWidth);
    return () => ro.disconnect();
  }, []);
  const [from, to] = win, span = to - from;
  // the bins' gestures (CghProbePanel): drag to move, Ctrl / ⌘ + wheel or a pinch to zoom around the pointer, a sideways
  // swipe or Shift + wheel to move; kept from the page (a plain vertical wheel scrolls it)
  const len = Math.max(chromLen, to), drag = useRef<{ x: number; from: number; to: number; moved: boolean; id: number } | null>(null);
  const live = useRef({ from, to, len, w, setWin: onWin ?? (() => {}) }); live.current = { from, to, len, w, setWin: onWin ?? (() => {}) };
  const root = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const el = box.current, all = root.current; if (!el || !all || !onWin) return;
    const f = (e: WheelEvent) => plotWheel(e, el, live.current, true);
    // elsewhere in the call's reads (the reconstruction, between the panels): Ctrl / ⌘ + wheel does not zoom the page
    const guard = (e: WheelEvent) => { if ((e.ctrlKey || e.metaKey) && !e.defaultPrevented) e.preventDefault(); };
    el.addEventListener('wheel', f, { passive: false }); all.addEventListener('wheel', guard, { passive: false });
    return () => { el.removeEventListener('wheel', f); all.removeEventListener('wheel', guard); };
  }, [!!onWin]); // eslint-disable-line react-hooks/exhaustive-deps
  const onDown = (e: React.PointerEvent) => { if (e.button !== 0 || !onWin) return; drag.current = { x: e.clientX, from, to, moved: false, id: e.pointerId }; };
  const onDrag = (e: React.PointerEvent) => {
    const d = drag.current; if (!d || d.id !== e.pointerId || !(e.buttons & 1)) return false;
    const dx = e.clientX - d.x;
    if (!d.moved && Math.abs(dx) > 3) { d.moved = true; e.currentTarget.setPointerCapture(e.pointerId); setTip(null); }
    if (d.moved) { const sh = -dx * (d.to - d.from) / (w - L - R); onWin?.(clampWindow(d.from + sh, d.to + sh, len)); }
    return d.moved;
  };

  useEffect(() => {
    const el = cv.current; if (!el || !w) return;
    const dpr = window.devicePixelRatio || 1, PW = w - L - R;
    el.width = Math.round(w * dpr); el.height = Math.round(H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, H);
    g.font = '10px Inter, ui-sans-serif, system-ui, sans-serif'; g.textBaseline = 'middle';
    const xOf = (p: number) => L + ((p - from) / span) * PW;
    // the call, shaded as in the bins above
    const ca = Math.max(L, xOf(c.start - 1)), cb = Math.min(w - R, xOf(c.end));
    if (cb > ca) { g.fillStyle = 'rgba(250, 204, 21, 0.16)'; g.fillRect(ca, AT - 4, cb - ca, DB - AT + 4); }
    // what was not read: hatched
    const loaded = (data ?? []).map(d => [Math.max(L, xOf(d.start)), Math.min(w - R, xOf(d.end))] as const).filter(([a, b]) => b > a).sort((p, q) => p[0] - q[0]);
    const gaps: [number, number][] = [];
    let at = L;
    for (const [a, b] of loaded) { if (a > at + 0.5) gaps.push([at, a]); at = Math.max(at, b); }
    if (at < w - R - 0.5) gaps.push([at, w - R]);
    const tile = document.createElement('canvas'); tile.width = tile.height = 6;
    const tg = tile.getContext('2d')!; tg.strokeStyle = '#cbd5e1'; tg.lineWidth = 1; tg.beginPath(); tg.moveTo(-1, 7); tg.lineTo(7, -1); tg.stroke();
    const hatch = g.createPattern(tile, 'repeat')!;
    // without a depth from the index (a .csi has none): hatched, with the reason
    if (!idx) for (const [a, b] of gaps) { g.fillStyle = 'rgba(241, 245, 249, 0.75)'; g.fillRect(a, DT, b - a, DB - DT); g.fillStyle = hatch; g.fillRect(a, DT, b - a, DB - DT); }
    const note = idx !== null ? '' : !data ? (busy != null ? 'reading the reads…' : 'reads not loaded · the index gives no depth (.csi)') : 'not loaded · the index gives no depth (.csi)';
    g.textAlign = 'center';
    for (const [a, b] of gaps) {
      const tw = g.measureText(note).width;
      if (!note || b - a < tw + 16) continue;
      g.fillStyle = 'rgba(255, 255, 255, 0.9)'; g.fillRect((a + b) / 2 - tw / 2 - 4, (DT + DB) / 2 - 7, tw + 8, 14);
      g.fillStyle = '#64748b'; g.fillText(note, (a + b) / 2, (DT + DB) / 2);
    }
    // depth: the mean of each pixel column, clipped at three times the median (pile-ups in repeats)
    const px = new Float64Array(Math.max(1, Math.ceil(PW))), bpp = span / PW;
    for (const d of data ?? []) for (const r of d.coverage) {
      if (r.end <= from || r.start >= to || !r.depth) continue;
      const s = Math.max(r.start, from), e = Math.min(r.end, to);
      let i = Math.floor((s - from) / bpp);
      for (; i < px.length && from + i * bpp < e; i++) { const o = Math.min(e, from + (i + 1) * bpp) - Math.max(s, from + i * bpp); if (o > 0) px[i] += (r.depth * o) / bpp; }
    }
    const nz = Array.from(px).filter(v => v > 0).sort((p, q) => p - q), med = nz.length ? nz[nz.length >> 1] : 0;
    let top = Math.max(1, Math.min(nz[nz.length - 1] ?? 1, med * 3 || 1));
    // where no read was loaded: the depth by the index, each pixel column its bin's value, on the exact depth's axis
    // (calibrated on the windows read); with nothing read yet, on its own scale (no × value)
    if (idx) {
      const k = cal?.scale ?? 1, iv = new Float64Array(px.length);
      for (const [a, b] of gaps) for (let i = Math.max(0, Math.floor(a - L)); i < px.length && L + i < b; i++) iv[i] = (idx.v[Math.floor((from + (i + 0.5) * bpp) / idx.bin)] || 0) * k;
      if (!cal) { const z = Array.from(iv).filter(v => v > 0).sort((p, q) => p - q), m = z.length ? z[z.length >> 1] : 0; top = Math.max(1e-12, Math.min(z[z.length - 1] ?? 1, m * 3 || 1)); }
      g.fillStyle = INDEX_COLOR;
      for (let i = 0; i < iv.length; i++) { if (!iv[i]) continue; const h = Math.min(1, iv[i] / top) * (DB - DT); g.fillRect(L + i, DB - h, 1.02, h); }
    }
    g.fillStyle = DEPTH_COLOR;
    for (let i = 0; i < px.length; i++) { if (!px[i]) continue; const h = Math.min(1, px[i] / top) * (DB - DT); g.fillRect(L + i, DB - h, 1.02, h); }
    g.strokeStyle = '#cbd5e1'; g.lineWidth = 1;
    g.beginPath(); g.moveTo(L, DB + 0.5); g.lineTo(w - R, DB + 0.5); g.stroke();
    for (const [a, b] of loaded) { g.strokeStyle = '#94a3b8'; g.beginPath(); for (const x of [a, b]) { g.moveTo(Math.round(x) + 0.5, DT); g.lineTo(Math.round(x) + 0.5, DB); } g.stroke(); }
    g.fillStyle = '#64748b'; g.textAlign = 'right';
    g.fillText('depth', L - 4, (DT + DB) / 2);
    if (data) { g.fillText(`${top >= 10 ? top.toFixed(0) : top.toFixed(1)}×`, L - 4, DT + 4); g.fillText('0', L - 4, DB - 3); }
    g.fillText('arcs', L - 4, (AT + AB) / 2);
    // x ticks: the bins' own
    const mag = 10 ** Math.floor(Math.log10(span / 6)), step = [1, 2, 5, 10].map(m => m * mag).find(s => span / s <= 8) ?? 10 * mag;
    g.textAlign = 'center'; g.strokeStyle = '#cbd5e1';
    for (let t = Math.ceil(from / step) * step; t <= to; t += step) { const x = Math.round(xOf(t)) + 0.5; g.beginPath(); g.moveTo(x, DB); g.lineTo(x, DB + 3); g.stroke(); g.fillText(fmtPos(t, step), x, DB + 10); }
    // the arcs' baseline, then the arcs: the widest first, each a level lower than those it lies under
    g.strokeStyle = '#e2e8f0'; g.beginPath(); g.moveTo(L, AB + 0.5); g.lineTo(w - R, AB + 0.5); g.stroke();
    g.save(); g.beginPath(); g.rect(L, 0, PW, MB + 2); g.clip();
    const out: Geo[] = [];
    for (const a of arcs.slice().sort((p, q) => q.end - q.start - (p.end - p.start))) {
      const x1 = xOf(a.start), x2 = xOf(a.end);
      if (x2 < L || x1 > w - R) continue;
      const lvl = out.filter(o => o.x1 < x2 && o.x2 > x1).length;
      const h = Math.max(10, Math.min(AB - AT - 8, (x2 - x1) * 0.3) - lvl * 11);
      g.strokeStyle = KIND_COLOR[a.cls]; g.lineWidth = Math.min(4.5, 1 + Math.log2(Math.max(1, a.reads + a.pairs)) * 0.55);
      g.setLineDash(a.reads ? [] : [5, 3]);
      g.beginPath(); g.moveTo(x1, AB); g.quadraticCurveTo((x1 + x2) / 2, AB - 2 * h, x2, AB); g.stroke(); g.setLineDash([]);
      for (const x of [x1, x2]) { g.fillStyle = KIND_COLOR[a.cls]; g.fillRect(x - 0.75, AB - 1, 1.5, 5); }
      out.push({ a, x1, x2, h });
    }
    // their counts, on the visible part of each arc
    for (const o of out) {
      const lo = Math.max(o.x1, L), hi = Math.min(o.x2, w - R); if (hi - lo < 14) continue;
      const x = (lo + hi) / 2, t = (x - o.x1) / (o.x2 - o.x1), y = AB - 4 * o.h * t * (1 - t);
      const text = String(Math.round(o.a.reads + o.a.pairs)), tw = g.measureText(text).width + 8;
      g.fillStyle = '#ffffff'; g.strokeStyle = KIND_COLOR[o.a.cls]; g.lineWidth = 1;
      g.beginPath(); g.roundRect(x - tw / 2, y - 6.5, tw, 13, 6.5); g.fill(); g.stroke();
      g.fillStyle = KIND_COLOR[o.a.cls]; g.textAlign = 'center'; g.fillText(text, x, y + 0.5);
    }
    // marks under the baseline: clipped reads not placed, links to other chromosomes
    const ms: Mark[] = [];
    for (const d of data ?? []) {
      for (const k of d.structural?.clips ?? []) {
        if (k.count < minSupport || k.pos < from || k.pos > to) continue;
        const x = xOf(k.pos); g.fillStyle = CLIP_COLOR; g.fillRect(x - 0.75, AB + 2, 1.5, 8);
        ms.push({ x, kind: 'clip', text: `${Math.round(k.count)} reads clipped ${k.side === 'left' ? 'before' : 'after'} ${c.chrom}:${(k.pos + (k.side === 'left' ? 1 : 0)).toLocaleString('en-US')}` });
      }
      for (const k of d.structural?.elsewhere ?? []) {
        if (k.count < minSupport || k.pos < from || k.pos > to) continue;
        const x = xOf(k.pos); g.fillStyle = ELSE_COLOR; g.beginPath(); g.moveTo(x - 3, AB + 10); g.lineTo(x + 3, AB + 10); g.lineTo(x, AB + 3); g.fill();
        ms.push({ x, kind: 'else', text: `${Math.round(k.count)} ${k.kind === 'split' ? 'split reads continue' : 'mates'} on ${k.chrom}${k.farPos != null ? `:${(k.farPos + 1).toLocaleString('en-US')}` : ''}, from ${c.chrom}:${(k.pos + 1).toLocaleString('en-US')}` });
      }
    }
    g.restore();
    geo.current = out; marks.current = ms;
    el.setAttribute('data-arcs', String(out.length)); el.setAttribute('data-x0', String(xOf(c.start - 1).toFixed(1))); el.setAttribute('data-x1', String(xOf(c.end).toFixed(1)));
    el.setAttribute('data-index', idx ? (cal ? 'scaled' : 'own') : idx === null ? 'none' : 'reading'); el.setAttribute('data-gaps', String(gaps.length));
  }, [w, from, to, data, arcs, busy, c, src, wins, minSupport, idx, cal]); // eslint-disable-line react-hooks/exhaustive-deps

  const onMove = (e: React.PointerEvent) => {
    if (onDrag(e)) return;
    const rc = e.currentTarget.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    let hit: { d: number; title: string; lines: string[] } | null = null;
    if (y > AB + 1 && y < MB + 4) for (const m of marks.current) {
      const d = Math.abs(m.x - x);
      if (d <= 4 && (!hit || d < hit.d)) hit = { d, title: m.kind === 'clip' ? 'Clipped reads (a breakpoint candidate)' : 'Link to another chromosome', lines: [m.text, 'evidence, not a call'] };
    }
    if (!hit && y <= AB + 3) for (const o of geo.current) {
      if (x < o.x1 - 3 || x > o.x2 + 3) continue;
      const t = Math.max(0, Math.min(1, (x - o.x1) / (o.x2 - o.x1))), d = Math.abs(AB - 4 * o.h * t * (1 - t) - y);
      if (d <= 6 && (!hit || d < hit.d)) hit = { d, title: `${CLS_TEXT[o.a.cls]} junction`, lines: [
        `${arcLocus(c.chrom, o.a)} · ${bpText(o.a.end - o.a.start)}`,
        `${supportText(o.a)}${o.a.reads ? '' : ' (pairs only: breakpoints within an insert size)'}`, 'evidence, not a call'] };
    }
    if (!hit && y >= DT && y <= DB && data && x >= L && x <= w - R) {
      const p = from + ((x - L) / (w - L - R)) * span;
      if (!data.some(d => p >= d.start && p < d.end)) hit = idx
        ? { d: 0, title: 'Depth from the index', lines: [`${cal ? `≈ ${((idx.v[Math.floor(p / idx.bin)] || 0) * cal.scale).toFixed(1)}×` : 'not scaled'} · ${bpText(idx.bin)} bin`, 'An estimate: the bytes of reads per bin, not counted reads', 'Load all reads for the exact depth'] }
        : { d: 0, title: 'Not loaded', lines: [wins.length > 1 ? "Only the call's ends are read: the breakpoints lie there" : 'Outside the window read for this call'] };
    } else if (!hit && y >= DT && y <= DB && !data && idx && x >= L && x <= w - R) hit = { d: 0, title: 'Depth from the index', lines: ['An estimate: the bytes of reads per bin, not counted reads', 'Not scaled: no read loaded yet'] };
    setTip(hit ? { x, y, title: hit.title, lines: hit.lines } : null);
  };

  const cost = src.remote ? wins.reduce((t, x) => t + src.cost(c.chrom, x.end - x.start), 0) : 0;
  const what = wins.length > 1 ? `the call's two ends, ${wins.map(x => bpText(x.end - x.start)).join(' + ')}` : `${bpText(bp)} around the call`;
  const readWhat = data && whole && (data.length === 1 && wins.length > 1) ? `the whole call, ${bpText(data[0].end - data[0].start)}` : what;
  const allWhat = `the whole call with ${bpText(Math.round((allBp - (c.end - c.start + 1)) / 2))} on each side, ${bpText(allBp)}`;
  const allSize = allBytes ? `≈ ${mb(allBytes)}${src.remote ? ' to download' : ''}` : '';
  // the reads themselves at each end: on the breakpoint the reads give, else on the call's end
  const uid = useMemo(() => `cr${++panelSeq}`, []);
  const [endsOn, setEndsOn] = useState(() => { if (src.remote) return false; try { return localStorage.getItem(ENDS_KEY) !== '0'; } catch { return true; } });
  const showEnds = (v: boolean) => { setEndsOn(v); if (!src.remote) try { localStorage.setItem(ENDS_KEY, v ? '1' : '0'); } catch { /* storage blocked */ } };
  const endsBytes = src.remote ? 2 * src.cost(c.chrom, 2 * END_HALF) : 0;
  const ends = [{ side: 'L', name: 'Left end', pos: best ? best.start : c.start - 1 }, { side: 'R', name: 'Right end', pos: best ? best.end : c.end }];
  return (
    <div ref={root} className="mx-5 mt-2" data-cgh-reads>
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600">
        <span className="font-semibold text-slate-900 text-xs">Reads at the call</span>
        <span className="truncate max-w-[280px]" title={src.label}>{src.label}</span>
        <span className="text-slate-500" data-cgh-reads-status>
          {busy != null ? `reading ${busy.all ? allWhat : what}… (${busy.i + 1}/${busy.n})`
            : error ? <span className="text-red-600" role="alert">{error}</span>
            : data ? `${readWhat} read · ${reads.toLocaleString('en-US')} reads · ${arcs.length} junction${arcs.length === 1 ? '' : 's'}`
            : `${what} to read${cost ? ` · ≈ ${mb(cost)} to download` : ''}`}
        </span>
        {!data && busy == null && <button className={BTN} onClick={() => void load()} data-cgh-reads-load title={`Read ${what}: depth, split reads, discordant pairs${cost ? ` (≈ ${mb(cost)} to download, by the index)` : ''}`}>{error ? 'Try again' : `Load reads${cost ? ` (≈ ${mb(cost)} to download)` : ''}`}</button>}
        {busy == null && !whole && (allRule.ok
          ? <button className={BTN} onClick={() => void load(true)} data-cgh-reads-all title={`Read ${allWhat}: exact depth everywhere, and the junctions of the whole call${allSize ? ` (${allSize}, by the index)` : ''}. Offered up to ${mb(LOAD_ALL_MAX_BYTES)} of reads and ${bpText(LOAD_ALL_MAX_BP)}`}>Load all reads{allSize ? ` (${allSize})` : ''}</button>
          : <span className="inline-flex items-center gap-1" title={allRule.why} data-cgh-reads-all-off><button className={BTN} disabled>Load all reads</button><span className="text-slate-500">{allRule.why}</span></span>)}
        {busy != null && <button className={BTN} onClick={() => { abort.current?.abort(); setBusy(null); }}>Stop</button>}
        {src.openInViewer && <button className={BTN} data-cgh-reads-open title="Leave for the reads viewer, at this call (the reads themselves, read by read)"
          onClick={() => src.openInViewer!({ chrom: c.chrom, start: c.start, end: c.end }, Math.round((c.end - c.start) * 0.15))}>Open in the viewer</button>}
      </div>
      <div className="mt-1"><Legend data-cgh-reads-legend>
        <Swatch kind="bar" color={DEPTH_COLOR} label="depth" title="Read depth, counted from the reads loaded" />
        {idx !== null && <Swatch kind="bar" color={INDEX_COLOR} label="depth from the index" title="Where no read was loaded. An estimate: the bytes of reads in each bin of the index, scaled on the windows read; not counted reads. No read is decoded for it" />}
        <Swatch kind="line" color={KIND_COLOR.deletion} label="deletion-type" title="Reads or pairs joining two points further apart than they should: a deletion's junction" />
        <Swatch kind="line" color={KIND_COLOR.duplication} label="duplication-type" title="Reads going back, pairs facing away: a tandem duplication's junction" />
        <Swatch kind="line" color={KIND_COLOR.inversion} label="inversion" title="Reads continuing on the other strand" />
        <Swatch kind="dash" color="#64748b" label="pairs only" title="An arc without split read: breakpoints within an insert size" />
        <Swatch kind="bar" color={CLIP_COLOR} label="clipped reads" title="Reads clipped at one position, their other part not placed" />
        <Swatch kind="dot" color={ELSE_COLOR} label="other chromosome" title="Mates or split reads on another chromosome" />
        {idx === null && <Swatch kind="area" color="#f1f5f9" label="not loaded" title="No read loaded there, and the index gives no depth (a .csi index has none)" />}
        <Info label="Reads at the call" width={350}>
          <div>Same window as the bins above, moved together: drag either, Ctrl / ⌘ + wheel or a pinch zooms around the pointer, a sideways swipe or Shift + wheel moves. Read from the alignment: the call with its margins when that is {bpText(300_000)} or less; else only its two ends, each ± {REBUILD_BINS} bins (10 kb at least, 250 kb wide at most). A call's ends are known to ± one bin, so the breakpoints lie there.</div>
          <div><b>Depth from the index</b> (lighter), where no read was loaded: the bytes of reads in each bin of the index{idx ? ` (${bpText(idx.bin)})` : ''}, no read decoded. Put on the same × axis by the windows read: the mean depth counted there over the mean index value there{cal ? ` (${cal.bins} bins)` : ''}. An estimate, not counted reads.</div>
          <div><b>Load all reads</b> reads the call with its margins ({bpText(LOAD_ALL_MARGIN_MAX)} each side at most): exact depth and junctions everywhere. Offered up to {mb(LOAD_ALL_MAX_BYTES)} of reads by the index and {bpText(LOAD_ALL_MAX_BP)}; never by itself.</div>
          <div>An arc joins the two ends of a junction; its number is the split reads plus the discordant pairs behind it ({minSupport} or more shown, 1 kb or more apart). Dashed: pairs only.</div>
          <div>Every read counts (no mapping-quality filter), as in the viewer. Evidence for the reviewer: nothing here changes the call.</div>
        </Info></Legend></div>
      <div ref={box} style={inset ? { marginLeft: inset.l, marginRight: inset.r } : undefined} className={`relative mt-1 select-none ${onWin ? 'cursor-grab' : ''}`} onPointerDown={onDown} onPointerMove={onMove} onPointerUp={() => { drag.current = null; }} onPointerCancel={() => { drag.current = null; }} onPointerLeave={() => setTip(null)} data-cgh-reads-plot
        data-win={`${Math.round(from)}-${Math.round(to)}`}>
        <canvas ref={cv} style={{ width: '100%', height: H, display: 'block' }} />
        {tip && <CghTip x={tip.x} y={tip.y} w={w} title={tip.title} lines={tip.lines} />}
      </div>
      <div className="mt-0.5 flex flex-wrap items-center gap-x-1.5 text-[11.5px] text-slate-700" data-cgh-rebuild>
        {!data ? <span className="text-slate-400">Breakpoints from the reads: {busy != null ? 'reading…' : 'reads not loaded'}</span>
          : best ? <>
            <span>Breakpoints from the reads:</span>
            <b className="font-mono text-[11.5px] text-slate-900" data-cgh-rebuild-locus>{best.reads ? '' : '≈ '}{arcLocus(c.chrom, best)}</b>
            <span className="tabular-nums">({bpText(best.end - best.start)}), {supportText(best)}{best.reads ? '' : ', within an insert size'}</span>
            <CopyButton text={arcLocus(c.chrom, best, '')} what="these coordinates" />
            <Info label="Breakpoints from the reads" width={320}>
              <div>The best supported {c.kind === 'loss' ? 'deletion-type' : 'tandem duplication-type'} junction whose two ends each lie within {REBUILD_BINS} bins ({bpText(Math.round(REBUILD_BINS * src.bin))}) of the call's ends.</div>
              <div>Shown only: the call keeps its coordinates, copies and ISCN (the bins'). Check the reads below before using these positions.</div>
            </Info>
          </> : <>
            <span data-cgh-rebuild-none>No junction found in the reads at the call's ends</span>
            {near && <span className="text-slate-500" data-cgh-rebuild-near title={`A ${CLS_TEXT[near.cls]} junction with one end within ${REBUILD_BINS} bins of the call's, the other further off: the call may be cut short by its bins, or it is another event`}>(one end only: <span className="font-mono">{arcLocus(c.chrom, near)}</span>, {bpText(near.end - near.start)}, {supportText(near)})</span>}
            <Info label="No junction found" width={320}>
              <div>No {c.kind === 'loss' ? 'deletion-type' : 'tandem duplication-type'} junction with both ends within {REBUILD_BINS} bins of the call's ends. Possible reasons:</div>
              <div>· the ends lie in repeats or segmental duplications (reads do not map across them);</div>
              {c.kind === 'gain' && <div>· the gain is not in tandem (the extra copy inserted elsewhere);</div>}
              <div>· too few reads cross the junction at this depth;</div>
              <div>· the ends, known to ± one bin, lie outside the windows read;</div>
              <div>· the depth change is not a copy-number change.</div>
            </Info>
          </>}
        {src.shallow && <span className="text-slate-500" data-cgh-reads-shallow>· shallow sequencing: junctions are rarely seen at this depth</span>}
      </div>
      {data && <CghRebuild key={`${data.length}|${data[0]?.start}|${data[data.length - 1]?.end}`} c={c} src={src} data={data} arcs={arcs} whole={whole} />}
      {src.readsPanel && <div className="mt-2" data-cgh-ends>
        <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600">
          <span className="font-semibold text-slate-900 text-xs">Reads at the two ends</span>
          {!data && !endsOn ? <span className="text-slate-400">{src.remote ? 'not loaded' : 'once the breakpoints are read'}</span>
            : <span className="text-slate-500">{best ? 'each panel centred on the breakpoint from the reads' : "each panel centred on the call's end (no junction found: the breakpoint may lie up to a bin away)"}, ± {bpText(END_HALF)}</span>}
          {(data || src.remote) && <button className={BTN} onClick={() => showEnds(!endsOn)} data-cgh-ends-toggle
            title={endsOn ? 'Hide the reads panels' : `The alignments at each end, drawn by the reads viewer: split reads, discordant pairs, clipped bases${endsBytes ? ` (≈ ${mb(endsBytes)} to download)` : ''}`}>{endsOn ? 'hide' : `Show the reads${endsBytes ? ` (≈ ${mb(endsBytes)} to download)` : ''}`}</button>}
          <Info label="Reads at the two ends" width={330}>
            <div>The reads viewer itself, on {bpText(2 * END_HALF)} around each end: every alignment, split reads with their clipped part, discordant pairs coloured by orientation, the viewer's own arcs. Each panel zooms and moves on its own (buttons above it; drag, Ctrl + wheel), and reads only its window.</div>
            <div>Centred on the breakpoint the reads give; without one, on the call's end, known to ± one bin ({bpText(src.bin)}).</div>
            <div><i>viewer ›</i> leaves for the full viewer on that window.</div>
          </Info>
        </div>
        {endsOn && (data || src.remote) && <div className="mt-1 grid grid-cols-1 xl:grid-cols-2 gap-2">
          {ends.map(e => <div key={`${e.side}${e.pos}`} className="min-w-0">{src.readsPanel!({ id: `${uid}${e.side}${e.pos}`, title: `${e.name} · ${c.chrom}:${(e.pos + 1).toLocaleString('en-US')}`, chrom: c.chrom, center: e.pos, half: END_HALF, mark: { start: Math.max(1, e.pos), end: e.pos + 1 } })}</div>)}
        </div>}
      </div>}
    </div>
  );
}
