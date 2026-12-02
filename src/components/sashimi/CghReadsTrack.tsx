/**
 * The reads behind a call, under its bins (CghProbePanel) and on the same window and x-axis: the depth where the reads
 * were loaded (the call whole when short, else its two ends: cghReads.ts), the junctions the reads show as arcs
 * (deletion-type, tandem duplication-type, inversion: split reads and discordant pairs, an arc may run from one window
 * to the other), marks for clipped reads and links to other chromosomes, and under it the junction that rebuilds the
 * call, when one is seen. Only for a patient with a reads source (a read-depth scan); display only.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { BTN, CghTip } from './CghGenome';
import { Info, Legend, Swatch } from './CghInfo';
import { CopyButton } from './CghIscnView';
import { CghProbePanel, PLOT_L as L, PLOT_R as R, callMargin, callWindow } from './CghProbePanel';
import type { CghCnv } from './cghIntervals';
import type { ProbeSeg } from './cghSegment';
import type { Cytoband } from './svNomenclature';
import { KIND_COLOR } from './svColors';
import { arcLocus, arcsOfEvidence, bpText, cghReads, nearJunction, readWindows, rebuildJunction, supportText, REBUILD_BINS, type ArcClass, type CghReadsSource, type ReadArc, type ReadsWindowData } from './cghReads';

/** the bins around a call and, for a patient with a reads source, the reads track under them on the same window */
export function CghCallPlots({ c, chromLen, segs, getBands }: { c: CghCnv; chromLen: number; segs?: ProbeSeg[]; getBands?: (chrom: string) => Promise<Cytoband[]> }) {
  const src = cghReads.of(c.sampleKey);
  const [win, setWin] = useState<[number, number]>(() => callWindow(c));
  if (!src) return <CghProbePanel c={c} chromLen={chromLen} segs={segs} getBands={getBands} />;
  return <>
    <CghProbePanel c={c} chromLen={chromLen} segs={segs} getBands={getBands} win={win} onWin={setWin} />
    <CghReadsTrack c={c} src={src} win={win} chromLen={chromLen} />
  </>;
}

const H = 150, AT = 8, AB = 70, MB = 80, DT = 84, DB = 132;
/** reads and pairs an arc or a mark needs: the viewer's default; one at shallow depth */
const MIN_SUPPORT = 3;
const CLS_TEXT: Record<ArcClass, string> = { deletion: 'deletion-type', duplication: 'tandem duplication-type', inversion: 'inversion' };
const CLIP_COLOR = '#0f766e', ELSE_COLOR = '#6d28d9';
const mb = (b: number) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : b >= 1e6 ? `${Math.round(b / 1e6)} MB` : '< 1 MB');
const fmtPos = (bp: number, step: number) => (step >= 1e6 ? `${(bp / 1e6).toFixed(0)} Mb` : step >= 1e5 ? `${(bp / 1e6).toFixed(1)} Mb` : step >= 1e4 ? `${(bp / 1e6).toFixed(2)} Mb` : `${(bp / 1e3).toFixed(0)} kb`);

type Geo = { a: ReadArc; x1: number; x2: number; h: number };
type Mark = { x: number; kind: 'clip' | 'else'; text: string };

export function CghReadsTrack({ c, src, win, chromLen }: { c: CghCnv; src: CghReadsSource; win: [number, number]; chromLen: number }) {
  const wins = useMemo(() => readWindows(c, src.bin, callMargin(c), chromLen), [c, src, chromLen]);
  const bp = wins.reduce((t, x) => t + x.end - x.start, 0);
  const [data, setData] = useState<ReadsWindowData[] | null>(() => cghReads.cached(c.sampleKey, c) ?? null);
  const [busy, setBusy] = useState<number | null>(null);
  const [error, setError] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  const load = async () => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    setError(null); setBusy(0);
    try {
      const out: ReadsWindowData[] = [];
      for (const [i, x] of wins.entries()) { setBusy(i); out.push(await src.load(c.chrom, x.start, x.end, ac.signal)); if (ac.signal.aborted) return; }
      cghReads.keep(c.sampleKey, c, out); setData(out); setBusy(null);
    } catch (e) { if (ac.signal.aborted) return; setBusy(null); setError((e as Error).message || 'the reads could not be read'); }
  };
  // files of this computer: read when the call is shown; at a URL: on demand (the cost first). Another call: this one's reading stops
  useEffect(() => { if (!data && !src.remote) void load(); return () => abort.current?.abort(); }, []); // eslint-disable-line react-hooks/exhaustive-deps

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
    for (const [a, b] of gaps) { g.fillStyle = 'rgba(241, 245, 249, 0.75)'; g.fillRect(a, DT, b - a, DB - DT); g.fillStyle = hatch; g.fillRect(a, DT, b - a, DB - DT); }
    const note = !data ? (busy != null ? 'reading the reads…' : src.remote ? 'reads not loaded' : '') : wins.length > 1 ? "not loaded: only the call's ends are read" : 'not loaded';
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
    const top = Math.max(1, Math.min(nz[nz.length - 1] ?? 1, med * 3 || 1));
    g.fillStyle = '#94a3b8';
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
  }, [w, from, to, data, arcs, busy, c, src, wins, minSupport]); // eslint-disable-line react-hooks/exhaustive-deps

  const onMove = (e: React.MouseEvent) => {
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
      if (!data.some(d => p >= d.start && p < d.end)) hit = { d: 0, title: 'Not loaded', lines: [wins.length > 1 ? "Only the call's ends are read: the breakpoints lie there" : 'Outside the window read for this call'] };
    }
    setTip(hit ? { x, y, title: hit.title, lines: hit.lines } : null);
  };

  const cost = src.remote ? wins.reduce((t, x) => t + src.cost(c.chrom, x.end - x.start), 0) : 0;
  const what = wins.length > 1 ? `the call's two ends, ${wins.map(x => bpText(x.end - x.start)).join(' + ')}` : `${bpText(bp)} around the call`;
  return (
    <div className="mx-5 mt-2" data-cgh-reads>
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600">
        <span className="font-semibold text-slate-900 text-xs">Reads at the call</span>
        <span className="truncate max-w-[280px]" title={src.label}>{src.label}</span>
        <span className="text-slate-500" data-cgh-reads-status>
          {busy != null ? `reading ${what}… (${busy + 1}/${wins.length})`
            : error ? <span className="text-red-600" role="alert">{error}</span>
            : data ? `${what} read · ${reads.toLocaleString('en-US')} reads · ${arcs.length} junction${arcs.length === 1 ? '' : 's'}`
            : `${what} to read${cost ? ` · ~${mb(cost)} from the URL` : ''}`}
        </span>
        {!data && busy == null && <button className={BTN} onClick={() => void load()} data-cgh-reads-load title={`Read ${what}: depth, split reads, discordant pairs${cost ? ` (about ${mb(cost)} from the URL, by the index)` : ''}`}>{error ? 'Try again' : `Load reads${cost ? ` · ~${mb(cost)}` : ''}`}</button>}
        {busy != null && <button className={BTN} onClick={() => { abort.current?.abort(); setBusy(null); }}>stop</button>}
        {src.openInViewer && <button className={BTN} data-cgh-reads-open title="Leave for the reads viewer, at this call (the reads themselves, read by read)"
          onClick={() => src.openInViewer!({ chrom: c.chrom, start: c.start, end: c.end }, Math.round((c.end - c.start) * 0.15))}>Open in the viewer</button>}
      </div>
      <div className="mt-1"><Legend data-cgh-reads-legend>
        <Swatch kind="bar" color="#94a3b8" label="depth" title="Read depth, where the reads were loaded" />
        <Swatch kind="line" color={KIND_COLOR.deletion} label="deletion-type" title="Reads or pairs joining two points further apart than they should: a deletion's junction" />
        <Swatch kind="line" color={KIND_COLOR.duplication} label="duplication-type" title="Reads going back, pairs facing away: a tandem duplication's junction" />
        <Swatch kind="line" color={KIND_COLOR.inversion} label="inversion" title="Reads continuing on the other strand" />
        <Swatch kind="dash" color="#64748b" label="pairs only" title="An arc without split read: breakpoints within an insert size" />
        <Swatch kind="bar" color={CLIP_COLOR} label="clipped reads" title="Reads clipped at one position, their other part not placed" />
        <Swatch kind="dot" color={ELSE_COLOR} label="other chromosome" title="Mates or split reads on another chromosome" />
        <Swatch kind="area" color="#f1f5f9" label="not loaded" />
        <Info label="Reads at the call" width={340}>
          <div>Same window as the bins above. Read from the alignment: the call with its margins when that is {bpText(300_000)} or less; else only its two ends, each ± {REBUILD_BINS} bins (10 kb at least, 250 kb wide at most). A call's ends are known to ± one bin, so the breakpoints lie there.</div>
          <div>An arc joins the two ends of a junction; its number is the split reads plus the discordant pairs behind it ({minSupport} or more shown, 1 kb or more apart). Dashed: pairs only.</div>
          <div>Every read counts (no mapping-quality filter), as in the viewer. Evidence for the reviewer: nothing here changes the call.</div>
        </Info></Legend></div>
      <div ref={box} className="relative mt-1 select-none" onMouseMove={onMove} onMouseLeave={() => setTip(null)} data-cgh-reads-plot>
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
              <div>Shown only: the call keeps its coordinates, copies and ISCN (the bins'). Check the reads in the viewer before using these positions.</div>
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
    </div>
  );
}
