/**
 * The CNV screen's plot, in the viewer above the tracks: the log ratio of each bin of a depth scan (DepthScan.tsx), over
 * the genome (chromosomes side by side) or one chromosome (with its cytobands), its CBS segments and calls, and the
 * calls' table. A click on a call (bar or row) opens it in the viewer; on the genome, a click on a chromosome opens it
 * in the plot. Each call can be checked with its reads (judgeCall: the reads of mapping quality 20 or more inside the call
 * against its flanks), the check the index cannot make, it has no mapping quality.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { Icon } from '../components/sashimi/controls';
import { CHECK_MAPQ, MASKED_STAINS, checkWindows, judgeCall, type CallCheck, type ScanCall } from '../components/sashimi/depthScan';
import type { CnvScan } from './DepthScan';
import type { LocalDataSource } from './localSource';

type Locus = { chrom: string; start: number; end: number };
const H = 190, TOP = 16, AXIS = 18, LEFT = 34;
const RANGES = [1, 2, 3];
const STAIN: Record<string, string> = { gneg: '#f8fafc', gpos25: '#d4d4d8', gpos50: '#a1a1aa', gpos75: '#71717a', gpos100: '#3f3f46', acen: '#fca5a5', gvar: '#c7d2fe', stalk: '#e9d5ff' };
const fmt = (n: number) => n.toLocaleString('en-US');
const size = (bp: number) => (bp >= 1e6 ? `${(bp / 1e6).toFixed(2)} Mb` : `${(bp / 1e3).toFixed(bp < 1e4 ? 1 : 0)} kb`);
const callText = (c: ScanCall) => `${c.kind === 'loss' ? 'del' : 'dup'} x${c.copies}`;
const VERDICT: Record<CallCheck['verdict'], { cls: string; tip: string }> = {
  confirmed: { cls: 'bg-emerald-50 text-emerald-800 border-emerald-200', tip: 'The reads of good mapping quality go the call\'s way against its flanks' },
  'not confirmed': { cls: 'bg-slate-100 text-slate-600 border-slate-200', tip: 'The reads of good mapping quality do not go the call\'s way: likely an artefact of the index depth (multi-mapping reads, compression)' },
  'low mappability': { cls: 'bg-amber-50 text-amber-800 border-amber-200', tip: 'Under half of the reads inside map uniquely: a repeated or duplicated stretch, where the depth says little of the copies' },
  'no reads': { cls: 'bg-slate-50 text-slate-500 border-slate-200', tip: 'No read to compare (no flank, or none read)' },
};

export function CnvScanPanel({ scan, ds, view, goTo, onClose }: {
  scan: CnvScan; ds: LocalDataSource; view: Locus;
  goTo: (l: Locus, pad?: number) => void; onClose: () => void;
}) {
  const { result: r, calls } = scan;
  const [zoom, setZoom] = useState<string | null>(scan.chrom);
  const [range, setRange] = useState(1);
  const [w, setW] = useState(800);
  const [hover, setHover] = useState<{ x: number; y: number; text: string } | null>(null);
  const [checks, setChecks] = useState<Record<number, CallCheck | 'busy' | string>>({});
  const [checking, setChecking] = useState<{ done: number; n: number } | null>(null);
  const [hideUnconfirmed, setHideUnconfirmed] = useState(false);
  const [listOpen, setListOpen] = useState(true);
  const abort = useRef<AbortController | null>(null);
  const box = useRef<HTMLDivElement>(null), cv = useRef<HTMLCanvasElement>(null);
  useEffect(() => { setZoom(scan.chrom); setChecks({}); setChecking(null); abort.current?.abort(); }, [scan]);
  useEffect(() => () => abort.current?.abort(), []);
  useEffect(() => {
    const el = box.current; if (!el) return;
    const ro = new ResizeObserver(() => setW(Math.max(300, el.clientWidth))); ro.observe(el); return () => ro.disconnect();
  }, []);

  // the chromosomes drawn, their lengths (the end of their last bin) and x offsets
  const chroms = useMemo(() => {
    const m = new Map<string, number>();
    for (const x of r.rows) m.set(x.chrom, Math.max(m.get(x.chrom) ?? 0, x.end));
    return [...m].map(([chrom, len]) => ({ chrom, len }));
  }, [r]);
  const shown = zoom ? chroms.filter(c => c.chrom === zoom) : chroms;
  const plotW = w - LEFT - 8, gap = shown.length > 1 ? 2 : 0;
  const total = shown.reduce((s, c) => s + c.len, 0), scale = (plotW - gap * (shown.length - 1)) / Math.max(1, total);
  const xOf = useMemo(() => { const o = new Map<string, number>(); let x = LEFT; for (const c of shown) { o.set(c.chrom, x); x += c.len * scale + gap; } return o; }, [shown, scale, gap]);
  const X = (chrom: string, pos: number) => (xOf.get(chrom) ?? 0) + pos * scale;
  const plotTop = TOP + (zoom ? 10 : 0), plotH = H - plotTop - AXIS, Y = (lr: number) => plotTop + plotH / 2 - (Math.max(-range, Math.min(range, lr)) / range) * (plotH / 2 - 3);
  const isHidden = (i: number) => hideUnconfirmed && typeof checks[i] === 'object' && (checks[i] as CallCheck).verdict !== 'confirmed';
  const visibleCalls = calls.map((c, i) => ({ c, i })).filter(({ c, i }) => xOf.has(c.chrom) && !isHidden(i));

  useEffect(() => {
    const c = cv.current; if (!c) return;
    const dpr = window.devicePixelRatio || 1;
    c.width = w * dpr; c.height = H * dpr; c.style.width = `${w}px`; c.style.height = `${H}px`;
    const g = c.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, H);
    // chromosome shading, labels
    shown.forEach((ch, k) => {
      const x0 = xOf.get(ch.chrom)!, x1 = x0 + ch.len * scale;
      if (k % 2) { g.fillStyle = '#f1f5f9'; g.fillRect(x0, plotTop, x1 - x0, plotH); }
      g.fillStyle = '#64748b'; g.font = '10px system-ui, sans-serif'; g.textAlign = 'center';
      if (!zoom && x1 - x0 > 9) g.fillText(ch.chrom.replace('chr', ''), (x0 + x1) / 2, H - 5);
    });
    if (zoom) {
      // cytobands, and Mb ticks
      for (const b of scan.bands.get(zoom) ?? []) { g.fillStyle = STAIN[b.stain] ?? '#e2e8f0'; g.fillRect(X(zoom, b.start), TOP - 2, Math.max(1, (b.end - b.start) * scale), 7); }
      const len = shown[0]?.len ?? 0, step = [1e6, 2e6, 5e6, 1e7, 2e7, 5e7].find(s => (len / s) * 60 < plotW) ?? 1e8;
      g.fillStyle = '#64748b'; g.font = '10px system-ui, sans-serif'; g.textAlign = 'center';
      for (let p = 0; p <= len; p += step) { const x = X(zoom, p); g.fillRect(x, plotTop + plotH, 1, 3); g.fillText(`${p / 1e6} Mb`, x, H - 4); }
    }
    // the axis: 0, ±0.2 dashed, the range
    g.textAlign = 'right'; g.fillStyle = '#64748b'; g.font = '10px system-ui, sans-serif';
    for (const v of [range, 0, -range]) { g.fillText(v > 0 ? `+${v}` : String(v), LEFT - 4, Y(v) + 3); }
    g.strokeStyle = '#94a3b8'; g.lineWidth = 1; g.beginPath(); g.moveTo(LEFT, Y(0) + 0.5); g.lineTo(w - 8, Y(0) + 0.5); g.stroke();
    g.setLineDash([3, 3]); g.strokeStyle = '#cbd5e1';
    for (const v of [0.2, -0.2]) { g.beginPath(); g.moveTo(LEFT, Y(v) + 0.5); g.lineTo(w - 8, Y(v) + 0.5); g.stroke(); }
    g.setLineDash([]);
    // the bins: black within ±0.2, red above, green below (the array-CGH page's colours); clipped ones as triangles
    const sz = zoom ? 2 : 1.6;
    for (const b of r.rows) {
      if (!xOf.has(b.chrom) || !Number.isFinite(b.lr)) continue;
      const x = X(b.chrom, (b.start + b.end) / 2);
      g.fillStyle = b.lr > 0.2 ? '#dc2626' : b.lr < -0.2 ? '#16a34a' : '#1e293b';
      if (Math.abs(b.lr) > range) { const y = b.lr > 0 ? plotTop + 1 : plotTop + plotH - 1, d = b.lr > 0 ? 1 : -1; g.beginPath(); g.moveTo(x - 2.5, y + d * 4); g.lineTo(x + 2.5, y + d * 4); g.lineTo(x, y); g.fill(); continue; }
      g.fillRect(x - sz / 2, Y(b.lr) - sz / 2, sz, sz);
    }
    // segments
    g.strokeStyle = '#a21caf'; g.lineWidth = 2;
    for (const [chrom, ss] of scan.segs) {
      if (!xOf.has(chrom)) continue;
      for (const s of ss) { g.beginPath(); g.moveTo(X(chrom, s.start), Y(s.mean)); g.lineTo(Math.max(X(chrom, s.end), X(chrom, s.start) + 1), Y(s.mean)); g.stroke(); }
    }
    // the calls: bars over the plot, loss red / gain blue; checked: solid when confirmed, pale when not
    for (const { c, i } of visibleCalls) {
      const ck = checks[i], dim = typeof ck === 'object' && ck.verdict !== 'confirmed';
      g.fillStyle = c.kind === 'loss' ? (dim ? '#fecaca' : '#dc2626') : (dim ? '#bfdbfe' : '#2563eb');
      g.fillRect(X(c.chrom, c.start), zoom ? 2 : 3, Math.max(2, (c.end - c.start) * scale), zoom ? 5 : 8);
    }
    // where the viewer is
    if (xOf.has(view.chrom)) {
      const x0 = X(view.chrom, view.start), x1 = X(view.chrom, view.end);
      g.fillStyle = 'rgba(13,148,136,.18)'; g.fillRect(x0 - 1, plotTop, Math.max(2, x1 - x0 + 2), plotH);
      g.fillStyle = '#0d9488'; g.fillRect((x0 + x1) / 2 - 0.5, plotTop, 1, plotH);
    }
  }, [w, shown, xOf, scale, r, scan, range, zoom, checks, hideUnconfirmed, view.chrom, view.start, view.end]); // eslint-disable-line react-hooks/exhaustive-deps

  const at = (e: React.MouseEvent) => {
    const rc = cv.current!.getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    const ch = shown.find(c => x >= xOf.get(c.chrom)! && x <= xOf.get(c.chrom)! + c.len * scale);
    const call = y < plotTop ? visibleCalls.find(({ c }) => x >= X(c.chrom, c.start) - 2 && x <= X(c.chrom, c.end) + 2) : undefined;
    return { x, y, ch, call, pos: ch ? Math.round((x - xOf.get(ch.chrom)!) / scale) : 0 };
  };
  const open = (c: ScanCall) => goTo({ chrom: c.chrom, start: c.start, end: c.end }, Math.round((c.end - c.start) * 0.15));
  const onMove = (e: React.MouseEvent) => {
    const a = at(e);
    if (a.call) { setHover({ x: a.x, y: a.y, text: `${callText(a.call.c)} · ${a.call.c.chrom}:${fmt(a.call.c.start)}-${fmt(a.call.c.end)} · ${size(a.call.c.end - a.call.c.start + 1)} · log2 ${a.call.c.mean.toFixed(2)} · ${a.call.c.n} bins — click: open in the viewer` }); return; }
    if (!a.ch) { setHover(null); return; }
    const b = r.rows.find(x => x.chrom === a.ch!.chrom && a.pos >= x.start && a.pos < x.end);
    setHover({ x: a.x, y: a.y, text: `${a.ch.chrom}:${fmt(a.pos)}${b ? ` · bin ${fmt(b.start + 1)}-${fmt(b.end)} · log2 ${Number.isFinite(b.lr) ? b.lr.toFixed(2) : 'left out'}` : ''} — click: ${zoom ? 'open here in the viewer' : 'this chromosome'}` });
  };
  const onClick = (e: React.MouseEvent) => {
    const a = at(e);
    if (a.call) { open(a.call.c); return; }
    if (!a.ch) return;
    if (!zoom) { setZoom(a.ch.chrom); return; }
    const half = Math.max(scan.bin * 2, 50_000);
    goTo({ chrom: a.ch.chrom, start: Math.max(1, a.pos - half), end: a.pos + half });
  };

  const masked = (chrom: string) => (s: number, e: number) => (scan.bands.get(chrom) ?? []).some(b => MASKED_STAINS.has(b.stain) && s < b.end && e > b.start);
  const check = async () => {
    abort.current?.abort();
    const ac = new AbortController(); abort.current = ac;
    const todo = visibleCalls.filter(({ i }) => typeof checks[i] !== 'object');
    setChecking({ done: 0, n: todo.length });
    for (const [k, { c, i }] of todo.entries()) {
      if (ac.signal.aborted) return;
      setChecks(p => ({ ...p, [i]: 'busy' }));
      try {
        const len = chroms.find(x => x.chrom === c.chrom)?.len ?? c.end;
        const wins = checkWindows(c, len, masked(c.chrom));
        const ws = [...wins.inside, ...wins.flanks], ni = wins.inside.length;
        const counts = await ds.mapqCounts(scan.sample.id, c.chrom, ws, CHECK_MAPQ, ac.signal);
        // the reference samples' reads at the same windows, summed (the scan's normalisation, for the reads)
        const refCounts = await Promise.all(scan.refs.map(x => ds.mapqCounts(x.id, c.chrom, ws, CHECK_MAPQ, ac.signal)));
        const add = (k: number) => ({ all: refCounts.reduce((a, rc) => a + rc[k].all, 0), hq: refCounts.reduce((a, rc) => a + rc[k].hq, 0) });
        const ref = refCounts.length ? { inside: ws.slice(0, ni).map((_, k) => add(k)), flanks: ws.slice(ni).map((_, k) => add(ni + k)) } : undefined;
        const res = judgeCall(c.kind, c.hemi, counts.slice(0, ni), counts.slice(ni), ref);
        setChecks(p => ({ ...p, [i]: res }));
      } catch (e) {
        if (ac.signal.aborted) return;
        setChecks(p => ({ ...p, [i]: (e as Error).message }));
      }
      setChecking({ done: k + 1, n: todo.length });
    }
    setChecking(null);
  };
  const nChecked = Object.values(checks).filter(x => typeof x === 'object').length;
  const nConfirmed = Object.values(checks).filter(x => typeof x === 'object' && x.verdict === 'confirmed').length;
  const listed = calls.map((c, i) => ({ c, i })).filter(({ c, i }) => (!zoom || c.chrom === zoom) && !isHidden(i));
  const btn = 'inline-flex items-center gap-1 h-[26px] px-2 rounded-[6px] border border-slate-200 bg-white text-[12px] text-slate-700 hover:bg-slate-50 disabled:opacity-40';

  return (
    <div className="mx-5 mb-3 rounded-lg border border-slate-200 bg-white" data-cnv-panel>
      <div className="flex flex-wrap items-center gap-2 px-3 pt-2 pb-1 text-[12px]">
        <span className="font-semibold text-slate-900">CNV screen · {scan.sample.name}</span>
        <span className="text-slate-500" title={`Read depth from ${scan.about.src}; normalised by ${scan.about.norm}; sex ${scan.about.sex}; bins of ${size(scan.bin)}, ${r.n - r.masked} with a value, ${r.masked} left out (centromeres, heterochromatin, PARs, no reads)`}>
          {scan.chrom ?? 'chr1–22, X, Y'} · {size(scan.bin)} bins · vs {scan.refs.length ? scan.refs.map(s => s.name).join(', ') : 'own median'} · {scan.sex} · noise {r.noise.toFixed(3)} · <b className="text-slate-700">{calls.length} call{calls.length === 1 ? '' : 's'}</b>
          {nChecked > 0 && <> · <span className="text-emerald-700">{nConfirmed} confirmed</span> / {nChecked} checked</>}
        </span>
        <span className="ml-auto flex flex-wrap items-center gap-1.5">
          {zoom && !scan.chrom && <button className={btn} onClick={() => setZoom(null)} title="Back to the whole genome">whole genome</button>}
          <span className="inline-flex rounded-[6px] border border-slate-200 overflow-hidden" title="Log-ratio range of the plot (beyond: triangles)">
            {RANGES.map(v => <button key={v} onClick={() => setRange(v)} className={`h-[24px] px-1.5 text-[11px] ${range === v ? 'bg-accent-600 text-white' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>±{v}</button>)}
          </span>
          {checking
            ? <button className={btn} onClick={() => { abort.current?.abort(); setChecking(null); setChecks(p => Object.fromEntries(Object.entries(p).filter(([, v]) => v !== 'busy'))); }} title="Stop the check">checking {checking.done}/{checking.n} · stop</button>
            : <button className={btn} onClick={() => void check()} disabled={!visibleCalls.some(({ i }) => typeof checks[i] !== 'object')} data-cnv-check
                title={`Check each call${zoom ? ` of ${zoom}` : ''} with its reads: the reads of mapping quality ${CHECK_MAPQ} or more in 8 windows of 2 kb inside it against 4 on each side${scan.refs.length ? `, over the same in ${scan.refs.map(x => x.name).join(', ')}` : ''} (the index counts every read, multi-mapping ones too). Seconds per call from disk; about 15 MB per call and sample of a 60× BAM from a URL`}>
                <Icon name="reads" size={13} />Check with reads (MAPQ ≥ {CHECK_MAPQ})</button>}
          {nChecked > 0 && <label className="inline-flex items-center gap-1 text-[12px] text-slate-600" title="Hide the calls checked and not confirmed"><input type="checkbox" checked={hideUnconfirmed} onChange={e => setHideUnconfirmed(e.target.checked)} />confirmed only</label>}
          <button className={btn} onClick={scan.toCgh} title="The same bins on the array-CGH page, as a probes-only patient: ISCN, ClinGen, DGV, classification and export">Array-CGH page ›</button>
          <button className="w-[26px] h-[26px] grid place-items-center rounded-[6px] text-slate-500 hover:bg-slate-100" onClick={onClose} title="Close the CNV screen" aria-label="Close the CNV screen"><Icon name="x" size={14} /></button>
        </span>
      </div>
      <div ref={box} className="relative px-0">
        <canvas ref={cv} onMouseMove={onMove} onMouseLeave={() => setHover(null)} onClick={onClick} className="block cursor-pointer" data-cnv-plot />
        {hover && <div className="pointer-events-none absolute z-10 px-2 py-1 rounded bg-slate-900/90 text-white text-[11px] whitespace-nowrap" style={{ left: Math.min(hover.x + 10, w - 360), top: hover.y + 12 }}>{hover.text}</div>}
      </div>
      <div className="px-3 pb-2 pt-1 text-[11px] text-slate-500 flex flex-wrap gap-x-3">
        <span>dots: log2 of the depth ratio per bin, black within ±0.2, <span className="text-red-600">red above</span>, <span className="text-green-700">green below</span> · <span className="text-fuchsia-700">segments</span> (CBS) · bars: <span className="text-red-600">loss</span> / <span className="text-blue-600">gain</span> · <span className="text-teal-700">the viewer's window</span></span>
        <button className="underline" onClick={() => setListOpen(v => !v)}>{listOpen ? 'hide' : 'show'} the {listed.length} call{listed.length === 1 ? '' : 's'}{zoom ? ` of ${zoom}` : ''}</button>
      </div>
      {listOpen && listed.length > 0 && (
        <div className="max-h-[220px] overflow-auto border-t border-slate-100">
          <table className="w-full text-[11.5px]">
            <thead className="sticky top-0 bg-slate-50 text-slate-500"><tr>
              <th className="text-left font-medium px-3 py-1">Region</th><th className="text-right font-medium px-2">Size</th><th className="text-left font-medium px-2">Call</th>
              <th className="text-right font-medium px-2" title="Mean log2 of the segment's bins">log2</th><th className="text-right font-medium px-2">Bins</th>
              <th className="text-left font-medium px-2" title={`The check with the reads: log2 of the reads of MAPQ ≥ ${CHECK_MAPQ} inside over the flanks${scan.refs.length ? ', over the same in the reference' : ''}, and the share of the reads inside that map uniquely (MAPQ ≥ ${CHECK_MAPQ})`}>Reads (MAPQ ≥ {CHECK_MAPQ})</th>
            </tr></thead>
            <tbody>
              {listed.map(({ c, i }) => {
                const ck = checks[i];
                return (
                  <tr key={i} onClick={() => open(c)} className="cursor-pointer hover:bg-accent-50 border-t border-slate-50" data-cnv-call>
                    <td className="px-3 py-0.5 font-mono">{c.chrom}:{fmt(c.start)}-{fmt(c.end)}</td>
                    <td className="px-2 text-right tabular-nums">{size(c.end - c.start + 1)}</td>
                    <td className="px-2"><span className={`px-1 rounded text-[10.5px] font-semibold ${c.kind === 'loss' ? 'bg-red-50 text-red-700' : 'bg-blue-50 text-blue-700'}`}>{callText(c)}</span></td>
                    <td className="px-2 text-right tabular-nums">{c.mean.toFixed(2)}</td>
                    <td className="px-2 text-right tabular-nums">{c.n}</td>
                    <td className="px-2" data-cnv-verdict>
                      {ck === 'busy' ? <span className="text-slate-400">reading…</span>
                        : typeof ck === 'string' ? <span className="text-red-600" title={ck}>failed</span>
                        : ck ? <span title={`${VERDICT[ck.verdict].tip}. log2 ${Number.isFinite(ck.lrHq) ? ck.lrHq.toFixed(2) : '–'} inside / flanks; MAPQ ≥ ${CHECK_MAPQ}: ${Math.round(ck.hqInside * 100)} % of the reads inside, ${Math.round(ck.hqFlanks * 100)} % in the flanks (${fmt(ck.reads)} reads)`}>
                            <span className={`px-1 rounded border text-[10.5px] ${VERDICT[ck.verdict].cls}`}>{ck.verdict}</span>
                            <span className="ml-1.5 text-slate-500 tabular-nums">{Number.isFinite(ck.lrHq) ? `${ck.lrHq > 0 ? '+' : ''}${ck.lrHq.toFixed(2)}` : ''} · {Math.round(ck.hqInside * 100)} % uniq.</span>
                          </span>
                        : <span className="text-slate-300">–</span>}
                    </td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </div>
      )}
    </div>
  );
}
