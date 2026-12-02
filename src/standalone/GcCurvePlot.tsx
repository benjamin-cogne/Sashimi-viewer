/**
 * The GC curve of a scan (depthScan.ts `ScanGc`), drawn small: its points, the straight lines between them, dashed
 * where it is held flat beyond its ends; and its figures in words. Shown in the ⓘ of the scan's strip on the CNVs page (CnvScanStrip.tsx).
 */
import type { GcCurve } from '../components/sashimi/gcContent';
import type { GcQuality, ScanGc } from '../components/sashimi/depthScan';

const W = 260, H = 120, L = 36, R = 8, T = 8, B = 26;
const signed = (v: number, d = 2) => `${v >= 0 ? '+' : '−'}${Math.abs(v).toFixed(d)}`;

export function GcCurvePlot({ curve }: { curve: GcCurve }) {
  const n = curve.gc.length, g0 = curve.gc[0], g1 = curve.gc[n - 1];
  // GC axis: ticks every 5 %, a little past the curve's ends (the flat stretches)
  const x0 = Math.floor((g0 - 0.02) * 20) / 20, x1 = Math.ceil((g1 + 0.02) * 20) / 20;
  const y0 = Math.min(-0.1, Math.floor(Math.min(...curve.lr) * 10) / 10), y1 = Math.max(0.1, Math.ceil(Math.max(...curve.lr) * 10) / 10);
  const x = (g: number) => L + ((g - x0) / (x1 - x0)) * (W - L - R), y = (v: number) => T + ((y1 - v) / (y1 - y0)) * (H - T - B);
  const xt: number[] = []; for (let g = x0; g <= x1 + 1e-9; g += 0.05) xt.push(g);
  const every = xt.length > 7 ? 2 : 1;
  return (
    <svg width={W} height={H} viewBox={`0 0 ${W} ${H}`} role="img" data-gc-curve-plot className="block font-sans"
      aria-label={`The sample's GC curve: ${n} points from ${(g0 * 100).toFixed(0)} to ${(g1 * 100).toFixed(0)} % GC, log2 depth from ${signed(Math.min(...curve.lr))} to ${signed(Math.max(...curve.lr))}`}>
      {[y0, 0, y1].map(v => <g key={v}>
        <line x1={L} x2={W - R} y1={y(v)} y2={y(v)} stroke={v === 0 ? '#94a3b8' : '#e2e8f0'} strokeWidth={1} />
        <text x={L - 4} y={y(v) + 3} textAnchor="end" fontSize={9} fill="#64748b">{v === 0 ? '0' : signed(v, 1)}</text>
      </g>)}
      {xt.map((g, i) => <g key={i}>
        <line x1={x(g)} x2={x(g)} y1={H - B} y2={H - B + 3} stroke="#94a3b8" strokeWidth={1} />
        {i % every === 0 && <text x={x(g)} y={H - B + 12} textAnchor="middle" fontSize={9} fill="#64748b">{(g * 100).toFixed(0)}</text>}
      </g>)}
      <text x={(L + W - R) / 2} y={H - 2} textAnchor="middle" fontSize={9} fill="#64748b">GC content of the bin (%)</text>
      <text transform={`translate(8 ${(T + H - B) / 2}) rotate(-90)`} textAnchor="middle" fontSize={9} fill="#64748b">log2 depth</text>
      {/* held flat beyond the first and the last point */}
      <line x1={x(x0)} x2={x(g0)} y1={y(curve.lr[0])} y2={y(curve.lr[0])} stroke="#475569" strokeWidth={1.5} strokeDasharray="3 3" data-gc-flat />
      <line x1={x(g1)} x2={x(x1)} y1={y(curve.lr[n - 1])} y2={y(curve.lr[n - 1])} stroke="#475569" strokeWidth={1.5} strokeDasharray="3 3" data-gc-flat />
      <polyline points={curve.gc.map((g, i) => `${x(g).toFixed(1)},${y(curve.lr[i]).toFixed(1)}`).join(' ')} fill="none" stroke="#475569" strokeWidth={1.5} strokeLinejoin="round" />
      {curve.gc.map((g, i) => <circle key={i} cx={x(g)} cy={y(curve.lr[i])} r={2.2} fill="#1e293b" stroke="#fff" strokeWidth={0.8}>
        <title>{`${(g * 100).toFixed(1)} % GC: ${signed(curve.lr[i])} log2 (median of ${curve.n[i].toLocaleString('en-US')} bins)`}</title>
      </circle>)}
    </svg>
  );
}

/** the figures of an applied correction, a line each */
export function GcFigures({ g, build }: { g: ScanGc; build: string }) {
  const q = g.quality as GcQuality, n = (v: number) => v.toLocaleString('en-US'), pct = (v: number) => (v * 100).toFixed(0);
  return <>
    <div data-gc-figures><b>{q.points} points</b> over {pct(q.gcFrom)}–{pct(q.gcTo)} % GC, from {n(q.bins)} autosomal bins of the sample.</div>
    <div>Curve from <b>{signed(q.lrMin)}</b> to <b>{signed(q.lrMax)}</b> log2: each bin's depth is divided by its value at the bin's GC.</div>
    <div><b>{n(q.beyond)}</b> of {n(q.kept)} bins ({q.kept ? ((100 * q.beyond) / q.kept).toFixed(1) : '0.0'} %) lie beyond the curve's ends, where it is held flat (dashed).</div>
    <div>{n(g.noGc)} bin{g.noGc === 1 ? '' : 's'} with reads but no GC value left out.</div>
    {q.cell > 0 && <div>Bins of {n(q.bin)} bp; GC table {build}, cells of {n(q.cell)} bp{q.approx ? <>: <span className="text-amber-800">{q.bin < q.cell ? 'bins smaller than a cell' : 'bins off the cells\' grid'}, GC approximate{q.bin < q.cell ? '' : ' at their edges'}</span></> : ''}.</div>}
  </>;
}
