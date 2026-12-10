/**
 * Drawing a signal track (signal.ts: bedGraph, bigWig): a window's intervals turned into pixel columns, each with the
 * min, max and mean of the values under it (the extremes, so that no peak and no dip is lost at any zoom: M4, Jugel et
 * al., PVLDB 2014, as the coverage track draws), through the viewer's own x scale (a reversed axis, equal introns);
 * then the scale a column is drawn on, and the colours of each kind of data.
 */
import type { SignalKind, SignalProfile, SignalWindow } from '../../standalone/signal';

export interface SignalColumns {
  /** per pixel column of the plot: the extremes and the mean (coverage-weighted) of the values under it */
  min: Float32Array; max: Float32Array; mean: Float32Array;
  /** 1 where the column has data (a gap is no data, not 0) */
  has: Uint8Array;
}

/**
 * The pixel columns of [left, left + width) from a window: each interval spread over the columns it covers on screen
 * (x(start) to x(end), either way round), a column taking the min of the mins, the max of the maxes and the mean
 * weighted by the share of the column each interval covers.
 */
export function signalColumns(w: SignalWindow, x: (pos: number) => number, left: number, width: number): SignalColumns {
  const n = Math.max(0, Math.ceil(width));
  const min = new Float32Array(n).fill(Infinity), max = new Float32Array(n).fill(-Infinity), sum = new Float64Array(n), cov = new Float64Array(n), has = new Uint8Array(n);
  for (let i = 0; i < w.starts.length; i++) {
    const xa = x(w.starts[i]) - left, xb = x(w.ends[i]) - left;
    let a = Math.min(xa, xb), b = Math.max(xa, xb);
    if (b <= 0 || a >= n) continue;
    // an interval narrower than a column still reaches the column it falls in
    if (b - a < 1e-9) b = a + 1e-9;
    const c0 = Math.max(0, Math.floor(a)), c1 = Math.min(n - 1, Math.ceil(b) - 1);
    const lo = w.min[i], hi = w.max[i], mv = w.mean[i];
    for (let c = c0; c <= c1; c++) {
      const ov = Math.min(b, c + 1) - Math.max(a, c);
      if (ov <= 0) continue;
      if (lo < min[c]) min[c] = lo;
      if (hi > max[c]) max[c] = hi;
      sum[c] += mv * ov; cov[c] += ov; has[c] = 1;
    }
  }
  const mean = new Float32Array(n);
  for (let c = 0; c < n; c++) mean[c] = has[c] ? sum[c] / cov[c] : NaN;
  return { min, max, mean, has };
}

export type SignalScale = 'auto' | 'fixed' | 'shared';
export type SignalGraph = 'bar' | 'line' | 'heat';

/** the extremes of the columns with data: [lowest, highest] (null when none) */
export function columnsExtent(c: SignalColumns): [number, number] | null {
  let lo = Infinity, hi = -Infinity;
  for (let i = 0; i < c.has.length; i++) if (c.has[i]) { if (c.min[i] < lo) lo = c.min[i]; if (c.max[i] > hi) hi = c.max[i]; }
  return lo <= hi ? [lo, hi] : null;
}

/**
 * The range a track is drawn on: the profile's fixed range when asked (and it has one); else from the view's extremes
 * (or every track of the same kind's, `shared`): 0 to the highest for a positive signal, ± the largest magnitude for a
 * diverging one; a value at the top is drawn full height.
 */
export function signalRange(profile: SignalProfile, mode: SignalScale, extent: [number, number] | null): [number, number] {
  if (mode === 'fixed' && profile.fixed) return profile.fixed;
  if (!extent) return profile.fixed ?? (profile.diverging ? [-1, 1] : [0, 1]);
  if (profile.diverging) { const m = Math.max(Math.abs(extent[0]), Math.abs(extent[1])) || 1; return [-m, m]; }
  return [Math.min(0, extent[0]), extent[1] > 0 ? extent[1] : 1];
}

/** each kind's colours: the bars (values above 0, or all), those below 0, and the light tint of a column's range */
export const SIGNAL_COLORS: Record<SignalKind, { pos: string; neg: string }> = {
  fraction: { pos: '#7c3aed', neg: '#7c3aed' },
  percent: { pos: '#7c3aed', neg: '#7c3aed' },
  // a CNV log2 ratio: gains blue, losses red, as the CNV tracks of the page
  log2: { pos: '#2563eb', neg: '#dc2626' },
  signed: { pos: '#0f766e', neg: '#b45309' },
  pvalue: { pos: '#b45309', neg: '#b45309' },
  counts: { pos: '#475569', neg: '#475569' },
  positive: { pos: '#0e7490', neg: '#0e7490' },
};

/** a number as the axis and tooltips write it: 3 significant digits, no trailing zeros */
export const fmtSignal = (v: number) => (Number.isInteger(v) ? String(v) : Math.abs(v) >= 1000 ? v.toFixed(0) : String(Number(v.toPrecision(3))));
