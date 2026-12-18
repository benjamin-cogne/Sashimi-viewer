/**
 * A UCSC getData answer for bigWig tracks (one item a run of bases: start, end, value) as one array a track over
 * [start, start + n), NaN where a track has none. Pure: run in baseValuesWorker.ts, or on the page when no worker starts.
 */
export function parseBaseValues(buf: ArrayBuffer, tracks: string[], start: number, n: number): { values: Float32Array[] | null; error: string | null } {
  let body: any = null;
  try { body = JSON.parse(new TextDecoder().decode(buf)); } catch { /* not JSON: said below */ }
  if (!body) return { values: null, error: 'not a JSON answer' };
  const end = start + n;
  return {
    error: null,
    values: tracks.map(track => {
      const out = new Float32Array(n).fill(NaN);
      for (const x of (body[track] ?? []) as { start: number; end: number; value: number }[]) for (let i = Math.max(start, x.start); i < Math.min(end, x.end); i++) out[i - start] = x.value;
      return out;
    }),
  };
}
