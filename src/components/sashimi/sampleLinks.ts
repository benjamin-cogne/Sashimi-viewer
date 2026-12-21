/**
 * RNA-seq samples linked as the conditions of one analysis (one patient: untreated and cycloheximide, fibroblasts and
 * blood…). A sample dragged by its grip and dropped on another is linked to it; the sample dropped on is the reference
 * condition. Linked samples are drawn together, and the junctions unique to the primary analysis are judged against
 * the samples outside it only.
 */
/** An analysis: its samples, the first the reference condition (see ViewerSettings.links). */
export interface SampleLink { sampleIds: number[]; /** each condition's label, by sample id; absent = the sample's name */ labels?: Record<string, string> }
/**
 * `sid` linked to `onto` (dropped on it): taken out of any analysis it was in, then added after the conditions of
 * `onto`'s analysis, or with `onto` as the reference of a new one. Analyses left with one sample are dropped.
 */
export function linkSamples(links: SampleLink[], sid: number, onto: number): SampleLink[] {
  if (sid === onto) return links;
  const out = unlinkSample(links, sid);
  const i = out.findIndex(l => l.sampleIds.includes(onto));
  if (i >= 0) return out.map((l, k) => (k === i ? { ...l, sampleIds: [...l.sampleIds, sid] } : l));
  return [...out, { sampleIds: [onto, sid] }];
}
/** `sid` out of its analysis (its label with it); an analysis left with one sample is dropped. */
export function unlinkSample(links: SampleLink[], sid: number): SampleLink[] {
  return links.map(l => {
    if (!l.sampleIds.includes(sid)) return l;
    const { [String(sid)]: _, ...labels } = l.labels ?? {};
    return { sampleIds: l.sampleIds.filter(x => x !== sid), ...(Object.keys(labels).length ? { labels } : {}) };
  }).filter(l => l.sampleIds.length > 1);
}
/** Panel keys in their order, each analysis's samples moved together where its first one stands, in the analysis's order. */
export function groupLinkedKeys(keys: string[], links: SampleLink[]): string[] {
  let out = keys;
  for (const l of links) {
    const mine = l.sampleIds.map(id => `s:${id}`).filter(k => out.includes(k));
    if (mine.length < 2) continue;
    const set = new Set(mine), at = out.findIndex(k => set.has(k));
    const rest = out.filter(k => !set.has(k));
    const before = out.slice(0, at).filter(k => !set.has(k)).length;
    out = [...rest.slice(0, before), ...mine, ...rest.slice(before)];
  }
  return out;
}
/**
 * The primary analysis and its comparison: the samples of the first track's analysis (the first track alone when it
 * is not linked), and every other sample, in their order. A junction is unique to the primary analysis when it is in
 * one of its samples and in none of the others: its own conditions never count against it.
 */
export function primaryAnalysis(ids: number[], links: SampleLink[]): { own: Set<number>; others: number[] } {
  if (!ids.length) return { own: new Set(), others: [] };
  const own = new Set(links.find(l => l.sampleIds.includes(ids[0]))?.sampleIds ?? [ids[0]]);
  own.add(ids[0]);
  return { own, others: ids.filter(id => !own.has(id)) };
}
/** The other conditions of `id`'s analysis (none when it is not linked), in the analysis's order. */
export function linkedConditions(links: SampleLink[], id: number): number[] {
  return links.find(l => l.sampleIds.includes(id))?.sampleIds.filter(x => x !== id) ?? [];
}
