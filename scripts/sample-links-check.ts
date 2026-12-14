/**
 * Checks of the linked conditions (sampleLinks.ts): linking by a drop, unlinking, panels kept together, and the
 * comparison behind "unique to the primary": the primary analysis's own conditions never count against it.
 * Run: npx tsx scripts/sample-links-check.ts
 */
import { groupLinkedKeys, linkSamples, primaryAnalysis, unlinkSample, type SampleLink } from '../src/components/sashimi/sampleLinks';

let pass = 0, fail = 0;
const eq = (what: string, got: unknown, want: unknown) => {
  const a = JSON.stringify(got), b = JSON.stringify(want);
  if (a === b) pass++; else { fail++; console.log(`FAIL ${what}\n  got  ${a}\n  want ${b}`); }
};

// linking: the sample dropped on is the reference; a third joins the analysis after the others
let L: SampleLink[] = [];
L = linkSamples(L, 2, 1); eq('drop 2 on 1', L, [{ sampleIds: [1, 2] }]);
L = linkSamples(L, 3, 2); eq('drop 3 on a condition joins its analysis', L, [{ sampleIds: [1, 2, 3] }]);
L = linkSamples(L, 1, 1); eq('dropped on itself: nothing', L, [{ sampleIds: [1, 2, 3] }]);
L = linkSamples(L, 5, 4); eq('a second analysis', L, [{ sampleIds: [1, 2, 3] }, { sampleIds: [4, 5] }]);
L = linkSamples(L, 3, 4); eq('a condition moved to another analysis', L, [{ sampleIds: [1, 2] }, { sampleIds: [4, 5, 3] }]);
L = linkSamples(L, 2, 6); eq('the last condition leaves: its analysis is dropped', L, [{ sampleIds: [4, 5, 3] }, { sampleIds: [6, 2] }]);

// unlinking, labels going with the sample
let M: SampleLink[] = [{ sampleIds: [1, 2, 3], labels: { 2: 'CHX', 3: 'puromycin' } }];
M = unlinkSample(M, 2); eq('unlink a condition', M, [{ sampleIds: [1, 3], labels: { 3: 'puromycin' } }]);
M = unlinkSample(M, 1); eq('unlink the reference of two: no analysis left', M, []);
eq('unlink the reference of three: the next one leads', unlinkSample([{ sampleIds: [1, 2, 3] }], 1), [{ sampleIds: [2, 3] }]);

// panels: an analysis's conditions together, the reference first, where its first sample stands
eq('grouped where the first stands', groupLinkedKeys(['tx', 's:3', 's:7', 's:1', 's:2'], [{ sampleIds: [1, 2, 3] }]), ['tx', 's:1', 's:2', 's:3', 's:7']);
eq('a sample not shown is left out', groupLinkedKeys(['s:9', 's:2', 's:8'], [{ sampleIds: [1, 2] }]), ['s:9', 's:2', 's:8']);
eq('two analyses', groupLinkedKeys(['s:1', 's:4', 's:2', 's:5'], [{ sampleIds: [1, 2] }, { sampleIds: [4, 5] }]), ['s:1', 's:2', 's:4', 's:5']);

// the comparison: the primary's analysis against every other sample
const one = primaryAnalysis([1, 2, 3, 4], [{ sampleIds: [1, 2] }]);
eq('primary analysis', [...one.own].sort(), [1, 2]); eq('its comparison', one.others, [3, 4]);
const cond = primaryAnalysis([2, 1, 3], [{ sampleIds: [1, 2] }]);
eq('a condition first: the same analysis', [...cond.own].sort(), [1, 2]); eq('same comparison', cond.others, [3]);
const none = primaryAnalysis([3, 1, 2], [{ sampleIds: [1, 2] }]);
eq('an unlinked primary: alone', [...none.own], [3]); eq('every other sample, conditions of others included', none.others, [1, 2]);

// the unique junctions that follow: a junction in the patient's two conditions, absent elsewhere, is unique to it
const junctions: Record<number, string[]> = { 1: ['a', 'x'], 2: ['a', 'x', 'y'], 3: ['a'], 4: ['a', 'z'] };
const uniqueOf = (ids: number[], links: SampleLink[]) => {
  const { own, others } = primaryAnalysis(ids, links), seen = new Set(others.flatMap(id => junctions[id]));
  return Object.fromEntries([...own].map(id => [id, junctions[id].filter(k => !seen.has(k))]));
};
eq('without links: the CHX sample hides x', uniqueOf([1, 2, 3, 4], []), { 1: [] });
eq('linked: x unique in both conditions, y in CHX', uniqueOf([1, 2, 3, 4], [{ sampleIds: [1, 2] }]), { 1: ['x'], 2: ['x', 'y'] });

console.log(`sample-links-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
