/**
 * Checks of the settings the RNA and the DNA tracks each have (reads track, Min VAF, least reads): (1) a session keeps
 * the two sets apart, their samples by name, renumbered when it opens; (2) one saved when they were a single set opens
 * with its values in both; (3) whether a state shows the reads of a kind.
 *   npx tsx scripts/track-settings-check.ts
 */
import type { ViewerState } from '../src/components/SashimiViewer';
import { dnaSettingsOf, readsOnFor } from '../src/components/sashimi/trackSettings';
import { buildSession, parseSession, viewerSettingsOf } from '../src/standalone/session';

let pass = 0, fail = 0;
const eq = (name: string, got: unknown, want: unknown) => { if (JSON.stringify(got) === JSON.stringify(want)) pass++; else { fail++; console.log(`FAIL ${name}: ${JSON.stringify(got)} instead of ${JSON.stringify(want)}`); } };

const sample = (id: number, name: string) => ({ id, name, file: { name: `${name}.bam`, size: 1 }, index: { name: `${name}.bam.bai` }, kind: 'bam' }) as any;
const state = (x: Partial<ViewerState>): ViewerState => ({ reads: false, readsAll: false, readsSample: null, minVafPct: 10, minJunctionReads: 3, groups: [], hiddenJunctions: [], gene: { name: 'G', chrom: 'chr1', start: 1, end: 100 }, view: { chrom: 'chr1', start: 1, end: 100 }, mark: null, ...x }) as ViewerState;
const text = (x: Partial<ViewerState>) => JSON.stringify(buildSession({ build: 'GRCh38', samples: [sample(1, 'rna'), sample(2, 'dna')], fasta: null, state: state(x) } as any));
const open = (t: string) => viewerSettingsOf(parseSession(t), [sample(8, 'dna'), sample(9, 'rna')]);

const two = open(text({ reads: true, readsSample: 1, minVafPct: 15, minJunctionReads: 7, dna: { reads: false, readsAll: true, readsSample: 2, minVafPct: 25, minReads: 4, minReadsSet: true } }));
eq('RNA settings kept', [two.reads, two.readsSample, two.minVafPct, two.minJunctionReads], [true, 9, 15, 7]);
eq('DNA settings kept', dnaSettingsOf(two), { reads: false, readsAll: true, readsSample: 8, minVafPct: 25, minReads: 4, minReadsSet: true });
eq('reads of a kind', [readsOnFor(two, 'rna'), readsOnFor(two, 'dna')], [true, false]);

const old = open(text({ reads: true, readsSample: 2, minVafPct: 5, minJunctionReads: 6, minJunctionReadsSet: true }));
eq('a single set opens in both', dnaSettingsOf(old), { reads: true, readsAll: false, readsSample: 8, minVafPct: 5, minReads: 6, minReadsSet: true });
eq('the default is not a typed value', dnaSettingsOf(open(text({}))).minReadsSet, false);
eq('a value from before the flag is', dnaSettingsOf({ minJunctionReads: 5 }).minReadsSet, true);

console.log(`track-settings-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
