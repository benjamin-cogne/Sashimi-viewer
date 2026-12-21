/**
 * Checks of the splicing signature's roles with linked conditions (spliceSignature.ts signatureRoles, linkedControls):
 * a linked condition of a tested sample (the same patient, e.g. cycloheximide-treated) is never made a control.
 * Run: npx tsx scripts/splice-signature-roles-check.ts
 */
import { linkedControls, signatureRoles } from '../src/standalone/spliceSignature';
import type { SampleLink } from '../src/components/sashimi/sampleLinks';

let pass = 0, fail = 0;
const eq = (what: string, got: unknown, want: unknown) => {
  const a = JSON.stringify(got), b = JSON.stringify(want);
  if (a === b) pass++; else { fail++; console.log(`FAIL ${what}\n  got  ${a}\n  want ${b}`); }
};

// PATIENT_untreated (1), PATIENT_CHX (2) linked to it, CTRL1 (3), CTRL2 (4), a DNA sample (5)
const S = [{ id: 1, rna: true }, { id: 2, rna: true }, { id: 3, rna: true }, { id: 4, rna: true }, { id: 5, rna: false }];
const L: SampleLink[] = [{ sampleIds: [1, 2], labels: { 2: 'CHX' } }];
eq('first tested: the patient and its CHX condition tested', signatureRoles(S, L, 'first'), { 1: 'case', 2: 'case', 3: 'control', 4: 'control', 5: 'skip' });
eq('no link: the first tested, the rest controls', signatureRoles(S, [], 'first'), { 1: 'case', 2: 'control', 3: 'control', 4: 'control', 5: 'skip' });
eq('the condition listed first: its reference tested with it', signatureRoles([S[1], S[2], S[0]], L, 'first'), { 2: 'case', 3: 'control', 1: 'case' });
eq('a DNA sample first: the first RNA sample leads', signatureRoles([S[4], S[2], S[3]], [{ sampleIds: [3, 4] }], 'first'), { 5: 'skip', 3: 'case', 4: 'case' });
eq('all tested', signatureRoles(S, L, 'case'), { 1: 'case', 2: 'case', 3: 'case', 4: 'case', 5: 'skip' });
eq('all controls', signatureRoles(S, L, 'control'), { 1: 'control', 2: 'control', 3: 'control', 4: 'control', 5: 'skip' });
// two controls linked together are two conditions of one control: allowed
eq('controls linked to each other: allowed', linkedControls({ 1: 'case', 2: 'case', 3: 'control', 4: 'control' }, [...L, { sampleIds: [3, 4] }]), []);

// a condition of a tested sample marked control by hand: reported, whichever is the reference
eq('CHX marked control', linkedControls({ 1: 'case', 2: 'control', 3: 'control', 4: 'control' }, L), [{ control: 2, tested: 1 }]);
eq('untreated marked control, CHX tested', linkedControls({ 1: 'control', 2: 'case', 3: 'control' }, L), [{ control: 1, tested: 2 }]);
eq('CHX left out: nothing', linkedControls({ 1: 'case', 2: 'skip', 3: 'control', 4: 'control' }, L), []);
eq('the patient all controls, nobody tested: nothing', linkedControls({ 1: 'control', 2: 'control', 3: 'case' }, L), []);
eq('three conditions', linkedControls({ 1: 'control', 2: 'skip', 6: 'case' }, [{ sampleIds: [1, 2, 6] }]), [{ control: 1, tested: 6 }]);

console.log(`${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
