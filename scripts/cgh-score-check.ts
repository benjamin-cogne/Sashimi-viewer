// Unit checks of the priority rules (invented calls only): size alone is a minor argument (MODERATE, never HIGH), a
// call without a protein-coding gene is LOW whatever its size, genes not read are unknown (not none).
// Run: npx esbuild scripts/cgh-score-check.ts --bundle --platform=node --outfile=/tmp/cgh-score-check.cjs && node /tmp/cgh-score-check.cjs
import { scoreCnv, SCORE_RULES, type GeneView, type ScoreInput } from '../src/components/sashimi/cghScore';
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
// a gene no rule notices: no dosage score, tolerant, in no panel
const plain = (n: number): GeneView[] => Array.from({ length: n }, (_, k) => ({
  g: { symbol: `GENE${k + 1}`, whole: true, exons: true, start: 1000 + k * 10000, end: 6000 + k * 10000, tx: `NM_${k}` },
  hi: null, ts: null, loeuf: 1.2, pli: 0, version: 'v2.1.1', pa: { best: 0, green: [], amber: [], diseases: [] }, paState: 'done' as const }));
const call = (o: Partial<ScoreInput>): ScoreInput => ({ kind: 'gain', copies: 3, chrom: 'chr3', sex: null, sizeKb: 1500, genes: [], refseq: true, achro: [], regions: [], ...o });
const out = (i: ScoreInput) => { const s = scoreCnv(i); return [s.level, s.reasons.map(r => r.id)]; };

const NO_GENE = 'no protein-coding gene (ACMG/ClinGen 1B; AChro-Puce: gene content, an argument towards class 2)';
const SIZE = 'more than 1 Mb: a minor argument (AChro-Puce guidelines: size is a minor evidence; one major and two minor, or two major, are needed for class 4)';
eq('1.5 Mb gain, RefSeq read, no gene: LOW', out(call({})), ['low', ['G0n']]);
eq('  its reason', scoreCnv(call({})).reasons[0].text, NO_GENE);
eq('1.5 Mb loss, RefSeq read, no gene: LOW', out(call({ kind: 'loss', copies: 1 })), ['low', ['L0n']]);
eq('1.5 Mb gain, 3 genes none notable: MODERATE (size)', out(call({ genes: plain(3) })), ['moderate', ['G3s']]);
eq('  its reason', scoreCnv(call({ genes: plain(3) })).reasons[0].text, `${SIZE}: 1.500 Mb`);
eq('1.5 Mb loss, 3 genes none notable: MODERATE (size)', out(call({ kind: 'loss', copies: 1, genes: plain(3) })), ['moderate', ['L5s']]);
eq('1.5 Mb loss, 40 genes: HIGH (genes), size listed under it', out(call({ kind: 'loss', copies: 1, genes: plain(40) })), ['high', ['L5', 'L5s']]);
eq('1.5 Mb gain, 50 genes: HIGH (genes)', out(call({ genes: plain(50) })), ['high', ['G3', 'G3s']]);
eq('1.5 Mb gain, 40 genes: MODERATE (35-49 genes, size)', out(call({ genes: plain(40) })), ['moderate', ['G7', 'G3s']]);
eq('1.5 Mb loss, 30 genes: MODERATE (25-34 genes, size)', out(call({ kind: 'loss', copies: 1, genes: plain(30) })), ['moderate', ['L12', 'L5s']]);
// genes not read: unknown, not none (the incomplete badge comes from the annotation's `missing`, not from the score)
eq('1.5 Mb gain, genes not read: MODERATE (size), no no-gene reason', out(call({ refseq: false })), ['moderate', ['G3s']]);
eq('1.5 Mb gain, the file\'s gene names only (60): MODERATE (size), not counted', out(call({ refseq: false, genes: plain(60) })), ['moderate', ['G3s']]);
eq('300 kb gain, genes not read: LOW, no no-gene reason', out(call({ refseq: false, sizeKb: 300 })), ['low', ['G0']]);
// a gene-less call wholly covering a ClinGen HI 3 region (a regulatory region): HIGH, both reasons
const reg = [{ id: 'ISCA-00000', label: 'invented regulatory region', hi: 3, ts: null, covered: 1 }];
eq('gene-less loss over a whole HI 3 region: HIGH, both reasons', out(call({ kind: 'loss', copies: 1, regions: reg })), ['high', ['L1R', 'L0n']]);
eq('  the no-gene reason is low', scoreCnv(call({ kind: 'loss', copies: 1, regions: reg })).reasons.map(r => r.level), ['high', 'low']);
eq('gene-less 300 kb loss over a whole HI 3 region: HIGH', out(call({ kind: 'loss', copies: 1, sizeKb: 300, regions: reg })), ['high', ['L1R', 'L0n']]);
eq('gene-less gain, AChro-Puce PIEV duplication: MODERATE, both reasons', out(call({ achro: [{ id: 'x', name: 'invented', type: 'dup', cls: ['PIEV'], how: 'coordinates' }] })), ['moderate', ['G6', 'G0n']]);
// 300 kb calls: unchanged
eq('300 kb gain, 3 genes: LOW', out(call({ sizeKb: 300, genes: plain(3) })), ['low', ['G8']]);
eq('300 kb loss, 3 genes: LOW', out(call({ kind: 'loss', copies: 1, sizeKb: 300, genes: plain(3) })), ['low', ['L13']]);
eq('300 kb loss, no gene: LOW', out(call({ kind: 'loss', copies: 1, sizeKb: 300 })), ['low', ['L0n']]);
eq('300 kb loss, 40 genes: HIGH', out(call({ kind: 'loss', copies: 1, sizeKb: 300, genes: plain(40) })), ['high', ['L5']]);
eq('exactly 1 Mb gain, 3 genes: LOW (more than 1 Mb only)', out(call({ sizeKb: 1000, genes: plain(3) })), ['low', ['G8']]);
{
  const hi3 = plain(1); hi3[0].hi = 3;
  eq('300 kb loss of an HI 3 gene: HIGH', out(call({ kind: 'loss', copies: 1, sizeKb: 300, genes: hi3 })), ['high', ['L1']]);
  eq('1.5 Mb loss of an HI 3 gene: HIGH, size listed under it', out(call({ kind: 'loss', copies: 1, genes: hi3 })), ['high', ['L1', 'L5s']]);
}
// the rules as listed in the Methods
eq('no rule gives HIGH by size', SCORE_RULES.filter(r => /Mb/.test(r.label)).map(r => [r.id, r.level]), [['L5s', 'moderate'], ['G3s', 'moderate']]);
eq('size label', SCORE_RULES.find(r => r.id === 'G3s')!.label, SIZE);
eq('no-gene label', SCORE_RULES.find(r => r.id === 'L0n')!.label, NO_GENE);
eq('rule ids unique', new Set(SCORE_RULES.map(r => r.id)).size, SCORE_RULES.length);
console.log(bad ? `${bad} FAILED` : 'all ok');
process.exit(bad ? 1 : 0);
