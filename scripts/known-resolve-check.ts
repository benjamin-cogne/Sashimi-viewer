/**
 * Checks of the variant resolver on typed variants (src/standalone/knownText.ts, variantResolve.ts) and of the variant
 * database's records (variantDb.ts), without the network: the hg38 reference around the variants and UCSC's answers
 * for the RefSeq models NM_007294.4 (BRCA1, minus strand) and NM_000059.4 (BRCA2, plus strand) were read once
 * (scripts/known-resolve-fixture.json); any other request fails the check.
 *  - bases a notation names that are not the reference's are refused: a substitution's REF (g. name, VCF-like line), the
 *    deleted or duplicated bases of a del, dup or delins (g. and c., on the transcript's strand);
 *  - a genomic name of the other build (NC_000017.10 on a GRCh38 page) is refused, a substitution as a deletion;
 *  - a variant typed by its genomic name or VCF line gets the c. name hgvsC gives with the whole reference around it
 *    (the 3′ rule on the transcript), and a c. name typed otherwise than HGVS writes it (ins for a dup) is stored as HGVS
 *    writes it, the text typed kept;
 *  - a session saved and loaded again keeps a c. name as HGVS writes it (and the text typed); a warning of an earlier
 *    check is dropped by a clean one; an N stated in a REF takes the reference's base;
 *  - a database variant whose stored bases the genome contradicts is kept, drawn on the genome's bases, marked and counted.
 *   npx tsx scripts/known-resolve-check.ts
 */
import { readFileSync } from 'node:fs';
import { alignKnown, knownOfSaved, knownOfText, type KnownContext } from '../src/standalone/knownText';
import { buildSession, parseSession } from '../src/standalone/session';
import { checkRef } from '../src/standalone/variantResolve';
import { getRefseqTranscript } from '../src/standalone/ucsc';
import { VariantDb, VariantDbVcf, type DbVariant } from '../src/standalone/variantDb';
import type { KnownVariant } from '../src/components/sashimi/types';

const fx = JSON.parse(readFileSync(new URL('./known-resolve-fixture.json', import.meta.url), 'utf8')) as {
  ref: Record<string, { chrom: string; start: number; seq: string }>; ucsc: Record<string, unknown>;
};
// UCSC answers from the fixture only
globalThis.fetch = (async (u: string | URL) => {
  const body = fx.ucsc[String(u)];
  if (body === undefined) throw new Error(`not in the fixture: ${String(u)}`);
  return new Response(JSON.stringify(body), { status: 200, headers: { 'content-type': 'application/json' } });
}) as typeof fetch;
/** the hg38 reference of the fixture's windows, N elsewhere */
const refAt = async (chrom: string, a: number, b: number) => {
  let t = '';
  for (let p = a; p < b; p++) {
    const w = Object.values(fx.ref).find(r => r.chrom === chrom && p >= r.start && p < r.start + r.seq.length);
    t += w ? w.seq[p - w.start] : 'N';
  }
  return t;
};
const GENE: Record<string, [string, string]> = { chr17: ['BRCA1', 'NM_007294.4'], chr13: ['BRCA2', 'NM_000059.4'] };
const ds = {
  getReference: refAt,
  getRegionGenes: async (chrom: string) => (GENE[chrom] ? [{ gene_name: GENE[chrom][0] }] : []),
  getTranscript: async (gene: string) => getRefseqTranscript('GRCh38', Object.values(GENE).find(g => g[0] === gene)![1]),
} as unknown as KnownContext['ds'];
let n = 0;
const ctx: KnownContext = { ds, build: 'GRCh38', nextId: () => `k${n++}` };

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };
const refused = async (text: string, why: RegExp) => { const r = await knownOfText(ctx, text, ''); ok(`${text} refused (${why})`, 'error' in r && why.test(r.error), r); };
const named = async (text: string, want: Partial<KnownVariant>) => {
  const r = await knownOfText(ctx, text, '');
  ok(`${text} → ${JSON.stringify(want)}`, !('error' in r) && Object.entries(want).every(([k, v]) => JSON.stringify((r as any)[k]) === JSON.stringify(v)), r);
};

async function main() {
  // checkRef: equal, N matches anything, another length or base is wrong; worded on the transcript's strand
  ok('checkRef equal', checkRef('AC', 'AC') === null);
  ok('checkRef N', checkRef('ANC', 'AGC') === null && checkRef('A', 'N') === null);
  ok('checkRef nothing stated', checkRef(undefined, 'A') === null && checkRef('', 'A') === null);
  ok('checkRef length', !!checkRef('GGGG', 'AC'));
  ok('checkRef minus strand', checkRef('CT', 'AG', -1) === "the transcript's bases there are CT, not AG (another transcript version, or the other build?)", checkRef('CT', 'AG', -1));

  // a substitution's REF (the hg38 base at chr17:43,124,028 is C, at 43,045,712 T)
  await refused('chr17:g.43124028G>A', /reference there is C, not G/);
  await refused('17-43124028-G-A', /reference there is C, not G/);
  await refused('17-43045712-A-C', /reference there is T, not A/);
  await refused('NC_000017.11:g.43045712G>C', /reference there is T, not G/);
  await named('17-43045712-T-C', { cdna: 'NM_007294.4:c.5558A>G', hgvsg: 'NC_000017.11:g.43045712T>C' });
  await refused('NM_007294.4:c.5558G>A', /transcript's base there is A, not G/);
  // the bases of a del, dup, delins (hg38 43,124,027-28 is AC; BRCA1 c.68_69 AG, c.5266 C; BRCA2 c.5946 T)
  await refused('chr17:g.43124027_43124028delTT', /reads AC, not TT/);
  await refused('chr17:g.43124027_43124028delGGGG', /reads AC, not GGGG/);
  await refused('NM_007294.4:c.68_69delTT', /transcript's bases there are AG, not TT/);
  await refused('NM_007294.4:c.68_69delCCinsT', /transcript's bases there are AG, not CC/);
  await refused('NM_007294.4:c.5266dupA', /transcript's base there is C, not A/);
  await refused('NM_000059.4:c.5946delA', /transcript's base there is T, not A/);
  await named('chr17:g.43124027_43124028delAC', { hgvsg: 'NC_000017.11:g.43124027_43124028del' });
  await named('NM_007294.4:c.68_69delAG', { cdna: 'NM_007294.4:c.68_69del', hgvsg: 'NC_000017.11:g.43124030_43124031del', vcf: { pos: 43124027, ref: 'ACT', alt: 'A' } });
  await named('NM_000059.4:c.5946delT', { cdna: 'NM_000059.4:c.5946del', hgvsg: 'NC_000013.11:g.32340301del' });
  // another build's genomic name, on a GRCh38 page (no reference read: it is refused first)
  await refused('NC_000017.10:g.41276045C>T', /GRCh37 position, the page is on GRCh38: switch the page to GRCh37/);
  await refused('NC_000017.10:g.41276045_41276046del', /GRCh37 position, the page is on GRCh38: switch the page to GRCh37/);
  // its c. name with the whole reference: BRCA1 185delAG typed by its g. name, BRCA2 6174delT by its g. name and VCF line
  await named('chr17:g.43124028_43124029del', { cdna: 'NM_007294.4:c.68_69del', hgvsg: 'NC_000017.11:g.43124030_43124031del', label: 'BRCA1 c.68_69del' });
  await named('chr13:g.32340301del', { cdna: 'NM_000059.4:c.5946del', hgvsg: 'NC_000013.11:g.32340301del' });
  await named('13-32340300-GT-G', { cdna: 'NM_000059.4:c.5946del', hgvsg: 'NC_000013.11:g.32340301del' });
  await named('chr17:g.43057065dup', { cdna: 'NM_007294.4:c.5266dup' });
  // a c. name typed otherwise than HGVS writes it: stored as HGVS writes it, the text typed kept
  await named('NM_007294.4:c.5265_5266insC', { cdna: 'NM_007294.4:c.5266dup', text: 'NM_007294.4:c.5265_5266insC', label: 'BRCA1 c.5266dup', hgvsg: 'NC_000017.11:g.43057065dup' });
  await named('NM_007294.4:c.5266dupC', { cdna: 'NM_007294.4:c.5266dup' });
  // a session's or a link's variant whose REF is wrong: the error, for the list to show it
  // Save session → Load: the stored c. name (5266dup), not the typed one, after the round trip and the realignment
  const typed = await knownOfText(ctx, 'NM_007294.4:c.5265_5266insC', '');
  if (!('error' in typed)) {
    const file = parseSession(JSON.stringify(buildSession({ build: 'GRCh38', samples: [], fasta: null, state: null, knownVariants: [typed] })));
    const back = knownOfSaved(file.knownVariants![0], 's1');
    const re = back && await alignKnown(ctx, back);
    ok('session round trip keeps the normalised c. name and the typed text', !!back && back.cdna === 'NM_007294.4:c.5266dup' && back.text === 'NM_007294.4:c.5265_5266insC' && back.gene === 'BRCA1', back);
    ok('session round trip, realigned', !!re && !('error' in re) && re.cdna === 'NM_007294.4:c.5266dup' && re.hgvsg === 'NC_000017.11:g.43057065dup', re);
  } else ok('c.5265_5266insC typed', false, typed);
  // a c. name typed as HGVS writes it is not saved twice
  const plain = await knownOfText(ctx, 'NM_007294.4:c.69G>A', '');
  ok('a c. name typed as written is saved as its text only', !('error' in plain) && !('cdna' in buildSession({ build: 'GRCh38', samples: [], fasta: null, state: null, knownVariants: [plain] }).knownVariants![0]), plain);
  // a warning of an earlier check does not survive a clean one
  const warned = await alignKnown(ctx, { id: 'w1', kind: 'snv', chrom: 'chr17', start: 43124027, end: 43124028, label: 'x', text: '17-43124028-C-T', source: 'indication', build: null, vcf: { pos: 43124028, ref: 'C', alt: 'T' }, warning: 'old' });
  ok('a clean realignment drops an earlier warning', !('error' in warned) && warned.warning === undefined, warned);
  // an N stated in the REF is any base: the allele and its names take the reference's (CAC at 43124026 is CAC once
  // N is read, left-aligned in the AC repeat of 43124025–43124028)
  await named('17-43124028-N-T', { vcf: { pos: 43124028, ref: 'C', alt: 'T' }, hgvsg: 'NC_000017.11:g.43124028C>T', cdna: 'NM_007294.4:c.69G>A' });
  const nDel = await knownOfText(ctx, '17-43124026-NAC-N', '');
  ok('17-43124026-NAC-N: the anchor N too', !('error' in nDel) && JSON.stringify(nDel.vcf) === JSON.stringify({ pos: 43124024, ref: 'GAC', alt: 'G' }) && nDel.hgvsg === 'NC_000017.11:g.43124027_43124028del' && nDel.cdna === 'NM_007294.4:c.71_72del', nDel);
  const linkVar: KnownVariant = { id: 'l1', kind: 'snv', chrom: 'chr17', start: 43124027, end: 43124028, label: 'x', text: 'chr17:g.43124028G>A', source: 'indication', build: null, vcf: { pos: 43124028, ref: 'G', alt: 'A' } };
  const al = await alignKnown(ctx, linkVar);
  ok('alignKnown: a wrong REF is an error, not a silent fallback', 'error' in al && /not G/.test(al.error), al);
  const other = await alignKnown(ctx, { ...linkVar, text: 'NC_000017.10:g.41276045C>T', build: 'GRCh37', vcf: { pos: 41276045, ref: 'C', alt: 'T' } });
  ok('alignKnown: another build is an error', 'error' in other && /GRCh37 position/.test(other.error), other);

  // the variant database: stored bases checked against the genome's
  const dbv = (id: number, start: number, end: number, type: string, ref: string, alt: string): DbVariant => ({ id, assembly: 'GRCh38', chrom: 'chr17', start, end, type, g: `g.${start}`, ref, alt, ann: [], history: [], patients: [] });
  const db = new VariantDb('lab.db', [
    dbv(1, 43124028, 43124028, 'substitution', 'G', 'A'), // the genome holds C
    dbv(2, 43124028, 43124028, 'substitution', 'C', 'T'),
    dbv(3, 43124027, 43124028, 'deletion', 'TT', ''),       // the genome holds AC
    dbv(4, 43124027, 43124028, 'deletion', 'AC', ''),
    dbv(5, 43124027, 43124028, 'substitution', 'AC', 'GT'), // two bases: an MNV over both
  ]);
  const vv = new VariantDbVcf(db, (c, s, e) => refAt(c, s, e));
  const told: number[] = [];
  vv.onRefMismatch = k => told.push(k);
  const { records } = await vv.records('GRCh38', 'chr17', 43124000, 43124100);
  const byId = new Map(records.map(r => [Number(r.info.DBID), r]));
  const show = (id: number) => { const r = byId.get(id); return r && `${r.pos} ${r.ref}>${r.alts[0]} ${r.info.DBREF ?? ''}/${r.info.GREF ?? ''}`; };
  ok('db: a wrong substitution REF kept on the genome base, marked', show(1) === '43124028 C>A G/C', show(1));
  ok('db: a right substitution not marked', show(2) === '43124028 C>T /', show(2));
  ok('db: a deletion of other bases kept, marked', show(3) === '43124026 CAC>C TT/AC', show(3));
  ok('db: a deletion of its bases not marked', show(4) === '43124026 CAC>C /', show(4));
  ok('db: a two-base substitution over both bases', show(5) === '43124027 AC>GT /', show(5));
  ok('db: the mismatches counted', vv.refMismatch.size === 2 && told.join() === '1,2', { size: vv.refMismatch.size, told });

  console.log(`known-resolve-check: ${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
void main();
