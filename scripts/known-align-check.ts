/**
 * Known variants are drawn where ClinVar's track draws the same allele (placeAllele, src/standalone/variantResolve.ts):
 * every ClinVar indel of BRCA1 (minus strand) and BRCA2 (plus strand), from UCSC's clinvarMain track, moved first to the
 * rightmost position of its repeat (where a g. name puts it), must come back on ClinVar's own VCF allele (vcfDesc,
 * left-aligned) and span (chromStart-chromEnd). Needs the network (api.genome.ucsc.edu).
 *   npx tsx scripts/known-align-check.ts
 */
import { placeAllele } from '../src/standalone/variantResolve';

const REGIONS: [string, number, number][] = [['chr17', 43044295, 43125483], ['chr13', 32315508, 32400268]];
const get = async (u: string) => (await fetch(u)).json();

async function main() {
  let n = 0, bad = 0, moved = 0;
  for (const [chrom, s, e] of REGIONS) {
    const items = (await get(`https://api.genome.ucsc.edu/getData/track?genome=hg38;track=clinvarMain;chrom=${chrom};start=${s};end=${e};maxItemsOutput=100000`)).clinvarMain;
    const S0 = s - 2000, seq: string = (await get(`https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=${chrom};start=${S0};end=${e + 2000}`)).dna.toUpperCase();
    const refAt = async (_c: string, a: number, b: number) => { let t = ''; for (let p = a; p < b; p++) t += seq[p - S0] ?? 'N'; return t; };
    const S = (p: number) => seq[p - S0];
    for (const it of items) {
      const m = /:(\d+):([ACGT]+)>([ACGT]+)$/.exec(it.vcfDesc ?? '');
      if (!m) continue;
      const pos = +m[1], ref = m[2], alt = m[3];
      if (ref.length === alt.length || ref[0] !== alt[0] || Math.min(ref.length, alt.length) !== 1) continue;
      // the same allele at the rightmost position of its repeat, anchored on the base before
      let p0 = pos, v: { pos: number; ref: string; alt: string };
      if (ref.length > 1) { let d = ref.slice(1); while (S(p0 + d.length) === d[0]) { d = d.slice(1) + d[0]; p0++; } v = { pos: p0, ref: S(p0 - 1) + d, alt: S(p0 - 1) }; }
      else { let ins = alt.slice(1); while (S(p0) === ins[0]) { ins = ins.slice(1) + ins[0]; p0++; } v = { pos: p0, ref: S(p0 - 1), alt: S(p0 - 1) + ins }; }
      if (p0 !== pos) moved++;
      n++;
      const r = await placeAllele('GRCh38', chrom, v, refAt);
      if ('error' in r || !(r.vcf.pos === pos && r.vcf.ref === ref && r.vcf.alt === alt && r.start === it.chromStart && r.end === it.chromEnd)) {
        bad++;
        if (bad <= 5) console.log('MISMATCH', it.vcfDesc, it.chromStart, it.chromEnd, JSON.stringify(v), JSON.stringify(r));
      }
    }
  }
  console.log(`known-align-check: ${n} ClinVar indels (${moved} typed elsewhere in their repeat), ${n - bad} placed on ClinVar's allele, ${bad} off`);
  if (bad) process.exit(1);
}
void main();
