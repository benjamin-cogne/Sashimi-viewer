/**
 * Checks of the splicing signatures (src/standalone/spliceSignature.ts): the counting of an A5SS event's IJC and SJC,
 * read by read, against rMATS-turbo's rules as its code states them (rmatspipeline.pyx: junction reads long → flanking
 * and short → flanking, unspliced reads across the short form's donor, NH:i:1, proper pairs, no indel, end clipping,
 * strand by library type, anchor, read length), on a + strand event (TOP1) and a − strand one (PTBP3); then the score
 * (renu-score's) on a case checked by hand, and an rMATS JC file read as renu-score reads it.
 *   npx esbuild scripts/splice-signature-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/sig-check.mjs && node <tmp>/sig-check.mjs
 */
import { RENU_INST, RENU_STEM3, countA5ss, eventWindow, libraryOfReads, parseSignatureToml, readRmatsJc, scoreSignature, type AlignmentRecord } from '../src/standalone/spliceSignature';
const opt = { libType: 'fr-firststrand' as const, anchor: 1, allowClipping: true, readLength: null };
let fail = 0;
const check = (label: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) fail++; console.log(ok ? 'ok  ' : 'FAIL', label, ok ? '' : `got ${JSON.stringify(got)} want ${JSON.stringify(want)}`); };
const one = (e: typeof RENU_INST.events[0], r: AlignmentRecord) => { const c = countA5ss([r], e, opt); return { ijc: c.ijc, sjc: c.sjc, l: c.longToFlanking, a: c.acrossShort, o: Object.entries(c.outcome).filter(([k, v]) => v && k !== 'used').map(([k]) => k).join(',') }; };
// + strand (TOP1): read 2 forward (163) or read 1 reverse (83) stand for +
const P = RENU_INST.events.find(e => e.gene === 'TOP1')!, R2F = 163, R1R = 83;
check('+ long→flank junction', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: R2F, nh: 1 }), { ijc: 1, sjc: 0, l: 1, a: 0, o: '' });
check('+ short→flank junction', one(P, { start: P.se - 30, cigar: `30M${P.fs - P.se}N40M`, flags: R1R, nh: 1 }), { ijc: 0, sjc: 1, l: 0, a: 0, o: '' });
check('+ exon read across the short donor (alt stretch ' + (P.le - P.se) + ' bp)', one(P, { start: P.se - 20, cigar: '30M', flags: R2F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('+ exon read across the donor and past the long exon', one(P, { start: P.se - 20, cigar: '50M', flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('+ exon read 1 base each side', one(P, { start: P.se - 1, cigar: '2M', flags: R2F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('+ exon read ending at the donor', one(P, { start: P.se - 20, cigar: '20M', flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('+ exon read starting after the donor', one(P, { start: P.se, cigar: '10M', flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('+ exon read past the long exon end', one(P, { start: P.se - 5, cigar: `${P.le - P.se + 10}M`, flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('+ junction read: last block across the donor', one(P, { start: P.ls - 120, cigar: `20M${100}N${P.se - P.ls + 10}M`, flags: R2F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('+ soft-clipped junction read', one(P, { start: P.le - 25, cigar: `5S25M${P.fs - P.le}N40M`, flags: R2F, nh: 1 }), { ijc: 1, sjc: 0, l: 1, a: 0, o: '' });
check('+ clipping inside', one(P, { start: P.le - 25, cigar: `25M5S${P.fs - P.le}N40M`, flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'badCigar' });
check('+ deletion: dropped', one(P, { start: P.le - 30, cigar: `10M2D18M${P.fs - P.le}N40M`, flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'badCigar' });
check('+ NH:2', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: R2F, nh: 2 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'notNh1' });
check('+ no NH tag', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: R2F, nh: null }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'noNh' });
check('+ antisense read (read 1 forward)', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: 99, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'wrongStrand' });
check('+ not a proper pair', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: 1 | 0x20 | 0x80, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'notPaired' });
check('+ duplicate flag still counted', one(P, { start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: R2F | 0x400, nh: 1 }), { ijc: 1, sjc: 0, l: 1, a: 0, o: '' });
check('+ anchor 0 (no M on one side)', one(P, { start: P.le, cigar: `0M${P.fs - P.le}N40M`, flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('+ unstranded library: antisense counted', (() => { const c = countA5ss([{ start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: 99, nh: 1 }], P, { ...opt, libType: 'fr-unstranded' }); return c.ijc; })(), 1);
check('+ fixed read length 76: a 70-base read dropped', countA5ss([{ start: P.le - 30, cigar: `30M${P.fs - P.le}N40M`, flags: R2F, nh: 1 }], P, { ...opt, readLength: 76 }).outcome.wrongLength, 1);
// − strand (PTBP3): read 1 forward (99) or read 2 reverse (147) stand for −
const M = RENU_INST.events.find(e => e.gene === 'PTBP3')!, R1F = 99, R2R = 147;
check('− flank→long junction', one(M, { start: M.fe - 30, cigar: `30M${M.ls - M.fe}N40M`, flags: R1F, nh: 1 }), { ijc: 1, sjc: 0, l: 1, a: 0, o: '' });
check('− flank→short junction', one(M, { start: M.fe - 30, cigar: `30M${M.ss - M.fe}N40M`, flags: R2R, nh: 1 }), { ijc: 0, sjc: 1, l: 0, a: 0, o: '' });
check('− exon read across the short exon start', one(M, { start: M.ss - 5, cigar: '40M', flags: R1F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('− exon read starting on the long exon first base', one(M, { start: M.ls, cigar: `${M.ss - M.ls + 5}M`, flags: R1F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('− exon read starting in the intron before the long exon', one(M, { start: M.ls - 3, cigar: `${M.ss - M.ls + 8}M`, flags: R1F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: '' });
check('− junction read: first block across, then splicing out', one(M, { start: M.ss - 4, cigar: `${M.se - M.ss + 4}M200N30M`, flags: R1F, nh: 1 }), { ijc: 1, sjc: 0, l: 0, a: 1, o: '' });
check('− sense read on + strand dropped', one(M, { start: M.fe - 30, cigar: `30M${M.ls - M.fe}N40M`, flags: R2F, nh: 1 }), { ijc: 0, sjc: 0, l: 0, a: 0, o: 'wrongStrand' });

// scoring, checked by hand: one event (direction −1, weight 0.5, intercept −2); controls (4, 4) and (4, 4) give a
// baseline of 0; a case (40, 4) has a log ratio log(81/9) = log 9, so a contribution −log 9 and P(case) σ(−2 − 0.5·log 9)
const sig = parseSignatureToml(['schema_version = 1', 'name = "one event"', 'reference_genome = "GRCh38"', 'intercept = -2', '[[events]]',
  'id = "A5SS:TOP1:chr20:41113969:41114155:41113969:41114137:41115370:41115439"', 'strand = "+"', 'direction = -1', 'weight = 0.5'].join('\n'));
const id = sig.events[0].id, m = (i: number, s: number) => new Map([[id, { ijc: i, sjc: s }]]);
const r = scoreSignature(sig, [{ name: 'case', role: 'case', counts: m(40, 4) }, { name: 'c1', role: 'control', counts: m(4, 4) }, { name: 'c2', role: 'control', counts: m(4, 4) }, { name: 'none', role: 'case', counts: m(0, 0) }]);
const near = (a: number | null, b: number) => a != null && Math.abs(a - b) < 1e-12;
check('score: uniform sum −log 9', near(r.samples[0].uniformSum, -Math.log(9)), true);
check('score: P(case) σ(−2 − 0.5·log 9)', near(r.samples[0].probability, 1 / (1 + Math.exp(2 + 0.5 * Math.log(9)))), true);
check('score: controls centred on 0', [r.samples[1].uniformSum, r.samples[2].uniformSum], [0, 0]);
check('score: no read → unavailable, not imputed', [r.samples[3].status, r.samples[3].zeroCoverage], ['unavailable', 1]);
// an rMATS JC file read as renu-score reads it: group 1 the cases, group 2 the controls
const head = 'ID\tGeneID\tgeneSymbol\tchr\tstrand\tlongExonStart_0base\tlongExonEnd\tshortES\tshortEE\tflankingES\tflankingEE\tID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2';
const jc = readRmatsJc(`${head}\n0\tG\tTOP1\tchr20\t+\t41113969\t41114155\t41113969\t41114137\t41115370\t41115439\t0\t40\t4\t4,4\t4,4\n`, sig);
check('rMATS file: 1 case and 2 controls', jc.samples.map(s => `${s.name}:${s.role}`), ['cases_1:case', 'controls_1:control', 'controls_2:control']);
check('rMATS file: same score', near(scoreSignature(sig, jc.samples).samples[0].probability, r.samples[0].probability as number), true);
// the library's orientation from spliced reads over genes of known strand: + strand gene, read 1 reverse (83) / read 2
// forward (163) under dUTP; forward libraries the opposite; unstranded half and half; too few reads: no call
const spl = (flags: number): AlignmentRecord => ({ start: 100, cigar: '30M200N40M', flags, nh: 1 });
const lib = (fl: number[]) => libraryOfReads([{ strand: '+', records: fl.map(spl) }]);
check('library: dUTP reads → fr-firststrand', lib(Array(40).fill(83).concat(Array(40).fill(163))).call, 'fr-firststrand');
check('library: forward reads → fr-secondstrand', lib(Array(40).fill(99).concat(Array(40).fill(147))).call, 'fr-secondstrand');
check('library: half and half → unstranded', lib(Array(40).fill(83).concat(Array(40).fill(99))).call, 'fr-unstranded');
check('library: unspliced reads ignored, too few → no call', libraryOfReads([{ strand: '+', records: [...Array(20).fill(83).map(spl), ...Array(50).fill(0).map(() => ({ start: 1, cigar: '70M', flags: 83, nh: 1 }))] }]).call, null);
check('library: − strand gene, dUTP reads (99/147) → fr-firststrand', libraryOfReads([{ strand: '-', records: [...Array(40).fill(99), ...Array(40).fill(147)].map(spl) }]).call, 'fr-firststrand');
// the read window: every read that can count overlaps the long exon form (eventWindow); random reads of every shape
// around each event (spliced to the flank, to upstream exons, across donors, clipped), counted all and windowed
{
  let seed = 7; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
  const pick = <T,>(xs: T[]) => xs[Math.floor(rnd() * xs.length)];
  let mismatches = 0, total = 0;
  for (const e of [...RENU_INST.events, ...RENU_STEM3.events]) {
    const lo = Math.min(e.ls, e.fs) - 1500, hi = Math.max(e.le, e.fe) + 1500;
    const sites = [e.ls, e.le, e.ss, e.se, e.fs, e.fe];
    const reads: AlignmentRecord[] = [];
    for (let k = 0; k < 4000; k++) {
      const flags = pick([83, 163, 99, 147]);
      const start = rnd() < 0.5 ? pick(sites) - Math.floor(rnd() * 120) : lo + Math.floor(rnd() * (hi - lo));
      const a = 1 + Math.floor(rnd() * 90);
      const shape = rnd();
      let cigar: string;
      if (shape < 0.35) cigar = `${a}M`;
      else {
        // a junction to an exon boundary of the event or anywhere, then a block
        const donor = start + a, acc = rnd() < 0.6 ? pick(sites) : donor + 50 + Math.floor(rnd() * 3000);
        const gap = acc - donor;
        if (gap < 1) { cigar = `${a}M`; }
        else cigar = `${rnd() < 0.15 ? '3S' : ''}${a}M${gap}N${1 + Math.floor(rnd() * 90)}M${rnd() < 0.3 ? `${100 + Math.floor(rnd() * 900)}N${1 + Math.floor(rnd() * 60)}M` : ''}`;
      }
      reads.push({ start, cigar, flags, nh: 1 });
    }
    const w = eventWindow(e);
    const refLen = (c: string) => [...c.matchAll(/(\d+)([MDN=X])/g)].reduce((t, m) => t + Number(m[1]), 0);
    const inWin = reads.filter(r => r.start < w.end && Math.max(r.start + refLen(r.cigar!), r.start + 1) > w.start);
    for (const lib of ['fr-firststrand', 'fr-unstranded'] as const) {
      const all = countA5ss(reads, e, { ...opt, libType: lib }), win = countA5ss(inWin, e, { ...opt, libType: lib });
      total++; if (all.ijc !== win.ijc || all.sjc !== win.sjc) mismatches++;
    }
  }
  check(`window: counts identical with all reads and with the long-exon window (${total} event × library cases, 4000 random reads each)`, mismatches, 0);
}
check('bundled signatures: 11 and 6 events', [RENU_INST.events.length, RENU_STEM3.events.length], [11, 6]);
console.log(fail ? `${fail} FAILED` : 'all passed');
if (fail) process.exit(1);
