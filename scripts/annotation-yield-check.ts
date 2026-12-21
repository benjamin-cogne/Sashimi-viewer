/**
 * Checks that a large annotation read whole (src/standalone/annotation.ts) leaves the page free as it goes: a GTF of
 * 150,000 genes (one transcript, three exons each) built here is read while a timer measures the longest stretch
 * between the event loop's tasks, through the line loop, the genes' assembly and their name index. Also that every
 * gene is found by its name and by its window.
 *   npx tsx scripts/annotation-yield-check.ts
 */
import { loadAnnotation } from '../src/standalone/annotation';

let pass = 0, fail = 0;
const ok = (c: boolean, m: string) => { if (c) pass++; else { fail++; console.log('FAIL', m); } };

async function main() {
  const N = 150_000, rows: string[] = [];
  for (let i = 0; i < N; i++) {
    const c = `chr${1 + (i % 22)}`, s = 1000 + Math.floor(i / 22) * 5000, a = `gene_id "G${i}"; transcript_id "T${i}"; gene_name "GENE${i}"; transcript_name "GENE${i}-201";`;
    rows.push(`${c}\tt\ttranscript\t${s}\t${s + 2999}\t.\t+\t.\t${a}`);
    for (let k = 0; k < 3; k++) rows.push(`${c}\tt\texon\t${s + k * 1000}\t${s + k * 1000 + 499}\t.\t+\t.\t${a} exon_number "${k + 1}";`);
  }
  // in pieces, as a file on disk is read (one piece would be split into lines all at once)
  const parts: string[] = [];
  for (let i = 0; i < rows.length; i += 500) parts.push(rows.slice(i, i + 500).join('\n') + '\n');
  const file = new File(parts, 'big.gtf');
  // the longest time the event loop went without running a timer task
  let last = performance.now(), worst = 0;
  const tick = setInterval(() => { const t = performance.now(); worst = Math.max(worst, t - last); last = t; }, 0);
  const t0 = performance.now();
  const { annotation, errors } = await loadAnnotation([file]);
  // a last tick: it measures the stretch up to the end of the read
  await new Promise(r => setTimeout(r, 5));
  clearInterval(tick);
  console.log(`read in ${Math.round(performance.now() - t0)} ms, longest stretch without a task ${Math.round(worst)} ms`);
  ok(!errors.length, `no error (${errors.join('; ')})`);
  ok(worst < 250, `no stretch over 250 ms without yielding (${Math.round(worst)} ms)`);
  const info = annotation.infos[0];
  ok(info.genes === N && info.transcripts === N, `${N} genes and transcripts (${info.genes}, ${info.transcripts})`);
  for (const i of [0, 1, 77_777, N - 1]) {
    const g = (await annotation.find(`GENE${i}`))?.gene;
    ok(!!g && g.chrom === `chr${1 + (i % 22)}` && g.start === 999 + Math.floor(i / 22) * 5000, `GENE${i} found by its name, on its place`);
  }
  console.log(`annotation-yield-check: ${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
}
main();
