/**
 * What a WisecondorX patient (cghWisecondor.ts) shows of its own on the CNVs page: its tab's chip (WGS 10 kb), the line
 * under the filters and in the import question (source, bins, bin noise, what is missing), the build its bins fit.
 */
import { cgh, useCgh } from './cghStore';
import type { CghFile, CghSample } from './cghIntervals';
import { binSizeText, wcxChip, wcxBuildFit, WCX, WCX_WARNING, POOL_GENOME, POOL_CHROM, POOL_CALL, type WcxStats } from './cghWisecondor';
import { Info, Warn } from './CghInfo';

export const BIN_NOISE_TIP = 'Bin noise: 1.4826 × the median of the absolute differences between neighbouring bins with a value, divided by √2 (the estimator the page\'s segmentation uses for an array\'s probes). Not a DLRS: no quality word is given.';
/** the tab's chip of a WisecondorX patient */
export function WcxChip({ f }: { f: CghFile }) {
  const b = f.wcx?.bin;
  return <span data-cgh-wcx-chip title={`Shallow whole-genome sequencing read from ${WCX} files${b ? `: bins of ${b.toLocaleString('en-US')} bp` : ' (no bins file: the bin size is not known)'} (not an array)`}
    className="ml-1 px-1 rounded border text-[9.5px] font-bold align-[1px] whitespace-nowrap border-indigo-300 bg-indigo-50 text-indigo-700">{wcxChip(b)}</span>;
}
/** the bins in words: 120,000 bins of 25 kb (4,100 without value) · bin noise 0.120 */
export function binsLine(f: CghFile, st: WcxStats | null): string {
  const w = f.wcx!;
  if (!w.bins) return 'no bins file: calls only (no plot of the bins, no bin count)';
  if (!st) return `bins of ${w.bin ? binSizeText(w.bin) : 'unknown size'}: being read…`;
  return `${st.n.toLocaleString('en-US')} bins${w.bin ? ` of ${binSizeText(w.bin)}` : ''} (${st.noValue.toLocaleString('en-US')} without value) · bin noise ${st.noise != null ? st.noise.toFixed(3) : 'N/A'}${st.noY ? ' · no chrY bins' : ''}`;
}
/** the bins' last positions against the two builds: said when they fit one only, or not the build chosen */
export function buildFitText(f: CghFile, key: string): { text: string; bad: boolean } | null {
  const pr = cgh.hasProbes(key) ? cgh.probes(key) : null, bin = f.wcx?.bin;
  if (!pr || !bin) return null;
  const fit = wcxBuildFit(pr.byChrom, bin);
  if (f.build && !fit[f.build]) return { text: `bins lie beyond the end of a chromosome on ${f.build}: another build?`, bad: true };
  if (!f.build && fit.GRCh37 !== fit.GRCh38) return { text: `the bins' last positions fit ${fit.GRCh38 ? 'GRCh38' : 'GRCh37'}, not ${fit.GRCh38 ? 'GRCh37' : 'GRCh38'} (a hint: the choice is yours)`, bad: false };
  return null;
}
/** one line per WisecondorX patient: the import question (`question`), and under the filters of its tab */
export function WcxLines({ listed, question }: { listed: { x: CghSample; f: CghFile }[]; question?: boolean }) {
  useCgh();
  const ws = listed.filter(e => e.f.wcx);
  if (!ws.length) return null;
  return <div className={question ? 'space-y-1' : 'mx-5 mb-1.5 space-y-1'} data-cgh-wcx-banner>
    {ws.map(({ x, f }, i) => {
      const st = cgh.hasProbes(x.key) && cgh.probes(x.key) ? cgh.binStats(x.key) : null, fit = buildFitText(f, x.key), w = f.wcx!;
      return <div key={x.key} className="flex flex-wrap items-center gap-x-1.5 gap-y-1 text-[11.5px] text-slate-600" data-cgh-wcx-line={x.key}>
        <span className="font-semibold text-slate-800">{WCX}{ws.length > 1 || listed.length > 1 ? ` · ${x.name}` : ''}:</span>
        <span className="tabular-nums" title={w.bins ? BIN_NOISE_TIP : undefined}>{binsLine(f, st)}</span>
        {!w.calls && <Warn title="No aberrations file of this patient was given: no call is listed. Add its _aberrations.bed (same name before the suffix) to list the tool's calls.">no aberrations file: no call listed</Warn>}
        {!f.build && <Warn title="WisecondorX's files do not state the genome build: choose it in the table above (nothing is assumed, nothing is lifted over)" data-cgh-wcx-nobuild>build not stated in the files: choose it</Warn>}
        {f.build && f.buildPicked && !question && <span className="text-slate-500" title="The files state no build: this one was chosen at import">· {f.build} (chosen at import)</span>}
        {fit && (fit.bad ? <Warn title={fit.text} data-cgh-wcx-fit="bad">{fit.text}</Warn> : <span className="text-amber-800" data-cgh-wcx-fit="hint">· {fit.text}</span>)}
        {i === 0 && <Info label={`${WCX} files`} section="wgs">
          <div>{WCX_WARNING}</div>
          <div>Bins are pooled for the drawings only (fixed blocks: {binSizeText(POOL_GENOME)} on the whole genome, {binSizeText(POOL_CHROM)} on a chromosome, {binSizeText(POOL_CALL)} in the call window, with the raw bins in grey there).</div>
          <div>{BIN_NOISE_TIP}</div>
          <div>Copies and mosaic fractions are estimated from the ratio as for an array: indicative only.</div>
        </Info>}
      </div>;
    })}
  </div>;
}
