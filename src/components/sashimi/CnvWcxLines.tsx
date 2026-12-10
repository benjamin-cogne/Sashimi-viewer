/**
 * What a WisecondorX patient (cnvWisecondor.ts) shows of its own on the CNVs page: its tab's chip (WGS 10 kb), the line
 * under the filters and in the import question (source, bins, bin noise, what is missing), the build its bins fit.
 */
import { cgh, useCgh } from './cnvStore';
import type { CghFile, CghSample } from './cnvIntervals';
import type { GenomeBuild } from '../../standalone/ensembl';
import { binSizeText, wcxChip, wcxBuildFit, WCX, WCX_WARNING, POOL_GENOME, POOL_CHROM, POOL_CALL, MASK_WORDS, MASK_CALL_SHARE, type WcxStats, type MaskState } from './cnvWisecondor';
import { Info, Warn } from './CnvInfo';

export const BIN_NOISE_TIP = 'Bin noise: 1.4826 × the median of the absolute differences between neighbouring bins with a value, divided by √2 (the estimator the page\'s segmentation uses for an array\'s probes). Not a DLRS: no quality word is given.';
/** the tab's chip of a WisecondorX patient */
export function WcxChip({ f }: { f: CghFile }) {
  const b = f.wcx?.bin;
  return <span data-cgh-wcx-chip title={`Shallow whole-genome sequencing read from ${WCX} files${b ? `: bins of ${b.toLocaleString('en-US')} bp` : ' (no bins file: the bin size is not known)'} (not an array)`}
    className="ml-1 px-1 rounded border text-[9.5px] font-bold align-[1px] whitespace-nowrap border-indigo-300 bg-indigo-50 text-indigo-700">{wcxChip(b)}</span>;
}
/** the bins in words: 120,000 bins of 25 kb (4,100 without value) · bin noise 0.120 */
export function binsLine(f: CghFile, st: WcxStats | null, mask?: MaskState | null): string {
  // a bedGraph / .cnr (f.seq): bins of varying size, no bins file of its own
  const w = f.wcx, bin = w?.bin, size = bin ? ` of ${binSizeText(bin)}` : f.seq ? ' of varying size' : '';
  if (w && !w.bins) return 'no bins file: calls only (no plot of the bins, no bin count)';
  if (!st) return `bins${size || ' of unknown size'}: being read…`;
  return `${st.n.toLocaleString('en-US')} bins${size} (${st.noValue.toLocaleString('en-US')} without value${mask?.on ? ` · ${mask.maskedValued.toLocaleString('en-US')} more left out by the mask` : ''}) · bin noise ${st.noise != null ? st.noise.toFixed(3) : 'N/A'}${st.noY ? ' · no chrY bins' : ''}`;
}
/** the bins' last positions against the two builds: said when they fit one only, or not the build chosen */
export function buildFitText(f: CghFile, key: string): { text: string; bad: boolean; /** the one build the bins fit, when only one does */ fits?: GenomeBuild } | null {
  const pr = cgh.hasProbes(key) ? cgh.probes(key) : null, bin = f.wcx?.bin ?? (f.seq ? cgh.binSize(key) : null);
  if (!pr || !bin) return null;
  const fit = wcxBuildFit(pr.byChrom, bin);
  if (f.build && !fit[f.build]) return { text: `bins lie beyond the end of a chromosome on ${f.build}: another build?`, bad: true };
  if (!f.build && fit.GRCh37 !== fit.GRCh38) return { text: `the bins' last positions fit ${fit.GRCh38 ? 'GRCh38' : 'GRCh37'}, not ${fit.GRCh38 ? 'GRCh37' : 'GRCh38'} (a hint: the choice is yours)`, bad: false, fits: fit.GRCh38 ? 'GRCh38' : 'GRCh37' };
  return null;
}
export const MASK_TIP = `Bins overlapping a centromere or heterochromatin band (${MASK_WORDS}, on the build chosen for the patient) are left out: not drawn, not in the bin noise, not in the page's own segmentation, not counted in a call. The tool's calls stay listed as they are; one with ${MASK_CALL_SHARE * 100} % or more of its length in these bands carries the chip “centromeric band”. Nothing is removed: “shown” gives every bin back as the file gives it.`;
/** the mask's switch (once, on the first line: one setting for every WisecondorX patient) and, per patient, why it is not applied */
function MaskSwitch({ mask, build, first }: { mask: MaskState | null; build: CghFile['build']; first: boolean }) {
  const on = cgh.get().view.cenMask;
  const B = (v: boolean, word: string) => <button type="button" aria-pressed={on === v} data-cgh-cen-set={word} onClick={() => cgh.setCenMask(v)}
    className={`px-1.5 h-[18px] text-[10.5px] font-semibold leading-none ${on === v ? 'bg-accent-600 text-white' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>{word}</button>;
  return <>
    {first && <span className="inline-flex items-center gap-1 whitespace-nowrap" data-cgh-cen-switch={on ? 'masked' : 'shown'} title={MASK_TIP}>
      <span>· Centromeres / heterochromatin:</span>
      <span className="inline-flex rounded border border-slate-300 overflow-hidden divide-x divide-slate-300">{B(true, 'masked')}{B(false, 'shown')}</span>
      <Info label="Centromeres and heterochromatin">
        <div>{MASK_TIP}</div>
        <div>It is the mask the read-depth scan of this viewer always applies to its own bins: the same list of bands, the same rule (any overlap).</div>
        <div>{WCX} itself leaves out the bins of its reference's blacklist (written NaN in the bins file); the bins it keeps next to a centromere can still be called.</div>
      </Info>
    </span>}
    {mask && !mask.on && mask.why === 'failed' && <Warn data-cgh-cen-failed title={`The cytobands of ${build ?? 'the build'} could not be read (UCSC, offline?): no bin is masked for this patient and no call is marked. Every bin is shown as the file gives it.`}>cytobands not read: no mask applied</Warn>}
    {mask && !mask.on && mask.why === 'failed' && build && <button type="button" className="text-[11px] text-accent-700 hover:underline" data-cgh-cen-retry onClick={() => cgh.retryMaskBands(build)}>retry</button>}
    {mask && !mask.on && mask.why === 'reading' && <span className="text-slate-400" data-cgh-cen-reading>mask: reading the cytobands…</span>}
  </>;
}
/** one line per WisecondorX patient: the import question (`question`), and under the filters of its tab */
export function WcxLines({ listed, question }: { listed: { x: CghSample; f: CghFile }[]; question?: boolean }) {
  const raw = useCgh().view.wgsRaw;
  // WisecondorX patients and sequencing log-ratio files (bedGraph, .cnr): one mask and one way of drawing the bins for all
  const ws = listed.filter(e => e.f.wcx || e.f.seq);
  if (!ws.length) return null;
  return <div className={question ? 'space-y-1' : 'mx-5 mb-1.5 space-y-1'} data-cgh-wcx-banner>
    {ws.map(({ x, f }, i) => {
      const st = cgh.hasProbes(x.key) && cgh.probes(x.key) ? cgh.binStats(x.key) : null, fit = buildFitText(f, x.key), w = f.wcx, mask = cgh.maskOf(x.key);
      return <div key={x.key} className="flex flex-wrap items-center gap-x-1.5 gap-y-1 text-[11.5px] text-slate-600" data-cgh-wcx-line={x.key}>
        <span className="font-semibold text-slate-800">{w ? WCX : 'Log-ratio bins'}{ws.length > 1 || listed.length > 1 ? ` · ${x.name}` : ''}:</span>
        <span className="tabular-nums" data-cgh-wcx-bins title={!w || w.bins ? `${mask?.on ? `Mask: ${mask.masked.toLocaleString('en-US')} bins overlap masked bands (${MASK_WORDS}); ${mask.maskedValued.toLocaleString('en-US')} of them have a value in the file and are left out, the others have none in the file.\n` : ''}${BIN_NOISE_TIP}` : undefined}>{binsLine(f, st, mask)}</span>
        {w && !w.calls && <Warn title="No aberrations file of this patient was given: its calls are detected by this page from the bins (CBS, the settings of its tab), not by WisecondorX. Add its _aberrations.bed (same name before the suffix) to list the tool's calls instead.">no aberrations file: calls detected by this page</Warn>}
        {w && !f.build && <Warn title="WisecondorX's files do not state the genome build: choose it in the table above (nothing is assumed, nothing is lifted over)" data-cgh-wcx-nobuild>build not stated in the files: choose it</Warn>}
        {f.build && f.buildPicked && !question && <span className="text-slate-500" title="The files state no build: this one was chosen at import">· {f.build} (chosen at import)</span>}
        {fit && (fit.bad ? <Warn title={fit.text} data-cgh-wcx-fit="bad">{fit.text}</Warn> : <span className="text-amber-800" data-cgh-wcx-fit="hint">· {fit.text}</span>)}
        <MaskSwitch mask={mask} build={f.build} first={i === 0} />
        {i === 0 && !question && <span className="inline-flex items-center gap-1 whitespace-nowrap" data-cgh-wgs-raw={raw ? 'raw' : 'pooled'} title={`Pooled: the mean of fixed blocks (${binSizeText(POOL_GENOME)} whole genome, ${binSizeText(POOL_CHROM)} chromosome, ${binSizeText(POOL_CALL)} call window, raw bins in grey there). Raw: every bin of the file drawn as it is, in every view, as an array's probes (denser, noisier; the median line follows the page's setting).`}>
          <span>· Bins drawn:</span>
          <span className="inline-flex rounded border border-slate-300 overflow-hidden divide-x divide-slate-300">{([[false, 'pooled'], [true, 'raw']] as const).map(([v, word]) => <button key={word} type="button" aria-pressed={raw === v} data-cgh-wgs-raw-set={word} onClick={() => cgh.setView({ wgsRaw: v })}
            className={`px-1.5 h-[18px] text-[10.5px] font-semibold leading-none ${raw === v ? 'bg-accent-600 text-white' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>{word}</button>)}</span>
        </span>}
        {i === 0 && <Info label={w ? `${WCX} files` : 'Log-ratio bins'} section="wgs">
          {w ? <div>{WCX_WARNING}</div> : <div>A bedGraph / CNVkit .cnr of log2 ratios: its bins as the file gives them (normalised upstream), the calls detected by this page.</div>}
          <div>Bins are pooled for the drawings only, unless <i>Bins drawn</i> is set to <i>raw</i> (fixed blocks: {binSizeText(POOL_GENOME)} on the whole genome, {binSizeText(POOL_CHROM)} on a chromosome, {binSizeText(POOL_CALL)} in the call window, with the raw bins in grey there).</div>
          <div>{BIN_NOISE_TIP}</div>
          <div>Copies and mosaic fractions are estimated from the ratio as for an array: indicative only.</div>
        </Info>}
      </div>;
    })}
  </div>;
}
