/**
 * The probe calls under the filters: events detected from each patient's probes (cghSegment.ts) that the file does not
 * call, a second opinion listed per patient on demand, drawn like a call when clicked, never exported. Their settings
 * (fewest probes, |mean log ratio|, sensitivity) in one popover.
 */
import { cgh, useCgh, probeCnv } from './cghStore';
import { agrees, coverageText, SENSITIVITY, SEG_DEFAULTS, INCLUDE_Y_LABEL, type ProbeCalls, type Sensitivity } from './cghSegment';
import { estCopies, estTip, estWhyNot } from './cghMosaic';
import { Stepper, Popover } from './controls';
import { fmtBp as fmt, sizeText, type CghCnv, type CghFile, type CghSample } from './cghIntervals';
import type { GenomeBuild } from '../../standalone/ensembl';
import { isProbeOnly } from './cghProbeOnly';

const sensOf = (t: number): Sensitivity => (t <= SENSITIVITY.high ? 'high' : t >= SENSITIVITY.low ? 'low' : 'normal');
const HOW = 'Circular binary segmentation of the probes (Olshen et al. 2004) with a fixed threshold, the segments called by their probes and mean log ratio, adjacent ones of one direction merged; chrY only for a patient said male. A second opinion beside the file\'s calls.';

/** the detected events the file does not call (same type, reciprocal overlap ≥ 50 %) */
export const extrasOf = (r: ProbeCalls, x: CghSample, build: GenomeBuild | null = 'GRCh37') => r.events.filter(e => !x.cnvs.some(c => agrees(e, c, build)));
/** the only words for an analysis that ended with no event: said for a completed one, never for one not performed, partial or failed */
export const NO_CNV = 'No CNV detected within current settings';
/** a segmentation that did not complete, in words (null: completed, or still being computed) */
export const segWords = (r: Pick<ProbeCalls, 'status' | 'reason'> | null, err?: string | null): string | null =>
  err ? `Segmentation failed: ${err.slice(0, 120)}` : !r ? null : r.status === 'notPerformed' ? `Segmentation not performed: ${r.reason ?? 'no reason given'}`
    : r.status === 'partial' ? `Partial analysis: ${r.reason ?? 'a chromosome was not analysed'}` : r.status === 'failed' ? `Segmentation failed: ${r.reason ?? ''}` : null;
/** why a patient's probe calls give no result to conclude from (failed, not performed, partial, or not computed yet); null when completed */
export const segProblem = (key: string): string | null => { const r = cgh.probeCallsOf(key); return segWords(r, cgh.probeErrorOf(key)) ?? (r ? null : 'segmentation being computed'); };


export function ProbeSettings() {
  const o = useCgh().probeOpts, sens = sensOf(o.t);
  const def = o.minProbes === SEG_DEFAULTS.minProbes && o.minLr === SEG_DEFAULTS.minLr && o.t === SEG_DEFAULTS.t && !o.includeY;
  return (
    <Popover width={300} title={HOW} label="Probe calls settings"
      buttonClass="inline-flex items-center gap-1 h-[22px] px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300"
      button={<>settings{def ? '' : ' •'} ▾</>}>
      <div className="flex flex-col items-start gap-2 p-1 text-xs" data-cgh-probe-settings>
        <span className="[&>span]:!h-[24px]"><Stepper value={o.minProbes} onChange={v => cgh.setProbeOpts({ minProbes: v })} min={1} max={100} label="probes ≥" title="Fewest probes of an event (3 by default: events of 1-2 probes are mostly noise)" /></span>
        <span className="[&>span]:!h-[24px]"><Stepper value={o.minLr} onChange={v => cgh.setProbeOpts({ minLr: v })} min={0.1} max={2} step={0.05} width={44} label="|log ratio| ≥" title="Smallest |mean log ratio| of an event (0.25 by default: a one-copy change in about 35 % of cells). A laboratory-adjustable setting, not a published value: chosen locally on Agilent 60K arrays (0.2 added small low-amplitude extras)" /></span>
        <label className="inline-flex items-center gap-1 text-slate-600" title="How easily a run of probes is cut off from its neighbours (the threshold on the segmentation statistic: high 6, normal 8, low 10). The defaults were tuned on Agilent 60K arrays: denser arrays (180K, 400K, 1M) may want other values">sensitivity
          <select value={sens} onChange={e => cgh.setProbeOpts({ t: SENSITIVITY[e.target.value as Sensitivity] })} className="h-[22px] rounded border border-slate-200 bg-white text-[11px] outline-none cursor-pointer">
            {(Object.keys(SENSITIVITY) as Sensitivity[]).map(k => <option key={k} value={k}>{k}</option>)}</select></label>
        <label className="inline-flex items-start gap-1.5 text-slate-600 cursor-pointer" data-cgh-include-y title="Off by default: chrY is read only for a patient declared male (elsewhere its probes give many false events). On: chrY is also segmented for a patient not declared male, by the same path, to see Y material in an atypical constitution; its events are listed with no copy number and no mosaic estimate (no Y baseline is assumed for the declared sex).">
          <input type="checkbox" className="mt-0.5" checked={!!o.includeY} onChange={e => cgh.setProbeOpts({ includeY: e.target.checked })} />{INCLUDE_Y_LABEL}</label>
        {!def && <button className="text-accent-700 hover:underline" onClick={() => cgh.setProbeOpts(SEG_DEFAULTS)}>back to the defaults</button>}
        <span className="text-[10.5px] text-slate-500 leading-4">{HOW}</span>
        <span className="text-[10.5px] text-slate-500 leading-4" data-cgh-tuned>The defaults (probes, |log ratio|, sensitivity) were tuned on Agilent 60K arrays; denser formats (180K, 400K, 1M) may need others.</span>
      </div>
    </Popover>
  );
}

/** the line under the filters: per patient with probes, its probe calls not in the file, listed on demand */
export function ProbeCallsBar({ listed, shown, onShow }: { listed: { x: CghSample; f: CghFile }[]; shown: string | null; onShow: (c: CghCnv, f: CghFile) => void }) {
  const s = useCgh();
  const withProbes = listed.filter(({ x }) => cgh.hasProbes(x.key));
  if (!withProbes.length) return null;
  const many = withProbes.length > 1;
  return (
    <div className="px-5 pb-1.5 text-[11px] text-slate-600" data-cgh-probe-calls>
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1">
        <span className="font-semibold text-slate-800" title={HOW}>Probe calls</span>
        {withProbes.map(({ x, f }) => {
          const err = cgh.probeErrorOf(x.key);
          if (err) return <span key={x.key} className="h-[22px] inline-flex items-center px-1.5 rounded border border-red-200 bg-red-50 text-red-700" data-cgh-probe-error={x.key}
            title="The probe calls could not be computed for these probes and settings (no result, not a normal one); changing a setting or the sex tries again">{many ? `${x.name}: ` : ''}{segWords(null, err)}</span>;
          // a probes-only patient: its probe calls are its table's rows
          const r = cgh.probeCallsOf(x.key), bad = segWords(r);
          // not performed (no noise estimate): said as such, with its reason; never "0 call"
          if (r?.status === 'notPerformed') return <span key={x.key} className="h-[22px] inline-flex items-center px-1.5 rounded border border-amber-300 bg-amber-50 text-amber-900 font-semibold" data-cgh-seg-status="notPerformed"
            title="The probes could not be segmented: no result, and not a normal one. The file's own calls, if any, are untouched.">{many ? `${x.name}: ` : ''}{bad}</span>;
          const part = bad && <span key={x.key + 'part'} className="h-[22px] inline-flex items-center px-1.5 rounded border border-amber-300 bg-amber-50 text-amber-900 font-semibold" data-cgh-seg-status="partial" title={r ? coverageText(r) : undefined}>{many ? `${x.name}: ` : ''}{bad}</span>;
          // a probes-only patient: its probe calls are its table's rows
          if (isProbeOnly(f)) return <span key={x.key} className="contents">{part}<span className="h-[22px] inline-flex items-center px-1.5 rounded border border-amber-200 bg-amber-50 text-amber-800" data-cgh-probe-toggle={x.key}
            title={`No call table: the probe calls are this patient's calls, listed in the table${r ? `\n${coverageText(r)}` : ''}`}>{many ? `${x.name}: ` : ''}{!r ? 'computing…' : r.events.length ? `${r.events.length} call${r.events.length === 1 ? '' : 's'} = the table's rows` : r.status === 'completed' ? NO_CNV : 'no call in the chromosomes analysed'}</span></span>;
          const n = r ? extrasOf(r, x, f.build).length : null, open = !!s.probeOpen[x.key];
          return <span key={x.key} className="contents">{part}<button disabled={n == null} onClick={() => cgh.setProbeOpen(x.key, !open)} data-cgh-probe-toggle={x.key}
            className={`h-[22px] px-1.5 rounded border text-[11px] ${open ? 'border-accent-300 bg-accent-50 text-accent-800' : 'border-slate-200 bg-white text-slate-700 hover:border-slate-300'} disabled:text-slate-400`}
            title={r ? `${r.events.length} events found in ${x.name}'s probes (${Math.round(r.ms)} ms; noise ${r.sigma.toFixed(2)}), ${n} not in the file\n${coverageText(r)}` : 'Being computed from the probes…'}>
            {open ? '▾' : '▸'} {many ? `${x.name}: ` : ''}{n == null ? 'computing…' : !r!.events.length && r!.status === 'completed' ? NO_CNV : `${n} not in the file`}</button></span>;
        })}
        <ProbeSettings />
        {withProbes.some(({ f }) => !isProbeOnly(f)) && <span className="text-slate-400">· probe calls not in a file are never exported</span>}
      </div>
      {withProbes.filter(({ x, f }) => s.probeOpen[x.key] && !isProbeOnly(f)).map(({ x, f }) => {
        const r = cgh.probeCallsOf(x.key); if (!r) return null;
        const ev = extrasOf(r, x, f.build);
        return <div key={x.key} className="mt-1 border border-slate-200 rounded-lg overflow-auto max-h-[180px]" data-cgh-probe-list={x.key}>
          <table className="w-full text-[11px] border-collapse italic text-slate-500">
            <thead className="sticky top-0 bg-slate-50 not-italic text-left whitespace-nowrap"><tr className="border-b border-slate-200">
              {many && <th className="px-1.5 py-0.5 font-medium">Sample</th>}
              <th className="px-1.5 py-0.5 font-medium">Position</th><th className="px-1.5 py-0.5 font-medium text-right">Size</th><th className="px-1.5 py-0.5 font-medium">Type</th>
              <th className="px-1.5 py-0.5 font-medium text-right">Probes</th><th className="px-1.5 py-0.5 font-medium text-right">Mean LogR</th><th className="px-1.5 py-0.5 font-medium" title="Estimated from the mean log ratio">Copies</th>
              <th className="px-1.5 py-0.5 font-medium w-full" /></tr></thead>
            <tbody>
              {ev.map(e => {
                const c = probeCnv(e, x.key, x.name), est = estCopies(c, s.sex[x.key], f.build), na = est ? null : estWhyNot(c, s.sex[x.key], f.build), on = shown === c.id;
                return <tr key={c.id} data-cgh-probe-row onClick={() => { cgh.setShown(c.id); onShow(c, f); }} title="From the probes, not in the file. Click: draw it below. Not exported."
                  className={`border-b border-slate-100 cursor-pointer ${on ? 'bg-accent-50 text-slate-700' : 'hover:bg-slate-50'}`}>
                  {many && <td className="px-1.5 py-0.5 whitespace-nowrap">{x.name}</td>}
                  <td className="px-1.5 py-0.5 font-mono text-[10.5px] whitespace-nowrap">{c.chrom}:{fmt(c.start)}-{fmt(c.end)}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums whitespace-nowrap">{sizeText(c.sizeKb)}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap">{e.kind === 'loss' ? 'del' : 'dup'}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums">{e.n}</td>
                  <td className="px-1.5 py-0.5 text-right tabular-nums">{e.mean.toFixed(2)}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap" title={est ? estTip(est, e.mean) : na ?? undefined}>{est?.text ?? (na ? 'N/A' : '')}</td>
                  <td className="px-1.5 py-0.5 whitespace-nowrap">from probes{e.noEst ? ' · not interpretable with the standard model (no Y expected for the declared sex)' : ''}</td>
                </tr>;
              })}
              {!ev.length && <tr><td colSpan={8} className="px-2 py-1">{r.status !== 'completed' ? 'No event not in the file in the chromosomes analysed.' : r.events.length ? 'Every event found in the probes is in the file.' : `${NO_CNV}.`}</td></tr>}
            </tbody>
          </table>
          <div className="px-2 py-0.5 not-italic text-[10.5px] text-slate-500 border-t border-slate-100" data-cgh-coverage>Coverage: {coverageText(r)}</div>
        </div>;
      })}
    </div>
  );
}

/** the methods of what is read from the probes, in the page's ⓘ panel (written from cghProbes / cghSegment / cghMosaic / CghGenome) */
export function ProbeMethods({ probes }: { probes: boolean }) {
  return <div className="mt-1.5" data-cgh-probe-methods>
    <div className="font-semibold text-slate-700">Methods: copy number, ISCN{probes ? ', and what is read from the probes (CGH_Log_Ratio.txt)' : ''}</div>
    {!probes && <div className="italic">No probe file loaded: the probe plots, DLRS and probe calls below apply only when a CGH_Log_Ratio.txt is added (with a patient's table, or alone: a probes-only patient).</div>}
    <div data-cgh-dlrs-methods><b>DLRS</b> (derivative log ratio spread), per patient, two values named distinctly, both from the log2 ratios of every chromosome of the file (X and Y included, chrM left out), no outlier removed. <b>DLRS (SD)</b>: the standard deviation of the differences between the log ratios of consecutive probes (sorted by position, within each chromosome), divided by √2; probes without a value are skipped, so a difference may bridge one; under 10 differences: N/A. The quality word uses this one (Agilent's guidance: below 0.2 excellent, 0.2 to 0.3 good, above 0.3 poor). <b>DLRS (robust, IQR)</b>: the differences only between two neighbouring probes that both have a value (none across a probe without a value, none across chromosomes); their interquartile range divided by 1.3489795 × √2 (the IQR of a standard normal; √2 for the difference of two independent noises); quartiles by linear interpolation between the two nearest order statistics at (n − 1)·p (type 7, the default of R and NumPy); under 10 pairs: N/A. Agilent's guide describes its metric as the standard deviation of the probe-to-probe difference of the log ratios: our DLRS (SD) divides that by √2, and the robust IQR variant is ours, for comparison. The log base and the probe filtering of the value Agilent reports are not stated in the guide: compare both values with the laboratory's QC reports. The segmentation uses its own noise estimate (below), not these.</div>
    <div><b>Probe calls</b>, per patient and chromosome, probes without a value skipped: circular binary segmentation (Olshen AB et al., Biostatistics 2004;5:557-72). The arc whose mean differs most from the rest of the stretch, Z = (S<sub>j</sub> − S<sub>i</sub> − k·T/n)·√(n / (k(n − k))) / σ, cuts it when |Z| ≥ t, and each piece is cut again (a stretch of more than 10,000 probes, as on 180k or 1M arrays: the arcs between 2,500 blocks first, then exactly around the best one, at the stretch's ends and every arc of up to two blocks, so a short event inside a block is not missed); a fixed threshold t, without the permutation test (sensitivity high / normal / low: t = 6 / 8 / 10). σ, the noise per probe, taken once per patient: the median absolute difference between consecutive probes × 1.4826 / √2 (robust to the events). It assumes differences centred near zero (the median of |d|, not of |d − median(d)|), Gaussian errors (the factor 1.4826) and independent consecutive errors of equal variance (the division by √2). A segment is a gain (loss) when its mean log ratio is ≥ +threshold (≤ −threshold; 0.25 by default: a laboratory-adjustable setting, not a published value, chosen locally on three real Agilent 60K arrays against CytoGenomics ADM-2 calls, where 0.2 kept every call of ≥ 3 probes but added 1 to 3 small low-amplitude extras per array (up to 4 on one)); a segment of fewer than the minimum probes (3 by default) lying between two of one direction takes that direction; neighbouring segments of one direction are merged (mean weighted by probes); kept when the merged mean still passes the threshold and it has at least the minimum probes. chrY: its pseudo-autosomal probes left out (the chrX PAR ones again), the rest read only for a patient said male (cross-hybridisation in a female). A probe call is <i>not in the file</i> when no file call of the same chromosome and type overlaps it reciprocally by ≥ 50 % (the overlap over the longer of the two; a chrY PAR call compared as its chrX twin); those are listed, never exported. The file's calls carry no mark (they are made from these same probes).</div>
    <div><b>Other probe files</b>: a probe-level table of another layout (Agilent Feature Extraction-like, Illumina Log R Ratio, Affymetrix ChAS-like Log2Ratio, CNVkit .cnr, DNAcopy / CBS input) is read like a CGH_Log_Ratio.txt, one patient per log-ratio column: recognised by its header (a chromosome, a position or start / end, log-ratio columns; at least 2,000 rows; no type, size or probe-count column), else by the columns chosen in the dialog's probe mode. Chromosomes 23 / 24 read as X / Y, MT and XY left out; positions 1-based (CNVkit and chromStart 0-based, moved to 1-based); empty, NA, NaN and null values are missing probes (left out of every computation); rows sorted by position. The same DLRS, segmentation and calls apply.</div>
    <div data-cgh-integrity-methods><b>Missing values, invalid coordinates</b>: in every probe file an empty, blank or absent log-ratio cell is a probe without a value (kept at its place, never read as 0; a written 0 stays 0). A row whose start or end is empty, not a whole number, negative, after its end, or beyond the chromosome's end for the file's build is left out, counted in the import question (<i>n rows ignored: invalid coordinates</i>) and never repaired; probes sharing a position are all kept.</div>
    <div data-cgh-status-methods><b>Analysis status</b>: <i>No CNV detected within current settings</i> is written only when the segmentation completed. Without a noise estimate (too few probes with a value, or a noise of zero on flat data) nothing is segmented and no other noise is used: <i>Segmentation not performed</i> with the reason; a chromosome that cannot be segmented gives <i>Partial analysis</i>; an error, <i>Segmentation failed</i>. None of these gives a normal result. The coverage (chromosomes analysed, and left out: chrY of a patient not declared male) is in the tooltip and the opened list. A patient's ISCN says <i>Incomplete ISCN: n event(s) omitted</i> when an event of the ticked classes cannot be written (no band, no copy number), each with its reason in the tooltip; when none can be written, no line and no normal result.</div>
    <div><b>Probes only</b>: a CGH_Log_Ratio.txt (or another probe file) added without its patient's table (alone, or in a zip without one; a zip whose table waits for its columns keeps its probes for that table) makes a patient of its own, named from its <i>Normalized log ratio(name)</i> header (else the file name), its build from the AMADID line. Its calls are these probe calls (current settings and sex, recomputed when they change; a class or note stays on a call whose position is unchanged): Probes and Log R the segment's, copies, mosaic and ISCN as above, band from the UCSC bands, then the usual annotation and priority. They are not CytoGenomics calls: to confirm in the dedicated software. Its calls are drawn once in the whole genome (as its calls, not again as probe calls). Exported as a new tab-separated file, <i>name</i>.probe-calls.txt (source file, build, settings, date; the UCSC bands read for every call first, a header line counting rows left without one; Chromosome, Start, Stop, Cytoband, Size(kb), Type, #Probes, Mean Log Ratio, Copies, ISCN, Classification, Comment). A table of the same patient added later takes the probes and replaces the probe-only patient when the question is accepted (its classes and notes are not carried over: the question says so).</div>
    <div><b>Copy number</b>, when the file gives none: the n whose log2(n / 2) is nearest the call's mean log ratio (x0 taken as −2, so a loss is x0 below −1.5, else x1; a gain x3 up to +0.79, x4 up to +1.16…; a male's X outside the PARs and chrY: log2(n / 1)). <b>Mosaic</b>: for a one-copy change, the fraction of cells from the AChro-Puce calculator (loss 2 − 2·2<sup>LR</sup>, gain 2·2<sup>LR</sup> − 2; one-copy X / Y of a male 1 − 2<sup>LR</sup> and 2<sup>LR</sup> − 1); below 80 % the call is shown <i>mosaic ~n%</i> (an autosomal loss above −0.74, a gain below +0.49), else as a whole x1 / x3. Both assume a sex-matched reference: the calls of a CNV group read as a male against a female reference (his whole X near −1, his Y far above 0) get neither (x1 = normal male, <i>female ref.?</i>). <b>Estimates not given (N/A, the reason in the tooltip)</b>; the call, and a copy number its file gives, are never changed: on chrX / chrY outside the PARs when the sex is not given, or when the call crosses a PAR boundary where one and two copies are expected (a male's X or Y; a female's X is estimated as before); when the log ratio's sign contradicts the call's type (a loss above 0, a gain below 0). A fraction above 100 % is read as 100 % up to 130 % (a deletion at −1.2 gives 113 %: a plain x1); beyond, <i>no mosaic estimate (ratio beyond a one-copy change)</i>, the nearest copy number (x0, x4) staying as above. <b>Chromosome Y</b>: read only for a patient declared male; the setting <i>Include chromosome Y regardless of declared sex</i> (off by default) segments it by the same path for the others too, its events listed with no copy number and no mosaic estimate (<i>not interpretable with the standard model</i>: no Y baseline is assumed for an XX sample); the coverage says which.</div>
    <div data-cgh-signal-methods><b>Signal type and build</b>: every computation uses log2 ratios. CytoGenomics' own files (<i>Normalized log ratio</i>, the interval tables) are log2. For any other table the column dialog has a <i>Signal</i> choice (log2, log10, linear ratio), converted once at reading (log2 = log10 × 3.3219; log2 of a ratio above 0, else no value), the original type kept with the file and said in the import question; a header that does not state it (a bare <i>LogRatio</i>, <i>Log Ratio</i>, <i>ratio</i>: Agilent Feature Extraction's feature files give log10) is asked: the answer is prefilled from the values with its reason (probe noise, about 0.03–0.09 in log10 and 0.10–0.30 in log2; losses near −0.30 or −1; all values above 0 around 1 for a linear ratio; log2 assumed without clear evidence) and applied only once confirmed in the dialog. Builds: hg19 = GRCh37, hg38 = GRCh38; a probe file is attached to the table of its name only when their builds do not differ (else kept as a separate probes-only patient, nothing computed across builds, no liftover); a file stating no build is read as <i>GRCh37 assumed</i>, with a build choice in the import question.</div>
    <div><b>ISCN</b> (array ISCN as in ISCN 2024): <span className="font-mono">arr[build] chromosome, bands from pter to qter (one band once), (start_end) with thousands commas, x copies</span>, the mosaic fraction in brackets (<span className="font-mono">x1[0.48]</span>), a whole chromosome as <span className="font-mono">(21)x3</span>; the band is read from the UCSC cytogenetic bands at sub-band precision, the file's band only when they cannot be read, the copies the file's, else those above. The file's own ISCN is shown beside ours when they differ. The patient's ISCN joins the calls of the chosen classes by commas, chromosomes 1-22, X, Y, then position; with none, the normal result for the patient's sex (<span className="font-mono">arr (1-22,X)x2</span> female, <span className="font-mono">arr (X,Y)x1,(1-22)x2</span> male; nothing when the sex is not given). Inheritance is not written.</div>
    <div data-cgh-array-methods><b>Array format</b>, per patient: the design id as the files give it (the probe file's <span className="font-mono">AMADID</span> line, the report's <i>Array Design Info: sample[design_date]</i>), shown as given; no id is translated into a product name (no certain mapping is embedded), so a design id alone deduces no format. With a probe file, the nearest standard format by its number of probe rows (header left out, NaN counted), on a log scale, among 8x60K (~60,000), 4x180K (~180,000), 2x400K (~400,000) and 1x1M (~1,000,000), when within ×1.4 of it, else <i>other</i>; the median distance between consecutive probes on chr1-22 is given beside (~54 kb on the 60K arrays tested). The patient's tab shows the short format as a chip (green 60K, orange 180K, blue 400K, purple 1M, grey other; none without a probe file), the details in its tooltip and in the import question. The probe-call defaults were tuned on 60K arrays.</div>
    <div className="text-amber-800" data-cgh-disclaimer><b>Disclaimer.</b> This page is a complementary tool, not a replacement for the analysis software; its probe methods were tested on Agilent 60K arrays. Copy numbers are inferred from the log ratio with the thresholds above. All numbers, calls and nomenclature must be checked in the dedicated analysis software; the authors cannot be held responsible for any misinterpretation of these data.</div>
    <div><b>Whole genome view</b>: each probe drawn in its pixel cell (one mark per cell and colour, so 61k probes cost no more than the pixels), chromosomes side by side (horizontal) or as columns, position going down from pter and log ratio across (vertical); the dark line is the median of each pixel line. A chromosome opened is drawn as the call's probe panel (every probe, moving median of 3 / 7 / 15 probes, 3 by default). Log-ratio range ±0.5 / ±1 (default) / ±2, further with ⊖ (buttons left of the log-ratio axis), shared by the three views; <i>show probes</i> off draws only the median line, segments and calls; every probe with a value is drawn (each colour present in a pixel cell marked); a call's probes' mean is over the probes whose midpoint lies within it, ends included; a probe beyond it is drawn as a triangle at the edge; the colours stay at ±0.2. A male's X and Y may lie near −1 (one copy against a reference of two): not normalised.</div>
  </div>;
}
