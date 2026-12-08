/**
 * The Splicing signature app (RNA, beta): a validated splicing signature scored in the page's RNA-seq samples.
 *
 * 1. the signature: its A5SS events, their directions and LASSO weights (spliceSignature.ts: the RNU4-2 n.64_65insT and
 *    Stem III signatures of Dawes et al., or a signature file of renu-score's form);
 * 2. the counts: each event's IJC and SJC counted in every sample's alignment as rMATS-turbo counts them (countA5ss),
 *    or read from an rMATS A5SS.MATS.JC.txt;
 * 3. the score: centred on the samples marked as controls, as renu-score scores (scoreSignature).
 *
 * The counts are kept (SplicingRun) and saved with the exported page; the scores are computed from them.
 */
import { useMemo, useRef, useState } from 'react';
import type { SashimiDataSource } from '../components/sashimi/datasource';
import type { LibraryStrand } from '../components/sashimi/types';
import {
  SIGNATURES, RENU_RMATS_OPTIONS, countA5ss, eventWindow, parseSignatureToml, readRmatsJc, scoreSignature,
  type A5ssCounts, type CountOutcome, type RmatsLibType, type SampleRole, type SignatureSampleInput, type SplicingSignature,
} from './spliceSignature';

/** One scoring: the signature, the samples with their roles and their counts. Everything else is computed from it. */
export interface SplicingRun {
  /** a bundled signature's key, or the signature itself (a file) */
  signature: string;
  file?: SplicingSignature;
  date: string;
  /** where the counts come from */
  source: 'alignments' | 'rmats';
  options?: { anchor: number; allowClipping: boolean; readLength: number | null };
  samples: {
    name: string; role: SampleRole; libType?: RmatsLibType;
    counts: Record<string, { ijc: number; sjc: number; longToFlanking?: number; acrossShort?: number } | null>;
    outcome?: CountOutcome;
  }[];
}

export interface SignatureSample { id: number; name: string; kind: string; rna: boolean; strand?: LibraryStrand }

const libOf = (s?: LibraryStrand): RmatsLibType | null => (s === 'reverse' ? 'fr-firststrand' : s === 'forward' ? 'fr-secondstrand' : s === 'unstranded' ? 'fr-unstranded' : null);
const sigOf = (run: SplicingRun): SplicingSignature | null => run.file ?? SIGNATURES.find(s => s.key === run.signature) ?? null;
const fmt = (x: number | null, d = 2) => (x == null ? '—' : x.toFixed(d));
const STATUS_TEXT: Record<string, string> = {
  used: 'used', absent_from_file: 'not counted', missing_counts: 'NA', zero_coverage: 'no read', below_min_read_depth: 'too few reads', no_control_baseline: 'no control',
};

/** the scores of a run */
export function runScores(run: SplicingRun) {
  const sig = sigOf(run);
  if (!sig) return null;
  const inputs: SignatureSampleInput[] = run.samples.map(s => ({ name: s.name, role: s.role, counts: new Map(Object.entries(s.counts).map(([k, v]) => [k, v ? { ijc: v.ijc, sjc: v.sjc } : null])) }));
  return { sig, ...scoreSignature(sig, inputs) };
}

/** TSV text of a run, with renu-score's column names (scores, or the event details). */
function tsv(run: SplicingRun, what: 'scores' | 'details'): string {
  const r = runScores(run);
  if (!r) return '';
  const n = (x: number | null) => (x == null ? 'NA' : String(x));
  if (what === 'scores') return ['sample\trole\tuniform_sum\tweighted_sum\tlasso_linpred\tlasso_prob\tn_events_used\tn_events_expected\tn_zero_coverage_events\tstatus',
    ...r.samples.map(s => [s.sample, s.role, n(s.uniformSum), n(s.weightedSum), n(s.linpred), n(s.probability), s.used, s.expected, s.zeroCoverage, s.status].join('\t'))].join('\n') + '\n';
  return ['sample\trole\tevent\tijc\tsjc\tlogit_psi\tcontrol_mean\tdirection\tweight\tstatus\tdelta_logit_psi_direction\tdelta_logit_psi_direction_weighted',
    ...r.details.map(d => [d.sample, d.role, d.event.id, n(d.ijc), n(d.sjc), n(d.logRatio), n(d.controlMean), d.event.direction, d.event.weight, d.status, n(d.contribution), n(d.weighted)].join('\t'))].join('\n') + '\n';
}
function download(name: string, text: string) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([text], { type: 'text/tab-separated-values' }));
  a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

export default function SplicingSignatureDialog({ ds, samples, build, runs, onRuns, onGo, onClose }: {
  ds: SashimiDataSource; samples: SignatureSample[]; build: string;
  runs: SplicingRun[]; onRuns: (runs: SplicingRun[]) => void;
  /** opens a locus in the viewer */
  onGo: (locus: string) => void;
  onClose: () => void;
}) {
  const human38 = build === 'GRCh38';
  const usable = samples;
  const [fileSigs, setFileSigs] = useState<SplicingSignature[]>([]);
  const allSigs = [...SIGNATURES, ...fileSigs];
  const [sigKey, setSigKey] = useState(SIGNATURES[0].key);
  const sig = allSigs.find(s => s.key === sigKey) ?? SIGNATURES[0];
  // roles: the RNA samples; the first one tested, the others controls, until changed
  const [roles, setRoles] = useState<Record<number, SampleRole | 'skip'>>(() => Object.fromEntries(usable.map((s, i) => [s.id, !s.rna ? 'skip' : i === usable.findIndex(x => x.rna) ? 'case' : 'control'])));
  const [libs, setLibs] = useState<Record<number, RmatsLibType>>(() => Object.fromEntries(usable.map(s => [s.id, libOf(s.strand) ?? 'fr-firststrand'])));
  const [allowClipping, setAllowClipping] = useState(RENU_RMATS_OPTIONS.allowClipping);
  const [readLength, setReadLength] = useState<number | null>(RENU_RMATS_OPTIONS.readLength);
  const [busy, setBusy] = useState<{ done: number; total: number; what: string } | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [shown, setShown] = useState<number>(runs.length - 1);
  const [detailSample, setDetailSample] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  const sigFile = useRef<HTMLInputElement>(null), rmatsFile = useRef<HTMLInputElement>(null);
  const [rmatsControls, setRmatsControls] = useState<1 | 2>(2);

  const chosen = usable.filter(s => roles[s.id] === 'case' || roles[s.id] === 'control');
  const nCtrl = chosen.filter(s => roles[s.id] === 'control').length, nCase = chosen.filter(s => roles[s.id] === 'case').length;

  const addRun = (run: SplicingRun) => { const next = [...runs, run]; onRuns(next); setShown(next.length - 1); setDetailSample(run.samples.find(s => s.role === 'case')?.name ?? null); };

  const count = async () => {
    if (!ds.getAlignmentRecords) { setError('this page cannot read alignment records'); return; }
    setError(null);
    const ctl = new AbortController(); abort.current = ctl;
    const total = chosen.length * sig.events.length;
    let done = 0;
    const out: SplicingRun['samples'] = [];
    try {
      for (const s of chosen) {
        const opts = { libType: libs[s.id], anchor: RENU_RMATS_OPTIONS.anchor, allowClipping, readLength };
        const counts: SplicingRun['samples'][number]['counts'] = {};
        const outcome: CountOutcome = { used: 0, notPaired: 0, notNh1: 0, noNh: 0, clipped: 0, badCigar: 0, wrongLength: 0, wrongStrand: 0 };
        for (const e of sig.events) {
          setBusy({ done, total, what: `${s.name} · ${e.gene}` });
          const w = eventWindow(e);
          const recs = await ds.getAlignmentRecords(s.id, e.chrom, w.start, w.end, { signal: ctl.signal });
          if (recs == null) throw new Error(`${s.name}: its file kind gives no alignment records`);
          const c: A5ssCounts = countA5ss(recs, e, opts);
          counts[e.id] = { ijc: c.ijc, sjc: c.sjc, longToFlanking: c.longToFlanking, acrossShort: c.acrossShort };
          for (const k of Object.keys(outcome) as (keyof CountOutcome)[]) outcome[k] += c.outcome[k];
          done++;
        }
        out.push({ name: s.name, role: roles[s.id] as SampleRole, libType: libs[s.id], counts, outcome });
      }
      addRun({ signature: sig.key, ...(sig.key.startsWith('file:') ? { file: sig } : {}), date: new Date().toISOString(), source: 'alignments', options: { anchor: RENU_RMATS_OPTIONS.anchor, allowClipping, readLength }, samples: out });
    } catch (e: any) {
      if (e?.name !== 'AbortError') setError(e?.message ?? String(e));
    } finally { setBusy(null); abort.current = null; }
  };

  const loadSignature = async (f: File) => {
    try { const s = parseSignatureToml(await f.text(), f.name); setFileSigs(prev => [...prev.filter(x => x.key !== s.key), s]); setSigKey(s.key); setError(null); }
    catch (e: any) { setError(`${f.name}: ${e?.message ?? e}`); }
  };
  const loadRmats = async (f: File) => {
    try {
      const { samples: ss, found } = readRmatsJc(await f.text(), sig, rmatsControls);
      addRun({ signature: sig.key, ...(sig.key.startsWith('file:') ? { file: sig } : {}), date: new Date().toISOString(), source: 'rmats',
        samples: ss.map(s => ({ name: `${f.name.replace(/\.txt$/, '')} · ${s.name}`, role: s.role, counts: Object.fromEntries([...s.counts].map(([k, v]) => [k, v])) })) });
      setError(found < sig.events.length ? `${f.name}: ${found} of the ${sig.events.length} events found` : null);
    } catch (e: any) { setError(`${f.name}: ${e?.message ?? e}`); }
  };

  const run = runs[shown] ?? null;
  const scored = useMemo(() => (run ? runScores(run) : null), [run]);

  return (
    <div className="fixed inset-0 z-50 bg-slate-900/40 flex items-start justify-center overflow-y-auto py-6" onMouseDown={e => { if (e.target === e.currentTarget && !busy) onClose(); }}>
      <div className="bg-white rounded-xl shadow-2xl w-[min(1180px,calc(100vw-32px))] text-[12.5px] text-slate-800" role="dialog" aria-label="Splicing signature" data-splice-signature>
        <header className="flex items-center gap-3 px-5 py-3 border-b border-slate-200">
          <span className="w-9 h-9 rounded-xl grid place-items-center text-white text-[18px]" style={{ background: 'linear-gradient(135deg,#7c3aed,#db2777)' }} aria-hidden="true">✂</span>
          <div>
            <div className="flex items-center gap-2"><b className="text-[15px] text-slate-900">Splicing signature</b><span className="text-[10px] font-bold rounded px-1.5 py-px bg-violet-50 text-violet-700">BETA</span></div>
            <div className="text-[11.5px] text-slate-500">A validated splicing signature scored in RNA-seq: its events counted as rMATS-turbo counts them, centred on controls of the same run, scored by its LASSO model. Research use.</div>
          </div>
          <button className="ml-auto text-slate-400 hover:text-slate-700 text-[18px]" onClick={() => { abort.current?.abort(); onClose(); }} title="Close" aria-label="Close">×</button>
        </header>

        <div className="grid grid-cols-[minmax(0,380px)_minmax(0,1fr)] gap-0">
          {/* setup */}
          <div className="p-4 border-r border-slate-100 space-y-4">
            <section>
              <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700 mb-1.5">1 · Signature</h3>
              <div className="space-y-1.5">
                {allSigs.map(s => (
                  <label key={s.key} className={`flex gap-2 rounded-lg border px-2.5 py-1.5 cursor-pointer ${s.key === sigKey ? 'border-violet-500 bg-violet-50/60' : 'border-slate-200 hover:bg-slate-50'}`}>
                    <input type="radio" name="sig" checked={s.key === sigKey} onChange={() => setSigKey(s.key)} className="mt-0.5" />
                    <span><b className="text-slate-900">{s.name}</b><br /><span className="text-[11px] text-slate-500">{s.summary}</span></span>
                  </label>
                ))}
                <button className="text-[11.5px] text-violet-700 hover:underline" onClick={() => sigFile.current?.click()} title="A signature file of renu-score's form (schema_version 1: name, reference_genome, intercept, [[events]] with id, strand, direction, weight)">+ Load a signature file (.toml)</button>
                <input ref={sigFile} type="file" accept=".toml,text/plain" hidden onChange={e => { const f = e.target.files?.[0]; if (f) void loadSignature(f); e.target.value = ''; }} />
              </div>
              <details className="mt-2 text-[11px] text-slate-600">
                <summary className="cursor-pointer text-slate-500">Its events, source and limits</summary>
                <div className="mt-1 space-y-1">
                  <div>{sig.source.citation}{sig.source.doi && <> · <a className="underline text-violet-700" href={`https://doi.org/${sig.source.doi}`} target="_blank" rel="noreferrer">doi:{sig.source.doi}</a></>}{sig.source.url && <> · <a className="underline text-violet-700" href={sig.source.url} target="_blank" rel="noreferrer">{sig.source.file}</a></>}</div>
                  <div><b>Defined with</b> {sig.rmats}. Intercept {sig.intercept}.</div>
                  <table className="w-full font-mono text-[10.5px]"><tbody>
                    {sig.events.map(e => <tr key={e.id}><td className="pr-1 font-sans font-semibold">{e.gene}</td><td>{e.strand}</td><td title="direction in cases: + more long-form inclusion, − less">{e.direction > 0 ? '↑' : '↓'}</td><td className="text-right">β {e.weight.toFixed(3)}</td></tr>)}
                  </tbody></table>
                  <ul className="list-disc pl-4">{sig.caveats.map(c => <li key={c}>{c}</li>)}</ul>
                </div>
              </details>
              {!human38 && <div className="mt-2 rounded bg-amber-50 text-amber-800 px-2 py-1">The signatures are on GRCh38: switch the page's build to GRCh38 (alignments on another build cannot be scored).</div>}
            </section>

            <section>
              <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700 mb-1.5">2 · Samples and counts</h3>
              {!usable.length && <div className="text-slate-500">Add RNA-seq BAM or CRAM files to the page (with their index): the events are counted in them.</div>}
              <div className="space-y-1">
                {usable.map(s => (
                  <div key={s.id} className="flex items-center gap-1.5" data-sig-sample={s.name}>
                    <span className={`text-[9.5px] font-bold rounded px-1 ${s.rna ? 'bg-violet-100 text-violet-800' : 'bg-slate-100 text-slate-500'}`}>{s.rna ? 'RNA' : 'DNA?'}</span>
                    <span className="flex-1 min-w-0 truncate" title={s.name}>{s.name}</span>
                    <select value={roles[s.id]} onChange={e => setRoles(r => ({ ...r, [s.id]: e.target.value as SampleRole | 'skip' }))} aria-label={`Role of ${s.name}`}
                      className={`rounded border px-1 py-0.5 text-[11.5px] ${roles[s.id] === 'case' ? 'border-rose-300 bg-rose-50' : roles[s.id] === 'control' ? 'border-slate-300 bg-slate-50' : 'border-slate-200 text-slate-400'}`}>
                      <option value="case">tested</option><option value="control">control</option><option value="skip">left out</option>
                    </select>
                    <select value={libs[s.id]} onChange={e => setLibs(l => ({ ...l, [s.id]: e.target.value as RmatsLibType }))} aria-label={`Library of ${s.name}`}
                      title={`rMATS --libType${s.strand ? ` (the reads say: ${s.strand})` : ' (not determined from the reads yet: open a gene with this sample, or set it)'}`}
                      className="rounded border border-slate-200 px-1 py-0.5 text-[11px] w-[112px]">
                      <option value="fr-firststrand">fr-firststrand</option><option value="fr-secondstrand">fr-secondstrand</option><option value="fr-unstranded">unstranded</option>
                    </select>
                  </div>
                ))}
              </div>
              {usable.length > 0 && nCtrl < 2 && <div className="mt-1.5 rounded bg-amber-50 text-amber-800 px-2 py-1">The scores are centred on the controls: mark at least two samples as controls, of the same tissue, library and pipeline as the tested ones (the more, the better).</div>}
              <details className="mt-2 text-[11.5px]">
                <summary className="cursor-pointer text-slate-500">Counting rules (rMATS-turbo, as the signature was defined)</summary>
                <div className="mt-1 space-y-1 text-slate-600">
                  <div>Junction counts (JC) of each A5SS event: IJC = reads spliced from the long exon form to the flanking exon, plus unspliced reads across the short form's donor (≥ {RENU_RMATS_OPTIONS.anchor} base each side, ending in the long exon); SJC = reads spliced from the short form. Each mate counts on its own; reads with NH:i:1 only, proper pairs, no insertion or deletion, on the gene's strand; duplicates are not removed (rMATS does not).</div>
                  <label className="flex items-center gap-1.5"><input type="checkbox" checked={allowClipping} onChange={e => setAllowClipping(e.target.checked)} />--allow-clipping (clipped reads kept, as both signatures' runs)</label>
                  <label className="flex items-center gap-1.5"><input type="checkbox" checked={readLength != null} onChange={e => setReadLength(e.target.checked ? 100 : null)} />fixed read length (no --variable-read-length)
                    {readLength != null && <input type="number" min={20} max={1000} value={readLength} onChange={e => setReadLength(Math.max(20, Number(e.target.value) || 100))} className="w-16 border rounded px-1" aria-label="Read length" />}</label>
                </div>
              </details>
              <div className="mt-2 flex items-center gap-2">
                <button disabled={!!busy || !nCase && !nCtrl || !human38} onClick={() => void count()} data-sig-run
                  className="rounded-lg bg-violet-600 px-3 py-1.5 font-semibold text-white hover:bg-violet-700 disabled:opacity-40">{busy ? 'Counting…' : `Count and score ${chosen.length} sample${chosen.length === 1 ? '' : 's'}`}</button>
                {busy && <button className="text-slate-500 hover:text-red-600" onClick={() => abort.current?.abort()}>stop</button>}
              </div>
              {busy && (
                <div className="mt-1.5">
                  <div className="h-1.5 rounded bg-slate-100 overflow-hidden"><div className="h-full bg-violet-500" style={{ width: `${(busy.done / Math.max(1, busy.total)) * 100}%` }} /></div>
                  <div className="text-[11px] text-slate-500 mt-0.5">{busy.done}/{busy.total} · {busy.what}</div>
                </div>
              )}
              <div className="mt-3 pt-2 border-t border-slate-100 text-[11.5px] text-slate-600">
                Or score rMATS's own counts: its unfiltered <span className="font-mono">A5SS.MATS.JC.txt</span>, controls in group
                <select value={rmatsControls} onChange={e => setRmatsControls(Number(e.target.value) as 1 | 2)} className="mx-1 border rounded px-0.5" aria-label="Control group"><option value={1}>1</option><option value={2}>2</option></select>
                <button className="text-violet-700 hover:underline" onClick={() => rmatsFile.current?.click()}>choose the file…</button>
                <input ref={rmatsFile} type="file" accept=".txt,.tsv,text/plain" hidden onChange={e => { const f = e.target.files?.[0]; if (f) void loadRmats(f); e.target.value = ''; }} />
              </div>
              {error && <div className="mt-2 rounded bg-red-50 text-red-700 px-2 py-1" role="alert">{error}</div>}
            </section>
          </div>

          {/* results */}
          <div className="p-4 min-w-0">
            <div className="flex items-center gap-2 mb-2">
              <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700">3 · Scores</h3>
              {runs.length > 1 && (
                <select value={shown} onChange={e => setShown(Number(e.target.value))} className="border rounded px-1 text-[11.5px]" aria-label="Scoring shown">
                  {runs.map((r, i) => <option key={i} value={i}>{`${sigOf(r)?.name ?? r.signature} · ${r.samples.length} samples · ${r.source === 'rmats' ? 'rMATS file' : 'counted here'} · ${r.date.slice(0, 16).replace('T', ' ')}`}</option>)}
                </select>
              )}
              {run && (
                <span className="ml-auto flex gap-2 text-[11.5px]">
                  <button className="text-violet-700 hover:underline" onClick={() => download('signature-scores.tsv', tsv(run, 'scores'))} title="renu-score's columns">scores.tsv</button>
                  <button className="text-violet-700 hover:underline" onClick={() => download('signature-events.tsv', tsv(run, 'details'))} title="renu-score's --details columns">events.tsv</button>
                  <button className="text-slate-400 hover:text-red-600" onClick={() => { const next = runs.filter((_, i) => i !== shown); onRuns(next); setShown(next.length - 1); }}>remove</button>
                </span>
              )}
            </div>
            {!scored ? (
              <div className="rounded-lg border border-dashed border-slate-300 bg-slate-50/60 px-4 py-8 text-center text-slate-500">
                Choose the tested samples and the controls, then <b>Count and score</b>: each event is counted in each alignment (a few kilobases each), then scored.
              </div>
            ) : (
              <>
                <div className="text-[11.5px] text-slate-500 mb-2"><b className="text-slate-700">{scored.sig.name}</b> · {scored.sig.events.length} events · {run!.source === 'rmats' ? 'counts from an rMATS file' : `counted in the alignments${run!.options ? ` (anchor ${run!.options.anchor}${run!.options.allowClipping ? ', clipping allowed' : ''}${run!.options.readLength ? `, read length ${run!.options.readLength}` : ', any read length'})` : ''}`}</div>
                <ScorePlot scores={scored.samples} />
                <table className="w-full mt-3 text-[12px]" data-sig-scores>
                  <thead><tr className="text-left text-[10.5px] uppercase tracking-wide text-slate-500 border-b">
                    <th className="py-1">Sample</th><th>Role</th><th className="text-right" title="LASSO P(case) = σ(intercept + Σ weight × contribution)">P(case)</th><th className="text-right" title="intercept + weighted sum">Linear pred.</th><th className="text-right" title="Σ direction × (log ratio − control mean)">Uniform sum</th><th className="text-right">Events</th><th>Status</th>
                  </tr></thead>
                  <tbody>
                    {scored.samples.map(s => {
                      const p = s.probability;
                      return (
                        <tr key={s.sample} className={`border-b border-slate-100 cursor-pointer ${detailSample === s.sample ? 'bg-violet-50' : 'hover:bg-slate-50'}`} onClick={() => setDetailSample(s.sample)}>
                          <td className="py-1 font-medium">{s.sample}</td>
                          <td><span className={`text-[10.5px] rounded px-1 ${s.role === 'case' ? 'bg-rose-50 text-rose-800' : 'bg-slate-100 text-slate-600'}`}>{s.role === 'case' ? 'tested' : 'control'}</span></td>
                          <td className={`text-right font-mono font-bold ${p == null ? '' : p >= 0.5 ? 'text-rose-700' : 'text-slate-700'}`}>{p == null ? '—' : p < 0.001 ? p.toExponential(1) : p.toFixed(3)}</td>
                          <td className="text-right font-mono">{fmt(s.linpred)}</td>
                          <td className="text-right font-mono">{fmt(s.uniformSum)}</td>
                          <td className="text-right font-mono">{s.used}/{s.expected}</td>
                          <td className={s.status === 'complete' ? 'text-emerald-700' : s.status === 'partial' ? 'text-amber-700' : 'text-red-700'}>{s.status}{s.zeroCoverage ? ` · ${s.zeroCoverage} without read` : ''}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
                {scored.warnings.length > 0 && <details className="mt-2 text-[11px] text-amber-800"><summary className="cursor-pointer">{scored.warnings.length} warning{scored.warnings.length === 1 ? '' : 's'}</summary><ul className="list-disc pl-4">{scored.warnings.map(w => <li key={w}>{w}</li>)}</ul></details>}
                {(() => {
                  const sample = run!.samples.find(s => s.name === detailSample) ?? run!.samples[0];
                  const rows = scored.details.filter(d => d.sample === sample.name);
                  const oc = sample.outcome;
                  return (
                    <div className="mt-4" data-sig-details>
                      <div className="flex items-baseline gap-2 mb-1"><b className="text-slate-900">{sample.name}</b><span className="text-[11px] text-slate-500">each event's counts and contribution (a click on a gene opens it in the viewer)</span></div>
                      <table className="w-full text-[11.5px]">
                        <thead><tr className="text-left text-[10px] uppercase tracking-wide text-slate-500 border-b">
                          <th className="py-1">Gene</th><th title="in cases: ↑ more long-form inclusion, ↓ less">Dir.</th><th className="text-right" title="the event's LASSO weight">Weight</th><th className="text-right" title="inclusion junction counts (long form)">IJC</th><th className="text-right" title="skipping junction counts (short form)">SJC</th><th className="text-right" title="IJC / (IJC + SJC)">Incl.</th><th className="text-right" title="log(2·IJC+1) − log(2·SJC+1)">Log ratio</th><th className="text-right" title="mean log ratio of the controls">Ctrl mean</th><th className="text-right" title="direction × (log ratio − control mean)">Contrib.</th><th className="text-right" title="weight × contribution: what the event adds to the linear predictor">Weight × contrib.</th><th>Status</th>
                        </tr></thead>
                        <tbody>
                          {rows.map(d => {
                            const e = d.event, c = sample.counts[e.id];
                            const w = d.weighted, max = Math.max(1e-9, ...rows.map(x => Math.abs(x.weighted ?? 0)));
                            return (
                              <tr key={e.id} className="border-b border-slate-50">
                                <td className="py-0.5"><button className="font-semibold text-violet-800 hover:underline" title={`${e.id}\nOpen ${e.chrom}:${Math.min(e.ls, e.fs) + 1}-${Math.max(e.le, e.fe)} in the viewer`} onClick={() => onGo(`${e.chrom}:${Math.min(e.ls, e.fs) + 1 - 50}-${Math.max(e.le, e.fe) + 50}`)}>{e.gene}</button></td>
                                <td>{e.direction > 0 ? '↑' : '↓'}</td>
                                <td className="text-right font-mono">{e.weight.toFixed(2)}</td>
                                <td className="text-right font-mono" title={c?.longToFlanking != null ? `${c.longToFlanking} spliced long → flanking, ${c.acrossShort} unspliced across the short donor` : undefined}>{d.ijc ?? '—'}</td>
                                <td className="text-right font-mono">{d.sjc ?? '—'}</td>
                                <td className="text-right font-mono">{d.ijc != null && d.sjc != null && d.ijc + d.sjc > 0 ? (d.ijc / (d.ijc + d.sjc)).toFixed(2) : '—'}</td>
                                <td className="text-right font-mono">{fmt(d.logRatio)}</td>
                                <td className="text-right font-mono">{fmt(d.controlMean)}</td>
                                <td className="text-right font-mono">{fmt(d.contribution)}</td>
                                <td className="text-right">
                                  <span className="inline-flex items-center gap-1 justify-end w-full">
                                    <span className="font-mono">{fmt(w)}</span>
                                    <span className="w-14 h-2 bg-slate-100 rounded relative overflow-hidden">{w != null && <span className="absolute top-0 h-2" style={{ left: w >= 0 ? '50%' : `${50 - (Math.abs(w) / max) * 50}%`, width: `${(Math.abs(w) / max) * 50}%`, background: w >= 0 ? '#e11d48' : '#64748b' }} />}<span className="absolute left-1/2 top-0 w-px h-2 bg-slate-400" /></span>
                                  </span>
                                </td>
                                <td className={d.status === 'used' ? 'text-slate-500' : 'text-amber-700'}>{STATUS_TEXT[d.status] ?? d.status}</td>
                              </tr>
                            );
                          })}
                        </tbody>
                      </table>
                      {oc && (
                        <div className="mt-1.5 text-[11px] text-slate-500" data-sig-outcome title="Records of the events' windows left out by rMATS-turbo's rules (each window read on its own: a read near two events counts twice here)">
                          Reads used {oc.used.toLocaleString('en-US')} · left out: {[['other strand', oc.wrongStrand], ['multi-mapped (NH > 1)', oc.notNh1], ['no NH tag', oc.noNh], ['not a proper pair', oc.notPaired], ['indel or other CIGAR', oc.badCigar], ['clipped', oc.clipped], ['other length', oc.wrongLength]].filter(([, n]) => (n as number) > 0).map(([k, n]) => `${k} ${(n as number).toLocaleString('en-US')}`).join(' · ') || 'none'}
                          {oc.noNh > 0 && oc.used === 0 && <div className="text-red-700">This file has no NH tags: rMATS-turbo counts no read without NH:i:1, so neither does this page. Realign with STAR (or add NH tags) to compare with the signature.</div>}
                        </div>
                      )}
                    </div>
                  );
                })()}
              </>
            )}
          </div>
        </div>
      </div>
    </div>
  );
}

/** P(case) of each sample on a 0–1 axis, controls grey, tested samples rose; the uniform sum under it. */
function ScorePlot({ scores }: { scores: ReturnType<typeof scoreSignature>['samples'] }) {
  const W = 640, H = 92, L = 90, R = 16;
  const x = (p: number) => L + p * (W - L - R);
  const sums = scores.map(s => s.uniformSum).filter((v): v is number => v != null);
  const lo = Math.min(0, ...sums), hi = Math.max(0, ...sums), xs = (v: number) => L + ((v - lo) / Math.max(1e-9, hi - lo)) * (W - L - R);
  const dot = (s: (typeof scores)[number], cx: number, cy: number) => (
    <circle key={`${s.sample}${cy}`} cx={cx} cy={cy} r={s.role === 'case' ? 6 : 4.5} fill={s.role === 'case' ? '#e11d48' : '#94a3b8'} fillOpacity={0.85} stroke="#fff" strokeWidth={1.2}>
      <title>{`${s.sample} (${s.role === 'case' ? 'tested' : 'control'}) · P(case) ${s.probability == null ? '—' : s.probability.toFixed(4)} · uniform sum ${s.uniformSum == null ? '—' : s.uniformSum.toFixed(2)}`}</title>
    </circle>
  );
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="w-full max-w-[680px]" data-sig-plot>
      <text x={L - 8} y={26} textAnchor="end" fontSize={10.5} fill="#475569" fontWeight={600}>P(case)</text>
      <line x1={x(0)} x2={x(1)} y1={22} y2={22} stroke="#cbd5e1" />
      <line x1={x(0.5)} x2={x(0.5)} y1={12} y2={32} stroke="#e11d48" strokeDasharray="3 2" opacity={0.5} />
      {[0, 0.5, 1].map(t => <text key={t} x={x(t)} y={44} textAnchor="middle" fontSize={9} fill="#94a3b8">{t}</text>)}
      {scores.filter(s => s.probability != null).map(s => dot(s, x(s.probability as number), 22))}
      <text x={L - 8} y={74} textAnchor="end" fontSize={10.5} fill="#475569" fontWeight={600}>Uniform sum</text>
      <line x1={xs(lo)} x2={xs(hi)} y1={70} y2={70} stroke="#cbd5e1" />
      <line x1={xs(0)} x2={xs(0)} y1={62} y2={78} stroke="#64748b" opacity={0.5} />
      {[lo, 0, hi].filter((v, i, a) => a.indexOf(v) === i && (v === 0 || Math.abs(xs(v) - xs(0)) > 28)).map(v => <text key={v} x={xs(v)} y={90} textAnchor="middle" fontSize={9} fill="#94a3b8">{v.toFixed(1)}</text>)}
      {scores.filter(s => s.uniformSum != null).map(s => dot(s, xs(s.uniformSum as number), 70))}
    </svg>
  );
}
