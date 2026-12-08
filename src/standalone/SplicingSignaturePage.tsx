/**
 * The Splicing signature app (RNA, beta), a full page as the CNVs page: validated splicing signatures scored in the
 * page's RNA-seq samples.
 *
 * 1. the signatures: their A5SS events, directions and LASSO weights (spliceSignature.ts: the RNU4-2 n.64_65insT and
 *    Stem III signatures of Dawes et al., or signature files of renu-score's form); all of them scored at once;
 * 2. the counts: each event's IJC and SJC counted once in every sample's alignment as rMATS-turbo counts them
 *    (countA5ss), or read from an rMATS A5SS.MATS.JC.txt;
 * 3. the scores: each signature on its events, centred on the samples marked as controls, as renu-score scores
 *    (scoreSignature); drawn on a vertical log-odds axis, one column a signature.
 *
 * A click on an event of a sample opens it in the viewer, with that sample and a control, its two forms drawn out.
 * The counts are kept (SplicingRun) and saved with the exported page; the scores are computed from them.
 */
import { useMemo, useRef, useState } from 'react';
import type { SashimiDataSource } from '../components/sashimi/datasource';
import type { LibraryStrand } from '../components/sashimi/types';
import {
  SIGNATURES, RENU_RMATS_OPTIONS, countSampleEvents, parseSignatureToml, readRmatsJc, scoreSignature,
  type A5ssEvent, type CountOutcome, type EventCounts, type RmatsLibType, type RmatsOptions, type SampleRole, type SignatureSampleInput, type SignatureScores, type SplicingSignature,
} from './spliceSignature';

/** One scoring: the signatures, the samples with their roles and their counts. Everything else is computed from it. */
export interface SplicingRun {
  /** the bundled signatures' keys and the signature files scored */
  signatures?: string[];
  files?: SplicingSignature[];
  /** a scoring of one signature (first version) */
  signature?: string; file?: SplicingSignature;
  date: string;
  source: 'alignments' | 'rmats';
  options?: { anchor: number; allowClipping: boolean; readLength: number | null };
  samples: {
    /** the page's sample (counted in its alignment) */
    id?: number;
    name: string; role: SampleRole; libType?: RmatsLibType;
    counts: Record<string, { ijc: number; sjc: number; longToFlanking?: number; acrossShort?: number } | null>;
    outcome?: CountOutcome;
  }[];
}
export interface SignatureSample { id: number; name: string; kind: string; rna: boolean; strand?: LibraryStrand }

const libOf = (s?: LibraryStrand): RmatsLibType | null => (s === 'reverse' ? 'fr-firststrand' : s === 'forward' ? 'fr-secondstrand' : s === 'unstranded' ? 'fr-unstranded' : null);
/** the signatures of a run */
export function runSignatures(run: SplicingRun): SplicingSignature[] {
  const keys = run.signatures ?? (run.signature ? [run.signature] : []);
  const files = run.files ?? (run.file ? [run.file] : []);
  return keys.map(k => files.find(f => f.key === k) ?? SIGNATURES.find(s => s.key === k)).filter((s): s is SplicingSignature => !!s);
}
/** the scores of a run, a signature each */
export function runScores(run: SplicingRun): (SignatureScores & { sig: SplicingSignature })[] {
  const inputs: SignatureSampleInput[] = run.samples.map(s => ({ name: s.name, role: s.role, counts: new Map(Object.entries(s.counts).map(([k, v]) => [k, v ? { ijc: v.ijc, sjc: v.sjc } : null])) }));
  return runSignatures(run).map(sig => ({ sig, ...scoreSignature(sig, inputs) }));
}

const fmt = (x: number | null, d = 2) => (x == null ? '—' : x.toFixed(d));
const fmtP = (p: number | null) => (p == null ? '—' : p < 0.001 ? '< 0.001' : p > 0.999 ? '> 0.999' : p.toFixed(3));
const STATUS_TEXT: Record<string, string> = {
  used: 'used', absent_from_file: 'not counted', missing_counts: 'NA', zero_coverage: 'no read', below_min_read_depth: 'too few reads', no_control_baseline: 'no control',
};
const SIG_COLORS = ['#7c3aed', '#0f766e', '#c2410c', '#1d4ed8'];

/** TSV of a run: renu-score's columns, a signature column first. */
function tsv(run: SplicingRun, what: 'scores' | 'details'): string {
  const n = (x: number | null) => (x == null ? 'NA' : String(x));
  const all = runScores(run);
  if (what === 'scores') return ['signature\tsample\trole\tuniform_sum\tweighted_sum\tlasso_linpred\tlasso_prob\tn_events_used\tn_events_expected\tn_zero_coverage_events\tstatus',
    ...all.flatMap(r => r.samples.map(s => [r.sig.name, s.sample, s.role, n(s.uniformSum), n(s.weightedSum), n(s.linpred), n(s.probability), s.used, s.expected, s.zeroCoverage, s.status].join('\t')))].join('\n') + '\n';
  return ['signature\tsample\trole\tevent\tijc\tsjc\tlogit_psi\tcontrol_mean\tdirection\tweight\tstatus\tdelta_logit_psi_direction\tdelta_logit_psi_direction_weighted',
    ...all.flatMap(r => r.details.map(d => [r.sig.name, d.sample, d.role, d.event.id, n(d.ijc), n(d.sjc), n(d.logRatio), n(d.controlMean), d.event.direction, d.event.weight, d.status, n(d.contribution), n(d.weighted)].join('\t')))].join('\n') + '\n';
}
function download(name: string, text: string) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([text], { type: 'text/tab-separated-values' }));
  a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

/** counts several samples' events at once (signatureWorkers.ts: a worker a sample); the progress in events counted */
export type SignatureCounter = (tasks: { sampleId: number; opts: RmatsOptions }[], events: A5ssEvent[],
  opt: { signal?: AbortSignal; onProgress?: (eventsDone: number, label: string) => void }) => Promise<Map<number, { counts: Record<string, EventCounts>; outcome: CountOutcome }>>;

export default function SplicingSignaturePage({ ds, counter, samples, build, runs, onRuns, onOpenEvent, back, onClose }: {
  ds: SashimiDataSource; samples: SignatureSample[]; build: string;
  /** the samples counted in parallel; without it, one after the other on the page */
  counter?: SignatureCounter;
  runs: SplicingRun[]; onRuns: (runs: SplicingRun[]) => void;
  /** an event of a sample opened in the viewer, with a control of the same scoring */
  onOpenEvent: (sample: { id?: number; name: string }, control: { id?: number; name: string } | null, e: A5ssEvent, note: string) => void;
  /** what the back control returns to */
  back: string;
  onClose: () => void;
}) {
  const human38 = build === 'GRCh38';
  const [fileSigs, setFileSigs] = useState<SplicingSignature[]>([]);
  const allSigs = [...SIGNATURES, ...fileSigs];
  const [picked, setPicked] = useState<string[]>(() => SIGNATURES.map(s => s.key));
  const sigs = allSigs.filter(s => picked.includes(s.key));
  const [roles, setRoles] = useState<Record<number, SampleRole | 'skip'>>(() => Object.fromEntries(samples.map((s, i) => [s.id, !s.rna ? 'skip' : i === samples.findIndex(x => x.rna) ? 'case' : 'control'])));
  const [libs, setLibs] = useState<Record<number, RmatsLibType>>(() => Object.fromEntries(samples.map(s => [s.id, libOf(s.strand) ?? 'fr-firststrand'])));
  const [allowClipping, setAllowClipping] = useState(RENU_RMATS_OPTIONS.allowClipping);
  const [readLength, setReadLength] = useState<number | null>(RENU_RMATS_OPTIONS.readLength);
  const [busy, setBusy] = useState<{ done: number; total: number; what: string } | null>(null);
  /** seconds the last counting took */
  const [took, setTook] = useState<number | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [shown, setShown] = useState<number>(runs.length - 1);
  const [sel, setSel] = useState<{ sample: string; sig: string } | null>(null);
  const abort = useRef<AbortController | null>(null);
  const sigFile = useRef<HTMLInputElement>(null), rmatsFile = useRef<HTMLInputElement>(null);
  const [rmatsControls, setRmatsControls] = useState<1 | 2>(2);

  const chosen = samples.filter(s => roles[s.id] === 'case' || roles[s.id] === 'control');
  const nCtrl = chosen.filter(s => roles[s.id] === 'control').length;
  /** the events of the signatures picked, each once (MAP4K4 is in both RNU4-2 signatures) */
  const events = useMemo(() => { const m = new Map<string, A5ssEvent>(); for (const s of sigs) for (const e of s.events) if (!m.has(e.id)) m.set(e.id, e); return [...m.values()]; }, [sigs]);

  const addRun = (run: SplicingRun) => {
    const next = [...runs, run]; onRuns(next); setShown(next.length - 1);
    const first = run.samples.find(s => s.role === 'case') ?? run.samples[0];
    setSel(first ? { sample: first.name, sig: run.signatures?.[0] ?? '' } : null);
  };
  const sigFields = () => ({ signatures: sigs.map(s => s.key), ...(sigs.some(s => s.key.startsWith('file:')) ? { files: sigs.filter(s => s.key.startsWith('file:')) } : {}) });

  const count = async () => {
    if (!ds.getAlignmentRecords) { setError('this page cannot read alignment records'); return; }
    if (!sigs.length) { setError('pick at least one signature'); return; }
    setError(null);
    const ctl = new AbortController(); abort.current = ctl;
    const total = chosen.length * events.length;
    const out: SplicingRun['samples'] = [];
    const started = performance.now();
    try {
      const optsOf = (id: number): RmatsOptions => ({ libType: libs[id], anchor: RENU_RMATS_OPTIONS.anchor, allowClipping, readLength });
      setBusy({ done: 0, total, what: 'starting' });
      let got: Map<number, { counts: Record<string, EventCounts>; outcome: CountOutcome }>;
      if (counter) got = await counter(chosen.map(s => ({ sampleId: s.id, opts: optsOf(s.id) })), events, { signal: ctl.signal, onProgress: (done, what) => setBusy({ done, total, what }) });
      else {
        got = new Map();
        let before = 0;
        for (const s of chosen) {
          got.set(s.id, await countSampleEvents((chrom, a, b) => ds.getAlignmentRecords!(s.id, chrom, a, b, { signal: ctl.signal }), events, optsOf(s.id),
            (n, gene) => setBusy({ done: before + n, total, what: `${s.name} · ${gene}` })));
          before += events.length;
        }
      }
      for (const s of chosen) {
        const r = got.get(s.id)!;
        out.push({ id: s.id, name: s.name, role: roles[s.id] as SampleRole, libType: libs[s.id], counts: r.counts, outcome: r.outcome });
      }
      setTook((performance.now() - started) / 1000);
      addRun({ ...sigFields(), date: new Date().toISOString(), source: 'alignments', options: { anchor: RENU_RMATS_OPTIONS.anchor, allowClipping, readLength }, samples: out });
    } catch (e: any) {
      if (e?.name !== 'AbortError') setError(e?.message ?? String(e));
    } finally { setBusy(null); abort.current = null; }
  };
  const loadSignature = async (f: File) => {
    try { const s = parseSignatureToml(await f.text(), f.name); setFileSigs(prev => [...prev.filter(x => x.key !== s.key), s]); setPicked(p => [...p.filter(k => k !== s.key), s.key]); setError(null); }
    catch (e: any) { setError(`${f.name}: ${e?.message ?? e}`); }
  };
  const loadRmats = async (f: File) => {
    try {
      // the union of the picked signatures' events, read as one signature
      const union: SplicingSignature = { ...sigs[0], events };
      const { samples: ss, found } = readRmatsJc(await f.text(), union, rmatsControls);
      addRun({ ...sigFields(), date: new Date().toISOString(), source: 'rmats',
        samples: ss.map(s => ({ name: `${f.name.replace(/\.txt$/, '')} · ${s.name}`, role: s.role, counts: Object.fromEntries([...s.counts].map(([k, v]) => [k, v])) })) });
      setError(found < events.length ? `${f.name}: ${found} of the ${events.length} events found` : null);
    } catch (e: any) { setError(`${f.name}: ${e?.message ?? e}`); }
  };

  const run = runs[Math.min(shown, runs.length - 1)] ?? null;
  const scored = useMemo(() => (run ? runScores(run) : []), [run]);
  const selSig = scored.find(r => r.sig.key === sel?.sig) ?? scored[0];
  const selSample = run?.samples.find(s => s.name === sel?.sample) ?? run?.samples.find(s => s.role === 'case') ?? run?.samples[0];

  /** an event of the sample shown, in the viewer, with a control of the scoring picked at random */
  const openEvent = (e: A5ssEvent) => {
    if (!run || !selSample) return;
    const pool = run.samples.filter(s => s.name !== selSample.name && s.role === 'control' && (s.id != null || run.source === 'rmats'));
    const others = pool.length ? pool : run.samples.filter(s => s.name !== selSample.name);
    const ctrl = others.length ? others[Math.floor(Math.random() * others.length)] : null;
    const c = selSample.counts[e.id];
    onOpenEvent({ id: selSample.id, name: selSample.name }, ctrl ? { id: ctrl.id, name: ctrl.name } : null, e,
      `${e.gene} · ${selSig?.sig.name ?? ''} · ${selSample.name}: IJC ${c?.ijc ?? '—'}, SJC ${c?.sjc ?? '—'}${ctrl ? ` · control ${ctrl.name}: IJC ${ctrl.counts[e.id]?.ijc ?? '—'}, SJC ${ctrl.counts[e.id]?.sjc ?? '—'}` : ''}`);
  };

  return (
    <div className="fixed inset-0 z-40 bg-slate-100 overflow-y-auto text-[12.5px] text-slate-800" data-splice-signature>
      <header className="sticky top-0 z-10 flex items-center gap-3 px-5 py-2.5 bg-bar text-bar-text border-b border-bar-line">
        <button onClick={() => { abort.current?.abort(); onClose(); }} className="inline-flex items-center gap-1.5 h-8 px-3 rounded-lg border border-bar-line bg-bar-ctrl hover:bg-bar-line text-xs font-semibold" data-sig-back title="Back to the viewer (the scorings stay: the Signature tab and the Apps menu reopen them)">← {back}</button>
        <span className="w-8 h-8 rounded-lg grid place-items-center text-white text-[16px]" style={{ background: 'linear-gradient(135deg,#7c3aed,#db2777)' }} aria-hidden="true">✂</span>
        <div className="min-w-0">
          <div className="flex items-center gap-2"><b className="text-[15px]">Splicing signature</b><span className="text-[10px] font-bold rounded px-1.5 py-px bg-violet-500/20 text-violet-200">BETA</span></div>
          <div className="text-[11px] text-bar-muted truncate">Validated splicing signatures scored in RNA-seq: events counted as rMATS-turbo counts them, centred on controls of the same run, scored by their LASSO models. Research use.</div>
        </div>
      </header>

      <div className="grid grid-cols-[minmax(0,370px)_minmax(0,1fr)] gap-4 p-4 max-w-[1500px] mx-auto">
        {/* setup */}
        <div className="space-y-4">
          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700 mb-2">1 · Signatures</h3>
            <div className="space-y-1.5">
              {allSigs.map((s, i) => (
                <label key={s.key} className={`flex gap-2 rounded-lg border px-2.5 py-1.5 cursor-pointer ${picked.includes(s.key) ? 'border-violet-400 bg-violet-50/60' : 'border-slate-200 hover:bg-slate-50'}`} data-sig-pick={s.key}>
                  <input type="checkbox" checked={picked.includes(s.key)} onChange={e => setPicked(p => (e.target.checked ? [...p, s.key] : p.filter(k => k !== s.key)))} className="mt-0.5" />
                  <span className="w-2 h-2 rounded-full mt-1.5 shrink-0" style={{ background: SIG_COLORS[i % SIG_COLORS.length] }} />
                  <span><b className="text-slate-900">{s.name}</b><br /><span className="text-[11px] text-slate-500">{s.summary}</span></span>
                </label>
              ))}
              <div className="flex items-center gap-3 text-[11.5px]">
                <button className="text-violet-700 hover:underline" onClick={() => setPicked(allSigs.map(s => s.key))}>all</button>
                <button className="text-violet-700 hover:underline" onClick={() => sigFile.current?.click()} title="A signature file of renu-score's form (schema_version 1: name, reference_genome, intercept, [[events]] with id, strand, direction, weight)">+ load a signature file (.toml)</button>
              </div>
              <input ref={sigFile} type="file" accept=".toml,text/plain" hidden onChange={e => { const f = e.target.files?.[0]; if (f) void loadSignature(f); e.target.value = ''; }} />
            </div>
            <details className="mt-2 text-[11px] text-slate-600">
              <summary className="cursor-pointer text-slate-500">Their events, source and limits</summary>
              {sigs.map(sig => (
                <div key={sig.key} className="mt-1.5 space-y-1">
                  <b className="text-slate-800">{sig.name}</b> · intercept {sig.intercept}
                  <div>{sig.source.citation}{sig.source.doi && <> · <a className="underline text-violet-700" href={`https://doi.org/${sig.source.doi}`} target="_blank" rel="noreferrer">doi:{sig.source.doi}</a></>}{sig.source.url && <> · <a className="underline text-violet-700" href={sig.source.url} target="_blank" rel="noreferrer">{sig.source.file}</a></>}</div>
                  <table className="w-full font-mono text-[10.5px]"><tbody>
                    {sig.events.map(e => <tr key={e.id}><td className="pr-1 font-sans font-semibold">{e.gene}</td><td>{e.strand}</td><td title="in cases: ↑ more long-form use, ↓ less">{e.direction > 0 ? '↑' : '↓'}</td><td className="text-right">weight {e.weight.toFixed(3)}</td></tr>)}
                  </tbody></table>
                </div>
              ))}
              {sigs[0] && <><div className="mt-1.5"><b>Defined with</b> {sigs[0].rmats}.</div><ul className="list-disc pl-4 mt-1">{sigs[0].caveats.map(c => <li key={c}>{c}</li>)}</ul></>}
            </details>
            {!human38 && <div className="mt-2 rounded bg-amber-50 text-amber-800 px-2 py-1">The signatures are on GRCh38: switch the page's build to GRCh38.</div>}
          </section>

          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700 mb-2">2 · Samples and counts</h3>
            {!samples.length && <div className="text-slate-500">Add RNA-seq BAM or CRAM files to the page (with their index).</div>}
            <div className="space-y-1">
              {samples.map(s => (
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
            {samples.length > 0 && nCtrl < 2 && <div className="mt-1.5 rounded bg-amber-50 text-amber-800 px-2 py-1">Scores are centred on the controls: mark at least two, of the same tissue, library and pipeline as the tested samples (the more, the better).</div>}
            <details className="mt-2 text-[11.5px]">
              <summary className="cursor-pointer text-slate-500">Counting rules (rMATS-turbo, as the signatures were defined)</summary>
              <div className="mt-1 space-y-1 text-slate-600">
                <div>Junction counts (JC): IJC = reads spliced from the long form to the flanking exon, plus unspliced reads across the short form's donor (≥ {RENU_RMATS_OPTIONS.anchor} base each side, ending in the long exon); SJC = reads spliced from the short form. Each mate counts on its own; NH:i:1 reads only, proper pairs, no insertion or deletion, on the gene's strand; duplicates kept (rMATS keeps them).</div>
                <label className="flex items-center gap-1.5"><input type="checkbox" checked={allowClipping} onChange={e => setAllowClipping(e.target.checked)} />--allow-clipping</label>
                <label className="flex items-center gap-1.5"><input type="checkbox" checked={readLength != null} onChange={e => setReadLength(e.target.checked ? 100 : null)} />fixed read length (no --variable-read-length)
                  {readLength != null && <input type="number" min={20} max={1000} value={readLength} onChange={e => setReadLength(Math.max(20, Number(e.target.value) || 100))} className="w-16 border rounded px-1" aria-label="Read length" />}</label>
              </div>
            </details>
            <div className="mt-2.5 flex items-center gap-2">
              <button disabled={!!busy || !chosen.length || !sigs.length || !human38} onClick={() => void count()} data-sig-run
                className="rounded-lg bg-violet-600 px-3 py-1.5 font-semibold text-white hover:bg-violet-700 disabled:opacity-40">{busy ? 'Counting…' : `Score ${chosen.length} sample${chosen.length === 1 ? '' : 's'} · ${sigs.length} signature${sigs.length === 1 ? '' : 's'}`}</button>
              {busy && <button className="text-slate-500 hover:text-red-600" onClick={() => abort.current?.abort()}>stop</button>}
              {!busy && <span className="text-[11px] text-slate-500" data-sig-took>{events.length} events{took != null ? ` · last run ${took.toFixed(1)} s` : ''}</span>}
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
              <input ref={rmatsFile} type="file" accept=".txt,.tsv,text/plain" hidden data-sig-rmats onChange={e => { const f = e.target.files?.[0]; if (f) void loadRmats(f); e.target.value = ''; }} />
            </div>
            {error && <div className="mt-2 rounded bg-red-50 text-red-700 px-2 py-1" role="alert">{error}</div>}
          </section>
        </div>

        {/* results */}
        <div className="min-w-0 space-y-4">
          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <div className="flex items-center gap-2 mb-2">
              <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-violet-700">3 · Scores</h3>
              {runs.length > 1 && (
                <select value={Math.min(shown, runs.length - 1)} onChange={e => setShown(Number(e.target.value))} className="border rounded px-1 text-[11.5px]" aria-label="Scoring shown">
                  {runs.map((r, i) => <option key={i} value={i}>{`${runSignatures(r).map(s => s.name).join(' + ')} · ${r.samples.length} samples · ${r.source === 'rmats' ? 'rMATS file' : 'counted here'} · ${r.date.slice(0, 16).replace('T', ' ')}`}</option>)}
                </select>
              )}
              {run && (
                <span className="ml-auto flex gap-2 text-[11.5px]">
                  <button className="text-violet-700 hover:underline" onClick={() => download('signature-scores.tsv', tsv(run, 'scores'))} title="renu-score's columns, a signature column first">scores.tsv</button>
                  <button className="text-violet-700 hover:underline" onClick={() => download('signature-events.tsv', tsv(run, 'details'))} title="renu-score's --details columns, a signature column first">events.tsv</button>
                  <button className="text-slate-400 hover:text-red-600" onClick={() => { const next = runs.filter((_, i) => i !== shown); onRuns(next); setShown(next.length - 1); }}>remove</button>
                </span>
              )}
            </div>
            {!run || !scored.length ? (
              <div className="rounded-lg border border-dashed border-slate-300 bg-slate-50/60 px-4 py-10 text-center text-slate-500">
                Mark the tested samples and the controls, then <b>Score</b>: every event of the signatures is counted once in each alignment (a few kilobases each), then each signature is scored.
              </div>
            ) : (
              <>
                <div className="text-[11.5px] text-slate-500 mb-3">{run.source === 'rmats' ? 'Counts from an rMATS file' : `Counted in the alignments${run.options ? ` (anchor ${run.options.anchor}${run.options.allowClipping ? ', clipping allowed' : ''}${run.options.readLength ? `, read length ${run.options.readLength}` : ', any read length'})` : ''}`} · {run.samples.filter(s => s.role === 'case').length} tested, {run.samples.filter(s => s.role === 'control').length} controls · a click on a dot or a cell shows that sample's events</div>
                <div className="flex flex-wrap gap-4 items-start">
                  {scored.map((r, i) => <ScoreColumn key={r.sig.key} r={r} color={SIG_COLORS[allSigs.findIndex(s => s.key === r.sig.key) % SIG_COLORS.length] ?? SIG_COLORS[i]} sel={sel} onPick={sample => setSel({ sample, sig: r.sig.key })} />)}
                  <table className="flex-1 min-w-[320px] text-[12px] self-start" data-sig-scores>
                    <thead><tr className="text-left text-[10.5px] uppercase tracking-wide text-slate-500 border-b">
                      <th className="py-1">Sample</th>
                      {scored.map(r => <th key={r.sig.key} className="text-center px-1" title={`${r.sig.name}: P(case), events used`}>{r.sig.name.replace(/^RNU4-2 /, '')}</th>)}
                    </tr></thead>
                    <tbody>
                      {run.samples.map(s => (
                        <tr key={s.name} className="border-b border-slate-100">
                          <td className="py-1 pr-2">
                            <span className={`mr-1.5 text-[10px] rounded px-1 ${s.role === 'case' ? 'bg-rose-50 text-rose-800' : 'bg-slate-100 text-slate-600'}`}>{s.role === 'case' ? 'tested' : 'control'}</span>
                            <span className="font-medium">{s.name}</span>
                          </td>
                          {scored.map(r => {
                            const x = r.samples.find(y => y.sample === s.name)!, p = x.probability, on = sel?.sample === s.name && (sel?.sig || scored[0].sig.key) === r.sig.key;
                            return (
                              <td key={r.sig.key} className="text-center px-1 py-1" data-sig-cell={`${r.sig.key}:${s.name}`}>
                                <button onClick={() => setSel({ sample: s.name, sig: r.sig.key })} title={`${r.sig.name} · ${s.name}\nP(case) ${p ?? '—'} · linear predictor ${fmt(x.linpred)} · uniform sum ${fmt(x.uniformSum)} · ${x.used}/${x.expected} events (${x.status})`}
                                  className={`inline-flex flex-col items-center min-w-[78px] rounded-lg px-2 py-0.5 border ${on ? 'ring-2 ring-violet-400' : ''} ${p == null ? 'border-slate-200 text-slate-400' : p >= 0.5 ? 'border-rose-300 bg-rose-50 text-rose-800' : 'border-slate-200 bg-slate-50 text-slate-700'}`}>
                                  <b className="font-mono text-[12.5px]">{fmtP(p)}</b>
                                  <span className={`text-[9.5px] ${x.status === 'complete' ? 'text-slate-400' : 'text-amber-700'}`}>{x.used}/{x.expected}{x.status !== 'complete' ? ` ${x.status}` : ''}</span>
                                </button>
                              </td>
                            );
                          })}
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
                {scored.some(r => r.warnings.length) && <details className="mt-2 text-[11px] text-amber-800"><summary className="cursor-pointer">warnings</summary><ul className="list-disc pl-4">{[...new Set(scored.flatMap(r => r.warnings))].map(w => <li key={w}>{w}</li>)}</ul></details>}
              </>
            )}
          </section>

          {run && selSig && selSample && (() => {
            const rows = selSig.details.filter(d => d.sample === selSample.name);
            const sc = selSig.samples.find(x => x.sample === selSample.name)!;
            const max = Math.max(1e-9, ...rows.map(x => Math.abs(x.weighted ?? 0)));
            const oc = selSample.outcome;
            return (
              <section className="bg-white rounded-xl border border-slate-200 p-3.5" data-sig-details>
                <div className="flex flex-wrap items-baseline gap-2 mb-2">
                  <b className="text-[13.5px] text-slate-900">{selSample.name}</b>
                  <span className="text-slate-500">· {selSig.sig.name} · P(case) <b className="font-mono text-slate-800">{fmtP(sc.probability)}</b> · linear predictor {fmt(sc.linpred)} = intercept {selSig.sig.intercept.toFixed(2)} + {fmt(sc.weightedSum)}</span>
                  <span className="ml-auto text-[11px] text-slate-500">a click on a gene opens it in the viewer, with this sample and a control</span>
                </div>
                <table className="w-full text-[11.5px]">
                  <thead><tr className="text-left text-[10px] uppercase tracking-wide text-slate-500 border-b">
                    <th className="py-1">Gene</th><th title="in cases: ↑ more long-form use, ↓ less">Dir.</th><th className="text-right" title="LASSO weight">Weight</th><th className="text-right" title="inclusion junction counts: the long form">IJC</th><th className="text-right" title="skipping junction counts: the short form">SJC</th><th className="text-right" title="IJC / (IJC + SJC)">Long form</th><th className="text-right" title="log(2·IJC+1) − log(2·SJC+1)">Log ratio</th><th className="text-right" title="mean log ratio of the controls">Ctrl mean</th><th className="text-right" title="direction × (log ratio − control mean)">Contrib.</th><th className="text-right pr-2" title="weight × contribution: what the event adds to the linear predictor">Weight × contrib.</th><th>Status</th>
                  </tr></thead>
                  <tbody>
                    {rows.map(d => {
                      const e = d.event, c = selSample.counts[e.id], w = d.weighted;
                      return (
                        <tr key={e.id} className="border-b border-slate-50 hover:bg-violet-50/40">
                          <td className="py-0.5"><button className="font-semibold text-violet-800 hover:underline" data-sig-gene={e.gene} title={`${e.id}\nOpen in the viewer: ${selSample.name} and a control, the long and short forms drawn out`} onClick={() => openEvent(e)}>{e.gene} ↗</button></td>
                          <td>{e.direction > 0 ? '↑' : '↓'}</td>
                          <td className="text-right font-mono">{e.weight.toFixed(2)}</td>
                          <td className="text-right font-mono" title={c?.longToFlanking != null ? `${c.longToFlanking} spliced long → flanking, ${c.acrossShort} unspliced across the short donor` : undefined}>{d.ijc ?? '—'}</td>
                          <td className="text-right font-mono">{d.sjc ?? '—'}</td>
                          <td className="text-right font-mono">{d.ijc != null && d.sjc != null && d.ijc + d.sjc > 0 ? (d.ijc / (d.ijc + d.sjc)).toFixed(2) : '—'}</td>
                          <td className="text-right font-mono">{fmt(d.logRatio)}</td>
                          <td className="text-right font-mono">{fmt(d.controlMean)}</td>
                          <td className="text-right font-mono">{fmt(d.contribution)}</td>
                          <td className="text-right pr-2">
                            <span className="inline-flex items-center gap-1.5 justify-end w-full">
                              <span className="font-mono">{fmt(w)}</span>
                              <span className="w-16 h-2 bg-slate-100 rounded relative overflow-hidden">{w != null && <span className="absolute top-0 h-2" style={{ left: w >= 0 ? '50%' : `${50 - (Math.abs(w) / max) * 50}%`, width: `${(Math.abs(w) / max) * 50}%`, background: w >= 0 ? '#e11d48' : '#64748b' }} />}<span className="absolute left-1/2 top-0 w-px h-2 bg-slate-400" /></span>
                            </span>
                          </td>
                          <td className={d.status === 'used' ? 'text-slate-500' : 'text-amber-700'}>{STATUS_TEXT[d.status] ?? d.status}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
                {oc && (
                  <div className="mt-1.5 text-[11px] text-slate-500" data-sig-outcome title="Records of the events' windows left out by rMATS-turbo's rules (each window read on its own)">
                    Reads used {oc.used.toLocaleString('en-US')} · left out: {[['other strand', oc.wrongStrand], ['multi-mapped (NH > 1)', oc.notNh1], ['no NH tag', oc.noNh], ['not a proper pair', oc.notPaired], ['indel or other CIGAR', oc.badCigar], ['clipped', oc.clipped], ['other length', oc.wrongLength]].filter(([, n]) => (n as number) > 0).map(([k, n]) => `${k} ${(n as number).toLocaleString('en-US')}`).join(' · ') || 'none'}
                    {oc.noNh > 0 && oc.used === 0 && <div className="text-red-700">This file has no NH tags: rMATS-turbo counts no read without NH:i:1, so neither does this page.</div>}
                  </div>
                )}
              </section>
            );
          })()}
        </div>
      </div>
    </div>
  );
}

/**
 * A signature's scores on a vertical log-odds axis: the linear predictor (intercept + weighted sum) up the axis, P(case)
 * ticks beside it (0.001 … 0.999), the 0.5 line between the control-like half (below) and the case-like one (above);
 * controls grey on the left, tested samples rose on the right with their names.
 */
function ScoreColumn({ r, color, sel, onPick }: { r: SignatureScores & { sig: SplicingSignature }; color: string; sel: { sample: string; sig: string } | null; onPick: (sample: string) => void }) {
  const W = 230, H = 290, T = 34, B = 18, ax = 58, LIM = 9;
  const y = (lp: number) => T + 9 + (1 - (Math.max(-LIM, Math.min(LIM, lp)) + LIM) / (2 * LIM)) * (H - T - B - 18);
  const logit = (p: number) => Math.log(p / (1 - p));
  const pts = r.samples.filter(s => s.linpred != null);
  const ctrl = pts.filter(s => s.role === 'control'), cases = pts.filter(s => s.role === 'case');
  // the tested samples' labels, spread so that they do not overlap
  const labels = cases.map(s => ({ s, y: y(s.linpred as number) })).sort((a, b) => a.y - b.y);
  for (let i = 1; i < labels.length; i++) if (labels[i].y - labels[i - 1].y < 12) labels[i].y = labels[i - 1].y + 12;
  return (
    <svg width={W} height={H} className="shrink-0" data-sig-column={r.sig.key} role="img" aria-label={`${r.sig.name} scores`}>
      <text x={8} y={14} fontSize={11.5} fontWeight={700} fill="#0f172a">{r.sig.name.replace(/^RNU4-2 /, 'RNU4-2 · ')}</text>
      <rect x={8} y={19} width={30} height={3} rx={1.5} fill={color} />
      <rect x={ax} y={T} width={W - ax - 8} height={y(0) - T} fill="#fff1f2" />
      <rect x={ax} y={y(0)} width={W - ax - 8} height={H - B - y(0)} fill="#f8fafc" />
      <text x={W - 12} y={y(0) - 5} textAnchor="end" fontSize={9} fill="#be123c" opacity={0.8}>case-like ↑</text>
      <text x={W - 12} y={y(0) + 12} textAnchor="end" fontSize={9} fill="#64748b">control-like ↓</text>
      <line x1={ax} x2={ax} y1={T} y2={H - B} stroke="#cbd5e1" />
      {[0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999].map(p => (
        <g key={p}>
          <line x1={ax - 4} x2={p === 0.5 ? W - 8 : ax} y1={y(logit(p))} y2={y(logit(p))} stroke={p === 0.5 ? '#e11d48' : '#cbd5e1'} strokeDasharray={p === 0.5 ? '4 3' : undefined} opacity={p === 0.5 ? 0.7 : 1} />
          <text x={ax - 7} y={y(logit(p)) + 3} textAnchor="end" fontSize={9} fill="#64748b">{p}</text>
        </g>
      ))}
      <text x={12} y={(T + H - B) / 2} fontSize={9.5} fill="#475569" transform={`rotate(-90 12 ${(T + H - B) / 2})`} textAnchor="middle">P(case)</text>
      {ctrl.map((s, i) => (
        <circle key={s.sample} cx={ax + 16 + (i % 4) * 7} cy={y(s.linpred as number)} r={4.5} fill="#94a3b8" fillOpacity={0.8} stroke={sel?.sample === s.sample ? '#7c3aed' : '#fff'} strokeWidth={sel?.sample === s.sample ? 2 : 1} style={{ cursor: 'pointer' }} onClick={() => onPick(s.sample)}>
          <title>{`${s.sample} (control) · P(case) ${fmtP(s.probability)} · ${s.used}/${s.expected} events`}</title>
        </circle>
      ))}
      {labels.map(({ s, y: ly }) => {
        const cy = y(s.linpred as number), cx = ax + 62;
        return (
          <g key={s.sample} style={{ cursor: 'pointer' }} onClick={() => onPick(s.sample)}>
            <title>{`${s.sample} (tested) · P(case) ${fmtP(s.probability)} · linear predictor ${fmt(s.linpred)} · ${s.used}/${s.expected} events`}</title>
            <circle cx={cx} cy={cy} r={6.5} fill="#e11d48" stroke={sel?.sample === s.sample ? '#7c3aed' : '#fff'} strokeWidth={sel?.sample === s.sample ? 2.5 : 1.3} />
            <line x1={cx + 7} x2={cx + 16} y1={cy} y2={ly} stroke="#e11d48" opacity={0.5} />
            <text x={cx + 18} y={ly + 3.5} fontSize={10} fontWeight={600} fill="#9f1239">{s.sample.length > 14 ? `${s.sample.slice(0, 13)}…` : s.sample} <tspan fontWeight={400} fill="#64748b">{fmtP(s.probability)}</tspan></text>
          </g>
        );
      })}
    </svg>
  );
}
