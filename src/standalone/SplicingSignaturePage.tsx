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
import { useInertBelow, isTextField, ClearButton } from '../components/sashimi/controls';
import { useEffect, useMemo, useRef, useState } from 'react';
import type { SashimiDataSource } from '../components/sashimi/datasource';
import type { LibraryStrand } from '../components/sashimi/types';
import {
  SIGNATURES, RENU_RMATS_OPTIONS, countSampleEvents, emptyOutcome, eventWindow, libraryOfReads, linkedControls, parseSignatureToml, readRmatsJc, scoreSignature, signatureRoles,
  type A5ssEvent, type AlignmentRecord, type CountOutcome, type EventCounts, type RmatsLibType, type RmatsOptions, type SampleRole, type SignatureSampleInput, type SignatureScores, type SplicingSignature,
} from './spliceSignature';
import { linkedConditions, type SampleLink } from '../components/sashimi/sampleLinks';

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

/** counts several samples' events at once (signatureWorkers.ts SignaturePool, kept while the page is open); the progress in events counted */
export interface SignatureCounter {
  count(tasks: { sampleId: number; opts: RmatsOptions; events?: A5ssEvent[] }[], events: A5ssEvent[],
    opt: { signal?: AbortSignal; onProgress?: (eventsDone: number, label: string) => void }): Promise<Map<number, { counts: Record<string, EventCounts>; outcome: CountOutcome; outcomes: Record<string, CountOutcome> }>>;
  /** the samples' files opened ahead of the counting */
  warm(sampleIds: number[], chrom: string): void;
  dispose(): void;
}

export default function SplicingSignaturePage({ ds, makeCounter, samples, links = [], build, runs, onRuns, onOpenEvent, back, onClose, onClear, onAddFiles }: {
  ds: SashimiDataSource; samples: SignatureSample[]; build: string;
  /** the page's linked conditions: a condition of a tested sample (the same patient) is never a control */
  links?: SampleLink[];
  /** the samples counted in parallel (a pool of workers, made when the page opens, closed with it); without it, one after the other on the page */
  makeCounter?: () => SignatureCounter;
  runs: SplicingRun[]; onRuns: (runs: SplicingRun[]) => void;
  /** an event of a sample opened in the viewer, with a control of the same scoring */
  onOpenEvent: (sample: { id?: number; name: string }, control: { id?: number; name: string } | null, e: A5ssEvent, note: string) => void;
  /** what the back control returns to */
  back: string;
  onClose: () => void;
  /** the Clear: the scorings forgotten, the page back to its start */
  onClear: () => void;
  /** the page's file picker (the bar's Add files is under this page) */
  onAddFiles?: () => void;
}) {
  const pageRef = useInertBelow<HTMLDivElement>();
  // Esc: back to the viewer, as from the SV and CNVs pages (a field typed in is only left)
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key !== 'Escape' || e.defaultPrevented) return;
      const t = e.target as HTMLElement | null;
      if (isTextField(t)) { t.blur(); return; }
      abort.current?.abort(); onClose();
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [onClose]);
  const human38 = build === 'GRCh38';
  const [fileSigs, setFileSigs] = useState<SplicingSignature[]>([]);
  const allSigs = [...SIGNATURES, ...fileSigs];
  const [picked, setPicked] = useState<string[]>(() => SIGNATURES.map(s => s.key));
  const sigs = allSigs.filter(s => picked.includes(s.key));
  const [roles, setRoles] = useState<Record<number, SampleRole | 'skip'>>(() => signatureRoles(samples, links, 'first'));
  /** the library orientation (rMATS --libType), one for every sample: set from one sample's reads, or by hand */
  const [lib, setLib] = useState<RmatsLibType>(() => samples.map(s => libOf(s.strand)).find(Boolean) ?? 'fr-firststrand');
  const libs = useMemo(() => Object.fromEntries(samples.map(s => [s.id, lib])) as Record<number, RmatsLibType>, [samples, lib]);
  const [libFrom, setLibFrom] = useState<{ sample: string; fraction: number; reads: number; call: RmatsLibType | null } | 'reading' | null>(null);
  /** the orientation read in one sample: its spliced reads over the signatures' events (genes of known strand) */
  const detectLibrary = async (sampleId?: number) => {
    const s = samples.find(x => x.id === sampleId) ?? samples.find(x => x.rna && roles[x.id] !== 'skip') ?? samples[0];
    if (!s || !ds.getAlignmentRecords) return;
    setLibFrom('reading');
    try {
      const evs = [...new Map(SIGNATURES.flatMap(g => g.events).map(e => [e.id, e])).values()];
      const windows = [];
      for (const e of evs) {
        const w = eventWindow(e);
        // straight from the BAM's bytes when it is one (the spliced reads kept only), else its records
        const spliced: AlignmentRecord[] = [];
        const direct = ds.visitBamRecords && await ds.visitBamRecords(s.id, e.chrom, w.start, w.end, (start, flags, nh, ops, n) => {
          for (let k = 0; k < n; k++) if ((ops[k] & 15) === 3) { spliced.push({ start, flags, nh, ops: ops.slice(0, n) }); break; }
        });
        const records = direct ? spliced : await ds.getAlignmentRecords(s.id, e.chrom, w.start, w.end);
        if (records) windows.push({ strand: e.strand, records });
      }
      const r = libraryOfReads(windows);
      setLibFrom({ sample: s.name, ...r });
      if (r.call) setLib(r.call);
    } catch { setLibFrom(null); }
  };
  useEffect(() => { if (samples.length && human38) void detectLibrary(); }, []); // eslint-disable-line react-hooks/exhaustive-deps
  /** every sample's role at once: all tested, all controls, the first tested (with its linked conditions) and the others controls */
  const setAllRoles = (how: SampleRole | 'first') => setRoles(signatureRoles(samples, links, how));
  /** controls that are conditions of a tested sample (the same patient): not scored until changed */
  const conflicts = linkedControls(roles, links);
  const nameOf = (id: number) => samples.find(s => s.id === id)?.name ?? String(id);
  const labelOf = (id: number) => links.find(l => l.sampleIds.includes(id))?.labels?.[String(id)] ?? nameOf(id);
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
  // the pool of workers, for the page's life: the chosen samples' files opened in it as soon as they are chosen
  const counter = useRef<SignatureCounter | null>(null);
  useEffect(() => { counter.current = makeCounter?.() ?? null; return () => { counter.current?.dispose(); counter.current = null; }; }, []); // eslint-disable-line react-hooks/exhaustive-deps
  const chosenKey = chosen.map(s => s.id).join(',');
  useEffect(() => { if (chosen.length && human38) counter.current?.warm(chosen.map(s => s.id), SIGNATURES[0].events[0].chrom); }, [chosenKey]); // eslint-disable-line react-hooks/exhaustive-deps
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
    if (conflicts.length) { setError('a condition of a tested sample cannot be a control'); return; }
    setError(null);
    const ctl = new AbortController(); abort.current = ctl;
    const out: SplicingRun['samples'] = [];
    const started = performance.now();
    try {
      const optsOf = (id: number): RmatsOptions => ({ libType: libs[id], anchor: RENU_RMATS_OPTIONS.anchor, allowClipping, readLength });
      // what each sample's file has been counted for already (same events, same options) is not counted again: a change
      // of roles or of signatures, a sample added, cost only what is new
      const keyOf = (id: number, e: A5ssEvent) => { const o = optsOf(id); return `${o.libType}|${o.anchor}|${o.allowClipping}|${o.readLength}|${e.id}`; };
      const cacheOf = (id: number) => {
        const file = (ds as { sampleFiles?: (id: number) => { file?: unknown } | undefined }).sampleFiles?.(id)?.file ?? id;
        // the counts of files no longer loaded let go
        for (const k of COUNTED.keys()) if (!samples.some(s => ((ds as { sampleFiles?: (id: number) => { file?: unknown } | undefined }).sampleFiles?.(s.id)?.file ?? s.id) === k)) COUNTED.delete(k);
        let m = COUNTED.get(file);
        if (!m) COUNTED.set(file, m = new Map());
        return m;
      };
      const tasks = chosen.map(s => ({ sampleId: s.id, opts: optsOf(s.id), events: events.filter(e => !cacheOf(s.id).has(keyOf(s.id, e))) })).filter(t => t.events.length);
      const total = tasks.reduce((n, t) => n + t.events.length, 0);
      setBusy({ done: 0, total, what: total ? 'starting' : 'known counts' });
      let got: Map<number, { counts: Record<string, EventCounts>; outcome: CountOutcome; outcomes: Record<string, CountOutcome> }> = new Map();
      if (!tasks.length) { /* everything counted before */ }
      else if (counter.current) got = await counter.current.count(tasks, events, { signal: ctl.signal, onProgress: (done, what) => setBusy({ done, total, what }) });
      else {
        let before = 0;
        for (const t of tasks) {
          const name = samples.find(x => x.id === t.sampleId)?.name ?? '';
          got.set(t.sampleId, await countSampleEvents((chrom, a, b) => ds.getAlignmentRecords!(t.sampleId, chrom, a, b, { signal: ctl.signal }), t.events, t.opts,
            (n, gene) => setBusy({ done: before + n, total, what: `${name} · ${gene}` }),
            ds.visitBamRecords ? (chrom, a, b, each) => ds.visitBamRecords!(t.sampleId, chrom, a, b, each, { signal: ctl.signal }) : undefined));
          before += t.events.length;
        }
      }
      for (const [id, r] of got) for (const e of events) if (r.counts[e.id]) cacheOf(id).set(keyOf(id, e), { c: r.counts[e.id], o: r.outcomes[e.id] });
      for (const s of chosen) {
        const counts: Record<string, EventCounts> = {}, outcome = emptyOutcome();
        for (const e of events) {
          const k = cacheOf(s.id).get(keyOf(s.id, e))!;
          counts[e.id] = k.c;
          for (const f of Object.keys(outcome) as (keyof CountOutcome)[]) outcome[f] += k.o[f];
        }
        out.push({ id: s.id, name: s.name, role: roles[s.id] as SampleRole, libType: libs[s.id], counts, outcome });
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
  const colorOf = (name: string) => { const k = run ? run.samples.filter(x => x.role === 'case').findIndex(x => x.name === name) : -1; return k < 0 ? '#94a3b8' : TESTED_COLORS[k % TESTED_COLORS.length]; };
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
    <div ref={pageRef} className="fixed inset-0 z-40 bg-page overflow-y-auto text-[12.5px] text-slate-800 accent-accent-600" data-splice-signature>
      <header className="sticky top-0 z-10 flex items-center gap-3 px-5 py-2.5 bg-bar text-bar-text border-b border-bar-line">
        <button onClick={() => { abort.current?.abort(); onClose(); }} className="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300" data-sig-back title="Back to the Sashimi viewer (Esc; the scorings stay: the Signature tab and the Apps menu reopen them)">← {back}</button>
        <span className="w-8 h-8 rounded-lg grid place-items-center" style={{ background: 'linear-gradient(135deg,#7c3aed,#db2777)' }} aria-hidden="true"><ClassifierIcon size={20} /></span>
        <div className="min-w-0">
          <div className="flex items-center gap-2"><b className="text-[15px]">Splicing signature</b><span className="text-[11px] font-bold rounded px-1.5 py-px bg-violet-500/20 text-violet-200">beta</span></div>
          <div className="text-[11px] text-bar-muted truncate">Validated splicing signatures scored in RNA-seq: events counted as rMATS-turbo counts them, centred on controls of the same run, scored by their LASSO models. Research use.</div>
        </div>
        <span className="ml-auto text-[11px] text-bar-muted whitespace-nowrap">Esc: back to the viewer</span>
        <span><ClearButton onClear={() => { abort.current?.abort(); onClear(); }}
          lose={runs.length ? `The ${runs.length} scoring${runs.length === 1 ? '' : 's'} (counts and scores) will be lost unless downloaded.` : undefined} /></span>
      </header>

      <div className="grid grid-cols-[minmax(0,370px)_minmax(0,1fr)] gap-4 p-4 max-w-[1500px] mx-auto">
        {/* setup */}
        <div className="space-y-4">
          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-slate-500 mb-2">1 · Signatures</h3>
            <div className="space-y-1.5">
              {allSigs.map((s, i) => (
                <label key={s.key} className={`flex gap-2 rounded-lg border px-2.5 py-1.5 cursor-pointer ${picked.includes(s.key) ? 'border-accent-400 bg-accent-50/60' : 'border-slate-200 hover:bg-slate-50'}`} data-sig-pick={s.key}>
                  <input type="checkbox" checked={picked.includes(s.key)} onChange={e => setPicked(p => (e.target.checked ? [...p, s.key] : p.filter(k => k !== s.key)))} className="mt-0.5" />
                  <span className="w-2 h-2 rounded-full mt-1.5 shrink-0" style={{ background: SIG_COLORS[i % SIG_COLORS.length] }} />
                  <span><b className="text-slate-900">{s.name}</b><br /><span className="text-[11px] text-slate-500">{s.summary}</span></span>
                </label>
              ))}
              <div className="flex items-center gap-3 text-[11.5px]">
                <button className="text-accent-700 hover:underline" onClick={() => setPicked(allSigs.map(s => s.key))}>all</button>
                <button className="text-accent-700 hover:underline" onClick={() => sigFile.current?.click()} title="A signature file of renu-score's form (schema_version 1: name, reference_genome, intercept, [[events]] with id, strand, direction, weight)">+ load a signature file (.toml)</button>
              </div>
              <input ref={sigFile} type="file" accept=".toml,text/plain" hidden onChange={e => { const f = e.target.files?.[0]; if (f) void loadSignature(f); e.target.value = ''; }} />
            </div>
            <details className="mt-2 text-[11px] text-slate-600">
              <summary className="cursor-pointer text-slate-500">Their events, source and limits</summary>
              {sigs.map(sig => (
                <div key={sig.key} className="mt-1.5 space-y-1">
                  <b className="text-slate-800">{sig.name}</b> · intercept {sig.intercept}
                  <div>{sig.source.citation}{sig.source.doi && <> · <a className="underline text-accent-700" href={`https://doi.org/${sig.source.doi}`} target="_blank" rel="noreferrer">doi:{sig.source.doi}</a></>}{sig.source.url && <> · <a className="underline text-accent-700" href={sig.source.url} target="_blank" rel="noreferrer">{sig.source.file}</a></>}</div>
                  <table className="w-full font-mono text-[11px]"><tbody>
                    {sig.events.map(e => <tr key={e.id}><td className="pr-1 font-sans font-semibold">{e.gene}</td><td>{e.strand}</td><td title="In cases: ↑ more long-form use, ↓ less">{e.direction > 0 ? '↑' : '↓'}</td><td className="text-right">weight {e.weight.toFixed(3)}</td></tr>)}
                  </tbody></table>
                </div>
              ))}
              {sigs[0] && <><div className="mt-1.5"><b>Defined with</b> {sigs[0].rmats}.</div><ul className="list-disc pl-4 mt-1">{sigs[0].caveats.map(c => <li key={c}>{c}</li>)}</ul></>}
            </details>
            {!human38 && <div className="mt-2 rounded bg-amber-50 text-amber-800 px-2 py-1">The signatures are on GRCh38: switch the page's build to GRCh38.</div>}
          </section>

          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-slate-500 mb-2">2 · Samples and counts</h3>
            {!samples.length && <div className="text-slate-500">Add RNA-seq BAM or CRAM files to the page (with their index).{onAddFiles && <> <button type="button" className="text-accent-700 hover:underline" onClick={onAddFiles} data-sig-add>Add files…</button></>}</div>}
            {samples.length > 0 && (
              <div className="mb-2 rounded-lg bg-slate-50 border border-slate-200 px-2 py-1.5 text-[11.5px]" data-sig-library>
                <div className="flex items-center gap-1.5">
                  <span className="text-slate-600 whitespace-nowrap">Library (all samples)</span>
                  <select value={lib} onChange={e => setLib(e.target.value as RmatsLibType)} aria-label="Library orientation of all samples"
                    title="rMATS --libType, the same for every sample (they come from one pipeline): detected from one sample's reads, or set here"
                    className="rounded border border-slate-300 bg-white px-1 py-0.5 text-[11px]">
                    <option value="fr-firststrand">fr-firststrand (dUTP, reverse)</option><option value="fr-secondstrand">fr-secondstrand (forward)</option><option value="fr-unstranded">unstranded</option>
                  </select>
                  <button className="ml-auto text-[11px] text-accent-700 hover:underline disabled:text-slate-400" disabled={libFrom === 'reading'} onClick={() => void detectLibrary()} title="Read it again from the first RNA sample's spliced reads">detect</button>
                </div>
                <div className="text-[11px] text-slate-500 mt-0.5" data-sig-library-note>
                  {libFrom === 'reading' ? 'reading the spliced reads of one sample over the signatures\' genes…'
                    : libFrom ? (libFrom.call
                      ? `from ${libFrom.sample}: ${(libFrom.fraction * 100).toFixed(1)} % of ${libFrom.reads.toLocaleString('en-US')} spliced reads on the gene's strand under the dUTP rule → ${libFrom.call}`
                      : `from ${libFrom.sample}: too few spliced reads over the signatures' genes (${libFrom.reads}) to tell; set it by hand`)
                    : 'not detected: set it by hand, or detect it'}
                </div>
              </div>
            )}
            {samples.length > 1 && (
              <div className="flex flex-wrap items-center gap-1.5 mb-1.5 text-[11px]" data-sig-batch>
                <span className="text-slate-500">All samples:</span>
                <button className="rounded border border-rose-200 bg-rose-50 px-1.5 py-0.5 text-rose-800 hover:bg-rose-100" onClick={() => setAllRoles('case')}>tested</button>
                <button className="rounded border border-slate-300 bg-slate-50 px-1.5 py-0.5 text-slate-700 hover:bg-slate-100" onClick={() => setAllRoles('control')}>controls</button>
                <button className="rounded border border-slate-200 px-1.5 py-0.5 text-slate-600 hover:bg-slate-50" onClick={() => setAllRoles('first')} title="The first RNA sample tested with its linked conditions, the other RNA samples controls">first tested, rest controls</button>
              </div>
            )}
            <div className="space-y-1">
              {samples.map(s => (
                <div key={s.id} className="flex items-center gap-1.5" data-sig-sample={s.name}>
                  <span className={`text-[11px] font-bold rounded px-1 ${s.rna ? 'bg-accent-100 text-accent-800' : 'bg-slate-100 text-slate-500'}`}>{s.rna ? 'RNA' : 'DNA?'}</span>
                  <span className="flex-1 min-w-0 truncate" title={s.name}>{s.name}</span>
                  {linkedConditions(links, s.id).length > 0 && (
                    <span className="shrink-0 max-w-[40%] truncate text-[11px] text-slate-500" data-sig-linked={linkedConditions(links, s.id).map(nameOf).join(',')}
                      title={`Linked conditions of one analysis: ${[s.id, ...linkedConditions(links, s.id)].map(labelOf).join(', ')}. A condition of a tested sample cannot be a control.`}>⛓{labelOf(s.id) !== s.name ? ` ${labelOf(s.id)}` : ''}</span>
                  )}
                  <span className="inline-flex rounded-md border border-slate-200 overflow-hidden text-[11px]" role="radiogroup" aria-label={`Role of ${s.name}`}>
                    {([['case', 'tested', 'bg-rose-700 text-white'], ['control', 'control', 'bg-slate-600 text-white'], ['skip', '—', 'bg-slate-200 text-slate-600']] as const).map(([v, label, on]) => (
                      <button key={v} role="radio" aria-checked={roles[s.id] === v} data-sig-role={v} onClick={() => setRoles(r => ({ ...r, [s.id]: v }))}
                        title={v === 'skip' ? 'left out' : v === 'case' ? 'tested' : 'control'}
                        className={`px-1.5 py-0.5 ${roles[s.id] === v ? on : 'bg-white text-slate-500 hover:bg-slate-50'}`}>{label}</button>
                    ))}
                  </span>
                </div>
              ))}
            </div>
            {conflicts.length > 0 && <div className="mt-1.5 rounded bg-amber-50 text-amber-800 px-2 py-1" data-sig-linked-control>
              A condition of the same patient cannot be a control: {conflicts.map(c => `${nameOf(c.control)} is linked to ${nameOf(c.tested)}, tested`).join('; ')}. Mark it tested or left out (—).</div>}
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
              <button disabled={!!busy || !chosen.length || !sigs.length || !human38 || conflicts.length > 0} onClick={() => void count()} data-sig-run
                className="rounded-lg bg-accent-600 px-3 py-1.5 font-semibold text-white hover:bg-accent-700 disabled:opacity-40">{busy ? 'Counting…' : `Score ${chosen.length} sample${chosen.length === 1 ? '' : 's'} · ${sigs.length} signature${sigs.length === 1 ? '' : 's'}`}</button>
              {busy && <button className="text-slate-500 hover:text-red-600" onClick={() => abort.current?.abort()}>stop</button>}
              {!busy && <span className="text-[11px] text-slate-500" data-sig-took>{events.length} events{took != null ? ` · last run ${took.toFixed(1)} s` : ''}</span>}
            </div>
            {busy && (
              <div className="mt-1.5">
                <div className="h-1.5 rounded bg-slate-100 overflow-hidden"><div className="h-full bg-accent-500" style={{ width: `${(busy.done / Math.max(1, busy.total)) * 100}%` }} /></div>
                <div className="text-[11px] text-slate-500 mt-0.5">{busy.done}/{busy.total} · {busy.what}</div>
              </div>
            )}
            <div className="mt-3 pt-2 border-t border-slate-100 text-[11.5px] text-slate-600">
              Or score rMATS's own counts: its unfiltered <span className="font-mono">A5SS.MATS.JC.txt</span>, controls in group
              <select value={rmatsControls} onChange={e => setRmatsControls(Number(e.target.value) as 1 | 2)} className="mx-1 border rounded px-0.5" aria-label="Control group"><option value={1}>1</option><option value={2}>2</option></select>
              <button className="text-accent-700 hover:underline" onClick={() => rmatsFile.current?.click()}>choose the file…</button>
              <input ref={rmatsFile} type="file" accept=".txt,.tsv,text/plain" hidden data-sig-rmats onChange={e => { const f = e.target.files?.[0]; if (f) void loadRmats(f); e.target.value = ''; }} />
            </div>
            {error && <div className="mt-2 rounded bg-red-50 text-red-700 px-2 py-1" role="alert">{error}</div>}
          </section>
        </div>

        {/* results */}
        <div className="min-w-0 space-y-4">
          <section className="bg-white rounded-xl border border-slate-200 p-3.5">
            <div className="flex items-center gap-2 mb-2">
              <h3 className="text-[11px] font-extrabold tracking-[.08em] uppercase text-slate-500">3 · Scores</h3>
              {runs.length > 1 && (
                <select value={Math.min(shown, runs.length - 1)} onChange={e => setShown(Number(e.target.value))} className="border rounded px-1 text-[11.5px]" aria-label="Scoring shown">
                  {runs.map((r, i) => <option key={i} value={i}>{`${runSignatures(r).map(s => s.name).join(' + ')} · ${r.samples.length} samples · ${r.source === 'rmats' ? 'rMATS file' : 'counted here'} · ${r.date.slice(0, 16).replace('T', ' ')}`}</option>)}
                </select>
              )}
              {run && (
                <span className="ml-auto flex gap-2 text-[11.5px]">
                  <button className="text-accent-700 hover:underline" onClick={() => download('signature-scores.tsv', tsv(run, 'scores'))} title="renu-score's columns, a signature column first">scores.tsv</button>
                  <button className="text-accent-700 hover:underline" onClick={() => download('signature-events.tsv', tsv(run, 'details'))} title="renu-score's --details columns, a signature column first">events.tsv</button>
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
                  <div className="shrink-0">
                    <SignaturePlot scored={scored} sel={sel} colorOf={colorOf} onPick={(sample, sig) => setSel({ sample, sig })} />
                    <div className="flex flex-wrap items-center gap-x-3 gap-y-1 mt-1 ml-[46px] text-[11px] text-slate-600" data-sig-legend>
                      {run.samples.filter(x => x.role === 'case').map(x => <span key={x.name} className="inline-flex items-center gap-1"><span className="w-2.5 h-2.5 rounded-full" style={{ background: colorOf(x.name) }} />{x.name}</span>)}
                      <span className="inline-flex items-center gap-1"><span className="w-2 h-2 rounded-full bg-slate-400" />controls ({run.samples.filter(x => x.role === 'control').length})</span>
                      <span className="inline-flex items-center gap-1 text-rose-700"><span className="w-4 border-t border-dashed border-rose-500" />0.5</span>
                    </div>
                  </div>
                  <table className="flex-1 min-w-[320px] text-[12px] self-start" data-sig-scores>
                    <thead><tr className="text-left text-[11px] uppercase tracking-wide text-slate-500 border-b">
                      <th className="py-1">Sample</th>
                      {scored.map(r => <th key={r.sig.key} className="text-center px-1" title={`${r.sig.name}: P(case), events used`}>{r.sig.name.replace(/^RNU4-2 /, '')}</th>)}
                    </tr></thead>
                    <tbody>
                      {run.samples.map(s => (
                        <tr key={s.name} className="border-b border-slate-100">
                          <td className="py-1 pr-2">
                            <span className="inline-block w-2.5 h-2.5 rounded-full mr-1.5 align-middle" style={{ background: colorOf(s.name) }} />
                            <span className={`mr-1.5 text-[11px] rounded px-1 ${s.role === 'case' ? 'bg-rose-50 text-rose-800' : 'bg-slate-100 text-slate-600'}`}>{s.role === 'case' ? 'tested' : 'control'}</span>
                            <span className="font-medium">{s.name}</span>
                          </td>
                          {scored.map(r => {
                            const x = r.samples.find(y => y.sample === s.name)!, p = x.probability, on = sel?.sample === s.name && (sel?.sig || scored[0].sig.key) === r.sig.key;
                            return (
                              <td key={r.sig.key} className="text-center px-1 py-1" data-sig-cell={`${r.sig.key}:${s.name}`}>
                                <button onClick={() => setSel({ sample: s.name, sig: r.sig.key })} title={`${r.sig.name} · ${s.name}\nP(case) ${p ?? '—'} · linear predictor ${fmt(x.linpred)} · uniform sum ${fmt(x.uniformSum)} · ${x.used}/${x.expected} events (${x.status})`}
                                  className={`inline-flex flex-col items-center min-w-[78px] rounded-lg px-2 py-0.5 border ${on ? 'ring-2 ring-accent-400' : ''} ${p == null ? 'border-slate-200 text-slate-400' : p >= 0.5 ? 'border-rose-300 bg-rose-50 text-rose-800' : 'border-slate-200 bg-slate-50 text-slate-700'}`}>
                                  <b className="font-mono text-[12.5px]">{fmtP(p)}</b>
                                  <span className={`text-[11px] ${x.status === 'complete' ? 'text-slate-400' : 'text-amber-700'}`}>{x.used}/{x.expected}{x.status !== 'complete' ? ` ${x.status}` : ''}</span>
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
                  <thead><tr className="text-left text-[11px] uppercase tracking-wide text-slate-500 border-b">
                    <th className="py-1">Gene</th><th title="In cases: ↑ more long-form use, ↓ less">Dir.</th><th className="text-right" title="LASSO weight">Weight</th><th className="text-right" title="Inclusion junction counts: the long form">IJC</th><th className="text-right" title="Skipping junction counts: the short form">SJC</th><th className="text-right" title="IJC / (IJC + SJC)">Long form</th><th className="text-right" title="log(2·IJC+1) − log(2·SJC+1)">Log ratio</th><th className="text-right" title="Mean log ratio of the controls">Ctrl mean</th><th className="text-right" title="Direction × (log ratio − control mean)">Contrib.</th><th className="text-right pr-2" title="Weight × contribution: what the event adds to the linear predictor">Weight × contrib.</th><th>Status</th>
                  </tr></thead>
                  <tbody>
                    {rows.map(d => {
                      const e = d.event, c = selSample.counts[e.id], w = d.weighted;
                      return (
                        <tr key={e.id} className="border-b border-slate-50 hover:bg-accent-50/40">
                          <td className="py-0.5"><button className="font-semibold text-accent-800 hover:underline" data-sig-gene={e.gene} title={`${e.id}\nOpen in the viewer: ${selSample.name} and a control, the long and short forms drawn out`} onClick={() => openEvent(e)}>{e.gene} ↗</button></td>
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
 * The app's mark: a classifier — two groups of samples (filled: cases, hollow: controls) on either side of a dashed
 * decision boundary. Drawn in `color` (white on the app's tile).
 */
export function ClassifierIcon({ size = 20, color = '#fff' }: { size?: number; color?: string }) {
  return (
    <svg width={size} height={size} viewBox="0 0 24 24" aria-hidden="true">
      <line x1="3" y1="21" x2="21" y2="3" stroke={color} strokeWidth="1.8" strokeDasharray="3 2.4" strokeLinecap="round" opacity="0.85" />
      {[[6, 7], [11.5, 5], [6.5, 12.5]].map(([x, y]) => <circle key={`h${x}${y}`} cx={x} cy={y} r="2.4" fill="none" stroke={color} strokeWidth="1.6" />)}
      {[[18, 12], [12.5, 18.5], [18, 18]].map(([x, y]) => <circle key={`f${x}${y}`} cx={x} cy={y} r="2.7" fill={color} />)}
    </svg>
  );
}

/**
 * The counts already made, by sample file (its File object, or its id): each event's counts and read outcome under a set
 * of options. Kept for the page's life, the Splicing signature page closed and opened again included.
 */
const COUNTED = new Map<unknown, Map<string, { c: EventCounts; o: CountOutcome }>>();

/** colours of the tested samples on the plot and in the table (the controls are grey) */
const TESTED_COLORS = ['#e11d48', '#ea580c', '#7c3aed', '#0891b2', '#16a34a', '#c026d3', '#ca8a04', '#2563eb'];

/**
 * Every signature on one plot, as methylation episignatures are shown (EpiSign's MVP score plot): the signatures along
 * the bottom, P(case) up a linear axis from 0 to 1, the 0.5 line; in each signature's column the controls as grey dots
 * spread across it, each tested sample as a larger dot of its own colour (the legend under the plot names them, no label
 * on the plot). A click on a dot shows that sample's events for that signature.
 */
function SignaturePlot({ scored, sel, onPick, colorOf }: {
  scored: (SignatureScores & { sig: SplicingSignature })[]; sel: { sample: string; sig: string } | null;
  onPick: (sample: string, sig: string) => void; colorOf: (sample: string) => string;
}) {
  const colW = 150, L = 46, R = 14, T = 14, B = 40, H = 300;
  const W = L + R + colW * scored.length;
  // a little room under 0 and over 1, so that dots at the ends are not cut by the axes
  const y = (p: number) => T + 8 + (1 - p) * (H - T - B - 16);
  // a control's place across its column: spread evenly, in a fixed pseudo-random order (the same each time)
  const jitter = (k: number, n: number) => (((k + 0.5) * 0.6180339887) % 1 - 0.5) * Math.min(0.7, 0.2 + n * 0.05);
  return (
    <svg width={W} height={H} className="shrink-0 max-w-full" data-sig-plot role="img" aria-label="P(case) of every sample for each signature">
      {[0, 0.25, 0.5, 0.75, 1].map(p => (
        <g key={p}>
          <line x1={L} x2={W - R} y1={y(p)} y2={y(p)} stroke={p === 0.5 ? '#e11d48' : '#e2e8f0'} strokeDasharray={p === 0.5 ? '5 4' : undefined} opacity={p === 0.5 ? 0.7 : 1} />
          <text x={L - 6} y={y(p) + 3} textAnchor="end" fontSize={9.5} fill="#64748b">{p.toFixed(p === 0 || p === 1 ? 0 : 2)}</text>
        </g>
      ))}
      <text x={12} y={(T + H - B) / 2} fontSize={10} fill="#475569" transform={`rotate(-90 12 ${(T + H - B) / 2})`} textAnchor="middle">P(case)</text>
      <line x1={L} x2={L} y1={T} y2={H - B} stroke="#94a3b8" />
      <line x1={L} x2={W - R} y1={H - B} y2={H - B} stroke="#94a3b8" />
      {scored.map((r, c) => {
        const cx = L + colW * c + colW / 2;
        const ctrl = r.samples.filter(x => x.role === 'control' && x.probability != null);
        const tested = r.samples.filter(x => x.role === 'case' && x.probability != null);
        return (
          <g key={r.sig.key} data-sig-column={r.sig.key}>
            {c > 0 && <line x1={L + colW * c} x2={L + colW * c} y1={T} y2={H - B} stroke="#f1f5f9" />}
            <text x={cx} y={H - B + 15} textAnchor="middle" fontSize={10.5} fontWeight={700} fill="#0f172a">{r.sig.name.replace(/^RNU4-2 /, '').replace(/ \(provisional\)/, '')}</text>
            <text x={cx} y={H - B + 28} textAnchor="middle" fontSize={9} fill="#64748b">{r.sig.name.startsWith('RNU4-2') ? 'RNU4-2' : ''}{r.sig.name.includes('provisional') ? ' · provisional' : ''} · {r.sig.events.length} events</text>
            {ctrl.map((x, k) => {
              const on = sel?.sample === x.sample && sel?.sig === r.sig.key;
              return (
                <circle key={x.sample} cx={cx + jitter(k, ctrl.length) * colW} cy={y(x.probability as number)} r={4} fill="#94a3b8" fillOpacity={0.7}
                  stroke={on ? '#0f172a' : '#fff'} strokeWidth={on ? 1.8 : 0.8} style={{ cursor: 'pointer' }} onClick={() => onPick(x.sample, r.sig.key)}>
                  <title>{`${x.sample} (control) · ${r.sig.name} · P(case) ${fmtP(x.probability)}`}</title>
                </circle>
              );
            })}
            {tested.map((x, k) => {
              const on = sel?.sample === x.sample && sel?.sig === r.sig.key;
              return (
                <circle key={x.sample} cx={cx + (tested.length > 1 ? (k - (tested.length - 1) / 2) * 9 : 0)} cy={y(x.probability as number)} r={6.5} fill={colorOf(x.sample)}
                  stroke={on ? '#0f172a' : '#fff'} strokeWidth={on ? 2.2 : 1.3} style={{ cursor: 'pointer' }} onClick={() => onPick(x.sample, r.sig.key)} data-sig-dot={x.sample}>
                  <title>{`${x.sample} (tested) · ${r.sig.name} · P(case) ${fmtP(x.probability)} · ${x.used}/${x.expected} events`}</title>
                </circle>
              );
            })}
          </g>
        );
      })}
    </svg>
  );
}
