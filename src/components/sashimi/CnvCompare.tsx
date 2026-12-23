/**
 * The Compare tab of the CNVs page: several patients on one page, as IGV stacks its samples. Its bar (above the calls)
 * chooses stacked or trio and the patients; the calls table then lists theirs (a trio: the index's, each with its
 * inheritance), and the Whole genome panel shows each patient's own whole genome (CghGenomePanel, every probe / bin, as
 * its tab shows it) one under the other in its colour: a chromosome clicked opens in all
 * of them on one shared window. Trio: each call of the index is matched against the parents' calls (same type, reciprocal
 * overlap ≥ 70 %, as the series counts): in both, from one, or in neither (de novo?, to confirm on the parents' plots); a duo (one parent):
 * from that parent, or not in it (never de novo: the other parent is not tested).
 * Arrays, WisecondorX, bedGraph / .cnr, CNV-screen and calls-only patients mix, on one genome build.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { cgh, useCgh, passes, compared, trioOf, entriesOf, CMP_ROLES, type CghEntry as Entry, type CmpRole as Role } from './cnvStore';
import { CghGenomePanel, CHROMS } from './CnvGenome';
import type { SvGeneLoaders } from './SvGenomeBrowser';
import { Info } from './CnvInfo';
import { SERIES_OVERLAP, type TrioVerdict } from './cnvSeries';
import { isScan, pageCalls } from './cnvProbeOnly';
import { SEX_MARK, type CghCnv, type CghFile } from './cnvIntervals';
import { chromLength } from '../../standalone/assembly';
import type { GenomeBuild } from '../../standalone/ensembl';

/** the most patients compared; the grouped strips' log-ratio range (narrower than the plots': a column's mean is flatter than its probes) */
const MAX = 8, STRIP_H = 44, STRIP_L = 206, CLIP = 0.6;
/** each patient's colour in the comparison (its name, its strip, its column, its plot), in the order shown */
// neutral hues, none read as a sex (no pink, no blue): teal, orange, violet, olive, ochre, slate, brown, stone (8: one 8-array slide)
const COLORS = ['#0d9488', '#ea580c', '#7c3aed', '#65a30d', '#ca8a04', '#64748b', '#92400e', '#78716c'];
/** the same, a shade darker: the names written in them (AA contrast on white) */
const INKS = ['#0f766e', '#c2410c', '#6d28d9', '#4d7c0f', '#a16207', '#475569', '#78350f', '#44403c'];
/** a compared patient's colour and ink, by its place in the comparison */
export const cmpColor = (list: Entry[], k: string) => COLORS[Math.max(0, list.findIndex(e => e.x.key === k)) % COLORS.length];
export const cmpInk = (list: Entry[], k: string) => INKS[Math.max(0, list.findIndex(e => e.x.key === k)) % INKS.length];
const ROLE_WORD: Record<Role, string> = { index: 'Index', mother: 'Mother', father: 'Father' };
export const VERDICT: Record<TrioVerdict, { word: string; cls: string }> = {
  both: { word: 'in both parents', cls: 'text-slate-600' },
  mother: { word: 'from the mother', cls: 'text-slate-700' },
  father: { word: 'from the father', cls: 'text-slate-700' },
  denovo: { word: 'de novo?', cls: 'text-amber-800 font-semibold' },
  notMother: { word: 'not in the mother (father not tested)', cls: 'text-slate-700 font-semibold' },
  notFather: { word: 'not in the father (mother not tested)', cls: 'text-slate-700 font-semibold' },
};
/** the index's calls found in no parent chosen: de novo? in a trio, not in the one parent of a duo */
const unmatched = (t: NonNullable<ReturnType<typeof trioOf>>) => { const v: TrioVerdict = t.mo && t.fa ? 'denovo' : t.mo ? 'notMother' : 'notFather';
  return { n: [...t.rows.values()].filter(r => r.v === v).length, word: v === 'denovo' ? 'de novo?' : v === 'notMother' ? 'not in the mother' : 'not in the father', trio: v === 'denovo' }; };
/** what a patient's track is made of, said beside its name */
const kindOf = (f: CghFile) => (f.wcx ? 'WisecondorX' : f.seq ? 'sequencing log ratios' : isScan(f) ? 'CNV screen' : 'array');
/** its noise: the DLRS of an array, else the bin noise */
const noiseOf = (e: Entry) => {
  if (!cgh.hasProbes(e.x.key)) return 'calls only';
  if (e.f.wcx || e.f.seq || isScan(e.f)) { const v = cgh.binStats(e.x.key)?.noise; return v != null ? `bin noise ${v.toFixed(3)}` : null; }
  const d = cgh.probes(e.x.key)?.dlrs; return d != null ? `DLRS ${d.toFixed(2)}` : null;
};
const buildOf = (e: Entry) => e.f.build ?? 'GRCh37';
const RADIO = (on: boolean) => `h-6 px-2 text-[11px] ${on ? 'bg-accent-50 text-accent-800 font-semibold' : 'bg-white text-slate-600 hover:bg-slate-50'}`;

/** the Compare tab's bar, above the calls: stacked or trio, and the patients (or the trio's roles) */
export function CompareBar() {
  const s = useCgh(), c = s.cmp, all = entriesOf(s), shown = compared(s), keys = shown.map(e => e.x.key);
  const t = useMemo(() => trioOf(s), [s.files, s.cmp]); // eslint-disable-line react-hooks/exhaustive-deps
  const build = shown[0] ? buildOf(shown[0]) : null, sameBuild = (e: Entry) => !build || buildOf(e) === build;
  const un = t ? unmatched(t) : null;
  const pick = (k: string) => cgh.setCmp({ picked: keys.includes(k) ? keys.filter(x => x !== k) : keys.length >= MAX ? keys : [...keys, k] });
  return (
    <div className="mx-5 mb-2 px-3 py-1.5 flex flex-wrap items-center gap-x-3 gap-y-1.5 rounded-lg border border-slate-200 bg-slate-50 text-[11px] text-slate-600" data-cgh-compare-choice>
      <span className="text-xs font-semibold text-slate-900">Compare</span>
      <span className="inline-flex rounded-md border border-slate-200 overflow-hidden" role="radiogroup" aria-label="Comparison">
        {([[false, 'stacked'], [true, 'trio']] as const).map(([v, w]) => <button key={w} type="button" role="radio" aria-checked={c.trio === v} onClick={() => cgh.setCmp({ trio: v })} data-cgh-compare-mode={w} className={RADIO(c.trio === v)}>{w}</button>)}
      </span>
      {c.trio ? CMP_ROLES.map(r => (
        <label className="inline-flex items-center gap-1" key={r}><span className="text-slate-500">{ROLE_WORD[r]}</span>
          <select value={c.roles[r]} onChange={e => cgh.setCmp({ roles: { ...c.roles, [r]: e.target.value } })} aria-label={ROLE_WORD[r]} data-cgh-trio-role={r}
            className="h-6 max-w-[180px] rounded border border-slate-200 bg-white text-[11px] font-medium outline-none cursor-pointer">
            <option value="">—</option>{all.map(e => <option key={e.x.key} value={e.x.key} disabled={(!sameBuild(e) && e.x.key !== c.roles[r]) || CMP_ROLES.some(o => o !== r && c.roles[o] === e.x.key)}>{e.x.name}</option>)}
          </select></label>))
        : <span className="inline-flex flex-wrap items-center gap-1" data-cgh-compare-picks>{all.map(e => {
          const on = keys.includes(e.x.key), ok = sameBuild(e) || on;
          return <button key={e.x.key} type="button" aria-pressed={on} disabled={!ok} onClick={() => pick(e.x.key)}
            title={ok ? (on ? 'Take off the comparison' : `Add to the comparison (up to ${MAX})`) : `Another genome build (${buildOf(e)}): not on the same coordinates`}
            className={`inline-flex items-center gap-1 h-6 px-1.5 rounded border text-[11px] ${on ? 'border-accent-300 bg-white text-slate-900 font-semibold' : 'border-slate-200 bg-white text-slate-600 hover:border-slate-300'} disabled:opacity-40`}>
            {on && <span className="w-2.5 h-2.5 rounded-sm" style={{ background: cmpColor(shown, e.x.key) }} aria-hidden="true" />}{e.x.name}</button>;
        })}</span>}
      {t && <span className={`px-1.5 rounded border ${un!.n && un!.trio ? 'border-amber-300 bg-amber-50 text-amber-900' : 'border-slate-200 bg-white text-slate-600'}`} data-cgh-denovo-count>{un!.n} {un!.word} of {t.rows.size} calls</span>}
      {c.trio && !t && <span className="text-slate-500">Choose the index and at least one parent.</span>}
      {!c.trio && !c.picked.length && <span className="text-slate-500">Pick the patients to compare.</span>}
      <button type="button" onClick={() => cgh.setCmp({ picked: [], roles: { index: '', mother: '', father: '' } })} disabled={!c.picked.length && !CMP_ROLES.some(r => c.roles[r])} data-cgh-compare-reset
        className="h-6 px-2 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300 disabled:opacity-40" title="Drop the patients picked and the trio's roles">reset</button>
      <Info label="Compare patients"><div>The calls below are the compared patients&apos; ({c.trio ? 'the index\'s, its inheritance in the first column' : 'the patient as the first column'}); the Whole genome panel stacks them: a chromosome clicked opens in every track on one window (drag, Ctrl / ⌘ + wheel, the buttons); a call clicked opens the call window, every compared patient in it. Arrays, WisecondorX, bedGraph / .cnr, CNV-screen and calls-only patients mix, on one genome build; compare profiles of a like noise.</div>
        <div><b>Trio</b>: each call of the index is matched against all the calls of each parent (under the minimums too): same type, same chromosome, reciprocal overlap ≥ {Math.round(SERIES_OVERLAP * 100)} %. <b>Duo</b> (one parent chosen): a call not in that parent says so, never <i>de novo?</i> (the other parent is not tested). <i>de novo?</i>: in neither parent&apos;s calls; a call the parents&apos; files miss (too few probes there, a lower quality) can be inherited all the same: look at their plots.</div></Info>
    </div>
  );
}

/** a compared patient's head line: its colour, its role in a trio, its name, its kind and its noise (the index: its de novo? count) */
export function CmpHead({ e }: { e: Entry }) {
  const s = useCgh(), shown = compared(s), t = useMemo(() => trioOf(s), [s.files, s.cmp]); // eslint-disable-line react-hooks/exhaustive-deps
  const r = s.cmp.trio ? CMP_ROLES.find(x => s.cmp.roles[x] === e.x.key) : undefined, n = noiseOf(e);
  const un = r === 'index' && t ? unmatched(t) : null;
  return <span className="inline-flex flex-wrap items-center gap-x-2 gap-y-0.5">
    <span className="w-3 h-3 rounded-sm shrink-0" style={{ background: cmpColor(shown, e.x.key) }} aria-hidden="true" />
    {r && <span className="px-1.5 rounded bg-slate-800 text-white text-[11px] font-bold uppercase tracking-wide">{ROLE_WORD[r]}</span>}
    <span className="font-bold text-[14px]" style={{ color: cmpInk(shown, e.x.key) }} data-cgh-compare-name>{e.x.name}{s.sex[e.x.key] && <span className="ml-1 text-slate-600 font-semibold" title={`${s.sex[e.x.key]} (as declared)`} data-cgh-compare-sex>{SEX_MARK[s.sex[e.x.key]]}</span>}</span>
    <span className="text-slate-500">{kindOf(e.f)}{pageCalls(e.f) ? ' · calls detected by this page' : ''}</span>
    {n && <span className="tabular-nums text-slate-500" title="The noise of the patient's log ratios: compare profiles of a like noise">{n}</span>}
    {!!un?.n && <span className={`px-1.5 rounded border ${un.trio ? 'border-amber-300 bg-amber-50 text-amber-900' : 'border-slate-200 bg-white text-slate-700'}`}>{un.n} {un.word}</span>}
  </span>;
}

/** the Whole genome panel of the Compare tab: each compared patient's own whole genome (as its tab shows it, every probe / bin), one under the other in its colour; a chromosome opened opens in all of them on one window; a call clicked opens the call window, every compared patient's plot in it */
export function CnvCompare({ open, onToggle, onShow, loadersFor }: { open: boolean; onToggle: () => void; onShow: (c: CghCnv, f: CghFile) => void; loadersFor: (b: GenomeBuild) => Pick<SvGeneLoaders, 'getCytobands'> }) {
  const s = useCgh(), shown = compared(s), [grouped, setGrouped] = useState(false);
  const [chrom, setChromRaw] = useState<string | null>(null), [win, setWin] = useState<[number, number] | null>(null);
  const build = (shown[0] ? buildOf(shown[0]) : 'GRCh37') as GenomeBuild, len = chrom ? chromLength(build, chrom) ?? 0 : 0, vert = s.view.layout === 'vertical';
  // another chromosome (a click, the arrows): the whole of it
  const setChrom: React.Dispatch<React.SetStateAction<string | null>> = u => { setChromRaw(u); setWin(null); };
  if (!open) return (
    <button onClick={onToggle} data-cgh-genome-strip className="mx-4 mt-3 block w-[calc(100%-2rem)] text-left px-5 py-1.5 bg-white border border-slate-200 rounded-xl shadow-sm text-xs font-semibold text-slate-800 hover:border-accent-300"
      title="Show the compared patients' whole genomes, one under the other">▸ Whole genome — compared: {shown.map(e => e.x.name).join(' · ') || 'none'}</button>
  );
  const roleOf = (k: string) => (s.cmp.trio ? CMP_ROLES.find(r => s.cmp.roles[r] === k) : undefined);
  /** a grouped strip's label, two short lines: the role and the name, then the kind and the noise */
  const stripHead = (e: Entry) => { const r = roleOf(e.x.key), n = noiseOf(e); return <>
    <span className="font-bold text-[13px]" style={{ color: cmpInk(shown, e.x.key) }} title={e.x.name}>{r && <span className="mr-1 px-1 rounded bg-slate-800 text-white text-[11px] font-bold uppercase align-[2px]">{ROLE_WORD[r]}</span>}{s.sex[e.x.key] && <span className="mr-1 text-slate-600" title={`${s.sex[e.x.key]} (as declared)`} data-cgh-compare-sex>{SEX_MARK[s.sex[e.x.key]]}</span>}{e.x.name}</span>
    <span className="text-slate-500 text-[11px]">{kindOf(e.f)}{n ? ` · ${n}` : ''}</span></>; };
  const sum = grouped && !chrom && shown.length > 0;
  return (
    <div className="mx-4 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2" data-cgh-compare>
      <div className="px-5 pt-2 flex flex-wrap items-center gap-x-3 gap-y-1.5 text-[11px] text-slate-600">
        <button onClick={onToggle} className="text-xs font-semibold text-slate-900 hover:text-accent-700" title="Fold the whole genome">▾ Whole genome — compared</button>
        <span className="inline-flex rounded border border-slate-200 overflow-hidden" role="group" aria-label="Layout" data-cgh-compare-layout title="Chromosomes side by side, or as columns, for every patient; kept as a setting. A chromosome's own view stays horizontal.">
          {(['horizontal', 'vertical'] as const).map(v => <button key={v} type="button" onClick={() => cgh.setView({ layout: v })} aria-pressed={s.view.layout === v} className={RADIO(s.view.layout === v)}>{v}</button>)}</span>
        <label className="inline-flex items-center gap-1 cursor-pointer" title="Every patient summed up in one strip (or, vertical, a column side by side in each chromosome): each pixel the mean log ratio of its probes / bins there; a chromosome clicked opens in each patient's own view" data-cgh-compare-grouped>
          <input type="checkbox" checked={grouped} onChange={e => setGrouped(e.target.checked)} className="accent-accent-600" />grouped</label>
        <span className="text-slate-500">A chromosome clicked opens in every patient on one window; a call clicked opens the call window, every patient in it.</span>
      </div>
      {!shown.length && <div className="px-5 py-3 text-[12px] text-slate-500">{s.cmp.trio ? 'Choose the index and at least one parent above the calls.' : 'Pick the patients to compare above the calls.'}</div>}
      {sum && !vert && <div className="px-5 mt-2 space-y-1" data-cgh-compare-strips>{shown.map(e => <GenomeStrip key={e.x.key} e={e} color={cmpColor(shown, e.x.key)} build={build} label={stripHead(e)} chrom={chrom} onChrom={setChrom} />)}</div>}
      {sum && vert && <div className="px-5 mt-2" data-cgh-compare-columns>
        <div className="flex flex-wrap items-center gap-x-4 gap-y-1 mb-1">{shown.map(e => <CmpHead key={e.x.key} e={e} />)}</div>
        <GenomeColumns list={shown.map(e => ({ e, color: cmpColor(shown, e.x.key) }))} build={build} chrom={chrom} onChrom={setChrom} />
      </div>}
      {!sum && shown.map(e => <CghGenomePanel key={e.x.key} only={e.x.key} open onToggle={onToggle} onOpen={onShow} loadersFor={loadersFor}
        cmp={{ color: cmpColor(shown, e.x.key), head: <CmpHead e={e} />, chrom, onChrom: setChrom, win: chrom ? win ?? [0, len] : undefined, onWin: setWin }} />)}
    </div>
  );
}

/** a chromosome's measures summed into n cells along its length (a strip's columns, a column's rows): the mean is sum / cnt */
function columnMeans(p: { start: ArrayLike<number>; lr: ArrayLike<number> }, n: number, len: number) {
  const sum = new Float64Array(n), cnt = new Uint32Array(n), k = n / len;
  for (let i = 0; i < p.lr.length; i++) { const v = p.lr[i]; if (!Number.isFinite(v)) continue; const c = Math.min(n - 1, Math.floor(p.start[i] * k)); sum[c] += v; cnt[c]++; }
  return { sum, cnt };
}

/** one patient's whole genome on one line: each pixel column the mean log ratio of its probes / bins, its calls as bars under it */
function GenomeStrip({ e, color, build, label, chrom, onChrom }: { e: Entry; color: string; build: GenomeBuild; label: React.ReactNode; chrom: string | null; onChrom: (ch: string) => void }) {
  const s = useCgh(), box = useRef<HTMLDivElement>(null), cv = useRef<HTMLCanvasElement>(null), [w, setW] = useState(0);
  useEffect(() => { const el = box.current; if (!el) return; const ro = new ResizeObserver(() => setW(el.clientWidth)); ro.observe(el); setW(el.clientWidth); return () => ro.disconnect(); }, []);
  const segs = useMemo(() => {
    const lens = CHROMS.map(ch => chromLength(build, ch) ?? 1), tot = lens.reduce((a, b) => a + b, 0), pw = Math.max(1, w - STRIP_L - 4), k = (pw - 2 * (CHROMS.length - 1)) / tot;
    let x = STRIP_L; return CHROMS.map((ch, i) => { const sg = { ch, x0: x, x1: x + lens[i] * k, len: lens[i] }; x = sg.x1 + 2; return sg; });
  }, [w, build]);
  const gen = cgh.probeGen(e.x.key);
  useEffect(() => {
    const el = cv.current, pr = cgh.hasProbes(e.x.key) ? cgh.probes(e.x.key) : null; if (!el || !w) return;
    const dpr = window.devicePixelRatio || 1; el.width = Math.round(w * dpr); el.height = Math.round(STRIP_H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, STRIP_H);
    const PT = 3, PH = 30, y = (v: number) => PT + ((CLIP - Math.max(-CLIP, Math.min(CLIP, v))) / (2 * CLIP)) * PH;
    for (const sg of segs) {
      g.fillStyle = sg.ch === chrom ? '#e0f2f1' : '#f8fafc'; g.fillRect(sg.x0, PT, Math.max(1, sg.x1 - sg.x0), PH);
      g.strokeStyle = '#cbd5e1'; g.beginPath(); g.moveTo(sg.x0, y(0) + 0.5); g.lineTo(sg.x1, y(0) + 0.5); g.stroke();
      const p = pr?.byChrom.get(sg.ch); if (!p) continue;
      // the mean of each pixel column's measures, coloured as the dots (green above +0.2, red below -0.2; blue above for bins)
      const n = Math.max(1, Math.ceil(sg.x1 - sg.x0)), { sum, cnt } = columnMeans(p, n, sg.len);
      for (let c = 0; c < n; c++) if (cnt[c]) { const v = sum[c] / cnt[c]; g.fillStyle = v > 0.2 ? (e.f.wcx || e.f.seq ? '#2563eb' : '#16a34a') : v < -0.2 ? '#dc2626' : '#334155'; g.fillRect(sg.x0 + c, y(v) - 1, 1.2, 2); }
    }
    // the calls, under the profile
    for (const c of e.x.cnvs) {
      if (!passes(s, c)) continue; const sg = segs.find(x => x.ch === c.chrom); if (!sg) continue;
      const k = (sg.x1 - sg.x0) / sg.len; g.fillStyle = c.kind === 'loss' ? '#dc2626' : '#2563eb';
      g.fillRect(sg.x0 + c.start * k, PT + PH + 3, Math.max(2, (c.end - c.start) * k), 5);
    }
  }, [w, segs, gen, chrom, s.filter, s.files, s.classes, s.lab, s.sex]); // eslint-disable-line react-hooks/exhaustive-deps
  const at = (x: number) => segs.find(sg => x >= sg.x0 - 1 && x <= sg.x1 + 1);
  return (
    <div ref={box} className="relative border-2 rounded-lg" style={{ borderColor: `${color}80` }} data-cgh-compare-strip={e.x.key}>
      <div className="absolute left-1.5 top-0 w-[196px] h-full flex flex-col justify-center gap-0.5 text-[11px] text-slate-600 leading-tight overflow-hidden [&>*]:truncate">{label}</div>
      <canvas ref={cv} role="img" aria-label={`${e.x.name}: whole genome log ratios, ${e.x.cnvs.filter(c => passes(s, c)).length} calls listed`} style={{ width: '100%', height: STRIP_H, display: 'block', cursor: 'pointer' }} onClick={ev => { const r = ev.currentTarget.getBoundingClientRect(), sg = at(ev.clientX - r.left); if (sg) onChrom(sg.ch); }}
        onMouseMove={ev => { const r = ev.currentTarget.getBoundingClientRect(), sg = at(ev.clientX - r.left); ev.currentTarget.title = sg ? `${sg.ch}: click to open it below` : ''; }} />
    </div>
  );
}

/**
 * The patients' genomes side by side, the chromosomes as columns (p-ter at the top), each patient a column in each, in
 * its colour: a pixel row the mean log ratio of its probes / bins there (left of the column's middle a loss, right a
 * gain), its calls as a bar at the column's right edge. A click on a chromosome opens it below.
 */
function GenomeColumns({ list, build, chrom, onChrom }: { list: { e: Entry; color: string }[]; build: GenomeBuild; chrom: string | null; onChrom: (ch: string) => void }) {
  const s = useCgh(), box = useRef<HTMLDivElement>(null), cv = useRef<HTMLCanvasElement>(null), [w, setW] = useState(0);
  useEffect(() => { const el = box.current; if (!el) return; const ro = new ResizeObserver(() => setW(el.clientWidth)); ro.observe(el); setW(el.clientWidth); return () => ro.disconnect(); }, []);
  const H = 340, TOP = 16, BOT = 4, L = 2, lens = CHROMS.map(ch => chromLength(build, ch) ?? 1), k = (H - TOP - BOT) / Math.max(...lens);
  const colW = (w - L) / CHROMS.length, P = Math.max(1, list.length), sub = Math.max(3, (colW - 4) / P);
  const gens = list.map(x => cgh.probeGen(x.e.x.key)).join();
  useEffect(() => {
    const el = cv.current; if (!el || !w) return;
    const dpr = window.devicePixelRatio || 1; el.width = Math.round(w * dpr); el.height = Math.round(H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, H);
    g.font = '600 10px Inter, ui-sans-serif, system-ui, sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
    CHROMS.forEach((ch, i) => {
      const x0 = L + i * colW, h = lens[i] * k;
      g.fillStyle = ch === chrom ? '#0f766e' : '#475569'; g.fillText(ch.replace(/^chr/, ''), x0 + (colW - 4) / 2, 7);
      if (ch === chrom) { g.strokeStyle = '#0f766e'; g.lineWidth = 1.5; g.strokeRect(x0 - 1, TOP - 2, colW - 2, h + 4); }
      list.forEach(({ e, color }, j) => {
        const sx = x0 + j * sub, cw = sub - 1, cx = sx + cw / 2, half = cw / 2 - 1;
        g.fillStyle = `${color}0d`; g.fillRect(sx, TOP, cw, h);
        g.strokeStyle = `${color}40`; g.lineWidth = 1; g.beginPath(); g.moveTo(cx + 0.5, TOP); g.lineTo(cx + 0.5, TOP + h); g.stroke();
        const p = cgh.hasProbes(e.x.key) ? cgh.probes(e.x.key)?.byChrom.get(ch) : undefined;
        if (p) {
          const n = Math.max(1, Math.ceil(h)), { sum, cnt } = columnMeans(p, n, lens[i]);
          for (let c = 0; c < n; c++) if (cnt[c]) { const v = sum[c] / cnt[c]; g.fillStyle = v > 0.2 ? (e.f.wcx || e.f.seq ? '#2563eb' : '#16a34a') : v < -0.2 ? '#dc2626' : '#334155'; g.fillRect(cx + (Math.max(-CLIP, Math.min(CLIP, v)) / CLIP) * half - 0.6, TOP + c, 1.4, 1.2); }
        }
        for (const c of e.x.cnvs) if (c.chrom === ch && passes(s, c)) { g.fillStyle = c.kind === 'loss' ? '#dc2626' : '#2563eb'; g.fillRect(sx + cw - 2, TOP + c.start * k, 2, Math.max(1.5, (c.end - c.start) * k)); }
      });
    });
  }, [w, build, chrom, gens, list.map(x => x.e.x.key + x.color).join(), s.filter, s.files, s.classes, s.lab, s.sex]); // eslint-disable-line react-hooks/exhaustive-deps
  return (
    <div ref={box} className="relative">
      <canvas ref={cv} role="img" aria-label={`Whole genome, the chromosomes as columns: ${list.map(x => x.e.x.name).join(', ')} side by side`} style={{ width: '100%', height: H, display: 'block', cursor: 'pointer' }} data-cgh-compare-vert
        onClick={ev => { const r = ev.currentTarget.getBoundingClientRect(), i = Math.floor((ev.clientX - r.left - L) / colW); if (i >= 0 && i < CHROMS.length) onChrom(CHROMS[i]); }}
        onMouseMove={ev => { const r = ev.currentTarget.getBoundingClientRect(), i = Math.floor((ev.clientX - r.left - L) / colW); ev.currentTarget.title = i >= 0 && i < CHROMS.length ? `${CHROMS[i]}: click to open it below` : ''; }} />
    </div>
  );
}
