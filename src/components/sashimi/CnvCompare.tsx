/**
 * Patients compared on one page: one track per patient, stacked on one shared window, as IGV stacks its samples. On top,
 * one genome strip per patient (each pixel column the mean log ratio of its probes / bins, the calls as bars under it);
 * a click on a chromosome opens it below, where each patient's probe plot (CghProbePanel, compact) shares the window,
 * its zoom and its moves, the ideogram drawn once under the last one. Trio: an index, a mother, a father; each call of
 * the index is matched against the parents' calls (same type, reciprocal overlap ≥ 70 %, as the series counts):
 * in both, from one, or in neither (de novo?, to confirm on the parents' plots). Arrays, WisecondorX, bedGraph / .cnr
 * and CNV-screen patients mix (all log2 ratios), on one genome build; each track says its kind and its noise.
 */
import { useEffect, useMemo, useRef, useState } from 'react';
import { cgh, useCgh, passes } from './cnvStore';
import { CghProbePanel, callWindow, clampWindow } from './CnvProbePanel';
import { BTN, CHROMS, DotsToggle } from './CnvGenome';
import { Info } from './CnvInfo';
import { bestOverlap, trioVerdict, SERIES_OVERLAP, type TrioVerdict } from './cnvSeries';
import { isScan, pageCalls } from './cnvProbeOnly';
import { fmtBp, sizeText, type CghCnv, type CghFile, type CghSample } from './cnvIntervals';
import { chromLength } from '../../standalone/assembly';
import type { GenomeBuild } from '../../standalone/ensembl';
import type { Cytoband } from './svNomenclature';

/** the strips' log-ratio range: narrower than the plots' (a column's mean is flatter than its probes) */
const MAX = 6, STRIP_H = 44, STRIP_L = 206, CLIP = 0.6;
/** each patient's colour in the comparison (its name, its strip, its column, its plot), in the order shown */
// neutral hues, none read as a sex (no pink, no blue): teal, orange, violet, olive, ochre, slate
const COLORS = ['#0d9488', '#ea580c', '#7c3aed', '#65a30d', '#ca8a04', '#64748b'];
/** the same, a shade darker: the names written in them (AA contrast on white) */
const INKS = ['#0f766e', '#c2410c', '#6d28d9', '#4d7c0f', '#a16207', '#475569'];
type Entry = { x: CghSample; f: CghFile };
type Role = 'index' | 'mother' | 'father';
const ROLE_WORD: Record<Role, string> = { index: 'Index', mother: 'Mother', father: 'Father' };
const VERDICT: Record<TrioVerdict, { word: string; cls: string }> = {
  both: { word: 'in both parents', cls: 'text-slate-600' },
  mother: { word: 'from the mother', cls: 'text-slate-700' },
  father: { word: 'from the father', cls: 'text-slate-700' },
  denovo: { word: 'de novo?', cls: 'text-amber-800 font-semibold' },
};
/** what a patient's track is made of, said beside its name */
const kindOf = (f: CghFile) => (f.wcx ? 'WisecondorX' : f.seq ? 'sequencing log ratios' : isScan(f) ? 'CNV screen' : 'array');
/** its noise: the DLRS of an array, else the bin noise */
const noiseOf = (e: Entry) => {
  if (e.f.wcx || e.f.seq || isScan(e.f)) { const v = cgh.binStats(e.x.key)?.noise; return v != null ? `bin noise ${v.toFixed(3)}` : null; }
  const d = cgh.probes(e.x.key)?.dlrs; return d != null ? `DLRS ${d.toFixed(2)}` : null;
};

export function CnvCompare({ onShow, getBands }: { onShow: (c: CghCnv, f: CghFile) => void; getBands: (b: GenomeBuild) => ((chrom: string) => Promise<Cytoband[]>) | undefined }) {
  const s = useCgh();
  // the patients with probes or bins (a table alone has nothing to draw)
  const all: Entry[] = s.files.flatMap(f => f.samples.map(x => ({ x, f }))).filter(e => cgh.hasProbes(e.x.key));
  const [open, setOpen] = useState(false), [trio, setTrio] = useState(false);
  const [picked, setPicked] = useState<string[]>([]), [roles, setRoles] = useState<Record<Role, string>>({ index: '', mother: '', father: '' });
  const [chrom, setChrom] = useState<string | null>(null), [win, setWin] = useState<[number, number]>([0, 1]), [vert, setVert] = useState(false);
  // patients closed meanwhile leave the comparison
  useEffect(() => { const on = new Set(all.map(e => e.x.key)); setPicked(p => p.filter(k => on.has(k))); setRoles(r => ({ index: on.has(r.index) ? r.index : '', mother: on.has(r.mother) ? r.mother : '', father: on.has(r.father) ? r.father : '' })); }, [all.map(e => e.x.key).join('\n')]); // eslint-disable-line react-hooks/exhaustive-deps
  const keys = trio ? (['index', 'mother', 'father'] as Role[]).map(r => roles[r]).filter(Boolean) : picked.length ? picked : all.filter(e => (e.f.build ?? 'GRCh37') === (all[0]?.f.build ?? 'GRCh37')).slice(0, 3).map(e => e.x.key);
  const shown = keys.map(k => all.find(e => e.x.key === k)).filter((e): e is Entry => !!e);
  // one genome build: the first patient's; the others on it only
  const build = (shown[0]?.f.build ?? all[0]?.f.build ?? 'GRCh37') as GenomeBuild;
  const colorOf = (k: string) => COLORS[Math.max(0, shown.findIndex(e => e.x.key === k)) % COLORS.length];
  const inkOf = (k: string) => INKS[Math.max(0, shown.findIndex(e => e.x.key === k)) % INKS.length];
  const sameBuild = (e: Entry) => !shown.length || (e.f.build ?? 'GRCh37') === build;
  const len = chrom ? chromLength(build, chrom) ?? 0 : 0;
  const go = (ch: string, w?: [number, number]) => { const l = chromLength(build, ch) ?? 0; setChrom(ch); setWin(w ? clampWindow(w[0], w[1], l) : [0, l]); };
  const roleOf = (k: string) => (trio ? (Object.keys(roles) as Role[]).find(r => roles[r] === k) : undefined);
  // trio: each listed call of the index against its parents' calls (all of them, under the minimums too)
  const idx = trio ? all.find(e => e.x.key === roles.index) : undefined, mo = all.find(e => e.x.key === roles.mother), fa = all.find(e => e.x.key === roles.father);
  const trioRows = useMemo(() => (idx && (mo || fa) ? idx.x.cnvs.filter(c => passes(s, c)).map(c => {
    const m = mo ? bestOverlap(c, mo.x.cnvs) : null, f = fa ? bestOverlap(c, fa.x.cnvs) : null;
    return { c, m, f, v: trioVerdict(m, f) };
  }) : []), [idx, mo, fa, s]); // eslint-disable-line react-hooks/exhaustive-deps
  const denovo = trioRows.filter(r => r.v === 'denovo').length;

  if (all.length < 2) return null;
  if (!open) return (
    <button onClick={() => setOpen(true)} data-cgh-compare-strip className="mx-4 mt-3 block w-[calc(100%-2rem)] text-left px-5 py-1.5 bg-white border border-slate-200 rounded-xl shadow-sm text-xs font-semibold text-slate-800 hover:border-accent-300"
      title="Several patients stacked on one window: a trio, or profiles to compare">▸ Compare patients — stacked, trio</button>
  );
  const pick = (k: string) => setPicked(p => { const base = p.length ? p : keys; return base.includes(k) ? base.filter(x => x !== k) : base.length >= MAX ? base : [...base, k]; });
  const roleSelect = (r: Role) => (
    <label className="inline-flex items-center gap-1" key={r}><span className="text-slate-500">{ROLE_WORD[r]}</span>
      <select value={roles[r]} onChange={e => setRoles(x => ({ ...x, [r]: e.target.value }))} aria-label={ROLE_WORD[r]} data-cgh-trio-role={r}
        className="h-6 max-w-[180px] rounded border border-slate-200 bg-white text-[11px] font-medium outline-none cursor-pointer">
        <option value="">—</option>{all.map(e => <option key={e.x.key} value={e.x.key} disabled={!sameBuild(e) && !!roles.index && e.x.key !== roles.index}>{e.x.name}</option>)}
      </select></label>
  );
  const head = (e: Entry) => {
    const r = roleOf(e.x.key), n = noiseOf(e);
    return <>
      <span className="w-3 h-3 rounded-sm shrink-0" style={{ background: colorOf(e.x.key) }} aria-hidden="true" />
      {r && <span className="px-1.5 rounded bg-slate-800 text-white text-[11px] font-bold uppercase tracking-wide">{ROLE_WORD[r]}</span>}
      <span className="font-bold text-[14px]" style={{ color: inkOf(e.x.key) }} data-cgh-compare-name>{e.x.name}</span>
      <span className="text-slate-500">{kindOf(e.f)}{pageCalls(e.f) ? ' · calls detected by this page' : ''}</span>
      {n && <span className="tabular-nums text-slate-500" title="The noise of the patient's log ratios: compare profiles of a like noise">{n}</span>}
      {r === 'index' && trioRows.length > 0 && denovo > 0 && <span className="px-1.5 rounded border border-amber-300 bg-amber-50 text-amber-900" data-cgh-denovo-count>{denovo} de novo?</span>}
    </>;
  };
  /** a genome strip's label, two short lines: the role and the name, then the kind and the noise */
  const stripHead = (e: Entry) => { const r = roleOf(e.x.key), n = noiseOf(e); return <>
    <span className="font-bold text-[13px]" style={{ color: inkOf(e.x.key) }} title={e.x.name}>{r && <span className="mr-1 px-1 rounded bg-slate-800 text-white text-[11px] font-bold uppercase align-[2px]">{ROLE_WORD[r]}</span>}{e.x.name}</span>
    <span className="text-slate-500 text-[11px]">{kindOf(e.f)}{n ? ` · ${n}` : ''}</span></>; };
  const span = win[1] - win[0], mid = (win[0] + win[1]) / 2, move = (a: number, b: number) => setWin(clampWindow(a, b, len));
  return (
    <div className="mx-4 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2" data-cgh-compare>
      <div className="px-5 pt-2 flex flex-wrap items-center gap-x-3 gap-y-1.5 text-[11px] text-slate-600">
        <button onClick={() => setOpen(false)} className="text-xs font-semibold text-slate-900 hover:text-accent-700" title="Fold the comparison">▾ Compare patients</button>
        <span className="inline-flex rounded-md border border-slate-200 overflow-hidden" role="radiogroup" aria-label="Comparison">
          {([[false, 'stacked'], [true, 'trio']] as const).map(([v, w]) => <button key={w} type="button" role="radio" aria-checked={trio === v} onClick={() => setTrio(v)} data-cgh-compare-mode={w}
            className={`h-6 px-2 text-[11px] ${trio === v ? 'bg-accent-50 text-accent-800 font-semibold' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>{w}</button>)}
        </span>
        <span className="inline-flex rounded-md border border-slate-200 overflow-hidden" role="radiogroup" aria-label="Genome layout">
          {([[false, 'horizontal'], [true, 'vertical']] as const).map(([v, w]) => <button key={w} type="button" role="radio" aria-checked={vert === v} onClick={() => setVert(v)} data-cgh-compare-layout={w}
            title={v ? 'The chromosomes as columns, each patient a column side by side in each' : 'Each patient its genome on one line'}
            className={`h-6 px-2 text-[11px] ${vert === v ? 'bg-accent-50 text-accent-800 font-semibold' : 'bg-white text-slate-600 hover:bg-slate-50'}`}>{w}</button>)}
        </span>
        {trio ? (['index', 'mother', 'father'] as Role[]).map(roleSelect)
          : <span className="inline-flex flex-wrap items-center gap-1" data-cgh-compare-picks>{all.map(e => {
            const on = keys.includes(e.x.key), ok = sameBuild(e) || on;
            return <button key={e.x.key} type="button" aria-pressed={on} disabled={!ok} onClick={() => pick(e.x.key)}
              title={ok ? (on ? 'Take off the comparison' : `Add to the comparison (up to ${MAX})`) : `Another genome build (${e.f.build ?? '?'}): not on the same coordinates`}
              className={`h-6 px-1.5 rounded border text-[11px] ${on ? 'border-accent-300 bg-accent-50 text-accent-800 font-semibold' : 'border-slate-200 bg-white text-slate-600 hover:border-slate-300'} disabled:opacity-40`}>{e.x.name}</button>;
          })}</span>}
        <Info label="Compare patients"><div>One track per patient on one window: a click on a genome strip opens that chromosome under it, every track on the same window (drag, Ctrl / ⌘ + wheel, the buttons). Arrays, WisecondorX, bedGraph / .cnr and CNV-screen patients mix, on one genome build; compare profiles of a like noise.</div>
          <div><b>Trio</b>: each call of the index listed (the filters applied) is matched against all the calls of each parent: same type, same chromosome, reciprocal overlap ≥ {Math.round(SERIES_OVERLAP * 100)} %. <i>de novo?</i>: in neither parent's calls; a call the parents' files miss (too few probes there, a lower quality) can be inherited all the same: look at their plots.</div></Info>
      </div>
      {!shown.length && <div className="px-5 py-3 text-[12px] text-slate-500">{trio ? 'Choose the index and at least one parent.' : 'Pick the patients to compare.'}</div>}
      {shown.length > 0 && !vert && <div className="px-5 mt-2 space-y-1" data-cgh-compare-strips>{shown.map(e => <GenomeStrip key={e.x.key} e={e} color={colorOf(e.x.key)} build={build} label={stripHead(e)} chrom={chrom} onChrom={ch => go(ch)} />)}</div>}
      {shown.length > 0 && vert && <div className="px-5 mt-2" data-cgh-compare-columns>
        <div className="flex flex-wrap items-center gap-x-4 gap-y-1 mb-1">{shown.map(e => <span key={e.x.key} className="inline-flex items-center gap-1.5 text-[11px] text-slate-500">{head(e)}</span>)}</div>
        <GenomeColumns list={shown.map(e => ({ e, color: colorOf(e.x.key) }))} build={build} chrom={chrom} onChrom={ch => go(ch)} />
      </div>}
      {trio && trioRows.length > 0 && <div className="mx-5 mt-2 max-h-[220px] overflow-auto border border-slate-200 rounded-lg" data-cgh-trio-table>
        <table className="w-full text-[11.5px]"><thead className="sticky top-0 bg-slate-100 text-slate-600 text-left"><tr>
          <th className="px-2 py-0.5 font-medium">Index call</th><th className="px-2 py-0.5 font-medium text-right">Size</th><th className="px-2 py-0.5 font-medium">Type</th>
          <th className="px-2 py-0.5 font-medium">Mother</th><th className="px-2 py-0.5 font-medium">Father</th><th className="px-2 py-0.5 font-medium">Inheritance</th></tr></thead>
          <tbody>{trioRows.map(({ c, m, f, v }) => <tr key={c.id} className="border-t border-slate-100 hover:bg-accent-50 cursor-pointer" data-cgh-trio-row={v} onClick={() => go(c.chrom, callWindow(c))} title="Show it on the tracks below">
            <td className="px-2 py-0.5 font-mono text-[11px]">{c.chrom}:{fmtBp(c.start)}-{fmtBp(c.end)}</td><td className="px-2 py-0.5 text-right tabular-nums">{sizeText(c.sizeKb)}</td><td className="px-2 py-0.5">{c.kind === 'loss' ? 'del' : 'dup'}</td>
            <td className="px-2 py-0.5 tabular-nums">{mo ? (m != null ? `${Math.round(m * 100)} %` : '—') : 'n/a'}</td><td className="px-2 py-0.5 tabular-nums">{fa ? (f != null ? `${Math.round(f * 100)} %` : '—') : 'n/a'}</td>
            <td className={`px-2 py-0.5 ${VERDICT[v].cls}`}>{VERDICT[v].word} <button type="button" className="ml-1 text-accent-700 font-normal hover:underline" onClick={ev => { ev.stopPropagation(); if (idx) onShow(c, idx.f); }}>open</button></td></tr>)}</tbody></table>
      </div>}
      {chrom && shown.length > 0 && <>
        <div className="px-5 mt-3 flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600" data-cgh-compare-bar>
          <select value={chrom} onChange={e => go(e.target.value)} aria-label="Chromosome" className="h-6 rounded border border-slate-200 bg-white text-[11px] font-semibold outline-none cursor-pointer">{CHROMS.map(ch => <option key={ch}>{ch}</option>)}</select>
          <span className="tabular-nums">{Math.round(win[0]).toLocaleString('en-US')}-{Math.round(win[1]).toLocaleString('en-US')}</span>
          <span className="inline-flex gap-1">
            <button className={BTN} title="Zoom out" aria-label="Zoom out" onClick={() => move(mid - span, mid + span)}>⊖</button>
            <button className={BTN} title="Zoom in" aria-label="Zoom in" onClick={() => move(mid - span / 4, mid + span / 4)}>⊕</button>
            <button className={BTN} title="Left by half the window" aria-label="Pan left" onClick={() => move(win[0] - span / 2, win[1] - span / 2)}>←</button>
            <button className={BTN} title="Right by half the window" aria-label="Pan right" onClick={() => move(win[0] + span / 2, win[1] + span / 2)}>→</button>
            <button className={BTN} onClick={() => setWin([0, len])}>whole chromosome</button>
            <button className={BTN} onClick={() => setChrom(null)} title="Close the chromosome view">close</button>
          </span>
          <DotsToggle />
        </div>
        {shown.map((e, i) => <div key={`${e.x.key}|${chrom}`} className="mx-3 mt-2 pb-1 border-2 rounded-lg" style={{ borderColor: `${colorOf(e.x.key)}80` }} data-cgh-compare-track={e.x.key}>
          <CghProbePanel at={{ sampleKey: e.x.key, chrom }} chromLen={len} win={win} onWin={setWin}
            calls={e.x.cnvs.filter(c => c.chrom === chrom && passes(s, c))} onCall={c => onShow(c, e.f)}
            getBands={i === shown.length - 1 ? getBands(build) : undefined} compact={head(e)} /></div>)}
      </>}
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
    const el = cv.current, pr = cgh.probes(e.x.key); if (!el || !w || !pr) return;
    const dpr = window.devicePixelRatio || 1; el.width = Math.round(w * dpr); el.height = Math.round(STRIP_H * dpr);
    const g = el.getContext('2d')!; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, STRIP_H);
    const PT = 3, PH = 30, y = (v: number) => PT + ((CLIP - Math.max(-CLIP, Math.min(CLIP, v))) / (2 * CLIP)) * PH;
    for (const sg of segs) {
      g.fillStyle = sg.ch === chrom ? '#e0f2f1' : '#f8fafc'; g.fillRect(sg.x0, PT, Math.max(1, sg.x1 - sg.x0), PH);
      g.strokeStyle = '#cbd5e1'; g.beginPath(); g.moveTo(sg.x0, y(0) + 0.5); g.lineTo(sg.x1, y(0) + 0.5); g.stroke();
      const p = pr.byChrom.get(sg.ch); if (!p) continue;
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
        const p = cgh.probes(e.x.key)?.byChrom.get(ch);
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
