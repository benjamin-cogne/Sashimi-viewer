/**
 * The Compare tab of the CNVs page: several patients on one page, as IGV stacks its samples. Its bar (above the calls)
 * chooses stacked or trio and the patients; the calls table then lists theirs (a trio: the index's, each with its
 * inheritance), and the Whole genome panel shows each patient's own whole genome (CghGenomePanel, every probe / bin, as
 * its tab shows it) one under the other in its colour: a chromosome clicked, or a call clicked in the table, opens in all
 * of them on one shared window. Trio: each call of the index is matched against the parents' calls (same type, reciprocal
 * overlap ≥ 70 %, as the series counts): in both, from one, or in neither (de novo?, to confirm on the parents' plots).
 * Arrays, WisecondorX, bedGraph / .cnr, CNV-screen and calls-only patients mix, on one genome build.
 */
import { useEffect, useMemo, useState } from 'react';
import { cgh, useCgh, compared, trioOf, entriesOf, CMP_ROLES, type CghEntry as Entry, type CmpRole as Role } from './cnvStore';
import { callWindow, clampWindow } from './CnvProbePanel';
import { CghGenomePanel } from './CnvGenome';
import type { SvGeneLoaders } from './SvGenomeBrowser';
import { Info } from './CnvInfo';
import { SERIES_OVERLAP, type TrioVerdict } from './cnvSeries';
import { isScan, pageCalls } from './cnvProbeOnly';
import type { CghCnv, CghFile } from './cnvIntervals';
import { chromLength } from '../../standalone/assembly';
import type { GenomeBuild } from '../../standalone/ensembl';

/** the most patients compared */
const MAX = 8;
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
};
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
  const denovo = t ? [...t.rows.values()].filter(r => r.v === 'denovo').length : 0;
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
            <option value="">—</option>{all.map(e => <option key={e.x.key} value={e.x.key} disabled={!sameBuild(e) && e.x.key !== c.roles[r]}>{e.x.name}</option>)}
          </select></label>))
        : <span className="inline-flex flex-wrap items-center gap-1" data-cgh-compare-picks>{all.map(e => {
          const on = keys.includes(e.x.key), ok = sameBuild(e) || on;
          return <button key={e.x.key} type="button" aria-pressed={on} disabled={!ok} onClick={() => pick(e.x.key)}
            title={ok ? (on ? 'Take off the comparison' : `Add to the comparison (up to ${MAX})`) : `Another genome build (${buildOf(e)}): not on the same coordinates`}
            className={`inline-flex items-center gap-1 h-6 px-1.5 rounded border text-[11px] ${on ? 'border-accent-300 bg-white text-slate-900 font-semibold' : 'border-slate-200 bg-white text-slate-600 hover:border-slate-300'} disabled:opacity-40`}>
            {on && <span className="w-2.5 h-2.5 rounded-sm" style={{ background: cmpColor(shown, e.x.key) }} aria-hidden="true" />}{e.x.name}</button>;
        })}</span>}
      {t && <span className={`px-1.5 rounded border ${denovo ? 'border-amber-300 bg-amber-50 text-amber-900' : 'border-slate-200 bg-white text-slate-600'}`} data-cgh-denovo-count>{denovo} de novo? of {t.rows.size} calls</span>}
      {c.trio && !t && <span className="text-slate-500">Choose the index and at least one parent.</span>}
      {!c.trio && !c.picked.length && <span className="text-slate-500">Pick the patients to compare.</span>}
      <button type="button" onClick={() => cgh.setCmp({ picked: [], roles: { index: '', mother: '', father: '' } })} disabled={!c.picked.length && !CMP_ROLES.some(r => c.roles[r])} data-cgh-compare-reset
        className="h-6 px-2 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300 disabled:opacity-40" title="Drop the patients picked and the trio's roles">reset</button>
      <Info label="Compare patients"><div>The calls below are the compared patients&apos; ({c.trio ? 'the index\'s, its inheritance in the first column' : 'the patient as the first column'}); the Whole genome panel stacks them, one track each on one window: a click on a genome strip or on a call opens that place in every track (drag, Ctrl / ⌘ + wheel, the buttons). Arrays, WisecondorX, bedGraph / .cnr, CNV-screen and calls-only patients mix, on one genome build; compare profiles of a like noise.</div>
        <div><b>Trio</b>: each call of the index is matched against all the calls of each parent (under the minimums too): same type, same chromosome, reciprocal overlap ≥ {Math.round(SERIES_OVERLAP * 100)} %. <i>de novo?</i>: in neither parent&apos;s calls; a call the parents&apos; files miss (too few probes there, a lower quality) can be inherited all the same: look at their plots.</div></Info>
    </div>
  );
}

/** the Whole genome panel of the Compare tab: each compared patient's own whole genome (as its tab shows it, every probe / bin), one under the other in its colour; a chromosome opened, or a call clicked in the table, opens in all of them on one window */
export function CnvCompare({ open, onToggle, onShow, loadersFor }: { open: boolean; onToggle: () => void; onShow: (c: CghCnv, f: CghFile) => void; loadersFor: (b: GenomeBuild) => Pick<SvGeneLoaders, 'getCytobands'> }) {
  const s = useCgh(), shown = compared(s);
  const t = useMemo(() => trioOf(s), [s.files, s.cmp]); // eslint-disable-line react-hooks/exhaustive-deps
  const [chrom, setChromRaw] = useState<string | null>(null), [win, setWin] = useState<[number, number] | null>(null);
  const build = (shown[0] ? buildOf(shown[0]) : 'GRCh37') as GenomeBuild, len = chrom ? chromLength(build, chrom) ?? 0 : 0;
  // another chromosome (a click, the arrows): the whole of it
  const setChrom: React.Dispatch<React.SetStateAction<string | null>> = u => { setChromRaw(u); setWin(null); };
  // a call clicked in the table: its place in every patient
  useEffect(() => { const c = s.shown ? shown.flatMap(e => e.x.cnvs).find(x => x.id === s.shown) : undefined; if (c) { setChromRaw(c.chrom); setWin(clampWindow(...callWindow(c), chromLength(build, c.chrom) ?? 0)); } }, [s.shown]); // eslint-disable-line react-hooks/exhaustive-deps
  if (!open) return (
    <button onClick={onToggle} data-cgh-genome-strip className="mx-4 mt-3 block w-[calc(100%-2rem)] text-left px-5 py-1.5 bg-white border border-slate-200 rounded-xl shadow-sm text-xs font-semibold text-slate-800 hover:border-accent-300"
      title="Show the compared patients' whole genomes, one under the other">▸ Whole genome — compared: {shown.map(e => e.x.name).join(' · ') || 'none'}</button>
  );
  const roleOf = (k: string) => (s.cmp.trio ? CMP_ROLES.find(r => s.cmp.roles[r] === k) : undefined);
  const denovo = t ? [...t.rows.values()].filter(r => r.v === 'denovo').length : 0;
  const head = (e: Entry) => {
    const r = roleOf(e.x.key), n = noiseOf(e);
    return <span className="inline-flex flex-wrap items-center gap-x-2 gap-y-0.5">
      <span className="w-3 h-3 rounded-sm shrink-0" style={{ background: cmpColor(shown, e.x.key) }} aria-hidden="true" />
      {r && <span className="px-1.5 rounded bg-slate-800 text-white text-[11px] font-bold uppercase tracking-wide">{ROLE_WORD[r]}</span>}
      <span className="font-bold text-[14px]" style={{ color: cmpInk(shown, e.x.key) }} data-cgh-compare-name>{e.x.name}</span>
      <span className="text-slate-500">{kindOf(e.f)}{pageCalls(e.f) ? ' · calls detected by this page' : ''}</span>
      {n && <span className="tabular-nums text-slate-500" title="The noise of the patient's log ratios: compare profiles of a like noise">{n}</span>}
      {r === 'index' && denovo > 0 && <span className="px-1.5 rounded border border-amber-300 bg-amber-50 text-amber-900">{denovo} de novo?</span>}
    </span>;
  };
  return (
    <div className="mx-4 mt-3 bg-white border border-slate-200 rounded-xl shadow-sm pb-2" data-cgh-compare>
      <div className="px-5 pt-2 flex flex-wrap items-center gap-x-3 gap-y-1.5 text-[11px] text-slate-600">
        <button onClick={onToggle} className="text-xs font-semibold text-slate-900 hover:text-accent-700" title="Fold the whole genome">▾ Whole genome — compared</button>
        <span className="inline-flex rounded border border-slate-200 overflow-hidden" role="group" aria-label="Layout" data-cgh-compare-layout title="Chromosomes side by side, or as columns, for every patient; kept as a setting. A chromosome's own view stays horizontal.">
          {(['horizontal', 'vertical'] as const).map(v => <button key={v} type="button" onClick={() => cgh.setView({ layout: v })} aria-pressed={s.view.layout === v} className={RADIO(s.view.layout === v)}>{v}</button>)}</span>
        <span className="text-slate-500">A chromosome clicked, or a call clicked in the table, opens in every patient on one window.</span>
      </div>
      {!shown.length && <div className="px-5 py-3 text-[12px] text-slate-500">{s.cmp.trio ? 'Choose the index and at least one parent above the calls.' : 'Pick the patients to compare above the calls.'}</div>}
      {shown.map(e => <CghGenomePanel key={e.x.key} only={e.x.key} open onToggle={onToggle} onOpen={onShow} loadersFor={loadersFor}
        cmp={{ color: cmpColor(shown, e.x.key), head: head(e), chrom, onChrom: setChrom, win: chrom ? win ?? [0, len] : undefined, onWin: setWin }} />)}
    </div>
  );
}
