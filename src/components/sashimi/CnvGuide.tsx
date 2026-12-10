/**
 * The CNVs page's quick guide: a short tour of the page's big blocks (the calls table, the whole genome, the call's
 * probes or bins, the genes under it, the reads of a read-depth scan's patient, the Methods), on whatever is loaded;
 * with nothing loaded it adds one built-in example (cnvExamples.ts). Each step outlines its target (the rest of the
 * page dimmed) and a popover beside it, never over it, with a pointer toward it; each step does its own action as it
 * opens (the whole genome, a call), so the user only clicks Next. A block the patient does not have (no probes, no
 * reads) is described without being pointed at. Esc or Skip ends it; the store's `help` keeps Esc from closing the
 * page too. The details the former 27 steps gave are in the page's i buttons and in the Methods.
 */
import { useEffect, useLayoutEffect, useRef, useState, type ReactNode } from 'react';
import { cgh, useCgh } from './cnvStore';
import { EXAMPLE_NAMES, loadExamples } from './cnvExamples';

const B = ({ children }: { children: ReactNode }) => <b className="font-semibold text-slate-900">{children}</b>;
const q = <T extends Element = HTMLElement>(sel: string) => document.querySelector<T>(sel);

interface Step {
  title: string; body: ReactNode;
  target: () => Element | null;
  /** outline only the target's top part (a tall target: the popover fits under it) */
  maxH?: number;
  /** done by the tour as the step opens: the user only clicks Next */
  enter?: () => void | Promise<void>;
}
const frame = () => new Promise(r => requestAnimationFrame(() => r(null)));
/** wait (up to `ms`) for a condition */
const waitFor = async <T,>(f: () => T, ms = 3000) => { const t = performance.now(); while (!f() && performance.now() - t < ms) await frame(); return f(); };
/** the example added when the page is empty */
const TOUR_EXAMPLE = 'del22q11';
/** the tour added it (said on the first step) */
let tourAdded = false;
/** something to show: with no patient and no question open, one example is added and analysed with the defaults */
const ensureLoaded = async () => {
  if (cgh.get().files.length) return;
  if (!cgh.get().pending) { tourAdded = true; await loadExamples(TOUR_EXAMPLE); }
  // only the tour's own example is analysed by the tour: a question on the user's files is left to the user
  const own = () => !!cgh.get().pending?.files.every(f => f.samples.every(x => EXAMPLE_NAMES.includes(x.name)));
  await waitFor(() => !!cgh.get().pending, 5000);
  if (!own()) return;
  const btn = () => { const b = q<HTMLButtonElement>('[data-cgh-analyse]'); return b && !b.disabled && !/detecting…/.test(q('[data-cgh-question]')?.textContent ?? '') ? b : null; };
  (await waitFor(btn, 20000))?.click();
  await waitFor(() => q('tr[data-cgh-row]'), 5000);
};
/** the whole genome panel open (it folds to a strip while a call is open) */
const genomeOpen = async () => { await ensureLoaded(); if (!q('[data-cgh-genome]')) q<HTMLButtonElement>('[data-cgh-genome-strip]')?.click(); await waitFor(() => q('[data-cgh-genome]')); };
/** a call open: the one shown (its window unfolded when the whole genome folded it), else the first of the table */
const callOpen = async () => {
  await ensureLoaded();
  const strip = q<HTMLButtonElement>('[data-cgh-call-strip]');
  if (strip) strip.click(); else if (!q('[data-cgh-call-view]') && !cgh.get().shown) q<HTMLElement>('tr[data-cgh-row]')?.click();
  await waitFor(() => q('[data-cgh-call-view]'), 8000);
};
const STEPS: Step[] = [
  { title: 'The calls table', target: () => q('[data-cgh-table]'), maxH: 260, enter: ensureLoaded,
    body: <>One tab per patient, one row per call: position, size, type, genes, <B>priority</B> (an order for the review, not a class). Click a row to open the call below, choose its class in <B>Classification</B>, then <B>Export classified table</B>.</> },
  { title: 'Whole genome and chromosome', target: () => q('[data-cgh-genome]'), maxH: 420, enter: genomeOpen,
    body: <>The patient's probes (array) or bins (sequencing: WisecondorX, bedGraph, .cnr, read-depth scan) over every chromosome, its calls as bars above. Click a chromosome to open it, a bar to open its call.</> },
  { title: "The call's probes or bins", target: () => q('[data-cgh-probes]'), enter: callOpen,
    body: <>The call centred with a margin: each probe or bin, the moving median, the ideogram. Drag, or Ctrl + wheel, to move and zoom: the genes below follow on the same window; <B>call</B> comes back. A table loaded without its probes has no such plot.</> },
  { title: 'The genes under the call', target: () => q('[data-cgh-svb]'), maxH: 340, enter: callOpen,
    body: <>The SV browser's own view of the call: the same tracks (genes, DGV, ClinVar, AChro-Puce, PanelApp, ClinGen) and the same gestures. <B>Legend &amp; notes ▸</B> under it opens its legend.</> },
  { title: 'Reads at the breakpoints', target: () => q('[data-cgh-reads]'), maxH: 420, enter: callOpen,
    body: <>Only for a patient made by a <B>read-depth scan</B> of an alignment (the viewer's CNV screen): under the bins, the depth and the junctions the reads show, the breakpoints, the chromosome rebuilt from the junctions (<B>details ▸</B>) and the reads at each end. <B>Open in the viewer</B> opens the reads viewer at the call, with every alignment loaded for the patient. Imported files have no reads.</> },
  { title: 'Methods', target: () => q('[data-cgh-disclaimer]'), enter: () => { const d = q<HTMLDetailsElement>('[data-cgh-methods]'); if (d) d.open = true; },
    body: <><B>ⓘ Methods</B>, the last card of the page: every formula, threshold and reference, in sections; each <B>i</B> button of the page opens its section. This page is a complementary tool: check everything in the reference software.</> },
];

/** "? Quick guide" in the page's bar: starts the tour */
export function CghGuideButton() {
  return <button onClick={() => cgh.setHelp(true)} className="ml-auto inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border bg-bar-ctrl border-bar-line text-bar-text hover:border-accent-300" title={'A short tour of this page\'s blocks, on the patients loaded (an invented example when none is).\nEsc on the page: first folds the view (call, detail, whole genome), then asks to go back to where it was opened from.'}>? Quick guide</button>;
}

type Box = { x: number; y: number; w: number; h: number };
type Side = 'below' | 'above' | 'right' | 'left' | 'spot';
type At = { left: number; top: number; side: Side };
const PAD = 6, GAP = 14, W = 340, TOP = 56;
/** how long a target may vanish (a redraw, a step's action under way) before the popover gives up its place */
const HOLD_MS = 1500;
const overlap = (a: Box, b: Box) => Math.max(0, Math.min(a.x + a.w, b.x + b.w) - Math.max(a.x, b.x)) * Math.max(0, Math.min(a.y + a.h, b.y + b.h) - Math.max(a.y, b.y));
/** the part of an element on screen: clipped by its scrolling ancestors (a row hidden in the table's own scroll box is not
 * on screen), the page's sticky bar and the window; `maxH`: only its top part */
const boxOf = (el: Element | null | undefined, maxH = Infinity): Box | null => {
  const r = el?.getBoundingClientRect();
  if (!el || !r || r.width <= 0) return null;
  let x0 = r.left, x1 = r.right, y0 = r.top, y1 = Math.min(r.bottom, r.top + maxH);
  for (let a = el.parentElement; a && a !== document.body; a = a.parentElement) {
    const st = getComputedStyle(a);
    if (!/(auto|scroll|hidden|clip)/.test(st.overflowX + st.overflowY)) continue;
    const b = a.getBoundingClientRect();
    x0 = Math.max(x0, b.left); x1 = Math.min(x1, b.right); y0 = Math.max(y0, b.top); y1 = Math.min(y1, b.bottom);
  }
  // the page's sticky bar hides what scrolls under it, but its own buttons are targets too
  x0 = Math.max(x0, 0); x1 = Math.min(x1, window.innerWidth); y0 = r.bottom <= TOP ? Math.max(y0, 0) : Math.max(y0, TOP - 4); y1 = Math.min(y1, window.innerHeight);
  return x1 - x0 > 2 && y1 - y0 > 2 ? { x: x0, y: y0, w: x1 - x0, h: y1 - y0 } : null;
};
/** where the popover goes: beside the target (below, above, right, left; the side it had kept while it still fits), never
 * over it; when nothing beside fits, the on-screen spot covering least of it; no target: bottom centre, a fixed place */
function place(t: Box | null, h: number, prev: Side | null): At {
  const vw = window.innerWidth, vh = window.innerHeight;
  const bottom: At = { left: Math.round((vw - W) / 2), top: vh - h - 16, side: 'spot' };
  if (!t) return bottom;
  const cx = (x: number) => Math.max(8, Math.min(vw - W - 8, x)), cy = (y: number) => Math.max(TOP, Math.min(vh - h - 8, y));
  const side: At[] = [
    { left: cx(t.x + t.w / 2 - W / 2), top: t.y + t.h + GAP, side: 'below' }, { left: cx(t.x + t.w / 2 - W / 2), top: t.y - GAP - h, side: 'above' },
    { left: t.x + t.w + GAP, top: cy(t.y + t.h / 2 - h / 2), side: 'right' }, { left: t.x - GAP - W, top: cy(t.y + t.h / 2 - h / 2), side: 'left' },
  ];
  const fits = (p: At) => p.left >= 8 && p.left + W <= vw - 8 && p.top >= TOP && p.top + h <= vh - 8;
  const cover = (p: At) => overlap({ x: p.left, y: p.top, w: W, h }, t);
  const ok = (p: At) => fits(p) && cover(p) === 0;
  const kept = prev ? side.find(p => p.side === prev && ok(p)) : undefined;
  if (kept) return kept;
  const first = side.find(ok);
  if (first) return first;
  const spots: At[] = [...side.filter(fits), bottom, { left: vw - W - 16, top: vh - h - 16, side: 'spot' }, { left: 16, top: vh - h - 16, side: 'spot' },
    { left: vw - W - 16, top: TOP + 8, side: 'spot' }, { left: 16, top: TOP + 8, side: 'spot' }];
  return spots.reduce((a, b) => (cover(b) < cover(a) ? b : a));
}

export function CghGuide() {
  const on = useCgh().help;
  const [i, setI] = useState(0);
  // the target's box; kept a moment when the target vanishes (`found` false: no spotlight meanwhile)
  const [box, setBox] = useState<Box | null>(null);
  const [found, setFound] = useState(false);
  const [h, setH] = useState(160);
  // the side chosen for this step, kept while it fits (no flip as the page scrolls)
  const sideRef = useRef<Side | null>(null);
  // the popover dragged by its title, for this step
  const [drag, setDrag] = useState({ dx: 0, dy: 0, on: false });
  useEffect(() => { setDrag({ dx: 0, dy: 0, on: false }); sideRef.current = null; }, [i]);
  const grab = (e: React.PointerEvent) => {
    const x0 = e.clientX - drag.dx, y0 = e.clientY - drag.dy;
    const mv = (m: PointerEvent) => setDrag({ dx: m.clientX - x0, dy: m.clientY - y0, on: true });
    const up = () => { setDrag(d => ({ ...d, on: false })); window.removeEventListener('pointermove', mv); window.removeEventListener('pointerup', up); };
    window.addEventListener('pointermove', mv); window.addEventListener('pointerup', up);
  };
  const card = useRef<HTMLDivElement>(null);
  const step = STEPS[i];
  const end = () => { tourAdded = false; cgh.setHelp(false); setI(0); setBox(null); setFound(false); };
  const go = (k: number) => setI(Math.max(0, Math.min(STEPS.length - 1, k)));
  const next = () => { if (i === STEPS.length - 1) end(); else go(i + 1); };
  // the step's own action, once, as it opens
  useEffect(() => { if (on) void STEPS[i].enter?.(); }, [on, i]);
  useEffect(() => {
    if (!on) return;
    // capture: before the page's own Esc; arrows left to fields
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') { e.stopPropagation(); end(); return; }
      if (/^(INPUT|TEXTAREA|SELECT)$/.test((e.target as HTMLElement)?.tagName)) return;
      if (e.key === 'ArrowRight') setI(k => Math.min(STEPS.length - 1, k + 1));
      else if (e.key === 'ArrowLeft') setI(k => Math.max(0, k - 1));
    };
    window.addEventListener('keydown', onKey, true);
    return () => window.removeEventListener('keydown', onKey, true);
  }, [on]); // eslint-disable-line react-hooks/exhaustive-deps
  // each step: its target scrolled into view (under the page's sticky bar), then followed frame by frame
  useEffect(() => {
    if (!on) return;
    let raf = 0, scrolled = 0, first = true, seen = performance.now();
    const tick = () => {
      const el = step.target();
      let nb = boxOf(el, step.maxH);
      // brought into view as it appears (always: a row may lie in the page's view but outside its table's own scroll box), and again while it stays hidden (a table's own scroll box, a panel opening above it)
      if (el && (first || (!nb && performance.now() - scrolled > 400))) {
        first = false; scrolled = performance.now();
        const r = el.getBoundingClientRect();
        (el as HTMLElement).style.scrollMarginTop = '64px';
        el.scrollIntoView({ block: r.height > (step.maxH ?? Infinity) || r.height > window.innerHeight * 0.5 ? 'start' : 'center' });
        nb = boxOf(el, step.maxH);
      }
      const same = (o: Box | null, n: Box | null) => (!o && !n) || (!!o && !!n && Math.abs(o.x - n.x) + Math.abs(o.y - n.y) + Math.abs(o.w - n.w) + Math.abs(o.h - n.h) < 1);
      if (nb) { seen = performance.now(); setBox(o => (same(o, nb) ? o : nb)); setFound(true); }
      else { setFound(false); if (performance.now() - seen > HOLD_MS) setBox(null); }
      raf = requestAnimationFrame(tick);
    };
    raf = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(raf);
  }, [on, i]); // eslint-disable-line react-hooks/exhaustive-deps
  useLayoutEffect(() => { if (card.current && Math.abs(card.current.offsetHeight - h) > 1) setH(card.current.offsetHeight); });
  if (!on) return null;
  const t = box && { x: box.x - PAD, y: box.y - PAD, w: box.w + 2 * PAD, h: box.h + 2 * PAD };
  const at = place(t, h, sideRef.current);
  if (t) sideRef.current = at.side;
  const pos = { left: at.left + drag.dx, top: at.top + drag.dy };
  // the pointer toward the target, on the popover's side facing it (none when moved by hand or in a fixed spot)
  const arrow = t && found && at.side !== 'spot' && !drag.dx && !drag.dy
    ? (at.side === 'below' || at.side === 'above'
      ? { side: at.side, off: Math.max(16, Math.min(W - 16, t.x + t.w / 2 - at.left)) }
      : { side: at.side, off: Math.max(16, Math.min(h - 16, t.y + t.h / 2 - at.top)) })
    : null;
  const example = tourAdded;
  const btn = 'h-[26px] px-2.5 rounded-[6px] border border-slate-300 text-slate-700 bg-white hover:bg-slate-50 disabled:opacity-40 disabled:cursor-not-allowed';
  const tri = 'absolute w-0 h-0 border-solid border-transparent';
  return (
    <div className="fixed inset-0 z-[90] pointer-events-none" data-cgh-guide>
      {box && found
        ? <div className="fixed rounded-lg border-2 border-accent-500 shadow-[0_0_0_9999px_rgba(15,23,42,0.42)] transition-all duration-200" data-cgh-spot
            style={{ left: box.x - PAD, top: box.y - PAD, width: box.w + 2 * PAD, height: box.h + 2 * PAD }} />
        : null}
      <div ref={card} role="dialog" aria-label={`Quick guide: ${step.title}`} data-cgh-tour data-side={at.side}
        className="fixed pointer-events-auto bg-white rounded-xl border-2 border-accent-600 text-slate-900 text-[12.5px] leading-5 shadow-[0_18px_48px_-6px_rgba(15,23,42,0.6),0_0_0_4px_rgba(255,255,255,0.85)]"
        style={{ left: pos.left, top: pos.top, width: W, transition: drag.on ? 'none' : 'left 220ms ease-out, top 220ms ease-out' }}>
        {arrow?.side === 'below' && <span className={`${tri} border-x-[9px] border-b-[10px] border-b-accent-600`} style={{ left: arrow.off - 9, top: -12 }} />}
        {arrow?.side === 'above' && <span className={`${tri} border-x-[9px] border-t-[10px] border-t-accent-600`} style={{ left: arrow.off - 9, bottom: -12 }} />}
        {arrow?.side === 'right' && <span className={`${tri} border-y-[9px] border-r-[10px] border-r-accent-600`} style={{ top: arrow.off - 9, left: -12 }} />}
        {arrow?.side === 'left' && <span className={`${tri} border-y-[9px] border-l-[10px] border-l-accent-600`} style={{ top: arrow.off - 9, right: -12 }} />}
        <div className="px-3.5 py-1.5 flex items-baseline gap-2 cursor-move select-none bg-accent-600 text-white rounded-t-[9px]" onPointerDown={grab} title="Drag to move this box">
          <div className="font-bold text-[13.5px]">{step.title}</div>
          <div className="ml-auto text-[11px] text-white/85 whitespace-nowrap">step {i + 1} of {STEPS.length}</div>
        </div>
        <div className="px-3.5 pt-2 pb-1.5 text-slate-700">{step.body}
          {i === 0 && example && <div className="mt-1 text-[11.5px] text-slate-500">An invented example was added for the tour; close it afterwards with × on its tab.</div>}
        </div>
        <div className="px-3.5 pb-2.5 pt-1 flex items-center gap-1.5">
          <button className="text-[11.5px] text-slate-500 hover:text-slate-800 hover:underline" onClick={end} title="End the tour (Esc)">Skip tour</button>
          <span className="ml-auto" />
          <button className={btn} disabled={i === 0} onClick={() => go(i - 1)}>Back</button>
          <button className="h-[26px] px-3 rounded-[6px] bg-accent-600 text-white font-semibold hover:bg-accent-700" onClick={next} data-cgh-next>{i === STEPS.length - 1 ? 'Done' : 'Next'}</button>
        </div>
      </div>
    </div>
  );
}
