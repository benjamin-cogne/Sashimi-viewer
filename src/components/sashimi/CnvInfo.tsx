/**
 * The CNVs page's small shared pieces of presentation: the ⓘ button (a popover with the few lines that explain a
 * place, and a link to the Methods panel's section), the one-line safety warning (amber: caution, red: no result), and
 * the plots' legend swatches. Data stay on the page; explanations come on demand.
 */
import { useEffect, useRef, useState, type ReactNode } from 'react';

/** the Methods panel's sections, in its order (CnvMethods.tsx) */
export const METHOD_SECTIONS = [
  ['inputs', 'Inputs'], ['calls', 'Calls & filters'], ['priority', 'Priority'], ['iscn', 'ISCN'], ['probes', 'Probes & DLRS'], ['probe-calls', 'Probe calls'], ['wgs', 'Sequencing (WisecondorX, bedGraph, .cnr)'],
  ['copies', 'Copies & mosaic'], ['groups', 'CNV groups'], ['array', 'Array format'], ['drawing', 'Drawing'], ['disclaimer', 'Disclaimer'],
] as const;
export type MethodSection = (typeof METHOD_SECTIONS)[number][0];

/** open the Methods panel at a section: the panel and the section unfolded, the section scrolled into view and outlined a moment */
export function openMethods(id: MethodSection) {
  const d = document.querySelector<HTMLDetailsElement>('[data-cgh-methods]');
  if (!d) return;
  d.open = true;
  const s = d.querySelector<HTMLElement>(`[data-cgh-m="${id}"]`);
  if (!s) return;
  if (s instanceof HTMLDetailsElement) s.open = true;
  s.style.scrollMarginTop = '64px';
  requestAnimationFrame(() => {
    s.scrollIntoView({ block: 'start', behavior: 'smooth' });
    s.setAttribute('data-cgh-m-at', '');
    window.setTimeout(() => s.removeAttribute('data-cgh-m-at'), 1600);
  });
}

const POP_W = 300;
/**
 * ⓘ: a small round button (keyboard: Tab, Enter / Space; Esc or a click elsewhere closes) opening a popover with the
 * lines given and, with `section`, a link "Methods" to that section of the Methods panel. The popover is fixed (a table's
 * scroll box or a card would clip it) and closes when the page scrolls.
 */
export function Info({ label, children, section, className = '', width = POP_W }: { label: string; children: ReactNode; section?: MethodSection; className?: string; width?: number }) {
  const [at, setAt] = useState<{ x: number; y: number; up: boolean } | null>(null);
  const btn = useRef<HTMLButtonElement>(null), pop = useRef<HTMLDivElement>(null);
  useEffect(() => {
    if (!at) return;
    const off = (e: Event) => { const t = e.target as Node; if (!btn.current?.contains(t) && !pop.current?.contains(t)) setAt(null); };
    // capture, and stopped: Esc closes the popover only, not the dialog it sits in nor the page's view
    const key = (e: KeyboardEvent) => { if (e.key === 'Escape') { e.stopPropagation(); setAt(null); btn.current?.focus(); } };
    const scroll = (e: Event) => { if (!pop.current?.contains(e.target as Node)) setAt(null); };
    document.addEventListener('mousedown', off); window.addEventListener('keydown', key, true); window.addEventListener('scroll', scroll, true); window.addEventListener('resize', scroll);
    return () => { document.removeEventListener('mousedown', off); window.removeEventListener('keydown', key, true); window.removeEventListener('scroll', scroll, true); window.removeEventListener('resize', scroll); };
  }, [at]);
  const toggle = (e: React.MouseEvent) => {
    e.stopPropagation();
    if (at) { setAt(null); return; }
    const r = e.currentTarget.getBoundingClientRect(), up = window.innerHeight - r.bottom < 220 && r.top > 240;
    setAt({ x: Math.max(8, Math.min(r.left - 8, window.innerWidth - width - 8)), y: up ? window.innerHeight - r.top + 6 : r.bottom + 6, up });
  };
  return <>
    <button ref={btn} type="button" data-cgh-info={section ?? ''} aria-label={`About: ${label}`} title={`About: ${label}`} aria-haspopup="true" aria-expanded={!!at} onClick={toggle} onMouseDown={e => e.stopPropagation()}
      className={`inline-flex items-center justify-center w-[16px] h-[16px] shrink-0 rounded-full border text-[10px] leading-none font-serif italic font-bold align-middle select-none focus:outline-none focus-visible:ring-2 focus-visible:ring-accent-400 ${at ? 'border-accent-500 bg-accent-600 text-white' : 'border-slate-300 bg-white text-slate-500 hover:border-accent-400 hover:text-accent-700'} ${className}`}>i</button>
    {at && <div ref={pop} role="dialog" aria-label={label} data-cgh-info-pop onClick={e => e.stopPropagation()} onMouseDown={e => e.stopPropagation()}
      className="fixed z-[85] bg-white border border-slate-200 rounded-lg shadow-[0_18px_40px_-12px_rgba(15,23,42,.35),0_2px_6px_rgba(15,23,42,.08)] px-3 py-2 text-left text-[11.5px] leading-[17px] font-sans font-normal not-italic text-slate-700 whitespace-normal cursor-default"
      style={{ left: at.x, width, maxHeight: 'min(60vh, 420px)', overflowY: 'auto', ...(at.up ? { bottom: at.y } : { top: at.y }) }}>
      <div className="font-semibold text-slate-900 mb-0.5">{label}</div>
      <div className="space-y-1 [&_b]:font-semibold [&_b]:text-slate-900">{children}</div>
      {section && <button type="button" data-cgh-info-methods={section} className="mt-1.5 text-accent-700 font-medium hover:underline" onClick={() => { setAt(null); openMethods(section); }}>Methods ›</button>}
    </div>}
  </>;
}

const WarnIcon = () => <svg width="11" height="11" viewBox="0 0 12 12" aria-hidden="true" className="shrink-0"><path d="M6 1.2 11.2 10.6H.8Z" fill="none" stroke="currentColor" strokeWidth="1.3" strokeLinejoin="round" /><path d="M6 4.6v2.8" stroke="currentColor" strokeWidth="1.3" strokeLinecap="round" /><circle cx="6" cy="8.9" r=".75" fill="currentColor" /></svg>;
const WARN = { caution: 'border-amber-300 bg-amber-50 text-amber-900', block: 'border-red-300 bg-red-50 text-red-800' } as const;
/**
 * A safety warning on one short line: an icon, a few words, the detail in its tooltip (`title`). `caution` (amber): read
 * with care; `block` (red): no result to conclude from. `wide`: a whole line (cut with … when too long, unless `wrap`) instead of a chip.
 */
export function Warn({ level = 'caution', title, children, wide, wrap, className = '', ...rest }: { level?: keyof typeof WARN; title?: string; children: ReactNode; wide?: boolean; wrap?: boolean; className?: string } & Record<`data-${string}`, string | boolean | undefined>) {
  return <span role="note" title={title} {...rest}
    className={`${wide ? 'flex w-full' : 'inline-flex max-w-full'} items-center gap-1 min-h-[20px] px-1.5 rounded border text-[11px] font-medium font-sans not-italic leading-[18px] align-middle ${WARN[level]} ${className}`}>
    <WarnIcon /><span className={`min-w-0 ${wrap ? 'whitespace-normal' : 'truncate'}`}>{children}</span></span>;
}

/** a legend entry: a small swatch and one or two words */
export function Swatch({ kind = 'dot', color, label, title }: { kind?: 'dot' | 'bar' | 'line' | 'dash' | 'area' | 'box' | 'tri'; color: string; label: string; title?: string }) {
  const mark = kind === 'dot' ? <span className="inline-block w-[7px] h-[7px] rounded-full" style={{ background: color }} />
    : kind === 'bar' ? <span className="inline-block w-[12px] h-[6px]" style={{ background: color }} />
    : kind === 'line' ? <span className="inline-block w-[14px] h-[2px]" style={{ background: color }} />
    : kind === 'dash' ? <span className="inline-block w-[14px] h-0 border-t border-dashed" style={{ borderColor: color }} />
    : kind === 'area' ? <span className="inline-block w-[12px] h-[9px] border border-slate-200" style={{ background: color }} />
    : kind === 'tri' ? <span className="text-[8px] leading-none" style={{ color }}>▲▼</span>
    : <span className="inline-block w-[12px] h-[8px] border-[1.5px]" style={{ borderColor: color }} />;
  return <span className="inline-flex items-center gap-1 whitespace-nowrap" title={title}>{mark}{label}</span>;
}
/** the legend's line: swatches, then the panel's ⓘ */
export const Legend = ({ children, ...rest }: { children: ReactNode } & Record<`data-${string}`, string | boolean | undefined>) =>
  <span className="inline-flex flex-wrap items-center gap-x-2.5 gap-y-0.5 text-[11px] text-slate-500" data-cgh-legend {...rest}>{children}</span>;
