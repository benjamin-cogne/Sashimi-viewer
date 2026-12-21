/**
 * The controls of the viewer's toolbars: one look for the whole page.
 *
 * - `Segmented`: one choice among a few (Reads | Usage, shared | own | % max), the active option a raised white chip.
 * - `Pill`: an on/off option, tinted with the accent when on.
 * - `Stepper`: a number with − / + buttons, typed in place.
 * - `Select`: a native select dressed as a pill, with its key in grey ("window ≤ 100 kb").
 * - `Section`: an uppercase label and the controls it groups, on a light panel; `Sep` a thin rule.
 * - `Popover` / `MenuItem` / `SwitchRow`: a panel under a button, closed by a click outside or Escape.
 *
 * They live at module level, not inside the viewer's render: a component declared in a render is a new type on every
 * render, so React would remount it and a number being typed would lose its focus.
 */
import { createContext, useContext, useEffect, useRef, useState } from 'react';
import { createPortal } from 'react-dom';

const ICON_PATHS: Record<string, string> = {
  search: 'M11 4a7 7 0 1 0 0 14 7 7 0 0 0 0-14zM20 20l-3.5-3.5',
  depth: 'M3 20h18M5 20v-6M9 20V8M13 20v-9M17 20V5M21 20v-4',
  plus: 'M12 5v14M5 12h14',
  edit: 'M4 20h4L19 9l-4-4L4 16v4zM14 6l4 4',
  video: 'M3 7a2 2 0 0 1 2-2h10a2 2 0 0 1 2 2v10a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V7zM17 10l4-2.5v9L17 14',
  minus: 'M5 12h14',
  reset: 'M3 12a9 9 0 1 0 3-6.7L3 8M3 3v5h5',
  chev: 'm6 9 6 6 6-6',
  chevUp: 'M6 15l6-6 6 6',
  arrowUp: 'M12 19V5M5 12l7-7 7 7',
  layers: 'm12 2 9 5-9 5-9-5 9-5zM3 12l9 5 9-5M3 17l9 5 9-5',
  filter: 'M3 5h18l-7 8v6l-4 2v-8L3 5z',
  users: 'M9 4.5a3.5 3.5 0 1 0 0 7 3.5 3.5 0 0 0 0-7zM2.5 20a6.5 6.5 0 0 1 13 0M16 4.5a3.5 3.5 0 0 1 0 7M18 20a6 6 0 0 0-3-5.2',
  grid: 'M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z',
  download: 'M12 3v12M7 10l5 5 5-5M4 21h16',
  image: 'M5 4h14a2 2 0 0 1 2 2v12a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V6a2 2 0 0 1 2-2zM9 8a2 2 0 1 0 0 4 2 2 0 0 0 0-4zM21 17l-5-5-9 9',
  file: 'M14 3H6a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V9zM14 3v6h6',
  folder: 'M3 7a2 2 0 0 1 2-2h4l2 2h8a2 2 0 0 1 2 2v8a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z',
  save: 'M5 3h11l5 5v11a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2zM7 3v5h8M7 21v-7h10v7',
  upload: 'M12 21V9M7 14l5-5 5 5M4 3h16',
  arc: 'M3 18c2-9 16-9 18 0',
  pct: 'M19 5 5 19M6.5 4a2.5 2.5 0 1 0 0 5 2.5 2.5 0 0 0 0-5zM17.5 15a2.5 2.5 0 1 0 0 5 2.5 2.5 0 0 0 0-5z',
  reads: 'M3 7h12M7 11h14M3 15h10M9 19h12',
  tx: 'M2 12h20M5 9h4v6H5zM15 9h4v6h-4z',
  snp: 'M12 11v10M12 5a3 3 0 1 0 0 6 3 3 0 0 0 0-6z',
  equal: 'M4 9h16M4 15h16',
  more: 'M5 11v2M12 11v2M19 11v2',
  info: 'M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18zM12 11v6M12 7.5v.5',
  pair: 'M3 12h6M15 12h6M10 12h1M13 12h1',
  scissors: 'M6 3a3 3 0 1 0 0 6 3 3 0 0 0 0-6zM6 15a3 3 0 1 0 0 6 3 3 0 0 0 0-6zM8.6 7.6 20 18M8.6 16.4 20 6',
  insert: 'M12 4v16M8 4h8M8 20h8',
  consensus: 'M4 7h16M4 12h10M4 17h16',
  globe: 'M12 3a9 9 0 1 0 0 18 9 9 0 0 0 0-18zM3 12h18M12 3a14 14 0 0 1 0 18M12 3a14 14 0 0 0 0 18',
  camera: 'M4 8h3l2-3h6l2 3h3a1 1 0 0 1 1 1v10a1 1 0 0 1-1 1H4a1 1 0 0 1-1-1V9a1 1 0 0 1 1-1zM12 10a3.5 3.5 0 1 0 0 7 3.5 3.5 0 0 0 0-7z',
  x: 'M6 6l12 12M18 6 6 18',
  check: 'm5 12 5 5 9-10',
  star: 'm12 3 2.7 5.6 6.1.9-4.4 4.3 1 6.1L12 17l-5.4 2.9 1-6.1-4.4-4.3 6.1-.9z',
  marker: 'M12 21s-7-6.2-7-11a7 7 0 0 1 14 0c0 4.8-7 11-7 11zM12 7.5a2.5 2.5 0 1 0 0 5 2.5 2.5 0 0 0 0-5z',
  strands: 'M4 8h13l-3-3M20 16H7l3 3',
  panelUp: 'm6 15 6-6 6 6',
  panelDown: 'm6 9 6 6 6-6',
  eyeOff: 'M3 3l18 18M10.6 6.1A9.8 9.8 0 0 1 12 6c6.5 0 10 6 10 6a17 17 0 0 1-3.1 3.8M6.6 6.6C3.7 8.4 2 12 2 12s3.5 6 10 6c1.7 0 3.2-.4 4.5-1',
};

/** A 24-unit line icon (lucide style), drawn in the current text colour. */
/**
 * A full-screen page over the app: what lies under it (the app, the page it was opened from) is made `inert` while it is
 * shown, so Tab and screen readers stay on it; given back as it was when the page goes. The ref goes on the page's root.
 */
/** a field that takes typing: Esc leaves it before it leaves the page */
export const isTextField = (t: EventTarget | null): t is HTMLElement => t instanceof HTMLElement && (t.tagName === 'TEXTAREA' || t.isContentEditable
  || (t.tagName === 'INPUT' && !/^(checkbox|radio|file|range|button|submit|reset|color)$/i.test((t as HTMLInputElement).type)));

export function useInertBelow<T extends HTMLElement>(on = true) {
  const ref = useRef<T>(null);
  useEffect(() => {
    const set: Element[] = [];
    if (!on) return;
    for (let el: Element | null = ref.current; el && el !== document.body; el = el.parentElement)
      for (const sib of Array.from(el.parentElement?.children ?? [])) if (sib !== el && !sib.hasAttribute('inert') && sib.tagName !== 'SCRIPT') { sib.setAttribute('inert', ''); set.push(sib); }
    return () => { for (const e of set) e.removeAttribute('inert'); };
  }, [on]);
  return ref;
}

export function Icon({ name, size = 16, className = '' }: { name: keyof typeof ICON_PATHS | string; size?: number; className?: string }) {
  return (
    <svg width={size} height={size} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth={1.8} strokeLinecap="round" strokeLinejoin="round"
      aria-hidden="true" className={`shrink-0 ${className}`}>
      <path d={ICON_PATHS[name] ?? ''} />
    </svg>
  );
}

/** One choice among a few. `size="sm"` for the secondary ones (depth axis, raw / collapsed). */
export function Segmented<T extends string>({ value, onChange, options, disabled, title, size = 'md', label, prefix, onBar }: {
  value: T; onChange: (v: T) => void; disabled?: boolean; title: string; size?: 'sm' | 'md'; label?: string;
  /** drawn on the dark app bar */
  onBar?: boolean;
  /** a key in grey inside the switch, before its choices ("AF ≥", "window ≤"): one control instead of a label and a menu */
  prefix?: string;
  /** `dot`: a colour dot (a sample's track colour) before the label, or overlapping dots for a choice covering several */
  options: { value: T; label: string; icon?: string; hint?: string; dot?: string | string[] }[];
}) {
  const sm = size === 'sm';
  return (
    <span role="radiogroup" aria-label={label ?? title} title={title}
      className={`inline-flex items-center gap-0.5 rounded-[7px] border p-[3px] select-none ${onBar ? 'bg-bar border-bar-line' : 'bg-slate-50 border-slate-200'} ${disabled ? 'opacity-60' : ''}`}>
      {prefix && <span className={`pl-1.5 pr-1 whitespace-nowrap ${onBar ? 'text-bar-muted' : 'text-slate-500'} ${sm ? 'text-[11px]' : 'text-xs'}`}>{prefix}</span>}
      {options.map(o => {
        const active = o.value === value;
        return (
          <button key={o.value} type="button" role="radio" aria-checked={active} disabled={disabled} onClick={() => onChange(o.value)} title={o.hint}
            className={`inline-flex items-center gap-1.5 whitespace-nowrap rounded-[4px] font-medium transition-all disabled:cursor-not-allowed ${sm ? 'h-[22px] px-2 text-[11.5px]' : 'h-[26px] px-2.5 text-[12.5px]'} ${active ? 'bg-white text-accent-600 shadow-[0_1px_2px_rgba(15,23,42,.12),0_0_0_1px_rgba(15,23,42,.04)]' : onBar ? 'text-bar-muted hover:text-bar-text' : 'text-slate-500 hover:text-slate-800'}`}>
            {o.icon && <Icon name={o.icon} size={sm ? 13 : 15} />}
            {o.dot && <Dots colors={Array.isArray(o.dot) ? o.dot : [o.dot]} faded={!active} />}
            <span className="truncate max-w-[150px]">{o.label}</span>
          </button>
        );
      })}
    </span>
  );
}

/** One colour dot, or several overlapping (a choice covering several samples); dimmed when not chosen. */
export function Dots({ colors, faded }: { colors: string[]; faded?: boolean }) {
  return (
    <span className={`inline-flex items-center shrink-0 ${faded ? 'opacity-60' : ''}`} aria-hidden="true">
      {colors.slice(0, 4).map((c, i) => (
        <span key={i} className="w-2 h-2 rounded-full ring-[1.5px] ring-white" style={{ background: c, marginLeft: i ? -3 : 0 }} />
      ))}
    </span>
  );
}

/** A tooltip's first clause, as the one-line hint of a switch row: up to the first colon, bracket or full stop. */
export function hintOf(title: string): string {
  const t = title.split(/[.:(;]\s|\n/)[0].trim();
  return t.length > 70 ? `${t.slice(0, 68).replace(/\s+\S*$/, '')}…` : t;
}

/** An on/off option: a pill, tinted with the accent when on; a switch row in a category's card. */
export function Pill({ on, onChange, label, title, icon, disabled, badge, size = 'md', hint }: {
  on: boolean; onChange: (v: boolean) => void; label: string; title: string; icon?: string; disabled?: boolean; badge?: string | number; size?: 'sm' | 'md';
  /** the one-line hint of its switch row in a category's card (else the tooltip's first clause) */
  hint?: string;
}) {
  // in a category's card: a row with its name, a short hint from its tooltip and a switch
  const inCard = useContext(InCard);
  if (inCard === 'inline') size = 'sm';
  if (inCard === 'rows') return (
    <button type="button" role="switch" aria-checked={on} aria-pressed={on} disabled={disabled} title={title} onClick={() => onChange(!on)} data-card-row
      className="w-full flex items-center gap-2.5 px-2 py-1.5 rounded-lg text-left hover:bg-slate-50 disabled:opacity-40 disabled:cursor-not-allowed">
      {icon && <span className={`w-6 h-6 rounded-md grid place-items-center shrink-0 ${on ? 'bg-accent-50 text-accent-600' : 'bg-slate-100 text-slate-500'}`}><Icon name={icon} size={13} /></span>}
      <span className="flex-1 min-w-0">
        <span className="flex items-center gap-1.5 text-[12.5px] font-semibold text-slate-900">{label}{badge != null && badge !== 0 && <span className="text-[10px] font-bold leading-4 px-1.5 rounded-full bg-accent-600 text-white">{badge}</span>}</span>
        <span className="block text-[11px] text-slate-500 leading-snug truncate">{hint ?? hintOf(title)}</span>
      </span>
      <span className={`relative w-[30px] h-[18px] rounded-full shrink-0 transition-colors ${on ? 'bg-accent-600' : 'bg-slate-300'}`}>
        <span className={`absolute top-[2px] w-[14px] h-[14px] rounded-full bg-white shadow transition-all ${on ? 'left-[14px]' : 'left-[2px]'}`} />
      </span>
    </button>
  );
  return (
    <button type="button" aria-pressed={on} disabled={disabled} title={title} onClick={() => onChange(!on)}
      className={`inline-flex items-center gap-1.5 whitespace-nowrap border font-medium transition-colors disabled:opacity-40 disabled:cursor-not-allowed select-none ${size === 'sm' ? 'h-[26px] px-2 rounded-lg text-xs' : 'h-[30px] px-2.5 rounded-[6px] text-[12.5px]'} ${on ? 'bg-accent-50 border-accent-200 text-accent-600' : 'bg-white border-slate-200 text-slate-700 hover:border-slate-300 hover:bg-slate-50'}`}>
      {icon && <Icon name={icon} size={size === 'sm' ? 13 : 15} />}
      {label}
      {badge != null && badge !== 0 && <span className="text-[10.5px] font-bold leading-4 px-1.5 rounded-full bg-accent-600 text-white">{badge}</span>}
    </button>
  );
}

/** A number with − / + buttons; the value is typed in place (committed on each keystroke, clamped to [min, max]). */
export function Stepper({ value, onChange, min, max, step = 1, label, unit, title, width = 34, after, ariaLabel }: {
  value: number; onChange: (v: number) => void; min: number; max?: number; step?: number; label?: string; unit?: string; title: string;
  width?: number; after?: React.ReactNode; ariaLabel?: string;
}) {
  const clamp = (v: number) => Math.min(max ?? Infinity, Math.max(min, v));
  const [text, setText] = useState(String(value));
  useEffect(() => { if (parseFloat(text) !== value) setText(String(value)); }, [value]); // eslint-disable-line react-hooks/exhaustive-deps
  const bump = (d: number) => onChange(clamp(Math.round((value + d) * 1000) / 1000));
  return (
    <span title={title} className="inline-flex items-center h-[30px] border border-slate-200 rounded-[6px] bg-white overflow-hidden text-[12.5px]">
      {label && <span className="pl-2.5 pr-1.5 text-slate-500 text-xs whitespace-nowrap">{label}</span>}
      <input type="number" value={text} min={min} max={max} step={step} aria-label={ariaLabel ?? label ?? title}
        onChange={e => { setText(e.target.value); const v = parseFloat(e.target.value); if (Number.isFinite(v)) onChange(clamp(v)); }}
        onBlur={() => setText(String(value))}
        className="text-center font-semibold text-slate-900 bg-transparent outline-none focus:bg-accent-50 [appearance:textfield] [&::-webkit-inner-spin-button]:appearance-none [&::-webkit-outer-spin-button]:appearance-none"
        style={{ width }} />
      {unit && <span className="pr-1.5 text-slate-500 text-xs whitespace-nowrap">{unit}</span>}
      {after}
      <button type="button" onClick={() => bump(-step)} disabled={value <= min} aria-label="Decrease" className="w-6 h-full grid place-items-center text-slate-400 hover:text-slate-800 hover:bg-slate-50 border-l border-slate-100 disabled:opacity-40"><Icon name="minus" size={13} /></button>
      <button type="button" onClick={() => bump(step)} disabled={max != null && value >= max} aria-label="Increase" className="w-6 h-full grid place-items-center text-slate-400 hover:text-slate-800 hover:bg-slate-50 border-l border-slate-100 disabled:opacity-40"><Icon name="plus" size={13} /></button>
    </span>
  );
}

/**
 * The reads' length floor: empty (none) by default; a number of bp applies on Enter or when the field is left (not at
 * each key, each value would reload the reads), × clears it. Accepts "10k", "1.5 kb".
 */
export function MinLengthField({ value, onChange }: { value: number | null; onChange: (v: number | null) => void }) {
  const [text, setText] = useState(value ? String(value) : '');
  useEffect(() => { setText(value ? String(value) : ''); }, [value]);
  const parse = (t: string): number | null | undefined => {
    const m = t.trim().toLowerCase().replace(/[\s,]/g, '').match(/^(\d+(?:\.\d+)?)(k|kb|bp|b)?$/);
    if (!t.trim()) return null;
    if (!m) return undefined;
    const v = Math.round(parseFloat(m[1]) * (m[2]?.startsWith('k') ? 1000 : 1));
    return v > 0 ? v : null;
  };
  const commit = () => { const v = parse(text); if (v === undefined) setText(value ? String(value) : ''); else if (v !== value) onChange(v); };
  const bad = parse(text) === undefined;
  return (
    <span title="Count and show only the reads at least this long, in bp, as sequenced (aligned, inserted and clipped bases; introns and deletions are not read bases): coverage, junctions, structural arcs, variant sites and the reads track. Empty: every read. Enter or leave the field to apply; 10k = 10,000 bp."
      className={`inline-flex items-center h-[30px] border rounded-[6px] bg-white overflow-hidden text-[12.5px] ${value ? 'border-accent-300 bg-accent-50' : 'border-slate-200'}`} data-min-read-length>
      <span className="pl-2.5 pr-1.5 text-slate-500 text-xs whitespace-nowrap">min length</span>
      <input type="text" inputMode="numeric" value={text} placeholder="none" aria-label="Minimum read length (bp)"
        onChange={e => setText(e.target.value)} onBlur={commit} onKeyDown={e => { if (e.key === 'Enter') { e.preventDefault(); commit(); (e.target as HTMLInputElement).blur(); } if (e.key === 'Escape') setText(value ? String(value) : ''); }}
        className={`text-center font-semibold bg-transparent outline-none focus:bg-accent-50 placeholder:font-normal placeholder:text-slate-400 ${bad ? 'text-red-600' : 'text-slate-900'}`}
        style={{ width: 52 }} />
      <span className="pr-1.5 text-slate-500 text-xs whitespace-nowrap">bp</span>
      {value != null && <button type="button" onClick={() => onChange(null)} aria-label="Clear the read length filter" title="Every read again" className="w-6 h-full grid place-items-center text-slate-400 hover:text-slate-800 hover:bg-slate-50 border-l border-slate-100">×</button>}
    </span>
  );
}

/** A native select dressed as a pill: the key in grey, the value in ink, a chevron. */
export function Select({ label, value, onChange, children, title, ariaLabel, dot }: {
  label?: string; value: string | number; onChange: (v: string) => void; children: React.ReactNode; title: string; ariaLabel?: string; dot?: string;
}) {
  return (
    <label title={title} className="relative inline-flex items-center gap-1.5 h-[30px] pl-2.5 pr-7 border border-slate-200 rounded-[6px] bg-white text-[12.5px] text-slate-700 whitespace-nowrap hover:border-slate-300 cursor-pointer">
      {dot && <span className="w-2 h-2 rounded-full shrink-0" style={{ background: dot }} />}
      {label && <span className="text-slate-500 text-xs">{label}</span>}
      <select value={value} onChange={e => onChange(e.target.value)} aria-label={ariaLabel ?? label ?? title}
        className="appearance-none bg-transparent outline-none font-medium text-slate-800 cursor-pointer pr-0.5 [field-sizing:content]">
        {children}
      </select>
      <Icon name="chev" size={13} className="absolute right-2 text-slate-400 pointer-events-none" />
    </label>
  );
}

/**
 * A group of the toolbar: its uppercase label (in the accent) and its controls on a light panel, all groups alike so
 * that colour stays for the data. A section that is not boxed (Filters) stands apart on the right of its line.
 */
/**
 * The colour of a toolbar category: a tinted background, its border and the label's ink, so that the categories (arcs,
 * show, tracks, layers, variants, depth) read apart at a glance.
 */
export type SectionTone = 'arcs' | 'show' | 'tracks' | 'layers' | 'variants' | 'depth' | 'filters';
const TONES: Record<SectionTone, { bg: string; border: string; ink: string }> = {
  arcs: { bg: '#eef2ff', border: '#c7d2fe', ink: '#4338ca' },
  show: { bg: '#e0f2fe', border: '#bae6fd', ink: '#0369a1' },
  tracks: { bg: '#dcfce7', border: '#a7f3d0', ink: '#047857' },
  layers: { bg: '#fef3c7', border: '#fde68a', ink: '#b45309' },
  variants: { bg: '#f3e8ff', border: '#ddd6fe', ink: '#6d28d9' },
  depth: { bg: '#e2e8f0', border: '#cbd5e1', ink: '#334155' },
  filters: { bg: '#ffedd5', border: '#fed7aa', ink: '#c2410c' },
};

export function Section({ label, title, boxed, tone, children }: { label?: string; title?: string; boxed?: boolean; tone?: SectionTone; children: React.ReactNode }) {
  const t = tone ? TONES[tone] : null;
  return (
    <div className={`flex flex-wrap items-center gap-1.5 ${boxed ? `rounded-xl border px-2 py-1 ${t ? '' : 'bg-[#f1f4f8] border-slate-200'}` : 'ml-auto'}`} role="group" aria-label={label}
      data-section={tone} style={boxed && t ? { background: t.bg, borderColor: t.border, boxShadow: `inset 3px 0 0 ${t.ink}` } : undefined}>
      {label && <span className={`text-[10px] font-bold tracking-[.08em] uppercase mr-0.5 pl-1 select-none ${boxed ? (t ? '' : 'text-accent-600') : 'text-slate-400'}`} style={boxed && t ? { color: t.ink } : undefined} title={title}>{label}</span>}
      {children}
    </div>
  );
}

/** The toolbar: its sections side by side, wrapping on narrow windows. */
export function Bar({ children, className = '' }: { children: React.ReactNode; className?: string }) {
  return <div className={`flex flex-wrap items-center gap-x-2.5 gap-y-2 ${className}`}>{children}</div>;
}

/** The thin rule between two sections. */
export function Sep() {
  return <span className="w-px h-[26px] bg-slate-200 shrink-0" aria-hidden="true" />;
}

/**
 * A button and the panel it opens under itself. The panel closes on a click outside or Escape; it opens towards the
 * side that keeps it inside the window.
 */
export function Popover({ button, children, width = 320, title, open: openProp, onOpenChange, buttonClass, label, flush, disabled }: {
  button: React.ReactNode; children: React.ReactNode | ((close: () => void) => React.ReactNode); width?: number; title: string;
  open?: boolean; onOpenChange?: (v: boolean) => void; buttonClass?: string; label?: string;
  /** no padding: the panel holds a search box and a list edge to edge */
  flush?: boolean;
  /** the button is disabled (greyed, out of the Tab order) */
  disabled?: boolean;
}) {
  const [own, setOwn] = useState(false);
  const open = openProp ?? own;
  const set = (v: boolean) => { setOwn(v); onOpenChange?.(v); };
  const ref = useRef<HTMLSpanElement>(null);
  const btn = useRef<HTMLButtonElement>(null);
  /** where the panel stands in the window (fixed, so a card with overflow hidden does not cut it): under the button, or over
   * it when the room under it is short and there is more over it; it scrolls inside past the window's edge */
  const [pos, setPos] = useState<{ left: number; top?: number; bottom?: number; max: number }>({ left: 0, top: 0, max: 10000 });
  const place = () => {
    const b = btn.current; if (!b) return;
    const r = b.getBoundingClientRect(), H = window.innerHeight, W = window.innerWidth;
    const below = H - r.bottom - 16, above = r.top - 16, up = below < 320 && above > below;
    const left = Math.max(8, Math.min(r.left + width + 16 > W ? r.right - width : r.left, W - width - 8));
    setPos(up ? { left, bottom: H - r.top + 8, max: Math.max(160, above - 8) } : { left, top: r.bottom + 8, max: Math.max(160, below - 8) });
  };
  useEffect(() => {
    if (!open) return;
    const down = (e: MouseEvent) => { if (ref.current && !ref.current.contains(e.target as Node)) set(false); };
    const key = (e: KeyboardEvent) => { if (e.key === 'Escape') set(false); };
    document.addEventListener('mousedown', down); document.addEventListener('keydown', key);
    return () => { document.removeEventListener('mousedown', down); document.removeEventListener('keydown', key); };
  }); // eslint-disable-line react-hooks/exhaustive-deps
  // the page scrolled or resized under an open panel: it follows its button
  useEffect(() => {
    if (!open) return;
    place();
    window.addEventListener('scroll', place, true); window.addEventListener('resize', place);
    return () => { window.removeEventListener('scroll', place, true); window.removeEventListener('resize', place); };
  }, [open]); // eslint-disable-line react-hooks/exhaustive-deps
  return (
    <span ref={ref} className="relative inline-flex">
      <button ref={btn} type="button" title={title} aria-haspopup="true" aria-expanded={open} aria-label={label} disabled={disabled}
        onClick={() => { place(); set(!open); }}
        className={buttonClass ?? `inline-flex items-center gap-1.5 h-[30px] px-2.5 rounded-[6px] border text-[12.5px] font-medium whitespace-nowrap transition-colors ${open ? 'bg-accent-50 border-accent-200 text-accent-600' : 'bg-white border-slate-200 text-slate-700 hover:border-slate-300 hover:bg-slate-50'}`}>
        {button}
      </button>
      {open && (
        <div role="dialog" className={`pop-in ${pos.bottom != null ? 'pop-up' : ''} fixed z-[95] bg-white border border-slate-200 rounded-[11px] ${flush ? 'overflow-hidden' : 'p-2 overflow-y-auto'} shadow-[0_18px_40px_-12px_rgba(15,23,42,.28),0_2px_6px_rgba(15,23,42,.08)] text-left`}
          style={{ width, left: pos.left, top: pos.top, bottom: pos.bottom, maxHeight: flush ? undefined : pos.max }}>
          {typeof children === 'function' ? children(() => set(false)) : children}
        </div>
      )}
    </span>
  );
}

/**
 * One choice among a list, as one button: its key in grey, the current value (with its colour dots), a chevron; the
 * list opens under it, each entry with its dots, a hint under it and a check on the current one, a search box on top
 * past `searchFrom` entries.
 */
export function PickButton<T extends string>({ prefix, value, onChange, options, title, label, width = 260, searchFrom = 7 }: {
  prefix: string; value: T; onChange: (v: T) => void; title: string; label?: string; width?: number; searchFrom?: number;
  options: { value: T; label: string; hint?: string; dot?: string | string[]; divider?: boolean }[];
}) {
  const [q, setQ] = useState('');
  const cur = options.find(o => o.value === value);
  const shown = q.trim() ? options.filter(o => o.label.toLowerCase().includes(q.trim().toLowerCase())) : options;
  return (
    <Popover width={width} flush title={title} label={label ?? prefix}
      buttonClass="inline-flex items-center gap-1.5 h-[30px] pl-2.5 pr-2 rounded-[6px] border border-slate-200 bg-white text-[12.5px] whitespace-nowrap hover:border-slate-300"
      button={<>
        <span className="text-slate-500 text-xs">{prefix}</span>
        {cur?.dot && <Dots colors={Array.isArray(cur.dot) ? cur.dot : [cur.dot]} />}
        <span className="font-medium text-slate-800 truncate max-w-[160px]">{cur?.label ?? ''}</span>
        <Icon name="chev" size={13} className="text-slate-400" />
      </>}>
      {close => (
        <>
          {options.length >= searchFrom && (
            <input value={q} onChange={e => setQ(e.target.value)} placeholder="Search…" autoFocus className="border-b border-slate-200 w-full px-3 py-2 text-xs outline-none" />
          )}
          <div className="max-h-72 overflow-y-auto py-1" role="listbox" aria-label={label ?? prefix}>
            {shown.map(o => {
              const on = o.value === value;
              return (
                <button key={o.value} type="button" role="option" aria-selected={on} title={o.hint} onClick={() => { onChange(o.value); setQ(''); close(); }}
                  className={`w-full flex items-start gap-2 px-3 py-1.5 text-xs text-left ${o.divider ? 'border-t border-slate-100' : ''} ${on ? 'bg-accent-50 text-accent-900' : 'text-slate-800 hover:bg-slate-50'}`}>
                  {o.dot && <span className="mt-1"><Dots colors={Array.isArray(o.dot) ? o.dot : [o.dot]} /></span>}
                  <span className="flex-1 min-w-0">
                    <span className={`block truncate ${on ? 'font-semibold' : ''}`}>{o.label}</span>
                    {o.hint && <span className="block text-[11px] text-slate-500 leading-snug">{o.hint}</span>}
                  </span>
                  {on && <Icon name="check" size={13} className="text-accent-600 mt-0.5" />}
                </button>
              );
            })}
            {!shown.length && <div className="px-3 py-2 text-xs text-slate-500">Nothing matches</div>}
          </div>
        </>
      )}
    </Popover>
  );
}

/** A line of a menu: icon, label, optional hint under it. */
export function MenuItem({ icon, label, hint, onClick, disabled, title }: { icon?: string; label: string; hint?: string; onClick: () => void; disabled?: boolean; title?: string }) {
  return (
    <button type="button" onClick={onClick} disabled={disabled} title={title}
      className="w-full flex items-start gap-2.5 px-2.5 py-2 rounded-lg text-left hover:bg-slate-50 disabled:opacity-40 disabled:hover:bg-transparent">
      {icon && <span className="mt-px text-slate-500"><Icon name={icon} size={15} /></span>}
      <span className="flex-1 min-w-0">
        <span className="block text-[12.5px] font-medium text-slate-800">{label}</span>
        {hint && <span className="block text-[11.5px] text-slate-500 leading-snug mt-px">{hint}</span>}
      </span>
    </button>
  );
}

/**
 * The one Clear of every app (the viewer, the SV browser, the CNVs page, the Splicing signature), at the right end of its
 * bar: empties what the app holds, back to its start. Asks first only when `lose` says what would be lost.
 */
export function ClearButton({ onClear, lose, disabled }: { onClear: () => void; lose?: string; disabled?: boolean }) {
  return (
    <button type="button" onClick={() => { if (!lose || window.confirm(`Clear and start over?\n${lose}`)) onClear(); }} disabled={disabled} data-app-clear
      className="inline-flex items-center gap-1.5 h-7 px-2.5 rounded-lg text-xs font-medium border bg-bar-ctrl border-bar-line text-bar-text hover:border-red-400 hover:text-red-300 disabled:opacity-40 disabled:pointer-events-none"
      title={`Clear: empty this app and start over${lose ? ` (asks first: ${lose})` : ''}`}>
      <Icon name="x" size={12} />Clear
    </button>
  );
}

/** An option of a popover: its name and what it does, and a switch. */
export function SwitchRow({ on, onChange, label, hint, title, disabled }: { on: boolean; onChange: (v: boolean) => void; label: string; hint: string; title?: string; disabled?: boolean }) {
  // in a pinned card's line: a pill
  if (useContext(InCard) === 'inline') return <Pill on={on} onChange={onChange} label={label} title={title ?? hint} disabled={disabled} size="sm" />;
  return (
    <button type="button" role="switch" aria-checked={on} disabled={disabled} onClick={() => onChange(!on)} title={title}
      className="w-full flex items-center gap-3 px-2.5 py-2 rounded-lg text-left hover:bg-slate-50 disabled:opacity-45">
      <span className="flex-1 min-w-0">
        <span className="block text-[12.5px] font-semibold text-slate-900">{label}</span>
        <span className="block text-[11.5px] text-slate-500 leading-snug mt-px">{hint}</span>
      </span>
      <span className={`relative w-[30px] h-[18px] rounded-full shrink-0 transition-colors ${on ? 'bg-accent-600' : 'bg-slate-300'}`}>
        <span className={`absolute top-[2px] w-[14px] h-[14px] rounded-full bg-white shadow transition-all ${on ? 'left-[14px]' : 'left-[2px]'}`} />
      </span>
    </button>
  );
}

// ---- the category bar: a chip per category, its controls in a card that opens under it and can be pinned ----

/** set inside a category's card: 'rows' in its popup card (Pill and SwitchRow as switch rows), 'inline' in a pinned
 * card laid out in one line (compact pills, the long hints put away) */
const InCard = createContext<false | 'rows' | 'inline'>(false);
/** the category bar's shared state: the pinned categories, where their cards dock, the open one */
const BarCtx = createContext<{ pinned: string[]; setPinned: (p: string[]) => void; dock: HTMLDivElement | null; open: string | null; setOpen: (k: string | null) => void } | null>(null);

/**
 * The toolbar as chips: each category one chip saying what it has on (`summary`); a click opens its controls in a card
 * under it, closed by a click outside or Escape; the pin keeps the card open, docked in a row under the chips beside the
 * other pinned ones (in the bar's order), where a click on its chip folds it. `pinned` / `onPinned`: the categories
 * pinned, kept by the host.
 */
export function CategoryBar({ pinned, onPinned, children, end, api }: {
  pinned: string[]; onPinned: (p: string[]) => void; children: React.ReactNode; end?: React.ReactNode;
  /** set to a function that opens a category's card from elsewhere (a track's menu); a pinned one is unfolded and scrolled to */
  api?: React.MutableRefObject<((k: string) => void) | null>;
}) {
  const [dock, setDock] = useState<HTMLDivElement | null>(null);
  const [open, setOpen] = useState<string | null>(null);
  if (api) api.current = (k: string) => {
    const el = document.querySelector(`[data-category="${k}"]`) as HTMLElement | null;
    el?.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
    if (pinned.includes(k)) { (document.querySelector(`[data-category-card="${k}"][data-pinned]`) as HTMLElement | null)?.scrollIntoView({ block: 'nearest' }); return; }
    window.setTimeout(() => setOpen(k), 0);
  };
  return (
    <BarCtx.Provider value={{ pinned, setPinned: onPinned, dock, open, setOpen }}>
      <div className="flex flex-wrap items-center gap-2" data-category-bar>{children}{end && <span className="ml-auto inline-flex items-center gap-2" style={{ order: 9999 }}>{end}</span>}</div>
      <div ref={setDock} className={`flex flex-wrap items-center gap-2 ${pinned.length ? 'mt-2' : ''}`} data-category-dock />
    </BarCtx.Provider>
  );
}

/**
 * Where each category chip first appeared on this page, so that the chips the user knows never move: chips that come
 * later (Depth, Arcs, Layers, Filters when an alignment is added to a view of annotation tracks) go after those already
 * shown. Chips that appear with no action of the user in between (a page opened with its samples, an alignment whose
 * type is known a moment after it is read) are one batch, kept in their usual order (`order`).
 */
const chipsSeen: { k: string; order: number; batch: number; acts: number }[] = [];
let userActs = 0;
if (typeof window !== 'undefined') for (const e of ['pointerdown', 'keydown', 'drop', 'change']) window.addEventListener(e, () => { userActs++; }, true);
function chipRank(k: string, order: number): number {
  if (!chipsSeen.some(c => c.k === k)) {
    const last = chipsSeen[chipsSeen.length - 1];
    chipsSeen.push({ k, order, acts: userActs, batch: !last ? 0 : last.acts !== userActs ? last.batch + 1 : last.batch });
  }
  return [...chipsSeen].sort((a, b) => a.batch - b.batch || a.order - b.order).findIndex(c => c.k === k);
}

export function Category({ k, label, tone, summary, title, width = 300, order = 0, children }: {
  k: string; label: string; tone: SectionTone; summary: React.ReactNode; title?: string; width?: number; order?: number; children: React.ReactNode;
}) {
  const bar = useContext(BarCtx)!;
  const t = TONES[tone];
  const rank = chipRank(k, order);
  const pinned = bar.pinned.includes(k), open = bar.open === k && !pinned;
  const [folded, setFolded] = useState(false);
  const chip = useRef<HTMLButtonElement>(null), card = useRef<HTMLDivElement>(null);
  const [pos, setPos] = useState<{ left: number; top: number; max: number }>({ left: 0, top: 0, max: 600 });
  const place = () => {
    const b = chip.current; if (!b) return;
    const r = b.getBoundingClientRect();
    setPos({ left: Math.max(8, Math.min(r.left, window.innerWidth - width - 8)), top: r.bottom + 6, max: Math.max(200, window.innerHeight - r.bottom - 20) });
  };
  useEffect(() => {
    if (!open) return;
    place();
    // a click outside the card and its chip closes it (a list opened from the card is inside it)
    const down = (e: MouseEvent) => { const n = e.target as Node; if (!card.current?.contains(n) && !chip.current?.contains(n)) bar.setOpen(null); };
    const key = (e: KeyboardEvent) => { if (e.key === 'Escape') bar.setOpen(null); };
    document.addEventListener('mousedown', down); document.addEventListener('keydown', key);
    window.addEventListener('scroll', place, true); window.addEventListener('resize', place);
    return () => { document.removeEventListener('mousedown', down); document.removeEventListener('keydown', key); window.removeEventListener('scroll', place, true); window.removeEventListener('resize', place); };
  }, [open]); // eslint-disable-line react-hooks/exhaustive-deps
  const pin = (v: boolean) => { bar.setPinned(v ? [...bar.pinned.filter(x => x !== k), k] : bar.pinned.filter(x => x !== k)); bar.setOpen(null); setFolded(false); };
  const head = (
    <div className="flex items-center gap-2 pl-3 pr-1.5 py-2">
      <span className="w-2.5 h-2.5 rounded-full shrink-0" style={{ background: t.ink }} />
      <span className="text-[13px] font-bold text-slate-900">{label}</span>
      {title && <span className="text-slate-400 cursor-help" title={title}><Icon name="info" size={13} /></span>}
      <span className="ml-auto inline-flex items-center gap-0.5">
        <button type="button" onClick={() => pin(!pinned)} aria-pressed={pinned} aria-label={pinned ? `Unpin ${label}` : `Pin ${label}`} data-pin={k}
          title={pinned ? 'Unpin: the card closes, the chip opens it again' : 'Pin: keep the card open under the bar'}
          className={`w-7 h-7 grid place-items-center rounded-md transition-colors ${pinned ? 'text-accent-600 bg-accent-50' : 'text-slate-400 hover:text-slate-700 hover:bg-slate-100'}`}>
          <svg width="15" height="15" viewBox="0 0 20 20" fill={pinned ? 'currentColor' : 'none'} stroke="currentColor" strokeWidth="1.6" strokeLinejoin="round" strokeLinecap="round"><path d="M7.5 3h5l-.8 5 3.3 3H5l3.3-3zM10 11v6" /></svg>
        </button>
        {pinned && <button type="button" onClick={() => setFolded(f => !f)} aria-label={folded ? `Unfold ${label}` : `Fold ${label}`} title={folded ? 'Unfold' : 'Fold the card to its title'}
          className="w-7 h-7 grid place-items-center rounded-md text-slate-400 hover:text-slate-700 hover:bg-slate-100"><Icon name="chev" size={13} className={folded ? '-rotate-90' : ''} /></button>}
      </span>
    </div>
  );
  const body = <InCard.Provider value="rows"><div className="flex flex-col items-start gap-1 px-2 pb-2.5 [&>*:not([data-card-row])]:ml-2 [&>*:not([data-card-row])]:my-0.5" data-card-body={k}>{children}</div></InCard.Provider>;
  const cardStyle = { borderTop: `3px solid ${t.ink}` };
  return (
    <>
      <button ref={chip} type="button" aria-expanded={open || pinned} aria-label={label} data-category={k} title={title}
        onClick={() => { if (pinned) setFolded(f => !f); else { place(); bar.setOpen(open ? null : k); } }}
        className="inline-flex items-center gap-2 h-[32px] pl-2.5 pr-2 rounded-[9px] border text-[12.5px] font-semibold whitespace-nowrap transition-colors max-w-full"
        style={{ order: rank, ...(open || pinned ? { background: t.bg, borderColor: t.ink, color: t.ink } : { background: '#fff', borderColor: '#e2e8f0', color: '#0f172a' }) }}>
        <span className="w-2.5 h-2.5 rounded-full shrink-0" style={{ background: t.ink }} />
        {label}
        <span className="font-normal text-[11.5px] text-slate-500 truncate max-w-[230px]" data-category-summary>{summary}</span>
        {pinned ? <svg width="11" height="11" viewBox="0 0 20 20" fill="currentColor" aria-hidden="true"><path d="M7.5 3h5l-.8 5 3.3 3H5l3.3-3zM9.2 11h1.6v6H9.2z" /></svg>
          : <Icon name="chev" size={12} className={`text-slate-400 transition-transform ${open ? 'rotate-180' : ''}`} />}
      </button>
      {open && (
        <div ref={card} role="dialog" aria-label={label} data-category-card={k}
          className="pop-in fixed z-[90] bg-white border border-slate-200 rounded-[13px] overflow-y-auto shadow-[0_18px_40px_-12px_rgba(15,23,42,.28),0_2px_6px_rgba(15,23,42,.08)]"
          style={{ ...cardStyle, width, left: pos.left, top: pos.top, maxHeight: pos.max }}>
          {head}{body}
        </div>
      )}
      {pinned && bar.dock && createPortal(
        // pinned: one line, as little height as it can (its name, its controls side by side, the pin and fold at its end);
        // the hints and notes of the popup card are put away
        <div role="group" aria-label={label} data-category-card={k} data-pinned
          className="max-w-full flex flex-wrap items-center gap-1.5 pl-2.5 pr-1 py-1 rounded-[10px] border [&_[data-row-hint]]:hidden [&_[data-card-row]]:w-auto [&_[data-card-body]>div]:p-0 [&_[data-card-body]>div]:m-0 [&_[data-card-body]>div]:border-0"
          style={{ order: rank, background: t.bg, borderColor: t.border, boxShadow: `inset 3px 0 0 ${t.ink}` }}>
          <span className="inline-flex items-center gap-1.5 mr-0.5 text-[10px] font-bold tracking-[.08em] uppercase select-none" style={{ color: t.ink }} title={title}>{label}</span>
          {!folded && <InCard.Provider value="inline"><div className="contents" data-card-body={k}>{children}</div></InCard.Provider>}
          {folded && <span className="text-[11px] text-slate-500 truncate max-w-[240px]">{summary}</span>}
          <span className="inline-flex items-center ml-0.5">
            <button type="button" onClick={() => setFolded(f => !f)} aria-label={folded ? `Unfold ${label}` : `Fold ${label}`} title={folded ? 'Unfold' : 'Fold to its name'}
              className="w-6 h-6 grid place-items-center rounded-md text-slate-400 hover:text-slate-700 hover:bg-white/70"><Icon name="chev" size={12} className={folded ? '-rotate-90' : 'rotate-90'} /></button>
            <button type="button" onClick={() => pin(false)} aria-pressed={true} aria-label={`Unpin ${label}`} data-pin={k} title="Unpin: the line goes, the chip opens its card again"
              className="w-6 h-6 grid place-items-center rounded-md hover:bg-white/70" style={{ color: t.ink }}>
              <svg width="13" height="13" viewBox="0 0 20 20" fill="currentColor" stroke="currentColor" strokeWidth="1.6" strokeLinejoin="round" strokeLinecap="round"><path d="M7.5 3h5l-.8 5 3.3 3H5l3.3-3zM10 11v6" /></svg>
            </button>
          </span>
        </div>, bar.dock)}
    </>
  );
}
