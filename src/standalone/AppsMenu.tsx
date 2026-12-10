/**
 * The Apps launcher of the app bar: a 9-dot button opening a grid of the page's applications (the SV browser, the CNVs
 * page, its CNV screen launched from that page; the Splicing signature for RNA). Each tile has its icon, name and one line of what it does, a badge when it needs something
 * first, and actions that use what is open (the view, the samples). A click on the tile runs its first action; the app
 * opened last is remembered in this browser. An app holding data (a search, patients, scans) has a dot on its tile, and
 * the Apps button one too.
 */
import type React from 'react';
import { Popover } from '../components/sashimi/controls';

export interface AppAction {
  label: string;
  /** what it does, for the tooltip */
  title?: string;
  /** the tile's own action (its click); drawn filled */
  primary?: boolean;
  disabled?: boolean;
  run: () => void;
}
/** the Apps menu's sections, in their order: the DNA apps, the RNA apps (a section without apps says they are in development) */
export type AppSection = 'dna' | 'rna';
const SECTIONS: { id: AppSection; title: string; note: string; color: string }[] = [
  { id: 'dna', title: 'DNA', note: 'structural variants, copy number', color: '#0f766e' },
  { id: 'rna', title: 'RNA', note: 'splicing, expression', color: '#7c3aed' },
];

export interface AppEntry {
  id: string;
  /** the section it is listed in: what it studies */
  section: AppSection;
  name: string;
  description: string;
  /** a glyph, and the gradient of its square */
  glyph: React.ReactNode; colors: [string, string];
  /** what it needs first (amber), or news (teal) */
  badge?: { text: string; tone: 'need' | 'new' };
  /** a line of state under the actions (patients loaded, a scan done) */
  status?: string;
  /** what the app holds (its last search, its patients…): a dot on its tile and on the Apps button, this in their tooltips */
  data?: string;
  actions: AppAction[];
}

/** the look of the DNA apps' squares, shared by their tiles and their pages' app bars */
export const APP_LOOK = { sv: { glyph: '🧬', colors: ['#7c3aed', '#4f46e5'] as [string, string] }, cnvs: { glyph: '▤', colors: ['#e11d48', '#be123c'] as [string, string] } };
/** an app's square in a page's app bar (as the Splicing signature's) */
export const AppMark = ({ glyph, colors }: { glyph: React.ReactNode; colors: [string, string] }) =>
  <span className="w-8 h-8 shrink-0 rounded-lg grid place-items-center text-[17px] text-white" style={{ background: `linear-gradient(135deg, ${colors[0]}, ${colors[1]})` }} aria-hidden="true">{glyph}</span>;

const LAST_KEY = 'sashimi.apps.last';
const readLast = () => { try { return localStorage.getItem(LAST_KEY); } catch { return null; } };
const writeLast = (id: string) => { try { localStorage.setItem(LAST_KEY, id); } catch { /* storage blocked */ } };

function Dots() {
  return (
    <span aria-hidden="true" className="grid grid-cols-3 gap-[3px]">
      {Array.from({ length: 9 }, (_, i) => <span key={i} className="w-[4px] h-[4px] rounded-[1px] bg-bar-text" />)}
    </span>
  );
}

export function AppsMenu({ apps }: { apps: AppEntry[] }) {
  const held = apps.filter(a => a.data);
  return (
    <Popover width={560} title={`Apps: the SV browser, the CNVs page (and its CNV screen), the Splicing signature${held.length ? `\nWith data: ${held.map(a => `${a.name} (${a.data})`).join('; ')}` : ''}`} label="Apps"
      buttonClass="inline-flex items-center justify-center w-8 h-8 rounded-lg border border-bar-line bg-bar-ctrl hover:bg-bar-line"
      button={<span className="relative"><Dots />{held.length > 0 && <span className="absolute -top-2 -right-2 w-2.5 h-2.5 rounded-full bg-orange-500 ring-2 ring-bar" data-apps-held aria-label="Apps with data" />}</span>}>
      {close => {
        const list = apps, last = list.find(a => a.id === readLast());
        const run = (a: AppEntry, act: AppAction) => { if (act.disabled) return; writeLast(a.id); close(); act.run(); };
        return (
          <div className="p-1.5" data-apps-menu>
            {(() => {
              const tile = (a: AppEntry) => {
                const main = a.actions.find(x => x.primary && !x.disabled);
                return (
                  <div key={a.id} data-app={a.id}
                    className={`relative flex flex-col items-center text-center rounded-[10px] border border-transparent px-2 pt-3 pb-2.5 ${main ? 'hover:bg-slate-50 hover:border-slate-200 cursor-pointer' : ''}`}
                    onClick={() => main && run(a, main)} title={`${main ? `${a.name}: ${main.title ?? main.label}` : a.name}${a.data ? `\n● ${a.data}` : ''}`}>
                    {a.data && <span className="absolute top-2 left-2 w-2.5 h-2.5 rounded-full bg-orange-500" data-app-held title={a.data} aria-label="Holds data" />}
                    {a.badge && <span className={`absolute top-1.5 right-1.5 text-[9.5px] font-bold rounded px-1.5 py-px ${a.badge.tone === 'need' ? 'bg-amber-50 text-amber-700' : 'bg-accent-50 text-accent-700'}`}>{a.badge.text}</span>}
                    <span className="w-11 h-11 rounded-xl grid place-items-center text-[21px] text-white mb-2 shadow-sm" style={{ background: `linear-gradient(135deg, ${a.colors[0]}, ${a.colors[1]})` }} aria-hidden="true"><span className={main ? 'app-ink' : undefined}>{a.glyph}</span></span>
                    <b className="text-[13px] text-slate-900">{a.name}</b>
                    <span className="text-[11px] leading-snug text-slate-500 mt-0.5">{a.description}</span>
                    {a.actions.length > 0 && (
                      <span className="mt-2 flex flex-wrap justify-center gap-1">
                        {a.actions.map(x => (
                          <button key={x.label} type="button" disabled={x.disabled} title={x.title} data-app-action={x.label}
                            onClick={e => { e.stopPropagation(); run(a, x); }}
                            className={`max-w-full truncate text-[11px] font-semibold rounded-md px-1.5 py-0.5 border disabled:opacity-40 disabled:cursor-default ${x.primary ? 'bg-accent-600 border-accent-600 text-white hover:bg-accent-700' : 'bg-white border-slate-200 text-accent-700 hover:bg-slate-50'}`}>
                            {x.label}
                          </button>
                        ))}
                      </span>
                    )}
                    {a.status && <span className="mt-1 text-[10.5px] text-slate-500">{a.status}</span>}
                  </div>
                );
              };
              return SECTIONS.map(sec => {
                const here = list.filter(a => a.section === sec.id);
                return (
                  <section key={sec.id} className="mb-2 last:mb-0" data-apps-section={sec.id}>
                    <div className="flex items-baseline gap-2 px-1 mb-1.5 pb-1 border-b border-slate-100">
                      <span className="text-[11px] font-extrabold tracking-[.1em] uppercase px-1.5 rounded text-white" style={{ background: sec.color }}>{sec.title}</span>
                      <span className="text-[11px] text-slate-500">{sec.note}</span>
                    </div>
                    {here.length
                      ? <div className="grid gap-2" style={{ gridTemplateColumns: `repeat(${Math.min(3, here.length)}, minmax(0, 1fr))` }}>{here.map(tile)}</div>
                      : <div className="flex items-center gap-3 mx-1 my-1 px-3 py-2.5 rounded-[10px] border border-dashed border-slate-300 bg-slate-50/60 text-slate-500" data-apps-soon={sec.id}>
                          <span className="w-9 h-9 rounded-xl grid place-items-center text-[17px] text-white opacity-70 shrink-0" style={{ background: sec.color }} aria-hidden="true">⚙</span>
                          <span className="text-[12px] leading-snug"><b className="text-slate-700">In development</b><br />{sec.title} apps will appear here.</span>
                        </div>}
                  </section>
                );
              });
            })()}
            <div className="mt-2 pt-2 px-1 border-t border-slate-100 flex justify-between text-[11px] text-slate-500">
              <span>A click on a tile opens it · Esc to close</span>
              {last && <span>Opened last: {last.name}</span>}
            </div>
          </div>
        );
      }}
    </Popover>
  );
}
