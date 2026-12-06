/**
 * The Apps launcher of the app bar: a 9-dot button opening a grid of the page's applications (the SV browser, the CNVs
 * page, the CNV screen, the repeat inspector, and those to come). Each tile has its icon, name and one line of what it
 * does, a badge when it needs something first, and actions that use what is open (the view, the samples, the repeat
 * loci in view). A click on the tile runs its first action; the app opened last is remembered in this browser.
 */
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
export interface AppEntry {
  id: string;
  name: string;
  description: string;
  /** a glyph, and the gradient of its square */
  glyph: string; colors: [string, string];
  /** what it needs first (amber), or news (teal) */
  badge?: { text: string; tone: 'need' | 'new' };
  /** a line of state under the actions (patients loaded, a scan done) */
  status?: string;
  actions: AppAction[];
}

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

export function AppsMenu({ apps }: { apps: () => AppEntry[] }) {
  return (
    <Popover width={560} title="Apps: the SV browser, the CNVs page, the CNV screen, the repeat inspector…" label="Apps"
      buttonClass="inline-flex items-center justify-center w-8 h-8 rounded-lg border border-bar-line bg-bar-ctrl hover:bg-bar-line"
      button={<Dots />}>
      {close => {
        const list = apps(), last = list.find(a => a.id === readLast());
        const run = (a: AppEntry, act: AppAction) => { if (act.disabled) return; writeLast(a.id); close(); act.run(); };
        return (
          <div className="p-1.5" data-apps-menu>
            <div className="text-[10.5px] font-bold tracking-[.08em] uppercase text-slate-500 px-1 mb-2">Apps</div>
            <div className="grid grid-cols-3 gap-2">
              {list.map(a => {
                const main = a.actions.find(x => x.primary && !x.disabled);
                return (
                  <div key={a.id} data-app={a.id}
                    className={`relative flex flex-col items-center text-center rounded-[10px] border border-transparent px-2 pt-3 pb-2.5 ${main ? 'hover:bg-slate-50 hover:border-slate-200 cursor-pointer' : ''}`}
                    onClick={() => main && run(a, main)} title={main ? `${a.name}: ${main.title ?? main.label}` : a.name}>
                    {a.badge && <span className={`absolute top-1.5 right-1.5 text-[9.5px] font-bold rounded px-1.5 py-px ${a.badge.tone === 'need' ? 'bg-amber-50 text-amber-700' : 'bg-accent-50 text-accent-700'}`}>{a.badge.text}</span>}
                    <span className="w-11 h-11 rounded-xl grid place-items-center text-[21px] text-white mb-2 shadow-sm" style={{ background: `linear-gradient(135deg, ${a.colors[0]}, ${a.colors[1]})` }} aria-hidden="true">{a.glyph}</span>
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
              })}
              <div className="flex flex-col items-center text-center px-2 pt-3 pb-2.5 opacity-50" data-app="more">
                <span className="w-11 h-11 rounded-xl grid place-items-center text-[21px] text-slate-500 bg-slate-200 mb-2" aria-hidden="true">＋</span>
                <b className="text-[13px] text-slate-700">More soon</b>
                <span className="text-[11px] text-slate-500 mt-0.5">New apps appear here</span>
              </div>
            </div>
            <div className="mt-2 pt-2 px-1 border-t border-slate-100 flex justify-between text-[11px] text-slate-500">
              <span>A click on a tile opens it · Esc closes</span>
              {last && <span>Opened last: {last.name}</span>}
            </div>
          </div>
        );
      }}
    </Popover>
  );
}
