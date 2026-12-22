/**
 * The home page: what can be dropped, and what is new in the release. The release is drawn as threads: they leave it
 * twisted together, a lane per group, and each ends in the bubble of its feature, so a bundle thins as its features are
 * reached. The feature chosen is lit from the release to its bubble, and shown below with a picture of the viewer.
 */
import { useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import type { CSSProperties, KeyboardEvent as ReactKeyboardEvent } from 'react';
import { FEATURES, FORMATS, GROUPS, RELEASE, homeShot, type HomeFeature } from './homeFeatures';
import './home.css';

const RELEASES_URL = 'https://github.com/benjamin-cogne/Sashimi-viewer/releases';
const N = FEATURES.length;
const color = (c: string) => ({ '--c': c }) as CSSProperties;
const groupOf = (f: HomeFeature) => GROUPS.find(g => g.name === f.group)!;

// ── the threads ──────────────────────────────────────────────────────────────
const H = 268, HUB = [92, 126], LANES = [36, 94, 156, 216], FAN = [140, 320], FIRST = 440, MARGIN = 96;
/** where the bubbles stand along each lane, 0-1; the first lane ends with the apps to come */
const AT = [[.02, .28, .51], [.12, .38, .635, .91], [0, .25, .5, .75, 1], [.15]];
const ease = (v: number) => { const u = Math.max(0, Math.min(1, v)); return u * u * u * (u * (6 * u - 15) + 10); };
const laneY = (g: number, x: number) => { const f = ease((x - FAN[0]) / (FAN[1] - FAN[0])); return HUB[1] + (LANES[g] - HUB[1]) * f + f * 4 * Math.sin(x / 105 + g * 1.9); };
/** the k-th of n threads of a lane, up to x = end, where it has left the twist: a point every 6 px */
function threadPath(g: number, k: number, n: number, end: number): string {
  let d = '';
  for (let x = HUB[0]; ; x += 6) {
    const X = Math.min(x, end), amp = n < 2 ? 0 : 6.5 * ease((end - X) / 70) * ease((X - HUB[0]) / 60);
    d += `${d ? 'L' : 'M'}${X.toFixed(1)} ${(laneY(g, X) + amp * Math.sin(X / 27 + 2 * Math.PI * k / n)).toFixed(1)}`;
    if (X === end) return d;
  }
}
interface Thread { feature: number | null; lane: number; x: number; y: number; d: string }
function layThreads(width: number): Thread[] {
  return GROUPS.flatMap((g, lane) => {
    const own: (number | null)[] = FEATURES.flatMap((f, i) => (f.group === g.name ? [i] : []));
    if (lane === 0) own.push(null);
    return own.map((feature, k) => { const x = FIRST + (width - FIRST - MARGIN) * AT[lane][k]; return { feature, lane, x, y: laneY(lane, x), d: threadPath(lane, k, own.length, x) }; });
  });
}

/** the pictures of a feature; the phone's in its case */
function Shots({ f }: { f: HomeFeature }) {
  return <>{f.shots.map((s, i) => {
    if ('src' in s) return <img key={i} className="hp-img" src={s.src} alt={f.title} />;
    const svg = <span key={i} className="hp-svg" role="img" aria-label={f.title} dangerouslySetInnerHTML={{ __html: homeShot(s.svg) }} />;
    return f.group !== 'Everywhere' ? svg : (
      <span key={i} className="hp-phone">
        <span className="hp-phone-bar"><span>NM_007294.4:c.181T&gt;G</span><b>Go</b></span>
        <span className="hp-phone-card"><em>BRCA1</em><b>c.181T&gt;G</b><small>NC_000017.11:g.43106487A&gt;C</small></span>
        {svg}
      </span>
    );
  })}</>;
}

/** a feature at full size, all its points */
function FullView({ at, go, onClose }: { at: number; go: (i: number) => void; onClose: () => void }) {
  const f = FEATURES[at], box = useRef<HTMLDivElement>(null), next = useRef<HTMLButtonElement>(null);
  useEffect(() => {
    const opener = document.activeElement as HTMLElement | null, overflow = document.documentElement.style.overflow;
    document.documentElement.style.overflow = 'hidden'; next.current?.focus({ preventScroll: true });
    return () => { document.documentElement.style.overflow = overflow; opener?.focus({ preventScroll: true }); };
  }, []);
  useEffect(() => {
    const key = (e: KeyboardEvent) => {
      if (e.key === 'Escape') onClose();
      else if (e.key === 'ArrowRight') go(at + 1);
      else if (e.key === 'ArrowLeft') go(at - 1);
      else if (e.key === 'Tab') { // the focus stays in the dialog
        const b = [...box.current!.querySelectorAll('button')], i = b.indexOf(document.activeElement as HTMLButtonElement);
        e.preventDefault(); b[(i + (e.shiftKey ? -1 : 1) + b.length) % b.length].focus();
      }
    };
    window.addEventListener('keydown', key);
    return () => window.removeEventListener('keydown', key);
  }, [at, go, onClose]);
  return (
    <div className="hp-over" onMouseDown={e => { if (e.target === e.currentTarget) onClose(); }}>
      <div ref={box} className="hp-full" role="dialog" aria-modal="true" aria-label={f.title} style={color(groupOf(f).tone)} data-home-full>
        <div className="hp-full-head"><span className="hp-tag">{f.group}</span><h3>{f.title}</h3><button type="button" onClick={onClose} aria-label="Close" title="Close (Esc)">×</button></div>
        <div className={`hp-full-shots ${f.shots.length > 1 ? 'two' : ''}`}><Shots f={f} /></div>
        <div className="hp-full-text">
          <p>{f.lede}</p>
          <ul>{f.points.map(p => <li key={p}>{p}</li>)}</ul>
          <div><b>How to start</b>{f.start}{f.note && <small>{f.note}</small>}</div>
        </div>
        <div className="hp-full-foot">
          <span>{at + 1} / {N}</span>
          <button type="button" onClick={() => go(at - 1)} aria-label="Previous feature">←</button>
          <button type="button" ref={next} className="go" onClick={() => (at === N - 1 ? onClose() : go(at + 1))}>{at === N - 1 ? 'Done' : `Next: ${FEATURES[at + 1].label} →`}</button>
        </div>
      </div>
    </div>
  );
}

export function HomePage({ ready, onAddFiles, openApp }: {
  /** the files already added, in words; null: none */
  ready: string | null;
  onAddFiles: () => void;
  /** opens one of the apps; null: this build has none */
  openApp: ((app: 'sv' | 'cnvs') => void) | null;
}) {
  const [at, setAt] = useState(0), [full, setFull] = useState(false), [over, setOver] = useState(false), [width, setWidth] = useState(1140);
  const flow = useRef<HTMLDivElement>(null), scroll = useRef<HTMLDivElement>(null), moved = useRef(false);
  const f = FEATURES[at], tone = groupOf(f).tone;
  useLayoutEffect(() => {
    const el = flow.current!, read = () => setWidth(el.clientWidth);
    read();
    const o = new ResizeObserver(read); o.observe(el);
    return () => o.disconnect();
  }, []);
  const threads = useMemo(() => layThreads(width), [width]);
  const lit = threads.find(t => t.feature === at)!;
  const go = useMemo(() => (i: number) => { moved.current = true; setAt((i + N) % N); }, []);
  const closeFull = useMemo(() => () => setFull(false), []);
  // the bubble chosen comes to the middle where the threads are wider than the page
  useEffect(() => { if (moved.current) scroll.current!.scrollTo({ left: lit.x - scroll.current!.clientWidth / 2, behavior: 'smooth' }); }, [at]); // eslint-disable-line react-hooks/exhaustive-deps
  // files held over the page: the formats, over it all (the page itself takes the drop)
  useEffect(() => {
    let held = 0;
    const files = (e: DragEvent) => !!e.dataTransfer?.types.includes('Files');
    const enter = (e: DragEvent) => { if (files(e)) { held++; setOver(true); } };
    const leave = (e: DragEvent) => { if (files(e) && --held <= 0) { held = 0; setOver(false); } };
    const end = () => { held = 0; setOver(false); };
    window.addEventListener('dragenter', enter); window.addEventListener('dragleave', leave); window.addEventListener('drop', end, true);
    return () => { window.removeEventListener('dragenter', enter); window.removeEventListener('dragleave', leave); window.removeEventListener('drop', end, true); };
  }, []);
  const onKey = (e: ReactKeyboardEvent) => {
    const d = e.key === 'ArrowRight' ? 1 : e.key === 'ArrowLeft' ? -1 : 0;
    if (!d) return;
    e.preventDefault(); go(at + d);
    flow.current!.querySelector<HTMLElement>(`[data-home-feature="${(at + d + N) % N}"]`)?.focus({ preventScroll: true });
  };

  return (
    <div className="hp" data-home>
      <section className="hp-drop" aria-label="Open files">
        <svg className="hp-drop-mark" viewBox="0 0 48 36" aria-hidden="true"><path d="M7 27C11 2 37 2 41 27" stroke="#5eead4" strokeDasharray="5 5" /><path d="M24 12v15m-6-6 6 6 6-6" stroke="#0f766e" /><path d="M2 32h10M36 32h10" stroke="#14233d" strokeWidth="5" strokeLinecap="butt" /></svg>
        <div className="hp-drop-text">
          <h2>{ready ? `${ready} ready` : 'Drop your files anywhere'}</h2>
          {ready ? <p>Type a gene or a locus above, then press Open</p>
            : <p tabIndex={0} className="hp-has-tip">🔒 They stay on your computer<span className="hp-tip"><b>Read in the browser, never uploaded</b>Annotation services (UCSC, Ensembl, gnomAD…) receive only the gene, position or variant asked. A browser dialog that speaks of “uploading” a folder only asks whether this page may read it.</span></p>}
        </div>
        <ul>{FORMATS.map(x => <li key={x.chip} tabIndex={0} className="hp-has-tip" style={color(x.color)}>{x.chip}<span className="hp-tip"><b>{x.name}</b><code>{x.ext}</code>{x.what}</span></li>)}</ul>
        <button type="button" className="hp-add" onClick={onAddFiles}>+ Add files</button>
      </section>

      <section className="hp-new" aria-label={`New in ${RELEASE}`} style={color(tone)}>
        <div className="hp-scroll" ref={scroll}>
          <div className="hp-flow" ref={flow} role="tablist" aria-label="New features" onKeyDown={onKey}>
            <svg viewBox={`0 0 ${width} ${H}`} width={width} height={H} aria-hidden="true">
              <defs>
                {GROUPS.map((g, i) => <linearGradient key={g.name} id={`hp-g${i}`} gradientUnits="userSpaceOnUse" x1={HUB[0]} x2={340}><stop stopColor="#e8f3ff" /><stop offset="1" stopColor={g.glow} /></linearGradient>)}
                <filter id="hp-blur" x="-5%" y="-60%" width="110%" height="220%"><feGaussianBlur stdDeviation="5" /></filter>
              </defs>
              {threads.map((t, i) => <path key={i} className={`hp-thread ${t.feature == null ? 'later' : ''}`} data-thread={t.feature ?? undefined} d={t.d} stroke={`url(#hp-g${t.lane})`} pathLength={1} style={{ animationDelay: `${i * 25}ms` }} />)}
              {GROUPS.map((g, i) => <text key={g.name} x={FAN[1] - 34} y={laneY(i, FAN[1]) - 15} fill={g.glow}>{g.name}</text>)}
              <g key={at} className={moved.current ? 'hp-lit run' : 'hp-lit'}><path className="halo" d={lit.d} stroke={groupOf(f).glow} filter="url(#hp-blur)" /><path className="core" d={lit.d} pathLength={1} /></g>
            </svg>
            <div className="hp-hub" aria-hidden="true"><span>new in</span><b>{RELEASE}</b></div>
            {threads.map(t => { const i = t.feature, style = { left: t.x, top: t.y, ...color(GROUPS[t.lane].glow) };
              if (i == null) return <div key="later" className="hp-bubble later" style={style}><span className="o" /><span className="lb">More to come</span></div>;
              const x = FEATURES[i];
              return (
                <button key={i} type="button" role="tab" id={`hp-tab-${i}`} aria-selected={i === at} aria-controls="hp-stage" tabIndex={i === at ? 0 : -1} data-home-feature={i} className={`hp-bubble ${i === at ? 'on' : ''}`} style={style} onClick={() => go(i)}>
                  <span className="o"><svg viewBox="0 0 24 24" aria-hidden="true"><path d={x.icon} /></svg></span>
                  <span className="lb">{x.label}{x.improved && <small>improved</small>}</span>
                </button>
              ); })}
            <a className="hp-log" href={RELEASES_URL} target="_blank" rel="noopener noreferrer">Full changelog →</a>
          </div>
        </div>
        <div className="hp-stage" id="hp-stage" role="tabpanel" aria-labelledby={`hp-tab-${at}`}>
          <div key={`t${at}`} className={`hp-say ${moved.current ? 'in' : ''}`}>
            <span className="hp-tag">{f.group}</span>
            <h2>{f.title}</h2><p>{f.lede}</p>
            <ul>{f.points.slice(0, 3).map(p => <li key={p}>{p}</li>)}</ul>
            <div className="how">{f.start}</div>
            <div className="act">
              <button type="button" className="go" onClick={() => go(at + 1)}>{at === N - 1 ? 'Back to the first' : `Next: ${FEATURES[at + 1].label}`}</button>
              {f.app && openApp && <button type="button" onClick={() => openApp(f.app!)} data-home-app={f.app}>Open it</button>}
              <button type="button" onClick={() => setFull(true)}>Full view</button>
            </div>
          </div>
          <button key={`v${at}`} type="button" className={`hp-view ${f.shots.length > 1 ? 'two' : ''} ${moved.current ? 'in' : ''}`} onClick={() => setFull(true)} aria-label={`${f.title}: full view`}><Shots f={f} /></button>
        </div>
      </section>
      {full && <FullView at={at} go={go} onClose={closeFull} />}
      {over && <div className="hp-dropping" aria-hidden="true"><div><h2>Drop to open</h2><div>{FORMATS.map(x => <span key={x.name} style={color(x.color)}><b>{x.name}</b><code>{x.ext}</code><small>{x.what}</small></span>)}</div></div></div>}
    </div>
  );
}
