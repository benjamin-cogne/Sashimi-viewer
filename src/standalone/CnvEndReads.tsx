/**
 * The reads at one end of a CNV call, in the call view of the CNVs module: an instance of the reads viewer itself
 * (SashimiViewer: its own alignments, split reads, discordant pairs, arcs), without its header, on a few kb around the
 * breakpoint, with the scanned sample alone and the reads track on. Given to the module as a node by the scan's reads
 * source (cnvReads.ts): the module does not import the viewer. The viewer reads only its window (and what its own
 * margins add), and stops when the panel goes (another call).
 */
import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import SashimiViewer from '../components/SashimiViewer';
import type { LibraryType } from '../components/sashimi/types';
import type { LocalDataSource, LocalSample } from './localSource';

const BTN = 'h-[22px] min-w-[22px] px-1.5 rounded border border-slate-200 bg-white text-[11px] text-slate-700 hover:border-slate-300';
const fmt = (n: number) => Math.round(n).toLocaleString('en-US');
type GoTo = (locus: { chrom: string; start: number; end: number }, pad?: number) => void;

export function CnvEndReads({ ds, sample, build, type, id, title, chrom, center, half, mark, onOpen }: {
  ds: LocalDataSource; sample: LocalSample; build: string; type: LibraryType;
  /** unique on the page: the ids of this viewer's SVG clip paths start with it */
  id: string; title: string; chrom: string;
  /** 0-based position the panel opens on, ± `half` */
  center: number; half: number;
  /** pinned in the plot (1-based, inclusive): the breakpoint, or the call's end */
  mark: { start: number; end: number };
  /** the full viewer on the window shown here */
  onOpen?: (l: { chrom: string; start: number; end: number }) => void;
}) {
  const s0 = Math.max(1, center - half + 1), e0 = center + half;
  const nav = useRef<GoTo | null>(null);
  const types = useMemo(() => ({ [sample.id]: type }), [sample.id, type]);
  const onNav = useCallback((g: GoTo) => { nav.current = g; }, []);
  const [view, setView] = useState<{ start: number; end: number }>({ start: s0, end: e0 });
  const go = (a: number, b: number) => { const w = Math.max(100, Math.round(b - a)), s = Math.max(1, Math.round((a + b) / 2 - w / 2)); nav.current?.({ chrom, start: s, end: s + w - 1 }, 0); };
  const mid = (view.start + view.end) / 2, span = view.end - view.start + 1;
  // Ctrl / ⌘ + wheel or a pinch: the viewer's plot zooms on it (its own listener); elsewhere in the panel it does nothing, and never zooms the page
  const root = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const el = root.current; if (!el) return;
    const f = (e: WheelEvent) => { if ((e.ctrlKey || e.metaKey) && !e.defaultPrevented) e.preventDefault(); };
    el.addEventListener('wheel', f, { passive: false });
    return () => el.removeEventListener('wheel', f);
  }, []);
  return (
    <div ref={root} className="border border-slate-200 rounded-lg overflow-hidden bg-white min-w-0" data-cnv-end-reads={id}>
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1 px-2 py-1 bg-slate-50 border-b border-slate-200 text-[11px] text-slate-600">
        <span className="font-semibold text-slate-900">{title}</span>
        <span className="font-mono text-[10.5px] tabular-nums" data-cnv-end-locus>{chrom}:{fmt(view.start)}-{fmt(view.end)}</span>
        <span className="inline-flex gap-1 ml-auto">
          <button className={BTN} title="Zoom out" aria-label="Zoom out" onClick={() => go(mid - span, mid + span)}>⊖</button>
          <button className={BTN} title="Zoom in" aria-label="Zoom in" onClick={() => go(mid - span / 4, mid + span / 4)}>⊕</button>
          <button className={BTN} title="Left by half the window" aria-label="Pan left" onClick={() => go(view.start - span / 2, view.end - span / 2)}>←</button>
          <button className={BTN} title="Right by half the window" aria-label="Pan right" onClick={() => go(view.start + span / 2, view.end + span / 2)}>→</button>
          <button className={BTN} title="Back to the position the panel opened on" onClick={() => go(s0, e0 + 1)}>centre</button>
          {onOpen && <button className={BTN} title="Leave for the reads viewer on this window, with its toolbar (reads options, arcs panel, SV rebuild)" onClick={() => onOpen({ chrom, start: view.start, end: view.end })} data-cnv-end-open>viewer ›</button>}
        </span>
      </div>
      <div className="overflow-y-auto" style={{ maxHeight: 560 }}>
        <SashimiViewer key={id} bare idPrefix={`${id}-`} embedded hideSamplePicker dataSource={ds} darkMode={false} runId={0} onClose={() => {}}
          geneName={`${chrom}:${fmt(s0)}-${fmt(e0)}`} chrom={chrom} geneStart={s0} geneEnd={e0} sampleId={sample.id} sampleName={sample.name}
          initialView={{ start: s0, end: e0 }} initialMark={mark} initialReads build={build} sampleTypes={types}
          initialSettings={{ shownSamples: [sample.id], reads: true, readsSample: sample.id }}
          onNavigator={onNav} onStateChange={st => setView(v => (st.view.start !== v.start || st.view.end !== v.end ? { start: st.view.start, end: st.view.end } : v))} />
      </div>
    </div>
  );
}
