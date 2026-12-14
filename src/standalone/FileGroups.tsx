/**
 * The files loaded, summed up in the app bar: one pill per kind (each alignment format, the VCFs, the gene models, the
 * reference), e.g. "BAM · 6 samples · 4 DNA", "VCF · 2 files · 5 samples", whatever their number, instead of a chip per
 * file: counts, no names. A pill says at a glance what it holds (DNA / RNA counts, files still opening, warnings) and opens
 * the list of its files: each sample renamed in place (a click on its name), made primary, switched DNA / RNA or strand, its details opened,
 * removed; each VCF or gene file opened or removed. A long list has a filter.
 */
import type { SignalInfo } from './signal';
import { useState } from 'react';
import { Icon, Popover } from '../components/sashimi/controls';
import type { LibraryEvidence, StrandEvidence } from '../components/sashimi/types';
import { kindLabel } from './fileKinds';
import type { LocalSample } from './localSource';
import type { SampleLink } from '../components/sashimi/sampleLinks';

export interface VcfFileInfo { name: string; samples: string[]; mode: string; annotation?: string | null }
export interface AnnotFileInfo { file: string; format: string; genes: number; transcripts: number; contigs: string[]; unmatched: string[]; indexed?: { index: string; namesReady: boolean; namesRead: number; error?: string } | null }

export interface FileGroupsProps {
  samples: LocalSample[];
  /** the sample being renamed and its text (shared with the rest of the page) */
  renaming: { id: number; value: string } | null;
  setRenaming: (r: { id: number; value: string } | null) => void;
  renameSample: (id: number, name: string) => void;
  removeSample: (id: number) => void;
  makePrimary: (id: number) => void;
  cycleLibrary: (id: number) => void;
  cycleStrand: (id: number) => void;
  sampleDetails: (id: number) => void;
  libBadge: (lib: LibraryEvidence | undefined) => string;
  strandBadge: (e: StrandEvidence | undefined) => string;
  strandTitle: (e: StrandEvidence | undefined) => string;
  sizeLabel: (n: number) => string;
  vcfs: VcfFileInfo[]; vcfLoading: boolean; vcfDetails: (name: string) => void; removeVcf: (name: string) => void;
  annots: AnnotFileInfo[]; annotLoading: boolean; removeAnnotation: (file: string) => void;
  /** signal files (bedGraph, bigWig): a pill a format */
  signals: SignalInfo[]; signalLoading: boolean; removeSignal: (file: string) => void;
  /** the reference: its name and what it is, or null (the build's, from the network) */
  reference: { label: string; title: string } | null;
  /**
   * RNA-seq samples linked as the conditions of one analysis: a sample dragged onto another in the list is linked to it
   * (the one dropped on is the reference condition); each condition renamed, or unlinked, from its row.
   */
  links?: SampleLink[];
  link?: (sid: number, onto: number) => void;
  unlink?: (sid: number) => void;
  renameCondition?: (sid: number, text: string) => void;
}

const plural = (n: number, w: string) => `${n} ${w}${n === 1 ? '' : 's'}`;

/** the pills' tones on the dark app bar (also the CNVs page's technique pills) */
export const PILL_TONES = {
  accent: { pill: 'bg-accent-50 border-accent-200 text-slate-900 hover:border-accent-400', tag: 'bg-accent-600 text-white' },
  violet: { pill: 'bg-violet-50 border-violet-200 text-violet-950 hover:border-violet-400', tag: 'bg-violet-600 text-white' },
  sky: { pill: 'bg-sky-50 border-sky-200 text-sky-950 hover:border-sky-400', tag: 'bg-sky-600 text-white' },
  emerald: { pill: 'bg-emerald-50 border-emerald-200 text-emerald-950 hover:border-emerald-400', tag: 'bg-emerald-600 text-white' },
  amber: { pill: 'bg-amber-50 border-amber-200 text-amber-950 hover:border-amber-400', tag: 'bg-amber-600 text-white' },
};
/** a kind's pill: its tag, its summary, a caret; the list it opens */
function Group({ tag, tone, summary, title, width = 470, children, busy, warn, testId }: {
  tag: string; tone: keyof typeof PILL_TONES; summary: React.ReactNode; title: string; width?: number;
  children: (close: () => void) => React.ReactNode; busy?: boolean; warn?: boolean; testId: string;
}) {
  const tones = PILL_TONES[tone];
  return (
    <Popover width={width} title={title} label={`${tag} files`}
      buttonClass={`inline-flex items-center gap-1.5 h-7 pl-1 pr-2 rounded-full border text-[12.5px] whitespace-nowrap transition-colors ${warn ? 'bg-amber-50 border-amber-300 text-amber-950 hover:border-amber-500' : tones.pill}`}
      button={<span className="inline-flex items-center gap-1.5" data-file-group={testId}>
        <span className={`px-1.5 rounded-full text-[10.5px] font-bold tracking-wide leading-5 ${warn ? 'bg-amber-500 text-white' : tones.tag}`}>{tag}</span>
        {summary}
        {busy && <span className="inline-block w-2.5 h-2.5 rounded-full border-2 border-current border-t-transparent animate-spin opacity-70" aria-label="Opening" />}
        <span className="text-[10px] opacity-60" aria-hidden="true">▾</span>
      </span>}>
      {children}
    </Popover>
  );
}

const Head = ({ children, note }: { children: React.ReactNode; note?: React.ReactNode }) => (
  <div className="px-2 pt-1 pb-2 border-b border-slate-100 mb-1">
    <div className="text-[12.5px] font-semibold text-slate-900">{children}</div>
    {note && <div className="text-[11px] text-slate-500 mt-0.5">{note}</div>}
  </div>
);
const IconBtn = ({ onClick, title, children, danger }: { onClick: () => void; title: string; children: React.ReactNode; danger?: boolean }) => (
  <button type="button" onClick={e => { e.stopPropagation(); onClick(); }} title={title} aria-label={title}
    className={`w-6 h-6 grid place-items-center rounded-md text-slate-400 ${danger ? 'hover:text-red-600 hover:bg-red-50' : 'hover:text-accent-700 hover:bg-slate-100'}`}>{children}</button>
);

export function FileGroups(p: FileGroupsProps) {
  const [filter, setFilter] = useState('');
  // a sample dragged in the list (to be linked to the one it is dropped on), the row under it, a condition label being typed
  const [dragId, setDragId] = useState<number | null>(null);
  const [overId, setOverId] = useState<number | null>(null);
  const [condEdit, setCondEdit] = useState<{ id: number; value: string } | null>(null);
  const linkOf = (id: number) => p.links?.find(l => l.sampleIds.includes(id));
  const linkable = (s: LocalSample) => !!p.link && !s.pending && s.lib?.type !== 'dna';
  /** the list in its order, each analysis's conditions right after its reference (where the first of them stands) */
  const linkedOrder = (list: LocalSample[]) => {
    const out: LocalSample[] = [], done = new Set<number>();
    for (const s of list) {
      if (done.has(s.id)) continue;
      const l = linkOf(s.id), mine = l ? l.sampleIds.map(id => list.find(x => x.id === id)).filter((x): x is LocalSample => !!x) : [s];
      for (const m of mine) { out.push(m); done.add(m.id); }
    }
    return out;
  };
  const primaryId = p.samples[0]?.id;
  // the alignments by kind (BAM, CRAM, and the kinds registered by plugins), in the order first loaded
  const kinds = [...new Set(p.samples.map(s => s.kind))];
  const libCount = (list: LocalSample[]) => {
    const dna = list.filter(s => s.lib?.type === 'dna').length, rna = list.filter(s => s.lib?.type === 'rna').length;
    return { dna, rna, other: list.length - dna - rna };
  };
  const sampleRow = (s: LocalSample, close?: () => void) => {
    const primary = s.id === primaryId, editing = p.renaming?.id === s.id;
    const l = linkOf(s.id), ref = l?.sampleIds[0] === s.id, condition = l && !ref;
    const refName = l ? p.samples.find(x => x.id === l.sampleIds[0])?.name ?? '' : '';
    const label = l?.labels?.[String(s.id)] ?? s.name;
    const canDrag = linkable(s) && !editing && condEdit?.id !== s.id;
    const target = dragId != null && dragId !== s.id && linkable(s);
    return (
      <div key={s.id} data-file-row={s.name} data-linked={l ? (ref ? 'reference' : 'condition') : undefined}
        draggable={canDrag}
        onDragStart={e => { if (!canDrag) return; e.dataTransfer.setData('application/x-sashimi-sample', String(s.id)); e.dataTransfer.effectAllowed = 'link'; setDragId(s.id); }}
        onDragEnd={() => { setDragId(null); setOverId(null); }}
        onDragOver={e => { if (!target) return; e.preventDefault(); e.stopPropagation(); e.dataTransfer.dropEffect = 'link'; if (overId !== s.id) setOverId(s.id); }}
        onDragLeave={e => { if (overId === s.id && !(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node)) setOverId(null); }}
        onDrop={e => { e.preventDefault(); e.stopPropagation(); const from = dragId; setDragId(null); setOverId(null); if (from != null && target) p.link!(from, s.id); }}
        title={canDrag ? 'Drag it onto another RNA-seq sample to link them as conditions of one analysis (the one dropped on is the reference)' : undefined}
        className={`group relative flex items-center gap-1.5 px-2 py-1 rounded-lg ${condition ? 'ml-6 border-l-2 border-accent-300 rounded-l-none' : ''} ${overId === s.id ? 'bg-accent-100 ring-2 ring-accent-400' : primary ? 'bg-accent-50/70' : 'hover:bg-slate-50'} ${dragId === s.id ? 'opacity-50' : ''} ${canDrag ? 'cursor-grab active:cursor-grabbing' : ''}`}>
        {overId === s.id && <span className="absolute -top-2.5 right-2 px-1.5 rounded bg-accent-600 text-white text-[10px] font-semibold leading-4 pointer-events-none" data-link-drop>⛓ link as a condition of {l ? refName : s.name}</span>}
        <button type="button" onClick={() => !primary && p.makePrimary(s.id)} title={primary ? 'The primary sample: drawn first, its reads and variants by default' : 'Make it the primary sample'}
          className={`w-5 h-5 grid place-items-center rounded ${primary ? 'text-accent-600' : 'text-slate-300 hover:text-accent-600'}`} aria-label={primary ? 'primary sample' : 'make primary'}>
          <Icon name="star" size={13} />
        </button>
        <div className="flex-1 min-w-0">
          {editing ? (
            <input autoFocus value={p.renaming!.value} onChange={e => p.setRenaming({ id: s.id, value: e.target.value })}
              onBlur={() => p.renameSample(s.id, p.renaming!.value)}
              onKeyDown={e => { if (e.key === 'Enter') p.renameSample(s.id, p.renaming!.value); else if (e.key === 'Escape') p.setRenaming(null); }}
              className="w-full px-1.5 py-0.5 text-[12.5px] rounded border border-accent-300 bg-white text-slate-900 outline-none" title="Enter to confirm, Esc to cancel" aria-label="Sample name" />
          ) : (
            <button type="button" onClick={() => p.setRenaming({ id: s.id, value: s.name })} className="block w-full text-left min-w-0 rounded hover:bg-white/80 cursor-text"
              title={`${s.file.name} · ${s.embedded ? 'data embedded in this exported page' : p.sizeLabel(s.file.size)} · click to rename; ⓘ for its details (reference, tools, parameters)`}>
              <span className="block truncate text-[12.5px] font-medium text-slate-900">{s.name}</span>
              {s.name !== s.file.name && <span className="block truncate text-[10.5px] text-slate-400">{s.file.name}</span>}
            </button>
          )}
          {l && (condEdit?.id === s.id ? (
            <input autoFocus value={condEdit.value} onChange={e => setCondEdit({ id: s.id, value: e.target.value })} placeholder={s.name} data-condition-input
              onBlur={() => { p.renameCondition?.(s.id, condEdit.value); setCondEdit(null); }}
              onKeyDown={e => { if (e.key === 'Enter') { p.renameCondition?.(s.id, condEdit.value); setCondEdit(null); } else if (e.key === 'Escape') setCondEdit(null); }}
              className="mt-0.5 w-full px-1.5 py-0.5 text-[11px] rounded border border-accent-300 bg-white text-slate-900 outline-none" aria-label="Condition label" title="Enter to confirm, Esc to cancel; empty: the sample's name" />
          ) : (
            <button type="button" onClick={() => setCondEdit({ id: s.id, value: label })} data-condition={label}
              className="block max-w-full truncate text-left text-[10.5px] text-accent-700 hover:underline" title="The condition's label in the viewer (by default, the sample's name): click to rename it">
              ⛓ {ref ? `reference · ${l.sampleIds.length} conditions` : `condition of ${refName}`} · <b className="font-semibold">{label}</b>
            </button>
          ))}
        </div>
        {s.pending
          ? <span className="inline-block w-3 h-3 rounded-full border-2 border-accent-500 border-t-transparent animate-spin" title="Opening the file: reading its header and index…" />
          : <>
            <button type="button" onClick={() => p.cycleLibrary(s.id)} data-file-lib
              className={`px-1.5 rounded-md text-[10px] font-bold tracking-wide leading-5 ${s.lib?.type === 'dna' ? 'bg-slate-100 text-slate-700' : s.lib?.type === 'rna' ? 'bg-emerald-50 text-emerald-700' : 'bg-gray-100 text-gray-500'}`}
              title={`${s.lib?.type === 'dna' ? 'Genomic DNA' : s.lib?.type === 'rna' ? 'RNA-seq' : 'Library type not determined yet (treated as RNA)'} · ${s.lib?.note ?? 'decided from the header and the first gene opened'} · click to switch`}>
              {p.libBadge(s.lib)}
            </button>
            {s.lib?.type !== 'dna' && (
              <button type="button" onClick={() => p.cycleStrand(s.id)} title={p.strandTitle(s.lib?.strand)}
                className={`px-1.5 rounded-md text-[10px] font-bold tracking-wide leading-5 ${s.lib?.strand ? (s.lib.strand.call === 'unstranded' ? 'bg-gray-100 text-gray-500' : 'bg-violet-50 text-violet-700') : 'bg-gray-50 text-gray-400'}`}>
                {p.strandBadge(s.lib?.strand)}
              </button>
            )}
          </>}
        {s.asm && <span className="text-amber-600" title={s.asm.note}>⚠</span>}
        <span className="flex items-center opacity-60 group-hover:opacity-100">
          <IconBtn onClick={() => p.setRenaming({ id: s.id, value: s.name })} title="Rename">✎</IconBtn>
          {l && p.unlink && <IconBtn onClick={() => p.unlink!(s.id)} title={ref && l.sampleIds.length > 2 ? 'Unlink it from its analysis (the next condition becomes the reference)' : 'Unlink it from its analysis'}><span data-unlink>⛓̸</span></IconBtn>}
          {/* the details open over the page: the list closes first, so the dialog is not left behind it */}
          <IconBtn onClick={() => { close?.(); p.sampleDetails(s.id); }} title="Details: reference, tools, parameters">ⓘ</IconBtn>
          <IconBtn onClick={() => p.removeSample(s.id)} title="Remove" danger><Icon name="x" size={13} /></IconBtn>
        </span>
      </div>
    );
  };
  const filtered = <T,>(list: T[], key: (x: T) => string) => { const q = filter.trim().toLowerCase(); return q ? list.filter(x => key(x).toLowerCase().includes(q)) : list; };
  const filterBox = (n: number, what: string) => n > 8 && (
    <div className="px-2 pb-1.5">
      <input value={filter} onChange={e => setFilter(e.target.value)} placeholder={`Filter the ${n} ${what}…`} aria-label="Filter"
        className="w-full border border-slate-200 rounded-md px-2 py-1 text-[12px] bg-white outline-none focus:border-accent-300" />
    </div>
  );

  return (
    <>
      {kinds.map(kind => {
        const list = p.samples.filter(s => s.kind === kind), lc = libCount(list);
        const label = kindLabel(kind);
        return (
          <Group key={kind} testId={`kind:${kind}`} tag={label} tone="accent" width={Math.min(720, (typeof window !== 'undefined' ? window.innerWidth : 1200) - 32)} busy={list.some(s => s.pending)} warn={list.some(s => s.asm)}
            title={`${label}: ${plural(list.length, 'sample')} (${list.map(s => s.name).slice(0, 12).join(', ')}${list.length > 12 ? '…' : ''})${list.some(s => s.asm) ? ` · ${list.filter(s => s.asm).length} with a build warning (⚠ in the list)` : ''} · click to list, rename, make primary, remove`}
            summary={<>
              <span className="font-semibold">{plural(list.length, 'sample')}</span>
              {/* the DNA / RNA counts as large as the sample count, in the colours of the list's badges */}
              {lc.dna > 0 && <span className="px-1.5 rounded-md bg-slate-200/80 text-slate-800 text-[12.5px] font-bold leading-5" data-file-lib-count="dna">{lc.dna} DNA</span>}
              {lc.rna > 0 && <span className="px-1.5 rounded-md bg-emerald-100 text-emerald-800 text-[12.5px] font-bold leading-5" data-file-lib-count="rna">{lc.rna} RNA</span>}
            </>}>
            {close => (
              <div data-file-list={kind}>
                <Head note={<>★ the primary sample (drawn first), a click on another star makes it primary · a click on a name renames it · DNA / RNA and the strand: a click switches them · ⓘ details</>}>
                  {label} · {plural(list.length, 'sample')}{lc.dna || lc.rna ? <span className="font-normal text-slate-500"> · {[lc.dna && `${lc.dna} DNA`, lc.rna && `${lc.rna} RNA`, lc.other && `${lc.other} undetermined`].filter(Boolean).join(', ')}</span> : null}
                </Head>
                {filterBox(list.length, 'samples')}
                <div className="max-h-[60vh] overflow-y-auto space-y-0.5">{filtered(linkedOrder(list), s => `${s.name} ${s.file.name}`).map(s => sampleRow(s, close))}</div>
                {p.link && list.filter(linkable).length > 1 && <div className="px-2 pt-1.5 text-[11px] text-slate-500" data-link-hint>⛓ Drag an RNA-seq sample onto another to link them as conditions of one analysis (the one dropped on is the reference). Linked samples are drawn together, and their junctions are judged against the samples outside the analysis.</div>}
              </div>
            )}
          </Group>
        );
      })}
      {(p.vcfs.length > 0 || p.vcfLoading) && (() => {
        const n = p.vcfs.reduce((t, v) => t + v.samples.length, 0);
        return (
          <Group testId="vcf" tag="VCF" tone="violet" busy={p.vcfLoading}
            title={`Variants: ${plural(p.vcfs.length, 'file')}${n ? `, ${plural(n, 'sample')}` : ''} · click to list them`}
            summary={<span className="font-semibold">{plural(p.vcfs.length, 'file')}{n ? <span className="font-normal text-[11px] text-violet-700"> · {plural(n, 'sample')}</span> : null}</span>}>
            {() => (
              <div data-file-list="vcf">
                <Head note="Each file's samples are a track each under the transcript; click a file for its header, samples and annotation">Variants · {plural(p.vcfs.length, 'file')}{n ? ` · ${plural(n, 'sample')}` : ''}</Head>
                {filterBox(p.vcfs.length, 'files')}
                <div className="max-h-[60vh] overflow-y-auto space-y-0.5">
                  {filtered(p.vcfs, v => `${v.name} ${v.samples.join(' ')}`).map(v => (
                    <div key={v.name} data-file-row={v.name} className="group flex items-center gap-2 px-2 py-1 rounded-lg hover:bg-slate-50">
                      <button type="button" onClick={() => p.vcfDetails(v.name)} className="flex-1 min-w-0 text-left" title={`${v.name}: click for its header, samples and annotation`}>
                        <span className="block truncate text-[12.5px] font-medium text-slate-900">{v.name}</span>
                        <span className="block truncate text-[10.5px] text-slate-500">{v.samples.length ? `${plural(v.samples.length, 'sample')}: ${v.samples.slice(0, 6).join(', ')}${v.samples.length > 6 ? '…' : ''}` : 'sites only'} · {v.mode === 'whole' ? 'read whole' : `indexed (${v.mode === 'csi' ? 'CSI' : 'tabix'})`}{v.annotation ? ` · ${v.annotation}` : ''}</span>
                      </button>
                      <span className="flex items-center opacity-60 group-hover:opacity-100">
                        <IconBtn onClick={() => p.vcfDetails(v.name)} title="Details: header, samples, annotation">ⓘ</IconBtn>
                        <IconBtn onClick={() => p.removeVcf(v.name)} title="Remove these variants" danger><Icon name="x" size={13} /></IconBtn>
                      </span>
                    </div>
                  ))}
                  {p.vcfLoading && <div className="px-2 py-1 text-[12px] text-violet-700 animate-pulse">reading variants…</div>}
                </div>
              </div>
            )}
          </Group>
        );
      })()}
      {(['bedgraph', 'bigwig'] as const).map(fmt => {
        const list = p.signals.filter(s => s.format === fmt);
        if (!list.length && !(p.signalLoading && fmt === 'bedgraph' && !p.signals.length)) return null;
        const tag = fmt === 'bigwig' ? 'BIGWIG' : 'BEDGRAPH';
        return (
          <Group key={fmt} testId={fmt} tag={tag} tone="amber" busy={p.signalLoading}
            title={fmt === 'bigwig' ? `Signal tracks (bigWig): ${plural(list.length, 'file')} · click to list them` : `bedGraph samples: ${plural(list.length, 'sample')}, each drawn with the samples · click to list them`}
            summary={<span className="font-semibold">{plural(list.length, fmt === 'bigwig' ? 'file' : 'sample')}<span className="font-normal text-[11px] text-amber-800"> · {[...new Set(list.map(s => s.profile.kind))].join(', ')}</span></span>}>
            {() => (
              <div data-file-list={fmt}>
                <Head note={fmt === 'bigwig' ? "Each file is a track under the gene model, its kind of data and its scale told from its values" : "Each file is a sample, drawn with the samples in a sample's colour: its kind of data and its scale told from its values (a track line's viewLimits wins)"}>{fmt === 'bigwig' ? 'bigWig' : 'bedGraph'} · {plural(list.length, fmt === 'bigwig' ? 'file' : 'sample')}</Head>
                {filterBox(list.length, 'files')}
                <div className="max-h-[60vh] overflow-y-auto space-y-0.5">
                  {filtered(list, s => `${s.file} ${s.profile.label}`).map(s => (
                    <div key={s.file} data-file-row={s.file} className="group flex items-center gap-2 px-2 py-1 rounded-lg hover:bg-slate-50"
                      title={`${s.file}\n${s.profile.label}: ${s.profile.why}\nvalues ${s.stats.min.toPrecision(3)} to ${s.stats.max.toPrecision(3)}, median ${s.stats.median.toPrecision(3)}`}>
                      <span className="flex-1 min-w-0">
                        <span className="block truncate text-[12.5px] font-medium text-slate-900">{s.track.name || s.file}</span>
                        <span className="block truncate text-[10.5px] text-slate-500">
                          {s.profile.label} · {s.profile.fixed ? `scale ${s.profile.fixed[0]} to ${s.profile.fixed[1]}` : s.profile.diverging ? 'scale ± the view\'s largest' : 'scale 0 to the view\'s largest'}
                          {' · '}{s.mode === 'whole' ? `read whole, ${(s.intervals ?? 0).toLocaleString('en-US')} intervals` : s.mode === 'tabix' ? 'indexed (tabix)' : 'bigWig, zoom levels'}{s.track.name ? ` · ${s.file}` : ''}
                        </span>
                      </span>
                      <span className="flex items-center opacity-60 group-hover:opacity-100">
                        <IconBtn onClick={() => p.removeSignal(s.file)} title="Remove this signal track" danger><Icon name="x" size={13} /></IconBtn>
                      </span>
                    </div>
                  ))}
                  {p.signalLoading && <div className="px-2 py-1 text-[12px] text-amber-800 animate-pulse">reading signal…</div>}
                </div>
              </div>
            )}
          </Group>
        );
      })}
      {(p.annots.length > 0 || p.annotLoading) && (
        <Group testId="genes" tag="GENES" tone="sky" busy={p.annotLoading || p.annots.some(a => a.indexed && !a.indexed.namesReady && !a.indexed.error)} warn={p.annots.some(a => a.unmatched.length > 0)}
          title={`Gene models: ${plural(p.annots.length, 'file')} · click to list them`}
          summary={<span className="font-semibold">{plural(p.annots.length, 'file')}<span className="font-normal text-[11px] opacity-75"> · {p.annots.reduce((t, a) => t + a.genes, 0).toLocaleString('en-US')} genes</span></span>}>
          {() => (
            <div data-file-list="genes">
              <Head note="On a human build their genes come before RefSeq's">Gene models · {plural(p.annots.length, 'file')}</Head>
              <div className="max-h-[60vh] overflow-y-auto space-y-0.5">
                {p.annots.map(a => {
                  const off = a.unmatched.length > 0;
                  return (
                    <div key={a.file} data-file-row={a.file} className="group flex items-center gap-2 px-2 py-1 rounded-lg hover:bg-slate-50">
                      <div className="flex-1 min-w-0">
                        <div className="truncate text-[12.5px] font-medium text-slate-900">{a.file}</div>
                        <div className={`truncate text-[10.5px] ${off ? 'text-amber-700' : 'text-slate-500'}`}>
                          {a.format.toUpperCase()} · {a.genes.toLocaleString('en-US')} genes, {a.transcripts.toLocaleString('en-US')} transcripts
                          {a.indexed ? (a.indexed.namesReady ? ' · indexed' : a.indexed.error ? ' · names failed' : ` · names ${Math.round(100 * a.indexed.namesRead)} %`) : ''}
                          {off ? ` · ${a.unmatched.length === a.contigs.length ? 'no' : a.unmatched.length} sequence name${a.unmatched.length === 1 ? '' : 's'} not in the reference` : ''}
                        </div>
                      </div>
                      <span className="flex items-center opacity-60 group-hover:opacity-100">
                        <IconBtn onClick={() => p.removeAnnotation(a.file)} title="Remove these gene models" danger><Icon name="x" size={13} /></IconBtn>
                      </span>
                    </div>
                  );
                })}
                {p.annotLoading && <div className="px-2 py-1 text-[12px] text-sky-700 animate-pulse">reading gene models…</div>}
              </div>
            </div>
          )}
        </Group>
      )}
      {p.reference && (
        <Group testId="ref" tag="REF" tone="emerald" width={380} title={p.reference.title}
          summary={<span className="font-semibold max-w-[180px] truncate">{p.reference.label}</span>}>
          {() => (
            <div data-file-list="ref">
              <Head>Reference</Head>
              <div className="px-2 py-1 text-[12px] text-slate-700">{p.reference!.title}</div>
            </div>
          )}
        </Group>
      )}
    </>
  );
}
