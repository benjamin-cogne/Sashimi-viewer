import { useEffect, useMemo, useRef, useState } from 'react';
import { rc } from './vcfConsequence';

/** A VCF allele: 1-based position, reference and alternate bases on the + strand (an indel carries its anchor base). */
export interface EditAllele { pos: number; ref: string; alt: string }
/** The names of an allele, as the variant panel gives them. */
export interface AlleleNames { g?: string; c?: string; p?: string; term?: string }

type Choice = { kind: 'sub'; base: string } | { kind: 'del' } | { kind: 'dup' } | { kind: 'ins' } | { kind: 'delins' };

interface Props {
  chrom: string;
  /** the selected reference stretch, 0-based [start, end) */
  start: number;
  end: number;
  /** where it opens, in the plot's coordinates */
  x: number;
  y: number;
  maxX: number;
  /** + strand reference bases [a, b), null where they are not read */
  refAt: (a: number, b: number) => string | null;
  /** the transcript shown is on the minus strand: typed bases may be given on it */
  minus: boolean;
  /** the axis is flipped (a minus-strand gene drawn 5′→3′): an insertion *after* the selection lies on its genomic left */
  reverse: boolean;
  describe: (a: EditAllele) => AlleleNames;
  /** adds the allele as a known variant; resolves to an error message, or null */
  onAdd?: (a: EditAllele) => Promise<string | null>;
  onClose: () => void;
}

const BASES = ['A', 'C', 'G', 'T'];

/**
 * The variant editor of a selected reference stretch (right click on the bases): a substitution, a deletion, a
 * duplication, an insertion after it or a deletion-insertion, built as a VCF allele from the reference, named as the
 * variant panel names alleles (g., c., p.) and added to the known variants.
 */
export default function VariantEditor({ chrom, start, end, x, y, maxX, refAt, minus, reverse, describe, onAdd, onClose }: Props) {
  const ref = (refAt(start, end) ?? '').toUpperCase();
  const n = end - start;
  const [choice, setChoice] = useState<Choice | null>(null);
  const [typed, setTyped] = useState('');
  /** the typed bases are read on the transcript's strand (a minus-strand gene), else on the genome's + strand */
  const [onTx, setOnTx] = useState(minus);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [added, setAdded] = useState<string | null>(null);
  const box = useRef<HTMLDivElement>(null);
  useEffect(() => { setChoice(null); setTyped(''); setError(null); setAdded(null); }, [start, end]);
  useEffect(() => {
    const key = (e: KeyboardEvent) => { if (e.key === 'Escape') onClose(); };
    window.addEventListener('keydown', key);
    return () => window.removeEventListener('keydown', key);
  }, [onClose]);

  const bases = typed.toUpperCase().replace(/[^ACGTN]/g, '');
  const plus = onTx && minus ? rc(bases) : bases;
  /** the VCF allele of the choice, null while it is incomplete */
  const allele = useMemo((): EditAllele | null => {
    if (!choice || !/^[ACGTN]+$/.test(ref) || ref.length !== n) return null;
    const last = ref[n - 1];
    switch (choice.kind) {
      case 'sub': return { pos: start + 1, ref, alt: choice.base };
      case 'del': {
        const anchor = (refAt(start - 1, start) ?? '').toUpperCase();
        return /^[ACGTN]$/.test(anchor) ? { pos: start, ref: anchor + ref, alt: anchor } : null;
      }
      case 'dup': return { pos: end, ref: last, alt: last + ref };
      case 'ins': {
        if (!plus) return null;
        if (!reverse) return { pos: end, ref: last, alt: last + plus };
        // after it on screen, 5′→3′ on the transcript: before it on the genome, anchored on the base before
        const anchor = (refAt(start - 1, start) ?? '').toUpperCase();
        return /^[ACGTN]$/.test(anchor) ? { pos: start, ref: anchor, alt: anchor + plus } : null;
      }
      case 'delins': return plus && plus !== ref ? { pos: start + 1, ref, alt: plus } : null;
    }
  }, [choice, ref, n, start, end, plus, refAt, reverse]);
  const names = allele ? describe(allele) : null;

  const add = async () => {
    if (!allele || !onAdd) return;
    setBusy(true); setError(null);
    const err = await onAdd(allele);
    setBusy(false);
    if (err) setError(err);
    else { setAdded(names?.c ?? names?.g ?? `${chrom}-${allele.pos}-${allele.ref}-${allele.alt}`); setChoice(null); setTyped(''); }
  };
  const pos = (p: number) => p.toLocaleString('en-US');
  const btn = (on: boolean) => `rounded px-1.5 py-0.5 font-semibold border ${on ? 'border-violet-600 bg-violet-600 text-white' : 'border-slate-300 bg-white text-slate-700 hover:bg-violet-50'}`;
  const W = 420;
  const shownRef = ref.length > 30 ? `${ref.slice(0, 12)}…${ref.slice(-12)}` : ref;

  return (
    <div ref={box} data-variant-editor="" role="dialog" aria-label="Create a variant"
      className="absolute z-30 rounded-lg border border-violet-300 bg-white p-2 text-[11.5px] shadow-xl space-y-1.5"
      style={{ left: Math.max(0, Math.min(x + 8, maxX - W - 4)), top: y + 8, width: W }}
      onMouseDown={e => e.stopPropagation()} onClick={e => e.stopPropagation()} onContextMenu={e => { e.preventDefault(); e.stopPropagation(); }}>
      <div className="flex items-center gap-2">
        <b className="text-violet-800 whitespace-nowrap">Create a variant</b>
        <span className="font-mono text-slate-600 truncate" title="the selected reference bases, + strand">
          {chrom}:{pos(start + 1)}{n > 1 ? `-${pos(end)}` : ''} · <span className="text-slate-900">{shownRef || '?'}</span>{n > 1 ? ` (${n} bp)` : ''}
        </span>
        <button className="ml-auto text-slate-400 hover:text-slate-700" onClick={onClose} title="Close (Esc)">×</button>
      </div>
      {!ref && <div className="text-amber-700">The reference bases of the selection are not read yet: zoom in on them.</div>}
      {n === 1 && (
        <div className="flex items-center gap-1.5">
          <span className="w-[74px] text-slate-500">Substitute</span>
          {BASES.filter(b => b !== ref).map(b => (
            <button key={b} className={`${btn(choice?.kind === 'sub' && choice.base === b)} font-mono w-7`} onClick={() => setChoice({ kind: 'sub', base: b })}
              title={`${ref}>${b} on the + strand${minus ? ` (${rc(ref)}>${rc(b)} on the transcript)` : ''}`}>{b}</button>
          ))}
          {minus && <span className="text-[10.5px] text-slate-400">+ strand</span>}
        </div>
      )}
      <div className="flex items-center gap-1.5">
        <span className="w-[74px] text-slate-500">{n > 1 ? 'Selection' : 'Base'}</span>
        <button className={btn(choice?.kind === 'del')} onClick={() => setChoice({ kind: 'del' })}>Delete{n > 1 ? ` ${n} bp` : ''}</button>
        <button className={btn(choice?.kind === 'dup')} onClick={() => setChoice({ kind: 'dup' })} title="A copy of the selection right after it">Duplicate</button>
      </div>
      {(['ins', 'delins'] as const).map(k => (
        <div key={k} className="flex items-center gap-1.5">
          <span className="w-[74px] text-slate-500">{k === 'ins' ? 'Insert after' : 'Replace by'}</span>
          <input value={choice?.kind === k ? typed : ''} placeholder={k === 'ins' ? 'bases inserted after it' : 'bases replacing it (delins)'}
            aria-label={k === 'ins' ? 'Inserted bases' : 'Replacing bases'}
            className="flex-1 min-w-0 rounded border border-slate-300 px-1.5 py-0.5 font-mono uppercase placeholder:normal-case placeholder:font-sans focus:border-violet-500 focus:outline-none"
            onFocus={() => { if (choice?.kind !== k) { setChoice({ kind: k }); setTyped(''); } }}
            onChange={e => { setChoice({ kind: k }); setTyped(e.target.value); }}
            onKeyDown={e => { if (e.key === 'Enter') void add(); }} />
        </div>
      ))}
      {minus && (
        <label className="flex items-center gap-1.5 text-[10.5px] text-slate-500">
          <input type="checkbox" checked={onTx} onChange={e => setOnTx(e.target.checked)} />
          typed bases read on the transcript's strand (−), 5′→3′; unticked: the genome's + strand
        </label>
      )}
      <div className="rounded bg-slate-50 px-1.5 py-1 font-mono text-[11px] leading-snug min-h-[22px]" data-variant-names="">
        {allele && names ? (
          <>
            {names.c && <div><b className="text-violet-800">{names.c}</b>{names.p && <> <b className="text-rose-800">{names.p}</b></>}{names.term && <span className="text-slate-500"> · {names.term.replace(/_/g, ' ')}</span>}</div>}
            {names.g && <div className="text-slate-600">{names.g}</div>}
            <div className="text-slate-400">VCF {chrom} {allele.pos} {allele.ref} {allele.alt}</div>
          </>
        ) : added ? <span className="text-emerald-700">✓ {added} added to the known variants</span>
          : <span className="text-slate-400">choose a change: its HGVS names show here</span>}
      </div>
      {error && <div className="text-red-700">{error}</div>}
      {onAdd && (
        <div className="flex justify-end">
          <button disabled={!allele || busy} onClick={() => void add()}
            className="rounded-md bg-violet-600 px-2.5 py-1 font-semibold text-white hover:bg-violet-700 disabled:opacity-40"
            title="Add it to the known variants (Variants of interest): drawn in their track, opened in the variant panel with its splicing predictions">
            {busy ? 'Adding…' : '+ Add to known variants'}
          </button>
        </div>
      )}
    </div>
  );
}
