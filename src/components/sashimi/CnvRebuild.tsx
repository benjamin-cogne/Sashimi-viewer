/**
 * The call rebuilt from the junctions its reads show, under the reads track (CnvReadsTrack.tsx): the junctions found
 * at the call's ends, ticked or not (the one that rebuilds the call ticked at first), the chromosome the SV model
 * rebuilds from those ticked (svModel.ts: segments A, B, C…, its path), and per segment the copies the model expects
 * against the copies the read depth shows, on the exact coverage of the windows read (cnvCallModel.ts). "Open in the SV
 * browser" gives the same event to the SV browser's search box. Display only: nothing here changes the call.
 * One summary line by default (the rebuilt chromosome, what is lost or gained, the verdict); "details" opens the junctions,
 * the table and the reference level. Opened by itself when the depth does not fit or when there is a choice of junctions.
 */
import { useMemo, useState } from 'react';
import { BTN } from './CnvGenome';
import { Info } from './CnvInfo';
import { cgh, useCgh } from './cnvStore';
import { CopyButton } from './CnvIscnView';
import type { CghCnv } from './cnvIntervals';
import { arcLocus, bpText, supportText, REBUILD_BINS, type ArcClass, type CghReadsSource, type ReadArc, type ReadsWindowData } from './cnvReads';
import { callJunctions, modelJunctions, rebuildCall, svBrowserText } from './cnvCallModel';
import { KIND_COLOR, segmentColors } from './svColors';
import { SV_DEPTH_MARGIN_BP, SV_DEPTH_MIN_BINS, SV_FIT_MIN_COPIES, SV_FIT_Z, type SegmentDepth } from './svModel';

const CLS_TEXT: Record<ArcClass, string> = { deletion: 'deletion-type', duplication: 'tandem duplication-type', inversion: 'inversion' };
const fmt = (n: number) => n.toLocaleString('en-US');
const num = (v: number) => (Math.abs(v) >= 10 ? v.toFixed(1) : v.toFixed(2));

export function CghRebuild({ c, src, data, arcs, whole }: { c: CghCnv; src: CghReadsSource; data: ReadsWindowData[]; arcs: ReadArc[]; /** the call was read whole */ whole: boolean }) {
  const cands = useMemo(() => callJunctions(c, src.bin, arcs, data), [c, src.bin, arcs, data]);
  const [picked, setPicked] = useState<Set<string>>(() => new Set(cands.filter(j => j.best && j.usable).map(j => j.key)));
  // the copies outside the event: 2, or 1 on a male's X / Y; the event on one copy of the chromosome, or on each
  const flankCopies = src.copiesAt?.(c.chrom, Math.round((c.start + c.end) / 2)) ?? 2;
  const [zyg, setZyg] = useState<'het' | 'hom'>('het');
  const stored = useCgh().view.reconOpen, [local, setLocal] = useState<boolean | null>(null);
  const chosen = cands.filter(j => picked.has(j.key) && j.usable).map(j => j.arc);
  const insert = Math.max(0, ...data.map(d => d.structural?.insertMedian ?? 0)) || null;
  const rb = useMemo(() => rebuildCall(c.chrom, modelJunctions(c.chrom, chosen, insert), data, { zygosity: flankCopies < 2 ? 'het' : zyg, flankCopies }),
    [c.chrom, chosen.map(a => `${a.cls}${a.start}-${a.end}`).join(','), insert, data, zyg, flankCopies]); // eslint-disable-line react-hooks/exhaustive-deps
  if (!cands.length) return null;
  const colors = rb ? segmentColors(rb.rec) : new Map<number, string>();
  const toggle = (k: string) => setPicked(p => { const n = new Set(p); if (n.has(k)) n.delete(k); else n.add(k); return n; });
  const sv = svBrowserText(c.chrom, chosen);
  /** how a segment sits on the rebuilt chromosome */
  const placeOf = (d: SegmentDepth) => {
    const ps = rb!.rec.ders.flatMap(x => x.pieces).filter(p => p.seg.id === d.seg.id), inv = ps.filter(p => p.reversed).length;
    return !ps.length ? 'lost' : ps.length > 1 ? `${ps.length} times${inv ? ` (${inv} inverted)` : ''}` : inv ? 'kept, inverted' : 'kept';
  };
  const v = rb?.depth.verdict;
  const misfit = rb?.depth.segments.filter(s => s.fits === false).map(s => s.seg.letter) ?? [];
  const verdict = !rb ? '' : v === 'explained' ? 'the read depth fits the rebuilt chromosome' : v === 'balanced' ? 'no segment changes copy number: the depth can neither confirm nor refute it'
    : v === 'unexplained' ? `the read depth does not fit segment${misfit.length > 1 ? 's' : ''} ${misfit.join(', ')}` : 'no segment could be measured';
  const th = 'px-1.5 py-0.5 font-medium text-left whitespace-nowrap', td = 'px-1.5 py-0.5 whitespace-nowrap tabular-nums';
  // segments the rebuilt chromosome holds more than once
  const gained = rb ? rb.rec.segs.filter(sg => rb.rec.ders.flatMap(x => x.pieces).filter(q => q.seg.id === sg.id).length > 1) : [];
  // the details open by themselves when the user must see why: no fit, a choice of junctions, nothing ticked, a warning
  const auto = !rb || v !== 'explained' || cands.length > 1 || rb.rec.warnings.length > 0;
  const open = local ?? (auto || stored);
  const toggle2 = () => { if (auto) setLocal(!open); else { setLocal(null); cgh.setView({ reconOpen: !open }); } };
  return (
    <div className="mt-2" data-cgh-recon data-open={open}>
      <div className="flex flex-wrap items-center gap-x-2 gap-y-1 text-[11px] text-slate-600" data-cgh-recon-summary>
        <span className="font-semibold text-slate-900 text-xs">Reconstruction from the junctions</span>
        <Info label="Reconstruction from the junctions" width={360}>
          <div>The junctions ticked cut the stretch read into segments A, B, C…; the SV browser's model walks the rebuilt chromosome through them (a segment the walk never reaches is lost, one reached twice is copied).</div>
          <div><b>Listed</b>: every junction of the reads with an end within {REBUILD_BINS} bins of one of the call's ends. Ticked at first: the one that gives the breakpoints above. A junction with an end outside the reads loaded cannot be used until <i>Load all reads</i>.</div>
          <div><b>Copies expected</b>: the copies outside the event ({flankCopies}), changed by the rebuilt chromosome (on one copy of the chromosome, or on each).</div>
          <div><b>Copies observed</b>: the exact depth of the reads loaded, in bins of 1 kb at most, {SV_DEPTH_MARGIN_BP} bp left out at each breakpoint, over the median depth of the two flanks (A and the last segment) taken as {flankCopies} copies. {whole ? '' : 'Where the middle of the call was not loaded, a segment is measured on its part that was. '}± its standard error.</div>
          <div><b>Fits</b> when observed and expected differ by {SV_FIT_MIN_COPIES} copy or less, or by {SV_FIT_Z} standard errors or less; fewer than {SV_DEPTH_MIN_BINS} bins: too short to assess.</div>
          <div>Shown only: the call keeps its coordinates, copies, ISCN, class and priority.</div>
        </Info>
        {flankCopies >= 2 && <label className="inline-flex items-center gap-1" title="Whether the event is on one copy of the chromosome (the other intact) or on each copy: it changes the copies expected, nothing else">on
          <select value={zyg} onChange={e => setZyg(e.target.value as 'het' | 'hom')} aria-label="Copies of the chromosome carrying the event" className="h-[22px] rounded border border-slate-200 bg-white text-[11px] outline-none cursor-pointer" data-cgh-recon-zyg>
            <option value="het">one copy of the chromosome</option><option value="hom">each copy</option></select></label>}
        {!rb ? <span className="text-slate-500">no junction ticked</span> : <>
          <b className="font-mono text-[12px] text-slate-900" title="Rebuilt chromosome: the segments in its order" data-cgh-recon-path>{rb.path || 'unchanged'}</b>
          {rb.path && <CopyButton text={rb.path} what="this path" />}
          {rb.rec.lost.length > 0 && <span className="text-slate-600" data-cgh-recon-lost>· {rb.rec.lost.map(s => s.letter).join(', ')} lost</span>}
          {gained.length > 0 && <span className="text-slate-600" data-cgh-recon-gained>· {gained.map(s => s.letter).join(', ')} gained</span>}
          <span className={v === 'explained' ? 'text-emerald-700 font-medium' : v === 'unexplained' ? 'text-red-700 font-medium' : 'text-slate-600'} data-cgh-recon-verdict={v}>· {v === 'explained' ? '✓ ' : v === 'unexplained' ? '✗ ' : ''}{verdict}</span>
        </>}
        {src.openInSvBrowser && <span title={sv.text ? `Open the SV browser on ${sv.text} (the breakpoints from the reads): the rearranged chromosome with its genes` : sv.why}>
          <button className={BTN} disabled={!sv.text} onClick={() => sv.text && src.openInSvBrowser!(sv.text)} data-cgh-recon-sv>Open in the SV browser</button></span>}
        <button className="text-accent-700 hover:underline whitespace-nowrap" aria-expanded={open} data-cgh-recon-details onClick={toggle2}
          title={open ? 'Fold the junctions, the segments table and the reference level' : `The junction${cands.length > 1 ? 's' : ''} ticked, the copies expected and observed per segment, the reference level`}>details {open ? '▾' : '▸'}</button>
      </div>
      {open && <>
      <div className="mt-1 flex flex-col gap-0.5 text-[11.5px] text-slate-700" data-cgh-recon-junctions>
        {cands.map(j => (
          <label key={j.key} className={`inline-flex flex-wrap items-center gap-x-1.5 ${j.usable ? 'cursor-pointer' : 'text-slate-400'}`} data-cgh-recon-junction={j.key}
            title={j.usable ? `${CLS_TEXT[j.arc.cls]} junction; ${j.both ? "both ends within" : 'one end within'} ${REBUILD_BINS} bins of the call's ends` : 'One end lies outside the reads loaded: Load all reads to use it'}>
            <input type="checkbox" className="accent-slate-600" checked={picked.has(j.key) && j.usable} disabled={!j.usable} onChange={() => toggle(j.key)} />
            <span className="inline-block w-[14px] h-[3px] rounded" style={{ background: KIND_COLOR[j.arc.cls] }} />
            <span>{CLS_TEXT[j.arc.cls]}</span>
            <span className="font-mono text-[11px] text-slate-900">{j.arc.reads ? '' : '≈ '}{arcLocus(c.chrom, j.arc)}</span>
            <span className="tabular-nums text-slate-600">{bpText(j.arc.end - j.arc.start)} · {supportText(j.arc)}</span>
            <span className="text-slate-500">· {j.best ? "both ends at the call's: gives the breakpoints" : j.both ? "both ends at the call's" : "one end at the call's"}{j.usable ? '' : ' · other end not loaded'}</span>
          </label>))}
      </div>
      {!rb ? <div className="mt-1 text-[11.5px] text-slate-500" data-cgh-recon-none>No junction ticked: nothing to rebuild. Tick a junction above.</div> : <>
        <div className="mt-1 border border-slate-200 rounded-lg overflow-x-auto inline-block max-w-full align-top">
          <table className="text-[11px] border-collapse" data-cgh-recon-table>
            <thead className="bg-slate-50 text-slate-500"><tr className="border-b border-slate-200">
              <th className={th}>Segment</th><th className={th}>Position</th><th className={`${th} text-right`}>Size</th><th className={th}>On the rebuilt chromosome</th>
              <th className={`${th} text-right`} title="Copies the rebuilt chromosome gives the segment">Copies expected</th>
              <th className={`${th} text-right`} title="Copies the read depth shows, ± its standard error">Copies observed</th>
              <th className={th} title="The bases the depth was measured on: those of the reads loaded">Depth measured on</th><th className={th}>Fit</th></tr></thead>
            <tbody>
              {rb.depth.segments.map((d, i) => {
                const s = d.seg, len = s.end - s.start, flank = s.first || s.last;
                return <tr key={s.id} className="border-b border-slate-100 last:border-b-0" data-cgh-recon-seg={s.letter} data-expected={d.expected} data-observed={d.observed?.toFixed(3) ?? ''} data-fits={d.fits == null ? '' : String(d.fits)}>
                  <td className={td}><span className="inline-flex items-center justify-center min-w-[18px] h-[16px] px-1 rounded text-[10.5px] font-bold text-white" style={{ background: colors.get(s.id) }}>{s.letter}</span>{flank && <span className="ml-1 text-slate-400">flank</span>}</td>
                  <td className={`${td} font-mono text-[10.5px]`}>{c.chrom}:{fmt(s.start + 1)}-{fmt(s.end)}</td>
                  <td className={`${td} text-right`}>{bpText(len)}</td>
                  <td className={td}>{placeOf(d)}</td>
                  <td className={`${td} text-right font-semibold text-slate-900`}>{d.expected}</td>
                  <td className={`${td} text-right`}>{d.observed == null ? <span className="text-slate-400">–</span> : <><b className="text-slate-900">{num(d.observed)}</b> ± {num(d.se ?? 0)}</>}</td>
                  <td className={td}>{rb.read[i] >= len ? <span className="text-slate-500">all of it</span> : <span title="The middle of the call was not loaded: Load all reads measures the whole segment">{bpText(rb.read[i])} of {bpText(len)}</span>} <span className="text-slate-400">· {d.bins} bins</span></td>
                  <td className={td}>{d.fits == null ? <span className="text-slate-500">too short to assess</span> : d.fits ? <span className="text-emerald-700 font-medium">fits</span>
                    : <span className="text-red-700 font-medium">does not fit{d.mosaic ? <span className="font-normal text-slate-600"> (would fit {Math.round(d.mosaic.fraction * 100)} % of cells, {Math.round(d.mosaic.lo * 100)}–{Math.round(d.mosaic.hi * 100)} %)</span> : ''}</span>}</td>
                </tr>;
              })}
            </tbody>
          </table>
        </div>
        <div className="mt-0.5 text-[10.5px] text-slate-500" data-cgh-recon-ref>Reference level: {rb.depth.reference.note}{Number.isFinite(rb.depth.reference.depth) ? ` (${num(rb.depth.reference.depth)}×)` : ''}; bins of {fmt(rb.depth.binBp)} bp.{rb.whole ? '' : ' The middle of the call was not loaded: each segment is measured on its part that was.'}</div>
        {rb.rec.warnings.map((t, i) => <div key={i} className="text-[11px] text-amber-800" data-cgh-recon-warning>{t}</div>)}
      </>}
      </>}
    </div>
  );
}
