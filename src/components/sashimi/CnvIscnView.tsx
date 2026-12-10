/** The array ISCN shown: a call's (call card, detail, table tooltip) and a patient's line, each with a copy button. */
import { useState } from 'react';
import { cgh, useCgh, classOf, activeGroups, refMismatch, type CghState } from './cnvStore';
import { groupIscn, type CnvGroup } from './cnvGroups';
import type { CghCnv, CghSample } from './cnvIntervals';
import { callIscn, patientIscnReport, incompleteIscn, normalIscn, iscnBandOf, type CallIscn } from './cnvIscn';
import { isProbeOnly, iscnTechOfKey } from './cnvProbeOnly';
import { segProblem } from './CnvProbeCalls';
import { Info, Warn } from './CnvInfo';

const ISCN_OFFERED = ['Pathogenic', 'Likely pathogenic', 'Uncertain significance', 'PIEV', 'Likely benign', 'Benign'];
const SHORT: Record<string, string> = { Pathogenic: 'P', 'Likely pathogenic': 'LP', 'Uncertain significance': 'VUS', PIEV: 'PIEV', 'Likely benign': 'LB', Benign: 'B' };

/** a call's ISCN from the state (band: the cytogenetic bands read, at sub-band precision, else the file's; whole chromosome from the topology) */
export const iscnOfCall = (s: CghState, c: CghCnv, build: string): CallIscn => refMismatch(s, c)
  // a call of a group read as a reference mismatch (a normal male's X against a female reference): nothing abnormal to write
  ? { text: null, part: null, file: c.iscn, differs: false, why: 'read as a normal male against a female reference' }
  : callIscn(c, build, iscnBandOf(c, s.ann[c.id]?.band), s.sex[c.sampleKey], s.ann[c.id]?.topo?.span === 'chr', iscnTechOfKey(s.files, c.sampleKey));

/** the tooltip lines of a call's ISCN (ours, the file's when it differs) */
/** a CNV group's ISCN (bands as the calls': read, else the file's) */
export const iscnOfGroup = (s: CghState, g: CnvGroup, build: string): CallIscn => groupIscn(g, build, s.sex[g.sampleKey], c => iscnBandOf(c, s.ann[c.id]?.band), iscnTechOfKey(s.files, g.sampleKey));
export const iscnTip = (i: CallIscn) => [i.text ?? i.file ?? '', i.differs ? `file: ${i.file} (differs)` : ''].filter(Boolean).join('\n');

export function CopyButton({ text, what, label = 'copy' }: { text: string; what: string; label?: string }) {
  const [done, setDone] = useState(false);
  return <button className="ml-1 px-1 rounded border border-slate-200 bg-white text-[10px] font-sans font-medium text-slate-600 hover:border-accent-300 hover:bg-accent-50 align-middle" data-cgh-copy
    title={`Copy ${what}`} onClick={e => { e.stopPropagation(); void navigator.clipboard?.writeText(text).then(() => { setDone(true); setTimeout(() => setDone(false), 1200); }, () => {}); }}>{done ? 'copied' : label}</button>;
}

/** a call's ISCN with its copy button; the file's own ISCN beside when it differs (flagged) */
export function CallIscnText({ i }: { i: CallIscn }) {
  if (!i.text && !i.file) return null;
  return <span className="font-mono text-[12px] text-slate-800" data-cgh-iscn>
    {i.text ?? i.file}<CopyButton text={(i.text ?? i.file)!} what="the ISCN" />
    {i.differs && <span className="ml-1.5 font-sans text-[10.5px] text-amber-700" title="The file's own ISCN differs from the one written here (positions, bands, copies or mosaic fraction)" data-cgh-iscn-differs>
      file: <span className="font-mono">{i.file}</span> (differs)</span>}
  </span>;
}

const FULL: Record<string, string> = { Pathogenic: 'Pathogenic', 'Likely pathogenic': 'Likely pathogenic', 'Uncertain significance': 'Variant of uncertain significance', PIEV: 'Polymorphism / inherited, expected variant (PIEV)', 'Likely benign': 'Likely benign', Benign: 'Benign' };

/** a patient's ISCN card (per patient): the calls of the chosen classes, ordered by chromosome then position, else the normal result by sex */
export function PatientIscn({ x, build }: { x: CghSample; build: string }) {
  const s = useCgh(), want = s.view.iscnClasses;
  // a CNV group classified with a class ticked replaces its calls' entries
  const groups = activeGroups(s).list.filter(g => g.sampleKey === x.key && want.includes((s.classes[g.id] ?? '').trim()));
  const inGroup = new Set(groups.flatMap(g => g.members.map(c => c.id)));
  const calls = [...x.cnvs.filter(c => !inGroup.has(c.id) && want.includes(classOf(s, c).trim())).map(c => { const i = iscnOfCall(s, c, build); return { c, part: i.part, why: i.why }; }),
    ...groups.map(g => { const i = iscnOfGroup(s, g, build); return { c: g.as, part: i.part, why: i.why }; })];
  // the events chosen, written and left out (each with its reason): an omission is said beside the line, never silent
  const tech = iscnTechOfKey(s.files, x.key), rep = patientIscnReport(build, calls, tech), abn = rep.text, missing = rep.omitted.length;
  // a probes-only patient whose segmentation did not complete has no result: no normal line from it
  const seg = s.files.some(f => isProbeOnly(f) && f.samples.some(y => y.key === x.key)) ? segProblem(x.key) : null;
  // the normal result only when no event was chosen: events chosen but none writable is not a normal result
  const sex = s.sex[x.key], normal = rep.selected || seg ? null : normalIscn(sex, tech), text = abn ?? normal;
  const note = missing ? incompleteIscn(missing) : '', omitTip = rep.omitted.map(o => `${o.label}: ${o.reason}`).join('\n');
  const flip = (v: string) => cgh.setView({ iscnClasses: want.includes(v) ? want.filter(w => w !== v) : [...want, v] });
  const picked = ISCN_OFFERED.filter(v => want.includes(v)).map(v => SHORT[v]).join(' / ') || 'none';
  const chips = <span className="inline-flex items-center gap-0.5 align-middle">
    {ISCN_OFFERED.map(v => <button key={v} onClick={() => flip(v)} aria-pressed={want.includes(v)} title={FULL[v]}
      className={`h-[20px] px-1 rounded border text-[10px] ${want.includes(v) ? 'border-accent-300 bg-accent-50 text-accent-700 font-semibold' : 'border-slate-200 bg-white text-slate-500'}`}>{SHORT[v]}</button>)}</span>;
  // the sentence that was on the card, now in its ⓘ
  const why = abn ? 'Built from the calls (and CNV groups, in place of their calls) of the classes ticked.'
    : rep.selected ? `The ${rep.selected} event${rep.selected > 1 ? 's' : ''} of the classes ticked cannot be written (hover the warning): no result line, not a normal result.`
    : seg ? 'No result line while the segmentation is not complete.'
    : normal ? `No call classified as ${picked} (the classes ticked): normal result shown for the patient's sex.`
    : `Set the patient's sex to write the normal result. No call classified as ${picked} (the classes ticked).`;
  return <div className="mx-5 mb-1.5 rounded-lg border border-slate-200 bg-white px-3 py-1.5 text-[11.5px] text-slate-600 flex flex-wrap items-center gap-x-2 gap-y-1" data-cgh-patient-iscn>
    <span className="font-semibold text-slate-900 text-xs" title={`ISCN of ${x.name}`}>ISCN</span>
    {text ? <span className="font-mono text-[12px] text-slate-800 break-all" data-cgh-patient-iscn-text>{text}<CopyButton text={note ? `${text} [${note}]` : text} what={note ? `the patient's ISCN with its note (${note})` : "the patient's ISCN"} label={note ? 'copy (incomplete)' : 'copy'} /></span>
      : missing ? <Warn data-cgh-patient-iscn-none title={`No ISCN written: none of the ${rep.selected} event${rep.selected > 1 ? 's' : ''} chosen can be written. Not a normal result.\n${omitTip}`}>No ISCN: {rep.selected} event{rep.selected > 1 ? 's' : ''} not writable</Warn>
      : <span className="text-slate-500" data-cgh-patient-iscn-none>no line</span>}
    {!abn && normal && <span className="text-slate-500" data-cgh-patient-iscn-normal title={why}>normal result</span>}
    {!text && !missing && !seg && <span className="text-slate-500" title={why}>sex not given</span>}
    {!text && seg && /being computed/.test(seg) && <span className="text-slate-500">computing…</span>}
    {!text && seg && !/being computed/.test(seg) && <Warn level={/not performed|failed/i.test(seg) ? 'block' : 'caution'} title={`${seg}\nNo result line while the segmentation is not complete.`} data-cgh-patient-iscn-seg>{seg.split(':')[0]}</Warn>}
    {missing > 0 && !!text && <Warn title={`Events of the classes ticked that are not in the line:\n${omitTip}`} data-cgh-iscn-incomplete>{note}</Warn>}
    <span className="ml-auto inline-flex items-center gap-1.5" data-cgh-patient-iscn-why><span className="text-slate-500">classes</span>{chips}
      <Info label="Patient's ISCN" section="iscn"><div>{why}</div><div>The calls of the classes ticked (P / LP / VUS by default), chromosomes 1-22, X, Y, then position; a classified CNV group replaces its calls. <b>copy</b> copies the line (with its note when incomplete).</div></Info></span>
  </div>;
}
