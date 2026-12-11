/**
 * The files loaded in the viewer, in the CNVs page's bar: its DNA alignments (each with its CNV screen) and its bedGraphs
 * of log2 ratios, which are added as patients when the page opens (once each: removed from the page, a file is not
 * added again). The pills have the viewer's look (a tag, a count, a caret; the list under them).
 */
import { useEffect } from 'react';
import { Popover } from './controls';
import { cgh, useCgh } from './cnvStore';
import { PILL_TONES } from '../../standalone/FileGroups';

export interface CnvViewerFiles {
  /** the viewer's alignments the CNV screen can read (DNA, or not told yet) */
  alignments: { id: number; name: string; kind: string }[];
  /** the viewer's bedGraphs whose values are log2 ratios */
  bedgraphs: { file: string; name: string; source: File }[];
  /** the CNV screen's panel, on that sample */
  scan: (id: number) => void;
  /** why the CNV screen cannot run (not a human build) */
  scanOff?: string;
}

/** the bedGraphs already handed to the page (by file name): a patient removed there is not added again */
const handed = new Set<string>();

const plural = (n: number, w: string) => `${n} ${w}${n === 1 ? '' : 's'}`;

export function CghViewerFiles({ files }: { files: CnvViewerFiles }) {
  const s = useCgh();
  const inPage = (name: string) => s.files.some(f => f.name === name) || !!s.pending?.files.some(f => f.name === name);
  // the bedGraphs of log2 ratios not on the page yet: added, in one import question
  useEffect(() => {
    const todo = files.bedgraphs.filter(b => !handed.has(b.file) && !inPage(b.file));
    if (!todo.length || s.pending) return;
    for (const b of todo) handed.add(b.file);
    void cgh.add(todo.map(b => b.source));
  }, [files.bedgraphs, s.pending]); // eslint-disable-line react-hooks/exhaustive-deps
  const kinds = [...new Set(files.alignments.map(a => a.kind))];
  if (!kinds.length && !files.bedgraphs.length) return null;
  const pill = (tag: string, tone: keyof typeof PILL_TONES, n: number, title: string, testId: string, body: (close: () => void) => React.ReactNode) => (
    <Popover key={testId} width={400} title={title} label={`${tag} from the viewer`}
      buttonClass={`inline-flex items-center gap-1.5 h-7 pl-1 pr-2 rounded-full border text-[12.5px] whitespace-nowrap transition-colors ${PILL_TONES[tone].pill}`}
      button={<span className="inline-flex items-center gap-1.5" data-cgh-viewer-files={testId}>
        <span className={`px-1.5 rounded-full text-[10.5px] font-bold tracking-wide leading-5 ${PILL_TONES[tone].tag}`}>{tag}</span>
        <span className="font-semibold">{plural(n, 'sample')}</span>
        <span className="text-[10px] opacity-60" aria-hidden="true">▾</span>
      </span>}>
      {body}
    </Popover>
  );
  const head = (text: string, note: string) => (
    <div className="px-2 pt-1 pb-2 border-b border-slate-100 mb-1">
      <div className="text-[12.5px] font-semibold text-slate-900">{text}</div>
      <div className="text-[11px] text-slate-500 mt-0.5">{note}</div>
    </div>
  );
  const btn = 'px-2 h-6 rounded-md text-[11px] font-semibold border border-accent-300 bg-white text-accent-700 hover:bg-accent-50 whitespace-nowrap disabled:opacity-40';
  return (
    <span className="inline-flex flex-wrap items-center gap-1.5" data-cgh-viewer-files-bar>
      {kinds.map(kind => {
        const list = files.alignments.filter(a => a.kind === kind), tag = kind.toUpperCase();
        return pill(tag, 'accent', list.length, `${tag} loaded in the viewer: ${plural(list.length, 'sample')}, each with its CNV screen`, `kind:${kind}`, close => (
          <div data-cgh-viewer-list={kind}>
            {head(`${tag} · ${plural(list.length, 'sample')} loaded in the viewer`, 'The CNV screen reads the depth of a sample along the genome; its calls are added here as a patient.')}
            <div className="max-h-[60vh] overflow-y-auto space-y-0.5">{list.map(a => (
              <div key={a.id} className="flex items-center gap-2 px-2 py-1 rounded-lg hover:bg-slate-50">
                <span className="flex-1 min-w-0 truncate text-[12.5px] font-medium text-slate-900">{a.name}</span>
                <button type="button" className={btn} disabled={!!files.scanOff} data-cgh-viewer-scan={a.name}
                  title={files.scanOff ?? `The CNV screen of ${a.name}: its panel opens on this sample`}
                  onClick={() => { close(); files.scan(a.id); }}>CNV screen</button>
              </div>
            ))}</div>
          </div>
        ));
      })}
      {files.bedgraphs.length > 0 && pill('BEDGRAPH', 'amber', files.bedgraphs.length, `bedGraphs of log2 ratios loaded in the viewer: ${plural(files.bedgraphs.length, 'sample')}, added here as patients`, 'bedgraph', close => (
        <div data-cgh-viewer-list="bedgraph">
          {head(`bedGraph · ${plural(files.bedgraphs.length, 'sample')} loaded in the viewer`, 'Their values are log2 ratios: each is added here as a patient when the page opens.')}
          <div className="max-h-[60vh] overflow-y-auto space-y-0.5">{files.bedgraphs.map(b => {
            const key = s.files.find(f => f.name === b.file)?.samples[0]?.key;
            return (
              <div key={b.file} className="flex items-center gap-2 px-2 py-1 rounded-lg hover:bg-slate-50">
                <span className="flex-1 min-w-0">
                  <span className="block truncate text-[12.5px] font-medium text-slate-900">{b.name}</span>
                  <span className="block truncate text-[10.5px] text-slate-500">{b.file}</span>
                </span>
                {key
                  ? <button type="button" className={btn} data-cgh-viewer-show={b.file} title="Show this patient" onClick={() => { close(); cgh.setSample(key); }}>Show</button>
                  : inPage(b.file)
                    ? <span className="text-[11px] text-slate-500">being added…</span>
                    : <button type="button" className={btn} data-cgh-viewer-add={b.file} title="Add it here as a patient again" onClick={() => { close(); void cgh.add([b.source]); }}>Add</button>}
              </div>
            );
          })}</div>
        </div>
      ))}
    </span>
  );
}
