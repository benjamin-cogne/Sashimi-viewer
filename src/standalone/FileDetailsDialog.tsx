/**
 * The details of a sample's file, opened by a click on its chip: for a BAM / CRAM, its header (the reference it was
 * aligned on and how its sequences are named, the programs that made it with their versions and command lines, its
 * read groups); for a VCF, the tools that called and annotated it, the predictors and population frequencies (gnomAD)
 * it carries, its reference and fields. The actions of the chip (make primary, rename, remove) are here too.
 */
import { useEffect, useMemo, useState, type ReactNode } from 'react';
import { alignmentDetails, vcfDetails, type ContigSummary } from './fileDetails';
import { isRemote, sizeLabel } from './remote';
import { kindLabel } from './fileKinds';
import type { LocalSample } from './localSource';
import type { VcfFile } from './vcf';

const H = ({ children }: { children: ReactNode }) => <h3 className="mt-4 mb-1.5 text-[10.5px] font-bold tracking-[.08em] uppercase text-slate-500">{children}</h3>;
const Row = ({ k, children }: { k: string; children: ReactNode }) => (
  <div className="grid grid-cols-[130px_minmax(0,1fr)] gap-2 py-0.5"><span className="text-slate-500">{k}</span><span className="min-w-0 break-words">{children}</span></div>
);
const Mono = ({ children }: { children: ReactNode }) => <code className="font-mono text-[11px] text-slate-700 break-all">{children}</code>;

function Contigs({ c }: { c: ContigSummary }) {
  return (
    <>
      <Row k="Build">{c.assembly ? <b>{c.assembly.note}</b> : <span className="text-slate-500">not told by the lengths{c.count ? '' : ' (no sequence declared)'}</span>}{c.named.length > 0 && <div className="text-slate-500 text-[11px]">named in the header: {c.named.join(' · ')}</div>}</Row>
      <Row k="Sequence names">{c.style}{c.count ? ` · ${c.count.toLocaleString('en-US')} sequence${c.count === 1 ? '' : 's'}` : ''}{c.examples.length > 0 && <div><Mono>{c.examples.join(', ')}{c.count > c.examples.length ? ', …' : ''}</Mono></div>}</Row>
      {c.extra.length > 0 && <Row k="Beyond chromosomes">{c.extra.map(x => `${x.n.toLocaleString('en-US')} ${x.label}`).join(' · ')}</Row>}
    </>
  );
}

function Actions({ children }: { children: ReactNode }) {
  return <div className="flex flex-wrap gap-2 pt-3 mt-4 border-t border-slate-100">{children}</div>;
}
const btn = 'px-2.5 h-7 rounded-md text-xs border border-slate-200 bg-white text-slate-700 hover:bg-slate-50';

export type DetailsTarget =
  | { kind: 'sample'; sample: LocalSample; primary: boolean; header: () => Promise<{ text: string; refs: { name: string; length: number }[] } | null>; onPrimary: () => void; onRename: () => void; onRemove: () => void }
  | { kind: 'vcf'; vcf: VcfFile; onRemove: () => void };

export default function FileDetailsDialog({ target, onClose }: { target: DetailsTarget; onClose: () => void }) {
  useEffect(() => {
    const k = (e: KeyboardEvent) => { if (e.key === 'Escape') onClose(); };
    window.addEventListener('keydown', k);
    return () => window.removeEventListener('keydown', k);
  }, [onClose]);
  return (
    <div className="fixed inset-0 z-50 bg-black/30 flex items-start justify-center p-6 overflow-y-auto" onMouseDown={onClose}>
      <div className="w-[680px] max-w-full rounded-xl bg-white shadow-2xl border border-slate-200 text-[12px] text-slate-800" onMouseDown={e => e.stopPropagation()} data-file-details role="dialog" aria-label="File details">
        {target.kind === 'sample' ? <SampleDetails t={target} onClose={onClose} /> : <VcfFileDetails t={target} onClose={onClose} />}
      </div>
    </div>
  );
}

function Title({ title, sub, onClose }: { title: string; sub: string; onClose: () => void }) {
  return (
    <div className="flex items-start gap-3 px-5 pt-4 pb-3 border-b border-slate-100">
      <div className="min-w-0 flex-1"><div className="text-[15px] font-semibold truncate">{title}</div><div className="text-slate-500 truncate">{sub}</div></div>
      <button onClick={onClose} className="text-slate-400 hover:text-slate-700 text-lg leading-none" aria-label="Close" title="Close (Esc)">×</button>
    </div>
  );
}

function SampleDetails({ t, onClose }: { t: Extract<DetailsTarget, { kind: 'sample' }>; onClose: () => void }) {
  const s = t.sample;
  const [head, setHead] = useState<{ text: string; refs: { name: string; length: number }[] } | null | 'loading' | { error: string }>('loading');
  useEffect(() => { let off = false; t.header().then(h => { if (!off) setHead(h); }, e => { if (!off) setHead({ error: e?.message || String(e) }); }); return () => { off = true; }; }, [t]);
  const d = useMemo(() => (head && head !== 'loading' && !('error' in head) ? alignmentDetails(head.text, head.refs) : null), [head]);
  return (
    <>
      <Title title={s.name} sub={`${kindLabel(s.kind)} · ${s.file.name}${t.primary ? ' · primary sample' : ''}`} onClose={onClose} />
      <div className="px-5 pb-4">
        <H>File</H>
        <Row k="File">{s.file.name} <span className="text-slate-500">({s.embedded ? 'embedded in this exported page' : sizeLabel(s.file.size)})</span></Row>
        <Row k="Index">{s.index.name}</Row>
        {isRemote(s.file) ? <Row k="URL"><Mono>{s.file.url.replace(/[?#].*$/, '')}</Mono></Row> : s.path && <Row k="In the run folder"><Mono>{s.path}</Mono></Row>}
        <Row k="Library">{s.lib ? `${s.lib.type === 'dna' ? 'genomic DNA' : s.lib.type === 'rna' ? 'RNA-seq' : 'not determined'} · ${s.lib.note}` : 'not determined yet'}{s.lib?.strand && <div className="text-slate-500 text-[11px]">strand: {s.lib.strand.call}{s.lib.strand.fraction != null ? ` · ${Math.round(s.lib.strand.fraction * 100)} % of spliced reads under the reverse rule${s.lib.strand.reads ? ` (${s.lib.strand.reads.toLocaleString('en-US')} reads)` : ''}` : ''}</div>}</Row>
        {head === 'loading' && <div className="mt-3 text-slate-500 animate-pulse">reading the header…</div>}
        {head && head !== 'loading' && 'error' in head && <div className="mt-3 text-red-700">The header could not be read: {head.error}</div>}
        {head === null && <div className="mt-3 text-slate-500">This kind of file has no SAM header to show.</div>}
        {d && (
          <>
            <H>Reference</H>
            <Contigs c={d.contigs} />
            {s.kind === 'cram' && <Row k="CRAM reference">{d.reference.md5 ? 'MD5 of each sequence given (M5): the FASTA added must match them' : 'no MD5 given'}{d.reference.uri && <div><Mono>{d.reference.uri}</Mono></div>}</Row>}
            {!s.kind.match(/cram/) && d.reference.uri && <Row k="Reference file"><Mono>{d.reference.uri}</Mono></Row>}
            <Row k="Sort order">{d.format.sort ?? 'not told'}{d.format.version ? <span className="text-slate-500"> · SAM {d.format.version}</span> : null}</Row>
            <H>Alignment: tools and parameters (@PG)</H>
            {d.programs.length === 0 ? <div className="text-slate-500">The header names no program (@PG).</div> : (
              <div className="space-y-2" data-details-programs>
                {d.programs.map((p, i) => (
                  <div key={`${p.id}-${i}`} className="rounded-md border border-slate-200 px-2.5 py-1.5">
                    <div><b>{p.tool ?? p.name ?? p.id}</b>{p.version && <span className="text-slate-600"> {p.version}</span>}{p.role && <span className="text-slate-500"> · {p.role}</span>}<span className="text-slate-400 text-[10.5px]"> · ID {p.id}{p.previous ? ` · after ${p.previous}` : ''}</span></div>
                    {p.command && <div className="mt-0.5"><Mono>{p.command}</Mono></div>}
                    {p.description && <div className="text-slate-500 text-[11px]">{p.description}</div>}
                  </div>
                ))}
              </div>
            )}
            {d.notes.length > 0 && <ul className="mt-2 list-disc pl-5 text-slate-700">{d.notes.map((n, i) => <li key={i}>{n}</li>)}</ul>}
            {d.readGroups.length > 0 && (
              <>
                <H>Read groups (@RG) · {d.readGroups.length}</H>
                {d.readGroups.slice(0, 8).map(rg => (
                  <Row key={rg.id} k={rg.id}>{rg.fields.map(([k, v]) => `${k}:${v}`).join(' · ')}{rg.ds.length > 0 && <div className="text-slate-600 text-[11px]">{rg.ds.map(([k, v]) => `${k}=${v}`).join(' · ')}</div>}</Row>
                ))}
                {d.readGroups.length > 8 && <div className="text-slate-500">… and {d.readGroups.length - 8} more</div>}
              </>
            )}
            {d.comments.length > 0 && <><H>Comments (@CO)</H>{d.comments.slice(0, 10).map((c, i) => <div key={i}><Mono>{c}</Mono></div>)}</>}
            {head && head !== 'loading' && !('error' in head) && (
              <details className="mt-3"><summary className="cursor-pointer text-[10.5px] font-bold tracking-[.08em] uppercase text-slate-500">The header as written</summary>
                <pre className="mt-1 max-h-64 overflow-auto rounded bg-slate-50 p-2 text-[10.5px] whitespace-pre-wrap break-all">{head.text.split('\n').filter(l => !l.startsWith('@SQ')).join('\n')}{/^@SQ/m.test(head.text) ? `\n(${d.contigs.count.toLocaleString('en-US')} @SQ lines not shown)` : ''}</pre>
              </details>
            )}
          </>
        )}
        <Actions>
          {!t.primary && <button className={btn} onClick={() => { t.onPrimary(); onClose(); }}>Make primary</button>}
          <button className={btn} onClick={() => { onClose(); t.onRename(); }}>Rename</button>
          <button className={`${btn} text-red-700`} onClick={() => { t.onRemove(); onClose(); }}>Remove</button>
        </Actions>
      </div>
    </>
  );
}

function VcfFileDetails({ t, onClose }: { t: Extract<DetailsTarget, { kind: 'vcf' }>; onClose: () => void }) {
  const v = t.vcf, info = v.info;
  const d = useMemo(() => vcfDetails(v.header), [v]);
  const gnomad = d.frequencies.filter(f => f.gnomad), otherFreq = d.frequencies.filter(f => !f.gnomad);
  const fmt = new Set(d.format.map(f => f.id));
  return (
    <>
      <Title title={info.name} sub={`VCF · ${info.samples.length ? `${info.samples.length} sample${info.samples.length === 1 ? '' : 's'}` : 'sites only'}${d.fileformat ? ` · ${d.fileformat}` : ''}`} onClose={onClose} />
      <div className="px-5 pb-4">
        <H>File</H>
        <Row k="File">{info.name} <span className="text-slate-500">({sizeLabel(v.file.size)})</span></Row>
        <Row k="Read">{info.mode === 'whole' ? `whole, kept in memory (no index)${info.records != null ? ` · ${info.records.toLocaleString('en-US')} records` : ''}` : `by region, through its ${info.mode === 'csi' ? 'CSI' : 'tabix'} index${v.index ? ` (${v.index.name})` : ''}`}</Row>
        {info.url ? <Row k="URL"><Mono>{info.url.replace(/[?#].*$/, '')}</Mono></Row> : v.path && <Row k="In the run folder"><Mono>{v.path}</Mono></Row>}
        <Row k="Samples">{info.samples.length ? <>{info.samples.slice(0, 12).join(', ')}{info.samples.length > 12 ? `, … (${info.samples.length.toLocaleString('en-US')})` : ''}</> : 'none: one track of its sites'}</Row>
        {d.fileDate && <Row k="Date">{d.fileDate}</Row>}
        <H>Reference</H>
        {d.contigs ? <Contigs c={d.contigs} /> : <Row k="Sequences">no ##contig line{d.reference ? '' : ' and no ##reference'}</Row>}
        {d.reference && <Row k="##reference"><Mono>{d.reference}</Mono></Row>}
        <H>Calling and annotation tools</H>
        {d.tools.length || d.sources.length ? (
          <div data-details-tools>
            {d.tools.map(x => <Row key={x.tool} k={x.tool}>{x.role}</Row>)}
            {d.sources.map((x, i) => <Row key={i} k="##source">{x}</Row>)}
          </div>
        ) : <div className="text-slate-500">The header names no tool (no ##source, command line or version line).</div>}
        {d.annotation && (
          <Row k="Consequences">{d.annotation.tool === 'VEP' ? 'Ensembl VEP' : d.annotation.tool} in INFO <b>{d.annotation.key}</b> · {d.annotation.fields} sub-fields{d.annotation.notable.length > 0 && <div className="text-slate-500 text-[11px]">{d.annotation.notable.join(' · ')}</div>}</Row>
        )}
        {d.vepResources.length > 0 && <Row k="VEP resources">{d.vepResources.map(([k, x]) => `${k} ${x}`).join(' · ')}</Row>}
        {d.provenance.length > 0 && (
          <details className="mt-1.5"><summary className="cursor-pointer text-slate-600">{d.provenance.length} provenance line{d.provenance.length === 1 ? '' : 's'} (command lines, versions)</summary>
            <div className="mt-1 max-h-60 overflow-auto space-y-1">{d.provenance.map((p, i) => <div key={i}><b className="text-[11px]">{p.key}</b> <Mono>{p.value.length > 1200 ? `${p.value.slice(0, 1200)}…` : p.value}</Mono></div>)}</div>
          </details>
        )}
        <H>Population frequencies</H>
        <div data-details-gnomad>
          {gnomad.length ? gnomad.map(f => <Row key={f.where + f.key} k="gnomAD">✓ <b>{f.key}</b> <span className="text-slate-500">({f.where})</span>{f.description && <div className="text-slate-500 text-[11px]">{f.description}</div>}</Row>)
            : <Row k="gnomAD">✗ no gnomAD frequency in the file: the viewer's <i>VCF › gnomAD API</i> switch looks the alleles up (gnomAD v4.1 on GRCh38, v2.1.1 on GRCh37)</Row>}
          {otherFreq.map(f => <Row key={f.where + f.key} k="other">{f.key} <span className="text-slate-500">({f.where})</span>{f.description && <div className="text-slate-500 text-[11px]">{f.description}</div>}</Row>)}
        </div>
        <H>Predictions and clinical significance</H>
        {d.predictors.length ? d.predictors.map(p => <Row key={p.name} k={p.name}>{p.where}</Row>) : <div className="text-slate-500">No predictor score found (REVEL, CADD, SpliceAI, AlphaMissense, PrimateAI, BayesDel, SIFT, PolyPhen).</div>}
        {d.clinvar.length > 0 && <Row k="ClinVar">{d.clinvar.join(' · ')}</Row>}
        <H>Sample fields (FORMAT)</H>
        {d.format.length ? (
          <>
            <Row k="Fields">{d.format.map(f => f.id).join(' · ')}</Row>
            <Row k="Allele fraction">{fmt.has('AD') ? 'from AD (the min VAF filter and the panel use it)' : fmt.has('AF') || fmt.has('VAF') ? `from ${fmt.has('VAF') ? 'VAF' : 'AF'}` : 'none (no AD, AF or VAF): the min VAF filter keeps every call'}</Row>
            <Row k="Genotypes">{fmt.has('GT') ? `GT${fmt.has('PS') || fmt.has('PGT') ? ', phased (PS / PGT)' : ''}` : 'no GT: zygosity unknown'}</Row>
          </>
        ) : <div className="text-slate-500">None: a sites-only file.</div>}
        {d.filters.length > 0 && (
          <details className="mt-2"><summary className="cursor-pointer text-slate-600">{d.filters.length} FILTER value{d.filters.length === 1 ? '' : 's'} defined</summary>
            <div className="mt-1">{d.filters.map(f => <Row key={f.id} k={f.id}>{f.description}</Row>)}</div>
          </details>
        )}
        <Actions><button className={`${btn} text-red-700`} onClick={() => { t.onRemove(); onClose(); }}>Remove</button></Actions>
      </div>
    </>
  );
}
