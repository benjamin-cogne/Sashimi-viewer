/**
 * The panel of a VCF variant clicked in a variant track, docked on the right of the viewer, beside the plot (which narrows to make room): the call (alleles, quality,
 * filter, the sample's genotype and FORMAT values), its consequence on every transcript of the gene (from the file's VEP
 * / SnpEff annotation when it has one for that transcript, else computed: vcfConsequence.ts), the scores and frequencies
 * the file carries, and the NMD test on the transcript chosen, which the splicing cartoon can play. A ClinVar variant
 * (the ClinVar track) or a known variant (typed by the user) opens here too, its allele as a record without samples: its
 * classification, or its names as typed and on the genome, instead of the call.
 */
import { latestClass, VDB_CLASS, type DbVariant } from '../../standalone/variantDb';
import { deltaClass, isShownTx, mergedTranscripts, type SpliceSite, type SpliceTx, type SplicePrediction } from './spliceLookup';
import { useEffect, useMemo, useRef, useState } from 'react';
import type { SashimiDataSource } from './datasource';
import type { AllTranscripts, TranscriptModel } from './types';
import type { TxModel } from './geometry';
import type { SpliceStory } from './spliceModel';
import { clinvarUrl, type ClinvarVariant } from './clinvar';
import type { KnownVariant } from './types';
import {
  CONS, ZYG_TEXT, alleleOf, alleleSpan, annotatedConsequences, clinvarOf, filterPassed, popFreqDetail, sameTranscript, sampleFields, scoresOf, termText, vafOf, zygosityOf,
  type TxConsequence, type VcfHeader, type VcfRecord,
  alleleKey, SCORES, svEvent, svWhere, type GnomadFreq,
} from './vcfModel';
import { computeConsequence, nmdTest, seqFromWindows, txSequence, txWindows, type NmdTest, type TxSeq } from './vcfConsequence';

/** the annotation keys of a CADD score (VEP's CADD_PHRED, CADD): vcfModel's */
const CADD_KEY = SCORES.find(x => x.name === 'CADD')!.re;

export interface VcfSelection {
  file: string; header: VcfHeader; rec: VcfRecord; a: number; sampleIdx: number | null;
  /** a ClinVar variant (its record built from ClinVar's VCF allele): its classification shown instead of the call */
  clinvar?: ClinvarVariant;
  /** a known variant (the Known variants panel): its names instead of the call */
  known?: KnownVariant;
}

/** a gene's transcript as the viewer models it (0-based half-open, exon ranks in transcription order) */
export function txModelOf(t: TranscriptModel, chrom: string, geneName: string): TxModel {
  const sorted = [...t.exons].map(e => ({ start: e.start - 1, end: e.end })).sort((a, b) => a.start - b.start);
  const coding = t.cds_start != null && t.cds_end != null;
  return {
    geneName, transcriptId: t.id, isMane: t.is_mane, modelKind: t.is_mane ? 'mane' : 'chosen', biotype: t.biotype, chrom, strand: t.strand > 0 ? 1 : -1,
    start: t.start - 1, end: t.end, exons: sorted.map((e, i) => ({ ...e, rank: t.strand > 0 ? i + 1 : sorted.length - i })),
    cdsStart: coding ? t.cds_start! - 1 : null, cdsEnd: coding ? t.cds_end! : null,
  };
}

const Disc = ({ color, z, size = 14, dashed = false }: { color: string; z: 'het' | 'hom' | 'hemi' | null; size?: number; dashed?: boolean }) => (
  <span aria-hidden="true" className="inline-block shrink-0 rounded-full box-border" style={{ width: size, height: size, border: `2px ${dashed ? 'dashed' : 'solid'} ${color}`,
    background: dashed ? '#fff' : z === 'het' ? `linear-gradient(90deg, ${color} 50%, #fff 50%)` : color }} />
);
/** HGVS without the transcript the annotation prefixes it with (NM_007294.4:p.(…) → p.(…)) */
export const shortHgvs = (h: string | undefined) => (h ? h.replace(/^[^:]*:/, '') : undefined);
const H = ({ children }: { children: React.ReactNode }) => <div className="text-[10.5px] font-bold tracking-[.08em] uppercase text-slate-500 mb-1.5">{children}</div>;

type PanelProps = Parameters<typeof AllelePanel>[0];

export default function VcfVariantPanel(p: PanelProps) {
  return p.sel.clinvar && !p.sel.clinvar.vcf ? <ClinvarNoAllele {...p} /> : <AllelePanel {...p} />;
}

/** A ClinVar entry without an exact allele (UCSC's vcfDesc "chr17:-1:na>na": an insertion given by its length, a CNV):
 *  ClinVar's record alone, nothing computed from an allele. */
function ClinvarNoAllele({ sel, chrom, onClose, onGo }: PanelProps) {
  const v = sel.clinvar!;
  return (
    <aside className="sticky top-2 self-start shrink-0 w-[400px] max-w-[45vw] max-h-[calc(100vh-1rem)] mr-2 mt-1 mb-2 flex flex-col rounded-xl border border-violet-200 bg-white shadow-md text-[12px] text-slate-800" data-vcf-panel aria-label="Variant details">
      <div className="flex items-start gap-2 px-4 pt-3 pb-2 border-b border-slate-100">
        <div className="min-w-0 flex-1">
          <div className="font-mono text-[15px] font-semibold text-slate-900 break-all" data-vcf-panel-hgvs>{shortHgvs(v.hgvs ?? undefined) ?? `${chrom}:${v.start + 1}`}{v.protein && <span className="ml-2 text-[13px] font-medium text-slate-600">{v.protein}</span>}</div>
          <div className="font-mono text-[11px] text-slate-500 truncate">{chrom}:{(v.start + 1).toLocaleString('en-US')}{v.end > v.start + 1 ? `-${v.end.toLocaleString('en-US')}` : ''} · no exact allele</div>
        </div>
        <button type="button" onClick={onClose} className="w-7 h-7 grid place-items-center rounded-md text-slate-400 hover:text-slate-700 hover:bg-slate-100 text-lg leading-none" title="Close the panel (Esc)" aria-label="Close the variant panel">×</button>
      </div>
      <div className="flex-1 overflow-y-auto px-4 py-3 space-y-4">
        <ClinvarSection v={v} />
        <div className="text-slate-500" data-clinvar-no-allele>Consequences, NMD test, splicing predictions (SpliceAI, Pangolin), frequencies and scores: not available, ClinVar gives no exact allele.</div>
      </div>
      <div className="flex flex-wrap gap-1.5 px-4 py-2.5 border-t border-slate-100">
        <button type="button" onClick={() => onGo({ chrom, start: Math.max(1, v.start - 40), end: v.end + 40 })} className="h-7 px-3 rounded-md text-[12px] font-semibold bg-accent-600 text-white hover:bg-accent-700">Zoom to it</button>
        <a className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50 inline-flex items-center" href={clinvarUrl(v)} target="_blank" rel="noreferrer" data-clinvar-link>ClinVar</a>
      </div>
    </aside>
  );
}

function AllelePanel({ sel, ds, tx, ts, chrom, build, apiFreq, gnomad, apiCadd, splice, onSplice, onClose, onCartoon, onGo, geneTranscripts }: {
  sel: VcfSelection; ds: SashimiDataSource; tx: TxModel | null; ts: TxSeq | null; chrom: string; build: string;
  /** the gene's transcripts as the viewer asks for them (its id and region: the same cached request), when it is the gene shown */
  geneTranscripts?: (geneName: string) => Promise<AllTranscripts> | null;
  /** the allele's splicing predictions (SpliceAI-lookup), when asked: loading, an error, or the result */
  splice?: { status: 'loading' } | { status: 'error'; error: string } | { status: 'done'; result: SplicePrediction };
  /** ask the splicing predictions (the viewer runs them and adds the variant to its Splicing predictions track) */
  onSplice?: (opts: { distance: number; masked: boolean }) => void;
  /** the allele's frequency from the gnomAD API when its file gives none (null: not in gnomAD; undefined: not read) */
  apiFreq?: GnomadFreq | null;
  /**
   * the allele's gnomAD key (gnomadKeyOf: an indel left-aligned); `exact` false: an indel not left-aligned, whose
   * absence from gnomAD at that key proves nothing (apiFreq is then never null)
   */
  gnomad?: { key: string; exact: boolean };
  /** the allele's CADD PHRED from CADD 1.7 (UCSC's tracks) when its file gives none (null: CADD has none; undefined: not read) */
  apiCadd?: number | null;
  onClose: () => void;
  /** play an NMD test in the splicing cartoon */
  onCartoon: (story: SpliceStory, tx: TxModel, label: string) => void;
  onGo: (locus: { chrom: string; start: number; end: number }) => void;
}) {
  const { rec, header, a, sampleIdx, clinvar: cv, known: kv } = sel;
  // a variant database's record: its classification history and patients in place of the call
  const dbv = useMemo(() => ds.dbVariantOf?.(sel.file, rec) ?? null, [ds, sel.file, rec]);
  const dbCls = dbv ? latestClass(dbv) ?? 0 : null;
  const al = useMemo(() => alleleOf(rec, a), [rec, a]);
  const span = useMemo(() => alleleSpan(al, rec), [al, rec]);
  // a structural allele (<DEL> to its END): no sequence change to build a transcript from; named by the bases it changes
  const sv = svEvent(al, span), svAt = svWhere(chrom, al, span);
  const annotated = useMemo(() => annotatedConsequences(rec, header, a), [rec, header, a]);
  // the gene's transcripts and their sequences (each fetched once), for the consequences the file does not give
  const [models, setModels] = useState<TxModel[] | null>(null);
  const seqs = useRef(new Map<string, Promise<TxSeq | null>>());
  const [seqOf, setSeqOf] = useState<Record<string, TxSeq | null>>({});
  useEffect(() => {
    if (!tx) { setModels([]); return; }
    let off = false;
    (geneTranscripts?.(tx.geneName) ?? ds.getAllTranscripts(tx.geneName)).then(d => {
      if (off) return;
      const ms = d.transcripts.map(t => txModelOf(t, chrom, tx.geneName)).filter(m => span[0] < m.end + 5000 && span[1] > m.start - 5000);
      // the transcript shown first, MANE Select next
      ms.sort((x, y) => Number(sameTranscript(y.transcriptId, tx.transcriptId)) - Number(sameTranscript(x.transcriptId, tx.transcriptId)) || Number(y.isMane) - Number(x.isMane));
      setModels(ms.length ? ms : [tx]);
    }).catch(() => { if (!off) setModels([tx]); });
    return () => { off = true; };
  }, [ds, tx, chrom, span]); // eslint-disable-line react-hooks/exhaustive-deps -- geneTranscripts: a new function each render, the same request
  // one row per transcript: the file's consequence when it lists it, else the one computed here; then the file's other transcripts
  const rows = useMemo(() => {
    const out: { model: TxModel | null; c: TxConsequence; shown: boolean; mane: boolean }[] = [];
    for (const m of models ?? []) {
      const f = annotated.find(x => sameTranscript(x.transcript, m.transcriptId));
      const c = f ?? computeConsequence(al, span, m, seqOf[m.transcriptId] ?? null);
      out.push({ model: m, c, shown: !!tx && sameTranscript(m.transcriptId, tx.transcriptId), mane: m.isMane });
    }
    for (const f of annotated) if (!out.some(r => sameTranscript(r.c.transcript, f.transcript))) out.push({ model: null, c: f, shown: false, mane: /MANE/i.test(f.fields?.MANE_SELECT ?? f.fields?.MANE ?? '') });
    return out;
  }, [models, annotated, al, span, seqOf, tx]);
  const main = rows.find(r => r.shown) ?? rows[0];
  /** the transcript shown, MANE Select, those the file annotates first; the others on demand */
  const [allRows, setAllRows] = useState(false);
  const ROWS_SHOWN = 5;
  const ordered = useMemo(() => [...rows].sort((x, y) => Number(y.shown) - Number(x.shown) || Number(y.mane) - Number(x.mane) || Number(y.c.source === 'file') - Number(x.c.source === 'file')), [rows]);
  const listed = allRows ? ordered : ordered.slice(0, ROWS_SHOWN);
  useEffect(() => {
    // the sequences of the transcripts listed only (a gene may have hundreds: BRCA1 368 in RefSeq), non-coding ones too
    // (an n. name follows the 3′ rule as a c. one)
    for (const m of listed.map(r => r.model).filter((x): x is TxModel => !!x)) {
      if (seqs.current.has(m.transcriptId)) continue;
      if (ts && tx && sameTranscript(m.transcriptId, tx.transcriptId)) { seqs.current.set(m.transcriptId, Promise.resolve(ts)); setSeqOf(p => ({ ...p, [m.transcriptId]: ts })); continue; }
      const p = (async () => {
        const ws = txWindows(m), got = await Promise.all(ws.map(([x, y]) => ds.getReference(chrom, x, y)));
        if (got.some(g => g == null)) return null;
        return txSequence(m, seqFromWindows(ws, got as string[]));
      })().catch(() => null);
      seqs.current.set(m.transcriptId, p);
      void p.then(v => setSeqOf(prev => ({ ...prev, [m.transcriptId]: v })));
    }
  }, [listed, ds, chrom, ts, tx]);
  const cat = main ? CONS[main.c.cat] : CONS.other;
  const z = sampleIdx != null ? zygosityOf(rec, sampleIdx, a) : null;
  const fmt = sampleIdx != null ? sampleFields(rec, sampleIdx) : {};
  // the VAF the min-VAF filter reads (vafOf: the allele's AD over the sum of AD, else its AF / VAF field)
  const ad = (fmt.AD ?? '').split(',').map(Number);
  const altN = ad[a], adSum = ad.reduce((x, y) => x + (Number.isFinite(y) ? y : 0), 0);
  const adVaf = Number.isFinite(altN) && adSum > 0;
  const vaf = sampleIdx != null ? vafOf(rec, sampleIdx, a) : null;
  // the file's scores and population frequency, read at the allele; the frequency the gnomAD AF filter reads (popFreqOf)
  const fileAnn = main?.c.source === 'file' ? main.c : annotated[0] ?? null;
  const { scores: fileScores } = useMemo(() => scoresOf(rec, al, fileAnn, header, a), [rec, al, fileAnn, header, a]);
  const freq = useMemo(() => popFreqDetail(rec, a, fileAnn, header), [rec, a, fileAnn, header]);
  // CADD from CADD 1.7 (UCSC's tracks) when the file has none, as one of the scores
  const scores = apiCadd != null && !fileScores.some(s => s.name === 'CADD')
    ? [...fileScores, { name: 'CADD', value: apiCadd, text: apiCadd.toFixed(1), max: 40, cut: 20, higherWorse: true, source: 'CADD 1.7 (UCSC)' }] : fileScores;
  // the allele's CADD (the file's, else CADD 1.7's), for the table's column
  const alleleCadd = (() => { const sc = scores.find(x => x.name === 'CADD'); return sc ? { v: sc.value, src: sc.source === 'CADD 1.7 (UCSC)' ? 'the allele\'s, CADD 1.7 (UCSC)' : `the allele's, the file's ${sc.source}` } : null; })();
  const clin = cv ? cv.sign : clinvarOf(rec, annotated[0] ?? null);
  // the NMD test: on the transcript chosen (the one shown by default)
  const [nmdTx, setNmdTx] = useState<string | null>(null);
  const [nmd, setNmd] = useState<{ tx: TxModel; test: NmdTest } | { error: string } | null>(null);
  const [nmdBusy, setNmdBusy] = useState(false);
  const nmdModel = (models ?? []).find(m => m.transcriptId === (nmdTx ?? main?.model?.transcriptId)) ?? main?.model ?? null;
  const runNmd = async () => {
    if (!nmdModel || sv) return;
    setNmdBusy(true); setNmd(null);
    try {
      if (nmdModel.cdsStart == null || nmdModel.cdsEnd == null) throw new Error(`${nmdModel.transcriptId} is not coding: no NMD test`);
      const seq = await (seqs.current.get(nmdModel.transcriptId) ?? Promise.resolve(seqOf[nmdModel.transcriptId] ?? null));
      if (!seq) throw new Error('no reference sequence for this transcript (add a FASTA, or allow the UCSC / Ensembl APIs)');
      const features = await ds.getProteinDomains({ transcriptId: nmdModel.transcriptId, translationId: nmdModel.translationId, chrom, strand: nmdModel.strand, exons: nmdModel.exons, cdsStart: nmdModel.cdsStart, cdsEnd: nmdModel.cdsEnd }).catch(() => []);
      // computed on this transcript, whatever the file says: the test reads the same transcript it builds
      const c = computeConsequence(al, span, nmdModel, seq);
      setNmd({ tx: nmdModel, test: nmdTest(al, span, nmdModel, seq, c, features) });
    } catch (e) { setNmd({ error: (e as Error).message }); }
    setNmdBusy(false);
  };
  useEffect(() => { setNmd(null); setNmdTx(null); }, [rec, a]);

  const pass = filterPassed(rec);
  // the allele as gnomAD names it: minimal, an indel left-aligned (gnomadKeyOf); the viewer's key when it gives one
  const gnomadId = gnomad?.key ?? alleleKey(chrom, rec.pos, rec.ref, rec.alts[a - 1] ?? '');
  const dataset = build === 'GRCh37' ? 'gnomad_r2_1' : 'gnomad_r4';
  const fieldDesc = (k: string, m: Map<string, { description: string }>) => m.get(k)?.description ?? '';
  return (
    <aside className="sticky top-2 self-start shrink-0 w-[400px] max-w-[45vw] max-h-[calc(100vh-1rem)] mr-2 mt-1 mb-2 flex flex-col rounded-xl border border-violet-200 bg-white shadow-md text-[12px] text-slate-800" data-vcf-panel aria-label="Variant details">
      <div className="flex items-start gap-2 px-4 pt-3 pb-2 border-b border-slate-100">
        <Disc color={cat.color} z={z} size={18} dashed={!pass} />
        <div className="min-w-0 flex-1">
          <div className="font-mono text-[15px] font-semibold text-slate-900 break-all" title={[main?.c.hgvsc, main?.c.hgvsp].filter(Boolean).join(' ')} data-vcf-panel-hgvs>
            {shortHgvs(main?.c.hgvsc) ?? shortHgvs(main?.c.hgvsp) ?? `${chrom}:${sv ? sv.start + 1 : rec.pos}`}
            {main?.c.hgvsc && main?.c.hgvsp && <span className="ml-2 text-[13px] font-medium text-slate-600">{shortHgvs(main.c.hgvsp)}</span>}
          </div>
          <div className="font-mono text-[11px] text-slate-500 truncate" title={sv ? `VCF record: ${chrom}:${rec.pos} ${rec.ref} ${rec.alts[a - 1]} (POS is the base before the event)` : undefined} data-vcf-panel-where>{svAt ?? <>{chrom}:{rec.pos.toLocaleString('en-US')} {rec.ref}&gt;{rec.alts[a - 1]}</>}{rec.id && rec.id !== '.' ? ` · ${rec.id}` : ''}{main?.c.hgvsc ? ` · ${main.c.hgvsc.replace(/:.*$/, '')}` : ''}</div>
          <div className="flex flex-wrap gap-1.5 mt-1.5">
            <span className="px-1.5 py-0.5 rounded font-semibold text-[11px]" style={{ background: cat.bg, color: cat.fg }}>{main ? termText(main.c.terms[0] ?? '') : 'consequence…'}</span>
            {main?.c.where && <span className="px-1.5 py-0.5 rounded bg-slate-100 text-[11px]">{main.c.where}</span>}
            {sampleIdx != null && <span className="px-1.5 py-0.5 rounded bg-slate-100 text-[11px]">{z ? ZYG_TEXT[z] : 'not carried'} · {header.samples[sampleIdx]}</span>}
            {dbv && <span className="px-1.5 py-0.5 rounded text-[11px] font-semibold" style={{ background: VDB_CLASS[dbCls ?? 0]?.bg, color: VDB_CLASS[dbCls ?? 0]?.color }} data-vdb-badge>Class {dbCls || '–'} · {VDB_CLASS[dbCls ?? 0]?.name}</span>}
            {clin && <span className={`px-1.5 py-0.5 rounded text-[11px] font-semibold ${/pathogenic/i.test(clin) && !/benign/i.test(clin) ? 'bg-red-50 text-red-800' : /benign/i.test(clin) ? 'bg-blue-50 text-blue-800' : 'bg-amber-50 text-amber-800'}`}>ClinVar: {clin}</span>}
          </div>
        </div>
        <button type="button" onClick={onClose} className="w-7 h-7 grid place-items-center rounded-md text-slate-400 hover:text-slate-700 hover:bg-slate-100 text-lg leading-none" title="Close the panel (Esc)" aria-label="Close the variant panel">×</button>
      </div>
      <div className="flex-1 overflow-y-auto px-4 py-3 space-y-4">
        {cv ? <ClinvarSection v={cv} /> : kv ? <KnownSection v={kv} rec={rec} /> : dbv ? <VariantDbSection v={dbv} file={sel.file} build={build} rec={rec} /> : (
        <section>
          <H>Call · {sel.file}</H>
          <div className="grid grid-cols-4 gap-1.5">
            {[['QUAL', rec.qual != null ? String(rec.qual) : '.'], ['FILTER', rec.filter], ['GT', fmt.GT ?? '·'], ['DP', fmt.DP ?? rec.info.DP ?? '·'], ['GQ', fmt.GQ ?? '·'], ['VAF', vaf != null ? `${Math.round(vaf * 100)} %` : '·'], ['AD', fmt.AD ?? '·'], ['PS', fmt.PS ?? '·']].map(([k, v]) => (
              <div key={k} className="rounded-md bg-slate-50 px-2 py-1" title={fieldDesc(k, header.format) || fieldDesc(k, header.info)}>
                <div className="text-[10px] text-slate-500">{k}</div>
                <div className={`font-semibold font-mono text-[12px] truncate ${k === 'FILTER' && !pass ? 'text-amber-700' : ''}`}>{v}</div>
              </div>
            ))}
          </div>
          {vaf != null && adVaf && (
            <div className="flex items-center gap-2 mt-2" title={`AD ${fmt.AD}: this allele's ${altN} reads of ${adSum}${rec.alts.length > 1 ? ' (all alleles)' : ''}`}>
              <span className="text-[11px] text-slate-500 w-14">alt / all</span>
              <div className="flex-1 flex h-2 rounded overflow-hidden bg-slate-200"><div style={{ width: `${(1 - vaf) * 100}%`, background: '#cbd5e1' }} /><div style={{ width: `${vaf * 100}%`, background: cat.color }} /></div>
              <span className="font-mono text-[11px] w-16 text-right">{altN}/{adSum}</span>
            </div>
          )}
          {rec.alts.length > 1 && <div className="mt-1 text-[11px] text-slate-500">multi-allelic: ALT {a} of {rec.alts.length} ({rec.alts.join(', ')})</div>}
        </section>
        )}

        <section>
          <H>Consequence per transcript{rows.length > ROWS_SHOWN ? ` · ${listed.length} of ${rows.length}` : ''}</H>
          {!models && <div className="text-slate-500">reading the gene's transcripts…</div>}
          <div className="grid grid-cols-[118px_110px_minmax(0,1fr)_48px] gap-2 px-2 pb-0.5 text-[10px] font-semibold uppercase tracking-wide text-slate-400" aria-hidden="true">
            <span>transcript</span><span>consequence</span><span>change</span><span className="text-right" title="CADD PHRED: the transcript's in the file's annotation, else the allele's (the file's, or CADD 1.7's from UCSC)">CADD</span>
          </div>
          <div className="space-y-1">
            {listed.map(r => {
              const c = CONS[r.c.cat], picked = (nmdModel && r.model && r.model.transcriptId === nmdModel.transcriptId);
              // CADD: this transcript's line of the file's annotation (VEP's CADD_PHRED), else the allele's score
              const own = Object.entries(r.c.fields ?? {}).find(([k]) => CADD_KEY.test(k))?.[1];
              const ownV = own != null && own !== '' && own !== '.' ? Number(own) : NaN;
              const cadd = Number.isFinite(ownV) ? { v: ownV, src: `the file's ${header.csq?.key ?? 'annotation'} for this transcript` } : alleleCadd;
              return (
                <button type="button" key={`${r.c.transcript}-${r.c.source}`} onClick={() => r.model && setNmdTx(r.model.transcriptId)} disabled={!r.model}
                  className={`w-full grid grid-cols-[118px_110px_minmax(0,1fr)_48px] gap-2 items-center text-left px-2 py-1 rounded-md border ${picked ? 'border-violet-300 bg-violet-50' : 'border-transparent hover:bg-slate-50'}`}
                  title={`${r.c.transcript}${r.mane ? ' · MANE Select' : ''}${r.shown ? ' · the transcript shown' : ''}\n${r.c.terms.map(termText).join(', ')}${r.c.hgvsc ? `\n${r.c.hgvsc}` : ''}${r.c.hgvsp ? ` ${r.c.hgvsp}` : ''}\n${r.c.source === 'file' ? `from the file's ${header.csq?.key} annotation` : 'computed in the page'}${r.model ? '\nclick: the transcript of the NMD test' : ''}`}>
                  <span className="font-mono text-[10.5px] truncate">{r.c.transcript}{r.mane ? ' ★' : ''}{r.shown ? ' ◂' : ''}</span>
                  <span className="flex items-center gap-1.5 min-w-0"><span className="w-2 h-2 rounded-full shrink-0" style={{ background: c.color }} /><span className="truncate">{termText(r.c.terms[0] ?? '')}</span></span>
                  <span className="font-mono text-[10.5px] text-slate-600 truncate">{shortHgvs(r.c.hgvsp) ?? shortHgvs(r.c.hgvsc) ?? r.c.where ?? ''}<span className="ml-1 text-[9.5px] text-slate-400">{r.c.source === 'file' ? 'VCF' : 'calc.'}</span></span>
                  <span className={`text-right font-mono text-[11px] font-semibold rounded px-1 ${!cadd ? 'text-slate-300' : cadd.v >= 30 ? 'bg-red-50 text-red-800' : cadd.v >= 20 ? 'bg-amber-50 text-amber-800' : 'text-slate-600'}`}
                    data-vcf-cadd-cell title={cadd ? `CADD ${cadd.v.toFixed(1)} · ${cadd.src}` : 'no CADD score (an indel CADD did not pre-score, or not read yet)'}>{cadd ? cadd.v.toFixed(1) : '·'}</span>
                </button>
              );
            })}
          </div>
          {rows.length > ROWS_SHOWN && <button type="button" className="mt-1 text-[11.5px] underline text-accent-700" onClick={() => setAllRows(v => !v)}>{allRows ? 'the first ones only' : `show all ${rows.length} transcripts`}</button>}
          <div className="text-[10.5px] text-slate-500 mt-1">★ MANE Select · ◂ the transcript shown · VCF: the file's {header.csq ? `${header.csq.key} (${header.csq.tool})` : ''} annotation · calc.: computed from the reference and the transcript model{header.csq ? ' where the file gives none' : ''}</div>
        </section>

        <section data-vcf-nmd>
          <H>NMD test</H>
          <div className="flex items-center gap-2 flex-wrap">
            <span className="text-slate-600">on <b className="font-mono text-[11px]">{nmdModel?.transcriptId ?? '…'}</b></span>
            <button type="button" onClick={() => void runNmd()} disabled={!nmdModel || nmdBusy || !!sv} data-vcf-nmd-run
              className="ml-auto h-7 px-3 rounded-md text-[12px] font-semibold bg-violet-700 text-white hover:bg-violet-800 disabled:opacity-40">{nmdBusy ? 'testing…' : 'Test NMD'}</button>
          </div>
          {nmd && 'error' in nmd && <div className="mt-2 text-red-600">{nmd.error}</div>}
          {nmd && 'test' in nmd && (() => {
            const { story, note, assumed } = nmd.test, v = story.verdict;
            const tone = v.verdict === 'nmd_borderline' ? 'border-orange-300 bg-orange-50 text-orange-900' : v.degraded ? 'border-red-200 bg-red-50 text-red-900' : v.verdict === 'no_ptc' ? 'border-emerald-200 bg-emerald-50 text-emerald-900' : 'border-amber-200 bg-amber-50 text-amber-900';
            return (
              <div className="mt-2 space-y-2" data-vcf-nmd-result>
                <div className={`rounded-lg border px-3 py-2 ${tone}`}>
                  <div className="font-semibold">{v.headline}{assumed ? ' (assumed)' : ''}</div>
                  <div className="text-[11.5px] mt-0.5 leading-snug">{v.text}</div>
                </div>
                <div className="text-[11.5px] text-slate-700"><b>Protein:</b> {story.diff.text}</div>
                {note && <div className="text-[11px] text-slate-500">{note}</div>}
                {story.domains.length > 0 && (
                  <div className="text-[11.5px]">
                    <b>Domains:</b> {story.domains.map(d => `${d.domain.description || d.domain.id} ${d.state === 'intact' ? 'kept' : d.state}`).join(' · ')}
                  </div>
                )}
                <button type="button" onClick={() => onCartoon(story, nmd.tx, `${sel.file} · ${shortHgvs(main?.c.hgvsc) ?? ''}`)} className="h-7 px-3 rounded-md text-[12px] font-medium border border-violet-300 text-violet-800 bg-white hover:bg-violet-50">Play it in the splicing cartoon</button>
              </div>
            );
          })()}
          {sv && <div className="mt-1 text-[11.5px] text-slate-700" data-vcf-nmd-sv>Not computed for a structural allele ({al.raw}): the test builds the transcript from a sequence change, which a symbolic allele does not give. Its effect on each transcript is the consequence above: {sv.kind === 'DEL' ? 'the exons it deletes, and whether the coding bases lost keep the frame' : sv.kind === 'DUP' ? 'the exons it duplicates' : sv.kind === 'INV' ? 'the exons it inverts' : 'the exon it is inserted into'}.</div>}
          {!nmd && !sv && <div className="mt-1 text-[11px] text-slate-500">The transcript is built from the reference with this allele and translated: a premature stop is judged by the 50-nt rule of PVS1 (last exon, within 50 nt of the last junction, start-proximal; 51–55 nt: NMD, borderline); a canonical splice-site allele is tested as the skipping of its exon. Click a transcript above to test another.</div>}
        </section>

        {(scores.length > 0 || freq || apiFreq !== undefined) && (
          <section>
            <H>Predictions and frequency</H>
            <div className="space-y-1.5">
              {scores.map(s => {
                const bad = s.cut == null ? false : s.higherWorse ? s.value >= s.cut : s.value <= s.cut;
                return (
                  <div key={s.name} className="grid grid-cols-[100px_minmax(0,1fr)_64px] gap-2 items-center" title={`${s.name}: ${s.text} (${s.source})${s.cut != null ? `; usual cut-off ${s.cut}` : ''}`}>
                    <span>{s.name}</span>
                    <div className="relative h-2 rounded bg-slate-200">
                      <div className="h-2 rounded" style={{ width: `${Math.min(100, (s.value / s.max) * 100)}%`, background: bad ? (s.name === 'SpliceAI' ? '#7c3aed' : '#b91c1c') : '#94a3b8' }} />
                      {s.cut != null && <div className="absolute -top-1 w-[1.5px] h-4 bg-slate-900/50" style={{ left: `${(s.cut / s.max) * 100}%` }} />}
                    </div>
                    <b className="font-mono text-[11px] text-right">{s.max === 1 ? s.value.toFixed(2) : s.value.toFixed(1)}</b>
                  </div>
                );
              })}
              {freq && <div className="text-slate-700" data-vcf-freq title="The highest population frequency the file gives the allele: the one the gnomAD AF filter reads">{freq.key}: <b className="font-mono">{freq.value < 0.001 && freq.value > 0 ? freq.value.toExponential(1) : freq.value.toFixed(4)}</b></div>}
              {!freq && gnomad && !gnomad.exact && apiFreq === undefined && <div className="text-slate-700" data-vcf-gnomad>gnomAD: not known <span className="text-slate-500">(an indel the page could not left-align, the reference around it not read: gnomAD may list it elsewhere in its repeat)</span></div>}
              {!freq && apiFreq !== undefined && (() => {
                const fx = (x: number) => (x < 0.001 && x > 0 ? x.toExponential(1) : x.toFixed(4));
                const url = `https://gnomad.broadinstitute.org/variant/${gnomadId}?dataset=${dataset}`;
                return apiFreq ? (
                  <div className="text-slate-700" data-vcf-gnomad title={`From the gnomAD API (the file gives no frequency): ${apiFreq.version === 'v4.1' ? 'exomes and genomes joint' : 'exomes and genomes together'}`}>
                    gnomAD {apiFreq.version}: <b className="font-mono">{fx(apiFreq.af)}</b> <span className="text-slate-500">({apiFreq.ac.toLocaleString('en-US')} / {apiFreq.an.toLocaleString('en-US')}{apiFreq.hom ? `, ${apiFreq.hom} homozygous` : ''}{apiFreq.exomeAf != null ? ` · exomes ${fx(apiFreq.exomeAf)}` : ''}{apiFreq.genomeAf != null ? ` · genomes ${fx(apiFreq.genomeAf)}` : ''})</span>{' '}
                    <a href={url} target="_blank" rel="noreferrer" className="underline text-accent-700">gnomAD</a>
                  </div>
                ) : <div className="text-slate-700" data-vcf-gnomad>Not in gnomAD {build === 'GRCh37' ? 'v2.1.1' : 'v4.1'} <span className="text-slate-500">(gnomAD API)</span></div>;
              })()}
            </div>
          </section>
        )}

        {onSplice && (
          <section data-splice-section>
            <H>Splicing predictions · SpliceAI and Pangolin</H>
            <SplicePanel splice={splice} onSplice={onSplice} shownTx={tx?.transcriptId ?? null} build={build} />
          </section>
        )}

        {!cv && !kv && !dbv && <section>
          <details>
            <summary className="cursor-pointer text-[10.5px] font-bold tracking-[.08em] uppercase text-slate-500">All INFO and FORMAT fields</summary>
            <div className="mt-2 space-y-0.5 font-mono text-[10.5px]">
              {Object.entries(rec.info).filter(([k]) => k !== header.csq?.key).map(([k, v]) => (
                <div key={k} className="grid grid-cols-[110px_minmax(0,1fr)] gap-2" title={fieldDesc(k, header.info)}><span className="text-slate-500 truncate">{k}</span><span className="break-all">{v || '✓'}</span></div>
              ))}
              {Object.entries(fmt).map(([k, v]) => (
                <div key={`f-${k}`} className="grid grid-cols-[110px_minmax(0,1fr)] gap-2" title={fieldDesc(k, header.format)}><span className="text-violet-700 truncate">{k}</span><span className="break-all">{v}</span></div>
              ))}
            </div>
          </details>
        </section>}
      </div>
      <div className="flex flex-wrap gap-1.5 px-4 py-2.5 border-t border-slate-100">
        <button type="button" onClick={() => onGo({ chrom, start: Math.max(1, rec.pos - 40), end: rec.pos + rec.ref.length + 40 })} className="h-7 px-3 rounded-md text-[12px] font-semibold bg-accent-600 text-white hover:bg-accent-700">Zoom to it</button>
        <button type="button" onClick={() => void navigator.clipboard?.writeText(`${chrom}\t${rec.pos}\t${rec.id}\t${rec.ref}\t${rec.alts[a - 1]}`)} className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50" title="Copy CHROM POS ID REF ALT">Copy VCF line</button>
        {main?.c.hgvsc && <button type="button" onClick={() => void navigator.clipboard?.writeText(`${main.c.hgvsc}${main.c.hgvsp ? ` ${main.c.hgvsp}` : ''}`)} className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50">Copy HGVS</button>}
        {build !== 'custom' && <a className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50 inline-flex items-center" href={`https://gnomad.broadinstitute.org/variant/${gnomadId}?dataset=${dataset}`} target="_blank" rel="noreferrer">gnomAD</a>}
        {cv && <a className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50 inline-flex items-center" href={clinvarUrl(cv)} target="_blank" rel="noreferrer" data-clinvar-link>ClinVar</a>}
        {!cv && !kv && rec.id && /^rs\d+$/.test(rec.id) && <a className="h-7 px-3 rounded-md text-[12px] border border-slate-200 hover:bg-slate-50 inline-flex items-center" href={`https://www.ncbi.nlm.nih.gov/clinvar/?term=${rec.id}`} target="_blank" rel="noreferrer">ClinVar</a>}
      </div>
    </aside>
  );
}

/** A known variant's names: as typed, on the genome (NC_…:g., 3′ rule), as VCF, and its label. */
function KnownSection({ v, rec }: { v: KnownVariant; rec: VcfRecord }) {
  const rows: [string, string | undefined][] = [
    ['Typed', v.text], ['Label', v.label !== v.text ? v.label : undefined], ['Transcript', v.cdna], ['Genomic', v.hgvsg],
    ['VCF', `${rec.chrom} ${rec.pos} ${rec.ref} ${rec.alts[0]}`], ['Build', v.build ?? undefined],
  ];
  return (
    <section data-known-section>
      <H>Known variant{v.gene ? ` · ${v.gene}` : ''}</H>
      <div className="space-y-0.5">
        {rows.filter(([, x]) => x).map(([k, x]) => (
          <div key={k} className="grid grid-cols-[78px_minmax(0,1fr)] gap-2 items-baseline">
            <span className="text-[11px] text-slate-500">{k}</span>
            <span className="font-mono text-[11.5px] break-all select-all">{x}</span>
          </div>
        ))}
      </div>
      <div className="text-[10.5px] text-slate-500 mt-1">The genomic name follows the HGVS 3′ rule on the + strand; the c. and p. names below are computed in the page on each transcript from this allele.</div>
    </section>
  );
}

/** a date as the database writes it (ISO, a time after it), shortened to the day */
const day = (t: string) => (t ? t.replace('T', ' ').slice(0, 10) : '');
/** ACMG criteria as chips: pathogenic ones (PVS, PS, PM, PP) red to amber, benign ones (BA, BS, BP) green */
function AcmgChips({ text }: { text: string }) {
  const list = text.split(/[,;\s]+/).map(x => x.trim()).filter(Boolean);
  if (!list.length) return null;
  const tone = (c: string) => (/^PVS/i.test(c) ? 'bg-red-100 text-red-800' : /^PS/i.test(c) ? 'bg-orange-100 text-orange-800' : /^PM/i.test(c) ? 'bg-amber-100 text-amber-800'
    : /^PP/i.test(c) ? 'bg-yellow-50 text-yellow-800' : /^B/i.test(c) ? 'bg-green-100 text-green-800' : 'bg-slate-100 text-slate-700');
  return <span className="inline-flex flex-wrap gap-1">{list.map((c, i) => <span key={`${c}${i}`} className={`px-1.5 py-px rounded font-mono text-[10.5px] font-semibold ${tone(c)}`}>{c}</span>)}</span>;
}
/** A variant database's record: its latest class and criteria, its names as recorded, its classification history and its patients. */
function VariantDbSection({ v, file, build, rec }: { v: DbVariant; file: string; build: string; rec: VcfRecord }) {
  const cls = latestClass(v) ?? 0, k = VDB_CLASS[cls] ?? VDB_CLASS[0];
  const last = [...v.history].reverse().find(e => e.cls != null) ?? v.history[v.history.length - 1];
  const history = [...v.history].reverse();
  const [allHist, setAllHist] = useState(false);
  const shownHist = allHist ? history : history.slice(0, 4);
  return (
    <section data-vdb-section>
      <H>Variant database · {file}</H>
      <div className="rounded-lg border px-3 py-2" style={{ borderColor: k.color, background: k.bg }}>
        <div className="flex items-center gap-2">
          <span className="w-7 h-7 rounded-full grid place-items-center text-white font-bold text-[14px] shrink-0" style={{ background: k.color }}>{cls || '–'}</span>
          <div className="min-w-0">
            <div className="font-semibold text-[13px]" style={{ color: k.color }}>{k.name[0].toUpperCase()}{k.name.slice(1)}</div>
            <div className="text-[11px] text-slate-600">{last ? `${day(last.updated || last.created)}${last.by ? ` · ${last.by}` : ''}` : 'no classification recorded'}</div>
          </div>
        </div>
        {last?.acmg && <div className="mt-1.5"><AcmgChips text={last.acmg} /></div>}
      </div>
      <div className="mt-2 space-y-0.5 text-[11.5px]">
        {v.ann.map((a, i) => (
          <div key={i} className="font-mono text-[11px] break-all"><span className="font-sans font-semibold">{a.gene}</span> {a.transcript}:{a.c}{a.p ? <span className="text-slate-600"> {a.p}</span> : null}{a.effect ? <span className="font-sans text-slate-500"> · {a.effect}</span> : null}</div>
        ))}
        <div className="font-mono text-[11px] text-slate-500 break-all">{v.assembly} {v.chrom}:{v.g}{v.assembly !== build ? <span className="font-sans"> · lifted to {build}</span> : null} · <span className="font-sans">{v.type}</span></div>
        {rec.info.DBREF && <div className="mt-1 rounded border border-red-200 bg-red-50 px-2 py-1 text-[11px] text-red-800" data-vdb-refbad>
          ⚠ The database stores <span className="font-mono">{rec.info.DBREF}</span> there; the {build} genome holds <span className="font-mono">{rec.info.GREF ?? '?'}</span>. The allele is drawn on the genome's bases: check the entry and its build.</div>}
      </div>
      {history.length > 0 && (
        <div className="mt-3">
          <div className="text-[10.5px] font-semibold text-slate-500 mb-1">Classification history · {history.length}</div>
          <ol className="relative border-l border-slate-200 ml-2 space-y-2" data-vdb-history>
            {shownHist.map((e, i) => {
              const ek = VDB_CLASS[e.cls ?? 0] ?? VDB_CLASS[0];
              return (
                <li key={i} className="ml-3">
                  <span className="absolute -left-[5px] mt-1 w-2.5 h-2.5 rounded-full ring-2 ring-white" style={{ background: ek.color }} />
                  <div className="flex flex-wrap items-center gap-1.5">
                    <span className="text-[11px] font-semibold" style={{ color: ek.color }}>{e.cls != null ? `class ${e.cls}${e.cls ? ` · ${ek.name}` : ''}` : 'no class'}</span>
                    <span className="text-[10.5px] text-slate-500">{day(e.updated || e.created)}{e.by ? ` · ${e.by}` : ''}</span>
                  </div>
                  {e.acmg && <div className="mt-0.5"><AcmgChips text={e.acmg} /></div>}
                  {e.note && <div className="mt-0.5 text-[11.5px] text-slate-700 whitespace-pre-wrap break-words">{e.note}</div>}
                </li>
              );
            })}
          </ol>
          {history.length > 4 && <button type="button" onClick={() => setAllHist(x => !x)} className="mt-1 text-[11px] text-accent-700 hover:underline">{allHist ? 'show the latest only' : `show all ${history.length}`}</button>}
        </div>
      )}
      {v.patients.length > 0 && (
        <div className="mt-3" data-vdb-patients>
          <div className="text-[10.5px] font-semibold text-slate-500 mb-1">Patients · {v.patients.length}</div>
          <div className="space-y-1.5">
            {v.patients.map((p, i) => (
              <div key={i} className="rounded-md border border-slate-200 px-2 py-1.5">
                <div className="flex flex-wrap items-baseline gap-x-2">
                  <span className="font-semibold text-[12px]">{p.id}</span>
                  {p.family && <span className="text-[11px] text-slate-500">family {p.family}</span>}
                  <span className="ml-auto text-[10.5px] text-slate-400">{day(p.created)}{p.by ? ` · ${p.by}` : ''}</span>
                </div>
                {p.phenotype && <div className="text-[11.5px] text-slate-700 mt-0.5">{p.phenotype}</div>}
                {p.hpo && <div className="flex flex-wrap gap-1 mt-0.5">{p.hpo.split(/[,;|]+/).map(h => h.trim()).filter(Boolean).map((h, j) => <span key={j} className="px-1.5 py-px rounded bg-violet-50 text-violet-800 font-mono text-[10.5px]">{h}</span>)}</div>}
                {p.rna && <div className="text-[11.5px] mt-0.5"><span className="text-slate-500">RNA analysis:</span> {p.rna}</div>}
                {p.comment && <div className="text-[11.5px] text-slate-600 mt-0.5 whitespace-pre-wrap break-words">{p.comment}</div>}
              </div>
            ))}
          </div>
        </div>
      )}
      <div className="text-[10.5px] text-slate-500 mt-2">Read from the file in this browser; the consequences below are computed in the page from its allele{v.assembly !== build ? ` lifted to ${build}` : ''}.</div>
    </section>
  );
}

/** A ClinVar variant's classification: significance and review, conditions, origin, ClinVar's own names. */
function ClinvarSection({ v }: { v: ClinvarVariant }) {
  const cells: [string, string][] = [['Significance', v.sign], ['Review', `${'★'.repeat(v.stars)}${'☆'.repeat(Math.max(0, 4 - v.stars))}`], ['Origin', v.origin || '·'], ['Type', v.type || v.kind]];
  return (
    <section data-clinvar-section>
      <H>ClinVar · {v.id}</H>
      <div className="grid grid-cols-4 gap-1.5">
        {cells.map(([k, x]) => (
          <div key={k} className={`rounded-md bg-slate-50 px-2 py-1 min-w-0 ${k === 'Significance' || k === 'Type' ? 'col-span-2' : ''}`} title={k === 'Review' ? v.review : x}>
            <div className="text-[10px] text-slate-500">{k}</div>
            <div className={`font-semibold text-[12px] truncate ${k === 'Significance' ? (v.code === 'VUS' ? 'text-amber-800' : 'text-red-800') : ''}`}>{x}</div>
          </div>
        ))}
      </div>
      <div className="mt-2 space-y-1 text-[11.5px]">
        <div><span className="text-slate-500">Review status:</span> {v.review || '·'}</div>
        <div><span className="text-slate-500">Conditions:</span> {v.conditions || 'not given'}</div>
        {(v.hgvs || v.protein) && <div className="font-mono text-[11px] break-all"><span className="font-sans text-slate-500">ClinVar's name:</span> {v.hgvs}{v.protein ? ` ${v.protein}` : ''}</div>}
        {v.conseq && <div><span className="text-slate-500">Molecular consequence (ClinVar):</span> {v.conseq}</div>}
        {v.genes.length > 0 && <div><span className="text-slate-500">Gene:</span> {v.genes.join(', ')}{v.rsid ? <span className="text-slate-500"> · {v.rsid}</span> : null}</div>}
      </div>
      <div className="text-[10.5px] text-slate-500 mt-1">From UCSC's ClinVar track{v.vcf ? '; the consequences below are computed in the page from ClinVar\'s allele' : ''}.</div>
    </section>
  );
}

const SITE_LABELS: [keyof SpliceTx, string, string][] = [
  ['ag', 'Acceptor gain', 'SpliceAI'], ['al', 'Acceptor loss', 'SpliceAI'], ['dg', 'Donor gain', 'SpliceAI'], ['dl', 'Donor loss', 'SpliceAI'],
  ['sg', 'Splice gain', 'Pangolin'], ['sl', 'Splice loss', 'Pangolin'],
];
const DELTA_BG: Record<string, string> = { high: 'bg-red-100 text-red-900', mid: 'bg-orange-100 text-orange-900', low: 'bg-amber-50 text-amber-900', none: 'text-slate-500' };

/** The splicing predictions of the allele: the button and options, then a table per transcript. */
function SplicePanel({ splice, onSplice, shownTx, build }: { splice: Parameters<typeof VcfVariantPanel>[0]['splice']; onSplice: (o: { distance: number; masked: boolean }) => void; shownTx: string | null; build: string }) {
  const [distance, setDistance] = useState(splice?.status === 'done' ? splice.result.distance : 500);
  const [masked, setMasked] = useState(splice?.status === 'done' ? splice.result.masked : true);
  const [all, setAll] = useState(false);
  const human = build === 'GRCh38' || build === 'GRCh37';
  if (!human) return <div className="text-slate-500">SpliceAI-lookup serves GRCh38 and GRCh37 only.</div>;
  const result = splice?.status === 'done' ? splice.result : null;
  const txs = result ? mergedTranscripts(result, shownTx) : [];
  const listed = all ? txs : txs.slice(0, 3);
  const fmt = (x: number | null) => (x == null ? '·' : x.toFixed(2));
  return (
    <div className="space-y-2">
      <div className="flex flex-wrap items-center gap-2 text-[11.5px]">
        <button type="button" data-splice-run onClick={() => onSplice({ distance, masked })} disabled={splice?.status === 'loading'}
          className="h-7 px-3 rounded-md text-[12px] font-medium bg-violet-600 text-white hover:bg-violet-700 disabled:opacity-50"
          title="Ask SpliceAI-lookup (Broad Institute) for this variant's SpliceAI and Pangolin scores; the variant is added to the Splicing predictions track. Interactive use only: a few variants a minute.">
          {splice?.status === 'loading' ? 'Predicting…' : result ? 'Predict again' : 'Predict splicing'}
        </button>
        <label className="inline-flex items-center gap-1" title="Masked scores (for variant interpretation, the SpliceAI authors' advice): a gain of an annotated site, or a loss of an unannotated one, set to 0. Raw: every change (for alternative splicing).">
          <select value={masked ? 'masked' : 'raw'} onChange={e => setMasked(e.target.value === 'masked')} className="border border-slate-200 rounded px-1 py-0.5 bg-white">
            <option value="masked">masked</option><option value="raw">raw</option>
          </select>
        </label>
        <label className="inline-flex items-center gap-1" title="How far from the variant a gained or lost site is looked for, in bases (SpliceAI-lookup's default 500, at most 10,000)">
          ± <select value={distance} onChange={e => setDistance(Number(e.target.value))} className="border border-slate-200 rounded px-1 py-0.5 bg-white">
            {[50, 500, 1000, 5000, 10000].map(d => <option key={d} value={d}>{d.toLocaleString('en-US')} bp</option>)}
          </select>
        </label>
      </div>
      {splice?.status === 'error' && <div className="text-red-700 text-[11.5px]">{splice.error}</div>}
      {result && (
        <>
          {(result.spliceai.error || result.pangolin.error) && (
            <div className="text-[11px] text-amber-800">{result.spliceai.error ? `SpliceAI: ${result.spliceai.error}` : ''}{result.spliceai.error && result.pangolin.error ? ' · ' : ''}{result.pangolin.error ? `Pangolin: ${result.pangolin.error}` : ''}</div>
          )}
          {!txs.length && !result.spliceai.error && <div className="text-slate-500">No transcript scored (the variant overlaps no GENCODE exon or intron).</div>}
          {listed.map(t => (
            <div key={t.transcriptId} className={`rounded-md border px-2 py-1.5 ${isShownTx(t, shownTx) ? 'border-violet-300 bg-violet-50/40' : 'border-slate-200'}`} data-splice-tx={t.transcriptId}>
              <div className="text-[11px] mb-1"><b>{t.gene}</b> <span className="font-mono">{t.transcriptId}</span>{t.refseq[0] ? <span className="font-mono text-slate-500"> / {t.refseq[0]}</span> : null}
                <span className="text-slate-500">{t.priority === 'MS' ? ' · MANE Select' : t.priority === 'MP' ? ' · MANE Plus Clinical' : t.priority === 'C' ? ' · canonical' : ''}{isShownTx(t, shownTx) ? ' · the transcript shown' : ''}{t.type && t.type !== 'protein_coding' ? ` · ${t.type.replace(/_/g, ' ')}` : ''}</span></div>
              <table className="w-full text-[11px] tabular-nums">
                <tbody>
                  {SITE_LABELS.map(([k, label, model]) => {
                    const st = t[k] as SpliceSite | undefined;
                    if (!st) return null;
                    const cls = deltaClass(st.ds);
                    return (
                      <tr key={k} title={`${model} ${label.toLowerCase()}: Δ ${st.ds.toFixed(2)} at ${st.rel > 0 ? '+' : ''}${st.rel} bp (position ${st.pos.toLocaleString('en-US')}); probability ${fmt(st.ref)} with REF → ${fmt(st.alt)} with ALT`}>
                        <td className="pr-2 text-slate-500 w-[58px]">{model}</td>
                        <td className="pr-2">{label}</td>
                        <td className={`px-1.5 rounded text-right font-mono font-semibold ${DELTA_BG[cls]}`}>{st.ds.toFixed(2)}</td>
                        <td className="pl-2 text-right font-mono text-slate-600">{st.rel > 0 ? '+' : ''}{st.rel} bp</td>
                        <td className="pl-2 text-right font-mono text-slate-500">{fmt(st.ref)}→{fmt(st.alt)}</td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          ))}
          {txs.length > 3 && <button type="button" className="text-[11.5px] underline text-accent-700" onClick={() => setAll(v => !v)}>{all ? 'the first ones only' : `all ${txs.length} transcripts`}</button>}
          <div className="text-[10.5px] text-slate-500">Δ score: 0.2 high recall, 0.5 recommended, 0.8 high precision (Jaganathan 2019). {result.masked ? 'Masked' : 'Raw'} scores, ±{result.distance.toLocaleString('en-US')} bp, GENCODE transcripts; position: of the site gained or lost, from the variant. Source: SpliceAI-lookup (Broad Institute).</div>
        </>
      )}
    </div>
  );
}
