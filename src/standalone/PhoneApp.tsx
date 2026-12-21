/**
 * The viewer on a phone: one box, as the page's search box, for a gene (names suggested as you type), a locus, or a
 * variant (a transcript name NM_…:c., a genomic name NC_…:g. or chr…:g., a VCF-like line, resolved as the Known
 * variants box does: knownText.ts); then the viewer, compact (SashimiViewer's compact: narrow margins, no legend), at
 * the screen's width, without alignment files: the gene model, ClinVar on the protein, CADD, phastCons and the Multiz
 * logo. A card over it names what was asked once (the view does not repeat it); Hide introns removes them from the axis.
 * Two fingers zoom, one finger drawn sideways pans. Chosen when the page is opened on a phone (wantsPhone), or with
 * ?view=phone; "Full viewer" goes back to the page.
 */
import { useMemo, useRef, useState } from 'react';
import { GeneSuggest } from '../components/sashimi/GeneSuggest';
import { parseCdna, parseExonQuery } from '../components/sashimi/geometry';
import SashimiViewer, { type ViewControl, type ViewerSettings } from '../components/SashimiViewer';
import type { KnownVariant } from '../components/sashimi/types';
import { LocalDataSource } from './localSource';
import { knownOfText } from './knownText';
import { Logo } from './Logo';
import type { GenomeBuild } from './ensembl';

/** Bases shown on each side of the variant at first: about fifteen codons, the Multiz logo and CADD's letters readable */
const AROUND = 45;
/** the tracks the phone opens with */
const PHONE_SETTINGS: Partial<ViewerSettings> = {
  clinvar: true, vcfProtein: true, proteinTracks: ['clinvar'], caddTrack: true, conservation: true, consScore: 'phastcons', multiz: true, commonSnps: false,
  // the variant asked for is named in the card and marked on the plot: no Known variants track repeating it
  knownVariants: false,
};
const STORE = 'sashimi.view';

/**
 * The page opened on a phone: a touch screen less than 600 px on its short side (a tablet keeps the page), unless the
 * address asks otherwise (?view=phone, ?view=desktop) or the user chose the full viewer on this phone before.
 */
export function wantsPhone(): boolean {
  const asked = new URLSearchParams(location.search).get('view');
  if (asked === 'phone') { try { localStorage.removeItem(STORE); } catch { /* private browsing */ } return true; }
  if (asked === 'desktop') return false;
  try { const kept = localStorage.getItem(STORE); if (kept === 'desktop') return false; if (kept === 'phone') return true; } catch { /* private browsing */ }
  return matchMedia('(pointer: coarse)').matches && Math.min(screen.width, screen.height) < 600;
}

const EXAMPLES: { q: string; what: string }[] = [
  { q: 'BRCA1', what: 'gene' }, { q: 'NM_007294.4:c.5266dupC', what: 'transcript' }, { q: 'NC_000017.11:g.43094464T>C', what: 'genomic' }, { q: '17-43045712-T-C', what: 'VCF-like' },
];
/** what the box holds: a variant's name, coordinates, else a gene */
const kindOf = (q: string): 'variant' | 'locus' | 'gene' => (
  /:\s*[cgnmr]\./i.test(q) || /^(chr)?[\dXYMT]{1,2}[-:\s]+\d+[-:\s]+[ACGTN]+[-:\s>]+[ACGTN]+$/i.test(q) ? 'variant'
    : /^(chr)?[\dXYMT]{1,2}:[\d,]+(\s*-\s*[\d,]+)?$/i.test(q) ? 'locus' : 'gene');

type Shown = {
  key: number; kind: 'variant' | 'locus' | 'gene';
  gene: {
    name: string; chrom: string; start: number; end: number; transcript?: string; strand?: number; exons?: number;
    /** the gene's MANE Select, when the viewer is opened on another transcript (the one the variant was named on) */
    mane?: string;
    /** the variant was named on a transcript the gene models do not have: c. positions and exons are read on `transcript` */
    unmatched?: string;
  };
  view: { start: number; end: number }; mark: { start: number; end: number } | null; v?: KnownVariant;
};

export function PhoneApp() {
  const [build, setBuild] = useState<GenomeBuild>('GRCh38');
  const ds = useMemo(() => new LocalDataSource({ build }), [build]);
  const [text, setText] = useState('');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [shown, setShown] = useState<Shown | null>(null);
  const [noIntrons, setNoIntrons] = useState(false);
  /** the transcript the viewer draws, on which c. positions and exon numbers are read (it reports a chosen one) */
  const [viewerTx, setViewerTx] = useState<string | null>(null);
  const ids = useRef(1);
  /** where the view is now (the viewer reports it): the card names it after Hide introns */
  const lastView = useRef<{ start: number; end: number } | null>(null);
  /** the viewer's move to a place of its transcript (c.522, exon 12): set by the viewer once drawn */
  const inGene = useRef<((q: string, opts?: { around?: number }) => Promise<string | null>) | null>(null);
  /** the viewer's window, mark and No introns, changed in place: the card's buttons do not draw a new viewer (it would read every track again) */
  const control = useRef<ViewControl | null>(null);
  /** a place of the gene shown, as the viewer reads it: why not, or null when the view went there */
  const goInGene = async (q: string) => {
    if (!inGene.current) return 'open a gene first';
    const err = await inGene.current(q, { around: AROUND });
    if (err) setError(err); else { setError(null); setText(''); (document.activeElement as HTMLElement | null)?.blur(); }
    return err;
  };

  const open = async (asked = text) => {
    const q = asked.trim();
    if (!q || busy) return;
    // with a gene open, a c. position or an exon number moves within it (c.522, c.*30, exon 12, 12, exons 3-5)
    if (shown?.gene.exons && (parseCdna(q) || parseExonQuery(q))) { await goInGene(q); return; }
    setBusy(true); setError(null);
    try {
      const kind = kindOf(q);
      let next: Shown;
      if (kind === 'variant') {
        const v = await knownOfText({ ds, build, nextId: () => `phone${ids.current++}` }, q, '');
        if ('error' in v) { setError(v.error); return; }
        if (!v.chrom) { setError('This name gives no position on the genome: add its chromosome or its transcript.'); return; }
        // the gene the variant is in (MANE Select), else the region around it drawn without a gene model
        const first = v.gene?.split(',')[0]?.trim();
        const t = first ? await ds.getTranscript(first).catch(() => null) : null;
        let gene: Shown['gene'] = t ? { name: t.gene_name, chrom: t.chrom, start: t.start, end: t.end, transcript: t.transcript_id, strand: t.strand, exons: t.exons.length }
          : { name: `${v.chrom}:${v.start + 1}`, chrom: v.chrom, start: Math.max(1, v.start + 1 - 5000), end: v.end + 5000 };
        // named on another transcript than MANE (NM_007300.4:c.5329dupC): the viewer opens on that one, so that a c.
        // position or an exon number typed next is read where the variant was named
        const named = v.cdna?.split(':')[0];
        if (t && named && named !== t.transcript_id) {
          const all = await ds.getAllTranscripts(t.gene_name, undefined, { chrom: t.chrom, start: t.start, end: t.end }).catch(() => null);
          const m = all?.transcripts.find(x => x.id === named);
          gene = m ? { ...gene, start: Math.min(gene.start, m.start), end: Math.max(gene.end, m.end), transcript: m.id, exons: m.exons.length, mane: t.transcript_id }
            : { ...gene, unmatched: named };
        }
        ds.knownVariants = [v];
        next = { key: Date.now(), kind, gene, v, view: { start: Math.max(1, v.start + 1 - AROUND), end: v.end + AROUND }, mark: { start: v.start + 1, end: Math.max(v.start + 1, v.end) } };
      } else if (kind === 'locus') {
        const m = q.replace(/,/g, '').match(/^(?:chr)?([\dXYMT]{1,2}):(\d+)(?:\s*-\s*(\d+))?$/i)!;
        const chrom = `chr${m[1].toUpperCase()}`, a = Number(m[2]), b = m[3] ? Number(m[3]) : a;
        const point = a === b;
        next = { key: Date.now(), kind, gene: { name: `${chrom}:${a}`, chrom, start: Math.max(1, a - (point ? 5000 : 0)), end: b + (point ? 5000 : 0) },
          view: point ? { start: Math.max(1, a - AROUND), end: a + AROUND } : { start: a, end: b }, mark: point ? { start: a, end: a } : null };
      } else {
        const t = await ds.getTranscript(q.toUpperCase()).catch(() => ds.getTranscript(q));
        next = { key: Date.now(), kind, gene: { name: t.gene_name, chrom: t.chrom, start: t.start, end: t.end, transcript: t.transcript_id, strand: t.strand, exons: t.exons.length }, view: { start: t.start, end: t.end }, mark: null };
        ds.knownVariants = [];
      }
      lastView.current = null;
      setViewerTx(null);
      setShown(next);
      (document.activeElement as HTMLElement | null)?.blur();
    } catch (e: any) {
      const msg = String(e?.message ?? e);
      setError(/failed to fetch|networkerror|load failed/i.test(msg) ? 'The gene and variant services could not be reached (network).' : msg);
    } finally { setBusy(false); }
  };
  /** Hide introns: the axis without them, the view where it was */
  const toggleIntrons = () => {
    control.current?.proteinNoIntrons(!noIntrons);
    setNoIntrons(!noIntrons); setShown(s => (s ? { ...s, view: lastView.current ?? s.view } : s));
  };
  /** the viewer moved to a window of the place shown, its mark pinned again (Back to it, Whole gene) */
  const showView = (view: { start: number; end: number }) => {
    if (!shown) return;
    control.current?.show(view, shown.mark);
    setShown({ ...shown, view });
  };

  const full = () => { try { localStorage.setItem(STORE, 'desktop'); } catch { /* private browsing */ } location.search = '?view=desktop'; };
  const v = shown?.v;
  const fmt = (n: number) => n.toLocaleString('en-US');
  return (
    <div className="min-h-screen bg-slate-50 text-gray-900" data-phone-app>
      <header className="sticky top-0 z-30 bg-bar/95 backdrop-blur border-b border-bar-line px-3 pt-[max(8px,env(safe-area-inset-top))] pb-2.5 shadow-sm">
        <form className="flex items-center gap-2" onSubmit={e => { e.preventDefault(); void open(); }}>
          <button type="button" onClick={() => { setShown(null); setText(''); setError(null); }} aria-label="Home" className="shrink-0 -ml-0.5"><Logo size={32} /></button>
          <div className="flex-1 min-w-0 flex items-center h-10 rounded-xl bg-white/95 ring-1 ring-black/5 focus-within:ring-2 focus-within:ring-accent-400 pl-3 pr-1">
            <GeneSuggest value={text} onChange={x => { setText(x); setError(null); }} placeholder={shown?.gene.exons ? (shown.gene.mane || shown.gene.unmatched ? `c.522 or exon 12 on ${viewerTx ?? shown.gene.transcript}` : 'Gene, variant, c.522, exon 12') : 'Gene, variant or chr:pos'} ariaLabel="Gene, variant or locus" width={Math.min(360, (typeof window !== 'undefined' ? window.innerWidth : 360) - 24)}
              className="flex-1 min-w-0 bg-transparent outline-none text-[16px] text-slate-900 placeholder:text-slate-400" />
            <button type="submit" disabled={busy || !text.trim()} data-phone-go aria-label="Open"
              className="shrink-0 h-8 px-3 rounded-lg bg-accent-600 text-white text-[14px] font-semibold disabled:opacity-40">{busy ? '…' : 'Go'}</button>
          </div>
          <button type="button" onClick={() => { setBuild(b => (b === 'GRCh38' ? 'GRCh37' : 'GRCh38')); setShown(null); }} data-phone-build
            title="Genome build: tap to switch" className="shrink-0 h-10 px-2 rounded-xl ring-1 ring-bar-line text-[11.5px] font-semibold text-bar-text leading-tight">
            {build === 'GRCh38' ? 'hg38' : 'hg19'}
          </button>
        </form>
        {error && <div className="mt-1.5 px-1 text-[12.5px] text-red-300" role="alert">{error}</div>}
      </header>

      {shown ? (
        <main>
          <section className="mx-2 mt-2 mb-1.5 px-3 py-2.5 rounded-2xl bg-white shadow-sm ring-1 ring-slate-200/70" data-phone-card>
            <div className="flex items-start gap-2">
              <div className="min-w-0 flex-1">
                {v ? <>
                  <div className="font-mono text-[15px] font-semibold text-slate-900 break-all leading-snug" data-phone-c>{(v.cdna ?? v.hgvsg ?? v.text).replace(/^[^:]*:/, m => (v.cdna ? '' : m))}</div>
                  <div className="font-mono text-[11.5px] text-slate-500 break-all" data-phone-g>{v.cdna ? `${v.cdna.split(':')[0]} · ${v.hgvsg ?? `${v.chrom}:${fmt(v.start + 1)}`}` : `${v.chrom}:${fmt(v.start + 1)}`}</div>
                </> : shown.kind === 'gene' ? <>
                  <div className="text-[17px] font-bold italic text-slate-900">{shown.gene.name}</div>
                  <div className="font-mono text-[11.5px] text-slate-500">{shown.gene.transcript} · {shown.gene.chrom}:{fmt(shown.gene.start)}-{fmt(shown.gene.end)}{shown.gene.strand ? ` · ${shown.gene.strand > 0 ? '+' : '−'}` : ''}</div>
                </> : <div className="font-mono text-[14px] font-semibold text-slate-900">{shown.gene.chrom}:{fmt(shown.view.start)}{shown.view.end > shown.view.start ? `-${fmt(shown.view.end)}` : ''}</div>}
              </div>
              {v?.gene && <span className="shrink-0 px-2 py-0.5 rounded-full bg-slate-100 text-[12.5px] font-semibold italic text-slate-700">{v.gene}</span>}
            </div>
            {/* which transcript a typed c. position or exon number is read on, when it is not the obvious one */}
            {shown.gene.mane && <div className="mt-1 text-[11.5px] text-slate-500" data-phone-tx>c. and exons on {shown.gene.transcript} (MANE Select: {shown.gene.mane})</div>}
            {shown.gene.unmatched && <div className="mt-1 text-[11.5px] text-amber-700" data-phone-tx>{shown.gene.unmatched} is not among the gene's models: c. and exons on {shown.gene.transcript} (MANE Select)</div>}
            <div className="mt-2 flex flex-wrap gap-1.5">
              <button type="button" onClick={toggleIntrons} aria-pressed={noIntrons} data-phone-introns
                className={`h-8 px-3 rounded-full text-[12.5px] font-semibold ring-1 ${noIntrons ? 'bg-accent-600 text-white ring-accent-600' : 'bg-white text-slate-700 ring-slate-300'}`}>
                {noIntrons ? '✓ Introns hidden' : 'Hide introns'}
              </button>
              {shown.mark && <button type="button" onClick={() => showView({ start: Math.max(1, shown.mark!.start - AROUND), end: shown.mark!.end + AROUND })}
                className="h-8 px-3 rounded-full text-[12.5px] font-semibold ring-1 ring-slate-300 bg-white text-slate-700">Back to it</button>}
              {shown.kind !== 'locus' && <button type="button" onClick={() => showView({ start: shown.gene.start, end: shown.gene.end })}
                className="h-8 px-3 rounded-full text-[12.5px] font-semibold ring-1 ring-slate-300 bg-white text-slate-700">Whole gene</button>}
              {!!shown.gene.exons && (
                // an exon in one tap: the view moves to it with its splice sites (the viewer's exon search)
                <label className="relative h-8 pl-3 pr-7 rounded-full text-[12.5px] font-semibold ring-1 ring-slate-300 bg-white text-slate-700 inline-flex items-center" data-phone-exon>
                  Exon…
                  <span className="absolute right-2.5 text-slate-400" aria-hidden="true">▾</span>
                  <select value="" onChange={e => { if (e.target.value) void goInGene(`exon ${e.target.value}`); }} aria-label="Go to an exon"
                    className="absolute inset-0 opacity-0 w-full h-full">
                    <option value="">Exon…</option>
                    {Array.from({ length: shown.gene.exons }, (_, i) => <option key={i + 1} value={i + 1}>Exon {i + 1}</option>)}
                  </select>
                </label>
              )}
            </div>
          </section>
          <div className="bg-white border-y border-slate-200" data-phone-view>
            <SashimiViewer key={shown.key} geneName={shown.gene.name} chrom={shown.gene.chrom} geneStart={shown.gene.start} geneEnd={shown.gene.end}
              sampleId={0} sampleName="" runId={0} darkMode={false} onClose={() => setShown(null)} embedded bare compact hideSamplePicker dataSource={ds} build={build}
              initialView={shown.view} initialMark={shown.mark}
              onStateChange={st => { if (st.view) lastView.current = { start: st.view.start, end: st.view.end }; setViewerTx(st.transcriptId ?? shown.gene.mane ?? shown.gene.transcript ?? null); }}
              onInGeneNavigator={go => { inGene.current = go; }} onViewControl={c => { control.current = c; }}
              knownVariantsVersion={shown.key} initialSettings={{ ...PHONE_SETTINGS, proteinNoIntrons: noIntrons, ...(shown.gene.mane ? { transcriptId: shown.gene.transcript } : {}) }} />
          </div>
          <p className="px-4 pt-2 text-center text-[11.5px] text-slate-400">Two fingers to zoom · one finger sideways to pan · type c.522 or exon 12 to go there</p>
        </main>
      ) : (
        <main className="px-4 pt-6 pb-2">
          <div className="flex items-center gap-3">
            <div className="w-12 h-12 rounded-2xl bg-bar grid place-items-center shadow"><Logo size={34} /></div>
            <div>
              <p className="text-[17px] font-bold text-slate-900 leading-tight">Search a gene or a variant</p>
              <p className="text-[12.5px] text-slate-500">ClinVar on the protein, CADD, phastCons and the vertebrates' amino acids</p>
            </div>
          </div>
          <div className="mt-5 grid gap-2">
            {EXAMPLES.map(x => (
              <button key={x.q} type="button" onClick={() => { setText(x.q); void open(x.q); }} data-phone-example
                className="flex items-center gap-3 text-left px-3.5 py-3 rounded-2xl bg-white shadow-sm ring-1 ring-slate-200/70 active:bg-slate-50">
                <span className="w-20 shrink-0 text-[11px] font-semibold uppercase tracking-wide text-slate-400">{x.what}</span>
                <span className="font-mono text-[13px] text-accent-700 break-all">{x.q}</span>
              </button>
            ))}
          </div>
          <p className="mt-5 text-center text-[12px] text-slate-400">Two fingers to zoom · one finger sideways to pan</p>
        </main>
      )}
      <footer className="px-4 py-5 text-center text-[12px] text-slate-500">
        <button type="button" onClick={full} className="underline" data-phone-full>Full viewer</button> · alignment files, sessions and the other tools
      </footer>
    </div>
  );
}
