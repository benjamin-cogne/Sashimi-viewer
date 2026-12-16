/**
 * The viewer on a phone: one box for a variant (a transcript name NM_…:c., a genomic name NC_…:g. or chr…:g., a
 * VCF-like line), resolved as the page's Known variants box does (knownText.ts), then the viewer opened on it, the
 * screen's width, without alignment files: the gene model, ClinVar on the protein's axis, CADD, phastCons and the
 * Multiz logo. Two fingers zoom, one finger drawn sideways pans. Chosen when the page is opened on a phone (wantsPhone),
 * or with ?view=phone; "Full viewer" goes back to the page.
 */
import { useMemo, useRef, useState } from 'react';
import SashimiViewer, { type ViewerSettings } from '../components/SashimiViewer';
import type { KnownVariant } from '../components/sashimi/types';
import { LocalDataSource } from './localSource';
import { knownOfText } from './knownText';
import { Logo } from './Logo';
import type { GenomeBuild } from './ensembl';

/** Bases shown on each side of the variant at first: about fifteen codons, the Multiz logo and CADD's letters readable */
const AROUND = 45;
/** the tracks the phone opens with */
const PHONE_SETTINGS: Partial<ViewerSettings> = {
  clinvar: true, vcfProtein: true, proteinTracks: ['clinvar'], caddTrack: true, conservation: true, consScore: 'phastcons', multiz: true, knownVariants: true, commonSnps: false,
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

const EXAMPLES = ['NM_007294.4:c.5266dupC', 'NC_000017.11:g.43094464T>C', '17-43045712-T-C'];

export function PhoneApp() {
  const [build, setBuild] = useState<GenomeBuild>('GRCh38');
  const ds = useMemo(() => new LocalDataSource({ build }), [build]);
  const [text, setText] = useState('');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [shown, setShown] = useState<{ v: KnownVariant; gene: { name: string; chrom: string; start: number; end: number }; key: number } | null>(null);
  const ids = useRef(1);

  const open = async (asked = text) => {
    const q = asked.trim();
    if (!q || busy) return;
    setBusy(true); setError(null);
    try {
      const v = await knownOfText({ ds, build, nextId: () => `phone${ids.current++}` }, q, '');
      if ('error' in v) { setError(v.error); return; }
      if (!v.chrom) { setError('This name gives no position on the genome: add its chromosome or its transcript.'); return; }
      // the gene the variant is in (MANE Select), else the region around it drawn without a gene model
      const first = v.gene?.split(',')[0]?.trim();
      const t = first ? await ds.getTranscript(first).catch(() => null) : null;
      const gene = t ? { name: t.gene_name, chrom: t.chrom, start: t.start, end: t.end }
        : { name: `${v.chrom}:${v.start + 1}`, chrom: v.chrom, start: Math.max(1, v.start + 1 - 5000), end: v.end + 5000 };
      ds.knownVariants = [v];
      setShown({ v, gene, key: Date.now() });
      (document.activeElement as HTMLElement | null)?.blur();
    } catch (e: any) {
      setError(/failed to fetch|networkerror|load failed/i.test(String(e?.message)) ? 'The gene and variant services could not be reached (network).' : String(e?.message ?? e));
    } finally { setBusy(false); }
  };

  const full = () => { try { localStorage.setItem(STORE, 'desktop'); } catch { /* private browsing */ } location.search = '?view=desktop'; };
  const v = shown?.v;
  return (
    <div className="min-h-screen bg-page text-gray-900" data-phone-app>
      <header className="sticky top-0 z-30 bg-bar border-b border-bar-line px-3 pt-[max(8px,env(safe-area-inset-top))] pb-2">
        <div className="flex items-center gap-2">
          <Logo size={26} />
          <span className="text-[15px] font-bold tracking-tight text-bar-text">Sashimi</span>
          <span className="ml-auto inline-flex rounded-md border border-bar-line overflow-hidden" role="group" aria-label="Genome build">
            {(['GRCh38', 'GRCh37'] as GenomeBuild[]).map(b => (
              <button key={b} type="button" onClick={() => { setBuild(b); setShown(null); }} aria-pressed={build === b}
                className={`px-2 h-7 text-[12px] font-semibold ${build === b ? 'bg-white text-accent-700' : 'text-bar-muted'}`}>{b}</button>
            ))}
          </span>
        </div>
        <form className="mt-2 flex gap-1.5" onSubmit={e => { e.preventDefault(); void open(); }}>
          <input value={text} onChange={e => { setText(e.target.value); setError(null); }} inputMode="text" autoCapitalize="off" autoCorrect="off" spellCheck={false}
            placeholder="NM_…:c.  or  NC_…:g.  or  chr-pos-ref-alt" aria-label="Variant" data-phone-variant
            className="flex-1 min-w-0 h-10 px-3 rounded-lg border border-bar-line bg-white text-[16px] font-mono text-slate-900 outline-none focus:border-accent-400" />
          <button type="submit" disabled={busy || !text.trim()} data-phone-go
            className="h-10 px-4 rounded-lg bg-accent-600 text-white text-[15px] font-semibold disabled:opacity-50">{busy ? '…' : 'Go'}</button>
        </form>
        {error && <div className="mt-1.5 text-[12.5px] text-red-300" role="alert">{error}</div>}
      </header>

      {v && shown ? (
        <main>
          <div className="px-3 py-2 bg-white border-b border-slate-200" data-phone-variant-card>
            <div className="flex items-baseline gap-2">
              <span className="font-mono text-[13.5px] font-semibold text-slate-900 break-all" data-phone-c>{v.cdna ?? v.hgvsg ?? v.text}</span>
              {v.gene && <span className="ml-auto shrink-0 text-[13px] font-semibold italic text-slate-700">{v.gene}</span>}
            </div>
            {v.cdna && <div className="font-mono text-[11.5px] text-slate-500 break-all" data-phone-g>{v.hgvsg ?? `${v.chrom}:${(v.start + 1).toLocaleString('en-US')}`}</div>}
            <div className="mt-1 text-[11px] text-slate-400">Two fingers to zoom · one finger sideways to pan · {build}</div>
          </div>
          <SashimiViewer key={shown.key} geneName={shown.gene.name} chrom={shown.gene.chrom} geneStart={shown.gene.start} geneEnd={shown.gene.end}
            sampleId={0} sampleName="" runId={0} darkMode={false} onClose={() => setShown(null)} embedded bare hideSamplePicker dataSource={ds} build={build}
            initialView={{ start: Math.max(1, v.start + 1 - AROUND), end: v.end + AROUND }} initialMark={{ start: v.start + 1, end: Math.max(v.start + 1, v.end) }}
            knownVariantsVersion={shown.key} initialSettings={PHONE_SETTINGS} />
        </main>
      ) : (
        <main className="px-4 py-6 text-slate-700">
          <p className="text-[15px] font-semibold text-slate-900">Type a variant</p>
          <p className="mt-1 text-[13.5px] text-slate-600">A transcript name, a genomic name or a VCF-like line. The view opens on it with ClinVar (on the protein), CADD, phastCons and the vertebrate alignment as amino acids.</p>
          <div className="mt-3 flex flex-col gap-2">
            {EXAMPLES.map(x => (
              <button key={x} type="button" onClick={() => { setText(x); void open(x); }}
                className="text-left px-3 py-2 rounded-lg border border-slate-200 bg-white font-mono text-[13px] text-accent-700">{x}</button>
            ))}
          </div>
        </main>
      )}
      <footer className="px-4 py-4 text-center text-[12px] text-slate-500">
        <button type="button" onClick={full} className="underline" data-phone-full>Full viewer</button> · alignment files, sessions and the other tools
      </footer>
    </div>
  );
}
