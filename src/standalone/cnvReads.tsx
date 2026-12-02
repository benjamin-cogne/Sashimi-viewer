/**
 * The reads source of a CNV screen's patient (cghReads.ts): the scanned sample's own alignment, read through the
 * viewer's coverage request with its structural evidence (split reads, discordant pairs), so that the CNVs module can
 * draw the reads at a call's ends wherever that patient is shown (the CNV screen tab, the CNVs page). It also gives the
 * module the depth by the index (no read decoded), the reads themselves as panels of the reads viewer
 * (CnvEndReads.tsx), and the ways out to the viewer and to the SV browser.
 */
import { cghReads, type IndexBins } from '../components/sashimi/cghReads';
import { isHemi } from '../components/sashimi/depthScan';
import type { CnvScan } from './DepthScan';
import { CnvEndReads } from './CnvEndReads';
import type { LocalDataSource } from './localSource';

/** every read counts, as in the viewer by default (its Min MAPQ is 0) */
const READS_MAPQ = 0;
/** as the viewer asks: the window is read whole, this bounds only what the reader would add around it */
const MAX_READS = 2_000_000;
/** the index's finest grid (a BAI's linear index; a CRAM's follows its slices) */
const INDEX_BIN = 16384;

export function registerScanReads(scan: CnvScan, ds: LocalDataSource, to: {
  /** the reads viewer at a locus (1-based), `pad` on each side */
  viewer: (l: { chrom: string; start: number; end: number }, pad: number) => void;
  /** the SV browser on a description */
  svBrowser: (text: string) => void;
}) {
  const c0 = scan.cost[0];
  let index: Promise<Map<string, IndexBins> | null> | null = null;
  const indexOf = () => (index ??= ds.indexDepth(scan.sample.id, INDEX_BIN).then(d => (d ? new Map(d.chroms.map(c => [c.chrom, { bin: d.bin, v: c.v }])) : null)).catch(() => { index = null; return null; }));
  cghReads.register(scan.cghKey, {
    label: scan.sample.file.name, bin: scan.bin, remote: !!c0?.remote, shallow: scan.source === 'reads',
    // the chromosome's bytes per base by the index, and a BGZF block at each end
    cost: (chrom, bp) => { const b = c0?.bytes.get(chrom) ?? 0, len = scan.lengths.get(chrom) ?? 0; return len > 0 ? (b / len) * bp + 2 * 65536 : 0; },
    load: async (chrom, start, end, signal) => {
      const r = await ds.getCoverage(scan.sample.id, chrom, start, end, READS_MAPQ, undefined, { structural: true, maxReads: MAX_READS, signal });
      if (r.error) throw new Error(r.error);
      return { start: r.window?.start ?? start, end: r.window?.end ?? end, coverage: r.coverage, structural: r.structural };
    },
    openInViewer: (l, pad) => to.viewer(l, pad),
    indexDepth: async chrom => (await indexOf())?.get(chrom) ?? null,
    readsPanel: p => <CnvEndReads key={p.id} ds={ds} sample={scan.sample} build={scan.build} type={scan.sample.lib?.type === 'rna' ? 'rna' : 'dna'}
      id={p.id} title={p.title} chrom={p.chrom} center={p.center} half={p.half} mark={p.mark} onOpen={l => to.viewer(l, 0)} />,
    openInSvBrowser: to.svBrowser,
    copiesAt: (chrom, pos) => (isHemi(chrom, pos, scan.sex, scan.build) ? 1 : 2),
  });
}
