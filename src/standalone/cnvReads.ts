/**
 * The reads source of a CNV screen's patient (cghReads.ts): the scanned sample's own alignment, read through the
 * viewer's coverage request with its structural evidence (split reads, discordant pairs), so that the CNVs module can
 * draw the reads at a call's ends wherever that patient is shown (the CNV screen tab, the CNVs page).
 */
import { cghReads, type CghReadsSource } from '../components/sashimi/cghReads';
import type { CnvScan } from './DepthScan';
import type { LocalDataSource } from './localSource';

/** every read counts, as in the viewer by default (its Min MAPQ is 0) */
const READS_MAPQ = 0;
/** as the viewer asks: the window is read whole, this bounds only what the reader would add around it */
const MAX_READS = 2_000_000;

export function registerScanReads(scan: CnvScan, ds: LocalDataSource, openInViewer: CghReadsSource['openInViewer']) {
  const c0 = scan.cost[0];
  cghReads.register(scan.cghKey, {
    label: scan.sample.file.name, bin: scan.bin, remote: !!c0?.remote, shallow: scan.source === 'reads',
    // the chromosome's bytes per base by the index, and a BGZF block at each end
    cost: (chrom, bp) => { const b = c0?.bytes.get(chrom) ?? 0, len = scan.lengths.get(chrom) ?? 0; return len > 0 ? (b / len) * bp + 2 * 65536 : 0; },
    load: async (chrom, start, end, signal) => {
      const r = await ds.getCoverage(scan.sample.id, chrom, start, end, READS_MAPQ, undefined, { structural: true, maxReads: MAX_READS, signal });
      if (r.error) throw new Error(r.error);
      return { start: r.window?.start ?? start, end: r.window?.end ?? end, coverage: r.coverage, structural: r.structural };
    },
    openInViewer,
  });
}
