/**
 * VCF files, of this computer or at URLs (remote.ts, read by ranges): bgzipped with their tabix (.tbi) or CSI index,
 * read by region (any size); or, without an index, read whole once and kept in memory as the exported pages keep them
 * (vcfColumnar.ts): columnar blocks of records, each deflated, inflated only for the window drawn: some 15 to 20 times
 * smaller than the text, so a file of this computer is read up to 2 GB of text (400 MB gzipped), one at a URL (fetched
 * whole) up to 200 MB (50 MB gzipped). A larger file without its index is refused, with the commands that index it.
 */
import { TabixIndexedFile } from '@gmod/tabix';
import { readLines } from './annotationScan';
import { handleOf, isRemote, readBytes, type SampleFile } from './remote';
import { resolveContig } from '../components/sashimi/geometry';
import { parseVcfHeader, parseVcfRecord, recordReach, type VcfHeader, type VcfRecord } from '../components/sashimi/vcfModel';
import { encodeVcf, readVcfBlock, readVcfStream, type VcfBlock, type VcfStream } from './vcfColumnar';

export const VCF_EXT = /\.vcf(\.gz|\.bgz)?$/i;
/** a VCF read whole without an index: up to this size (plain text), and gzipped (its text several times larger) */
export const VCF_WHOLE_MAX_BYTES = 2048 * 1024 * 1024, VCF_WHOLE_GZ_MAX_BYTES = 400 * 1024 * 1024;
/** a VCF at a URL without its index is downloaded whole: up to this size */
export const VCF_REMOTE_WHOLE_MAX_BYTES = 200 * 1024 * 1024, VCF_REMOTE_WHOLE_GZ_MAX_BYTES = 50 * 1024 * 1024;
/** records encoded together (a chromosome's run), in blocks of 2,000 */
const VCF_CHUNK = 20000;
/** records read for one window at most (a window of a large cohort or a gVCF) */
export const VCF_MAX_RECORDS = 20000;

export interface VcfFileInfo {
  name: string;
  /** read from a URL (remote.ts) */
  url?: string;
  samples: string[];
  /** how it is read */
  mode: 'tabix' | 'csi' | 'whole';
  /** the annotation found (VEP CSQ, SnpEff ANN), else null */
  annotation: string | null;
  records?: number;
}

export class VcfFile {
  header!: VcfHeader;
  info!: VcfFileInfo;
  private tbx: TabixIndexedFile | null = null;
  /** a file read whole: its records as columnar blocks (vcfColumnar), each block's records parsed when first drawn */
  private blocks: { chrom: string; block: VcfBlock; stream: VcfStream; /** the reference its records reach (a structural allele's END past the block's end) */ reach?: number }[] | null = null;
  private parsed = new Map<VcfBlock, Promise<VcfRecord[]>>();
  private names: string[] = [];
  /** the file and its index: of this computer or at URLs; their paths in the run folder when known (sessions) */
  constructor(readonly file: SampleFile, readonly index?: SampleFile, readonly path?: string, readonly indexPath?: string) {}

  /** onProgress: the records read so far, and the fraction of the file when it can tell (plain text) */
  async open(onProgress?: (records: number, fraction: number | null) => void): Promise<this> {
    const url = isRemote(this.file) ? this.file.url : undefined;
    if (this.index) {
      const csi = /\.csi$/i.test(this.index.name);
      this.tbx = new TabixIndexedFile({ filehandle: handleOf(this.file), ...(csi ? { csiFilehandle: handleOf(this.index) } : { tbiFilehandle: handleOf(this.index) }) });
      const text = await this.tbx.getHeader();
      this.header = parseVcfHeader(text.split(/\r?\n/));
      this.names = (await this.tbx.getMetadata()).refIdToName;
      this.info = { name: this.file.name, url, samples: this.header.samples, mode: csi ? 'csi' : 'tabix', annotation: this.annotationName() };
      return this;
    }
    const head2 = await readBytes(this.file, 0, 2);
    const gz = /\.(gz|bgz)$/i.test(this.file.name) || (head2[0] === 0x1f && head2[1] === 0x8b);
    if (!Number.isFinite(this.file.size)) throw new Error(`${this.file.name}: the server does not tell its size, so it cannot be read whole: give its index (.tbi / .csi) beside it or after its URL`);
    const remote = isRemote(this.file);
    const max = remote ? (gz ? VCF_REMOTE_WHOLE_GZ_MAX_BYTES : VCF_REMOTE_WHOLE_MAX_BYTES) : (gz ? VCF_WHOLE_GZ_MAX_BYTES : VCF_WHOLE_MAX_BYTES);
    if (this.file.size > max) {
      throw new Error(`${this.file.name} (${(this.file.size / 1e6).toFixed(0)} MB) is too large to be read whole${remote ? ' from its URL' : ''} (up to ${(max / 1048576).toFixed(0)} MB ${gz ? 'gzipped' : 'of text'}): give its index to read it by region: ${gz ? '' : `bgzip it (bgzip ${this.file.name}), then `}index it (tabix -p vcf ${this.file.name}${gz ? '' : '.gz'}, or bcftools index -t) and add both files${gz ? ' (a file gzipped with gzip, not bgzip: zcat it | bgzip > new.vcf.gz first)' : ''}`);
    }
    const blob = remote ? new Blob([await readBytes(this.file, 0, this.file.size) as BlobPart]) : this.file;
    const head: string[] = [], pending = new Map<string, string[]>(), blocks: NonNullable<VcfFile['blocks']> = [], names: string[] = [];
    // records reaching past their REF (a structural allele's END or SVLEN): kept by chromosome, so that a window inside
    // a long deletion still finds its record, which starts before it
    const long = new Map<string, { pos0: number; reach: number }[]>();
    let n = 0, chars = 0, lastReport = 0;
    const flush = async (chrom: string) => {
      const lines = pending.get(chrom);
      if (!lines?.length) return;
      pending.set(chrom, []);
      const stream = readVcfStream(await encodeVcf(lines));
      for (const block of stream.blocks) blocks.push({ chrom, block, stream });
    };
    for await (const line of readLines(blob, gz)) {
      chars += line.length + 1;
      if (!line) continue;
      if (line[0] === '#') { head.push(line.replace(/\r$/, '')); continue; }
      const tab = line.indexOf('\t');
      if (tab <= 0) continue;
      const chrom = line.slice(0, tab);
      let l = pending.get(chrom);
      if (!l) { pending.set(chrom, l = []); names.push(chrom); }
      l.push(line.replace(/\r$/, ''));
      n++;
      // (a gVCF's reference blocks, <NON_REF> alone, are not drawn: left out)
      if (/END=|SVLEN=/.test(line) && line.split('\t', 5)[4]?.split(',').some(x => x !== '<NON_REF>' && x !== '<*>' && x !== '*')) {
        const r = parseVcfRecord(line.replace(/\r$/, ''));
        const reach = r ? recordReach(r) : 0;
        if (r && reach > r.pos - 1 + Math.max(1, r.ref.length)) { let k = long.get(chrom); if (!k) long.set(chrom, k = []); k.push({ pos0: r.pos - 1, reach }); }
      }
      if (l.length >= VCF_CHUNK) await flush(chrom);
      if (onProgress && n - lastReport >= 50000) { lastReport = n; onProgress(n, gz ? null : Math.min(1, chars / Math.max(1, this.file.size))); }
    }
    for (const c of pending.keys()) await flush(c);
    for (const b of blocks) for (const x of long.get(b.chrom) ?? []) if (x.pos0 >= b.block.start && x.pos0 < b.block.end && x.reach > (b.reach ?? b.block.end)) b.reach = x.reach;
    if (!n && !head.some(l => l.startsWith('#CHROM'))) throw new Error(`${this.file.name} is not a VCF: no #CHROM header line and no tab-separated record${this.file.size ? '' : ' (the file is empty)'}`);
    this.header = parseVcfHeader(head);
    this.blocks = blocks;
    this.names = names;
    this.info = { name: this.file.name, url, samples: this.header.samples, mode: 'whole', annotation: this.annotationName(), records: n };
    return this;
  }
  private annotationName() {
    const c = this.header.csq;
    return c ? `${c.key} (${c.tool})` : this.header.info.has('SpliceAI') ? 'SpliceAI' : null;
  }

  /** The records overlapping [start, end) (0-based) of a chromosome, named as the viewer names it (chr1 = 1 = NC_000001.11). */
  async records(chrom: string, start: number, end: number, signal?: AbortSignal): Promise<{ records: VcfRecord[]; capped: boolean }> {
    const name = resolveContig(this.names, chrom);
    if (!name) return { records: [], capped: false };
    if (this.blocks) {
      const out: VcfRecord[] = [];
      for (const b of this.blocks) {
        if (b.chrom !== name || (b.reach ?? b.block.end) <= start || b.block.start >= end) continue;
        let p = this.parsed.get(b.block);
        if (!p) {
          p = readVcfBlock(b.stream, b.block).then(ls => ls.map(l => parseVcfRecord(l)).filter((r): r is VcfRecord => !!r));
          this.parsed.set(b.block, p);
          // the blocks parsed last kept (a few windows' worth), the others dropped: memory stays that of the compressed blocks
          if (this.parsed.size > 64) this.parsed.delete(this.parsed.keys().next().value!);
        }
        for (const r of await p) {
          if (r.pos - 1 >= end || recordReach(r) <= start) continue;
          out.push(r);
          if (out.length >= VCF_MAX_RECORDS) return { records: out.sort((a, b) => a.pos - b.pos), capped: true };
        }
      }
      return { records: out.sort((a, b) => a.pos - b.pos), capped: false };
    }
    const out: VcfRecord[] = [];
    let capped = false;
    await this.tbx!.getLines(name, Math.max(0, start), end, {
      lineCallback: (line: string) => { if (out.length >= VCF_MAX_RECORDS) { capped = true; return; } const r = parseVcfRecord(line); if (r) out.push(r); },
      signal,
    });
    return { records: out, capped };
  }
}

/** The VCF files given and their indexes (same folder, x.vcf.gz.tbi or .csi) paired. */
export function pairVcfFiles(items: { file: File; path?: string }[]): { vcf: File; index?: File; path?: string; indexPath?: string }[] {
  const dirOf = (x: { path?: string }) => (x.path ? x.path.slice(0, x.path.lastIndexOf('/') + 1) : '');
  const byKey = new Map(items.map(x => [`${dirOf(x)}|${x.file.name.toLowerCase()}`, x]));
  return items.filter(x => VCF_EXT.test(x.file.name)).map(x => {
    const near = (n: string) => byKey.get(`${dirOf(x)}|${n.toLowerCase()}`);
    const idx = /\.(gz|bgz)$/i.test(x.file.name) ? near(`${x.file.name}.tbi`) ?? near(`${x.file.name}.csi`) : undefined;
    return { vcf: x.file, index: idx?.file, path: x.path, indexPath: idx?.path };
  });
}
