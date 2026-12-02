/**
 * VCF files, of this computer or at URLs (remote.ts, read by ranges): bgzipped with their tabix (.tbi) or CSI index,
 * read by region (any size); or, without an
 * index, read whole when small (plain text up to 200 MB, gzipped up to 50 MB), their records kept by chromosome. A larger
 * file without its index is refused, with the commands that index it.
 */
import { TabixIndexedFile } from '@gmod/tabix';
import { readLines } from './annotationScan';
import { handleOf, isRemote, readBytes, type SampleFile } from './remote';
import { resolveContig } from '../components/sashimi/geometry';
import { parseVcfHeader, parseVcfRecord, type VcfHeader, type VcfRecord } from '../components/sashimi/vcfModel';

export const VCF_EXT = /\.vcf(\.gz|\.bgz)?$/i;
export const VCF_INDEX_EXT = /\.vcf(\.gz|\.bgz)?\.(tbi|csi)$/i;
/** a VCF read whole without an index: up to this size (plain text), and gzipped (its text several times larger) */
export const VCF_WHOLE_MAX_BYTES = 200 * 1024 * 1024, VCF_WHOLE_GZ_MAX_BYTES = 50 * 1024 * 1024;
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
  private byChrom: Map<string, VcfRecord[]> | null = null;
  private names: string[] = [];
  /** the file and its index: of this computer or at URLs; their paths in the run folder when known (sessions) */
  constructor(readonly file: SampleFile, readonly index?: SampleFile, readonly path?: string, readonly indexPath?: string) {}

  async open(): Promise<this> {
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
    if (this.file.size > (gz ? VCF_WHOLE_GZ_MAX_BYTES : VCF_WHOLE_MAX_BYTES)) {
      throw new Error(`${this.file.name} (${(this.file.size / 1e6).toFixed(0)} MB) needs its index to be read by region: ${gz ? '' : `bgzip it (bgzip ${this.file.name}), then `}index it (tabix -p vcf ${this.file.name}${gz ? '' : '.gz'}, or bcftools index -t) and add both files`);
    }
    const blob = isRemote(this.file) ? new Blob([await readBytes(this.file, 0, this.file.size) as BlobPart]) : this.file;
    const head: string[] = [], by = new Map<string, VcfRecord[]>();
    let n = 0;
    for await (const line of readLines(blob, gz)) {
      if (!line) continue;
      if (line[0] === '#') { head.push(line); continue; }
      const r = parseVcfRecord(line);
      if (!r) continue;
      let l = by.get(r.chrom); if (!l) by.set(r.chrom, l = []);
      l.push(r); n++;
    }
    for (const l of by.values()) l.sort((a, b) => a.pos - b.pos);
    this.header = parseVcfHeader(head);
    this.byChrom = by;
    this.names = [...by.keys()];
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
    if (this.byChrom) {
      const l = this.byChrom.get(name) ?? [];
      // the first record that may reach the window (a deletion starting a little before it)
      let lo = 0, hi = l.length;
      while (lo < hi) { const m = (lo + hi) >> 1; if (l[m].pos - 1 + 1000 < start) lo = m + 1; else hi = m; }
      const out: VcfRecord[] = [];
      for (let i = lo; i < l.length && l[i].pos - 1 < end; i++) {
        const r = l[i];
        if (r.pos - 1 + Math.max(1, r.ref.length) <= start) continue;
        out.push(r);
        if (out.length >= VCF_MAX_RECORDS) return { records: out, capped: true };
      }
      return { records: out, capped: false };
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
