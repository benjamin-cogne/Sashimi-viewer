/**
 * VCF files of this computer: bgzipped with their tabix (.tbi) or CSI index, read by region (any size); or, without an
 * index, read whole when small (plain text up to 200 MB, gzipped up to 50 MB), their records kept by chromosome. A larger
 * file without its index is refused, with the commands that index it.
 */
import { TabixIndexedFile } from '@gmod/tabix';
import { BlobFile } from 'generic-filehandle2';
import { readLines, isGzipped } from './annotationScan';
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
  constructor(readonly file: File, readonly index?: File) {}

  async open(): Promise<this> {
    if (this.index) {
      const fh = new BlobFile(this.index), csi = /\.csi$/i.test(this.index.name);
      this.tbx = new TabixIndexedFile({ filehandle: new BlobFile(this.file), ...(csi ? { csiFilehandle: fh } : { tbiFilehandle: fh }) });
      const text = await this.tbx.getHeader();
      this.header = parseVcfHeader(text.split(/\r?\n/));
      this.names = (await this.tbx.getMetadata()).refIdToName;
      this.info = { name: this.file.name, samples: this.header.samples, mode: csi ? 'csi' : 'tabix', annotation: this.annotationName() };
      return this;
    }
    const gz = await isGzipped(this.file, this.file.name);
    if (this.file.size > (gz ? VCF_WHOLE_GZ_MAX_BYTES : VCF_WHOLE_MAX_BYTES)) {
      throw new Error(`${this.file.name} (${(this.file.size / 1e6).toFixed(0)} MB) needs its index to be read by region: ${gz ? '' : `bgzip it (bgzip ${this.file.name}), then `}index it (tabix -p vcf ${this.file.name}${gz ? '' : '.gz'}, or bcftools index -t) and add both files`);
    }
    const head: string[] = [], by = new Map<string, VcfRecord[]>();
    let n = 0;
    for await (const line of readLines(this.file, gz)) {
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
    this.info = { name: this.file.name, samples: this.header.samples, mode: 'whole', annotation: this.annotationName(), records: n };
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
export function pairVcfFiles(items: { file: File; path?: string }[]): { vcf: File; index?: File }[] {
  const dirOf = (x: { path?: string }) => (x.path ? x.path.slice(0, x.path.lastIndexOf('/') + 1) : '');
  const byKey = new Map(items.map(x => [`${dirOf(x)}|${x.file.name.toLowerCase()}`, x]));
  return items.filter(x => VCF_EXT.test(x.file.name)).map(x => {
    const near = (n: string) => byKey.get(`${dirOf(x)}|${n.toLowerCase()}`);
    const idx = /\.(gz|bgz)$/i.test(x.file.name) ? near(`${x.file.name}.tbi`) ?? near(`${x.file.name}.csi`) : undefined;
    return { vcf: x.file, index: idx?.file };
  });
}
