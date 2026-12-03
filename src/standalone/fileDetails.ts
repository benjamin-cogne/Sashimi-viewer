/**
 * What a sample's file says of itself, for its details (a click on its chip): a BAM / CRAM's SAM header (the reference
 * it was aligned on, its read groups, the programs that made it and their command lines), a VCF's header (the tools
 * that called and annotated it, their versions and command lines, the predictors and population frequencies it
 * carries, its reference). Read from the headers alone: nothing of the reads or records.
 */
import { assemblyOfHeader, type AssemblyCall } from './assembly';
import { POP_FREQ, SCORES, type VcfHeader } from '../components/sashimi/vcfModel';

/** How a set of sequence names is spelt: UCSC (chr1), Ensembl / 1000 Genomes (1), RefSeq (NC_000001.11), other. */
export interface ContigSummary {
  count: number;
  style: string;
  examples: string[];
  /** sequences beyond the chromosomes: alternate haplotypes, unplaced / unlocalized, decoys, HLA, EBV, phiX… */
  extra: { label: string; n: number }[];
  /** the build, from the chromosome lengths (assembly.ts); null: lengths not given or not recognised */
  assembly: AssemblyCall | null;
  /** an assembly the header names itself (@SQ AS, ##contig assembly=, ##reference) */
  named: string[];
}
export function contigSummary(seqs: { name: string; length?: number }[], named: string[] = []): ContigSummary {
  const n = seqs.length, names = seqs.map(s => s.name);
  const ucsc = names.filter(x => /^chr([0-9]{1,2}|X|Y|M|MT)$/i.test(x)).length;
  const ens = names.filter(x => /^([0-9]{1,2}|X|Y|MT)$/.test(x)).length;
  const refseq = names.filter(x => /^N[CTW]_\d+\.\d+$/.test(x)).length;
  const style = !n ? 'none declared'
    : ucsc >= ens && ucsc >= refseq && ucsc > 0 ? 'UCSC style (chr1, chr2, … chrX, chrM)'
    : ens >= refseq && ens > 0 ? 'Ensembl / 1000 Genomes style (1, 2, … X, MT)'
    : refseq > 0 ? 'RefSeq accessions (NC_000001.11 …)'
    : 'names of their own (not a human reference spelling)';
  const count = (re: RegExp) => names.filter(x => re.test(x)).length;
  const extra = [
    { label: 'alternate haplotypes (_alt)', n: count(/_alt$/i) },
    { label: 'unplaced / unlocalized (chrUn_, _random)', n: count(/^chrUn_|_random$|^(GL|KI)\d+/i) },
    { label: 'decoys (_decoy, hs37d5)', n: count(/_decoy$|^hs37d5$/i) },
    { label: 'HLA alleles', n: count(/^HLA-/i) },
    { label: 'EBV', n: count(/^chrEBV$|^NC_007605/i) },
    { label: 'spike-ins / controls (phiX, lambda, ERCC, SIRV)', n: count(/phix|lambda|^ERCC-|^SIRV/i) },
  ].filter(x => x.n > 0);
  const withLen = seqs.filter((s): s is { name: string; length: number } => !!s.length);
  return {
    count: n, style, examples: names.slice(0, 6), extra,
    assembly: withLen.length ? assemblyOfHeader('', withLen) : null,
    named: [...new Set(named.filter(Boolean))],
  };
}

/** The role of a program of a SAM header (@PG), from its name and command line. */
const PROGRAMS: { re: RegExp; tool: string; role: string }[] = [
  { re: /dorado/i, tool: 'Dorado', role: 'basecalling (and alignment when given a reference)' },
  { re: /guppy/i, tool: 'Guppy', role: 'basecalling' },
  { re: /^minimap2|minimap2/i, tool: 'minimap2', role: 'alignment' },
  { re: /pbmm2/i, tool: 'pbmm2', role: 'alignment (PacBio)' },
  { re: /bwa-mem2|bwa_mem2/i, tool: 'BWA-MEM2', role: 'alignment' },
  { re: /^bwa\b|\bbwa (mem|aln|sampe)/i, tool: 'BWA', role: 'alignment' },
  { re: /\bSTAR\b/, tool: 'STAR', role: 'spliced alignment (RNA-seq)' },
  { re: /hisat2/i, tool: 'HISAT2', role: 'spliced alignment (RNA-seq)' },
  { re: /bowtie2/i, tool: 'Bowtie 2', role: 'alignment' },
  { re: /tophat/i, tool: 'TopHat', role: 'spliced alignment (RNA-seq)' },
  { re: /gsnap/i, tool: 'GSNAP', role: 'alignment' },
  { re: /novoalign/i, tool: 'Novoalign', role: 'alignment' },
  { re: /dragen/i, tool: 'DRAGEN', role: 'alignment / processing (Illumina)' },
  { re: /isaac/i, tool: 'Isaac', role: 'alignment (Illumina)' },
  { re: /sentieon/i, tool: 'Sentieon', role: 'alignment / processing' },
  { re: /pbrun|parabricks|fq2bam/i, tool: 'Parabricks', role: 'alignment / processing (GPU)' },
  { re: /markduplicates|mark_duplicates/i, tool: 'Picard / GATK MarkDuplicates', role: 'duplicate marking' },
  { re: /samblaster/i, tool: 'samblaster', role: 'duplicate marking' },
  { re: /sambamba.*markdup|markdup/i, tool: 'markdup', role: 'duplicate marking' },
  { re: /applybqsr|baserecalibrator|printreads/i, tool: 'GATK BQSR', role: 'base quality recalibration' },
  { re: /indelrealigner|abra2/i, tool: 'indel realignment', role: 'indel realignment' },
  { re: /fgbio|umi/i, tool: 'UMI tools', role: 'UMI consensus / grouping' },
  { re: /samtools/i, tool: 'samtools', role: 'sorting / merging / conversion' },
  { re: /picard/i, tool: 'Picard', role: 'processing' },
  { re: /gatk/i, tool: 'GATK', role: 'processing' },
];
export interface ProgramLine { id: string; name?: string; version?: string; previous?: string; command?: string; description?: string; tool: string | null; role: string | null }
export interface ReadGroup { id: string; fields: [string, string][]; /** DS key=value pairs (Dorado / MinKNOW: runid, basecall_model…) */ ds: [string, string][] }
export interface AlignmentDetails {
  format: { version?: string; sort?: string; group?: string };
  contigs: ContigSummary;
  /** MD5 / URI of the reference (@SQ M5, UR): a CRAM needs that reference */
  reference: { md5: boolean; uri?: string };
  readGroups: ReadGroup[];
  programs: ProgramLine[];
  comments: string[];
  /** the presets / options worth saying of the aligner's command line (minimap2 -x, STAR two-pass…), in words */
  notes: string[];
}

const tabs = (line: string) => Object.fromEntries(line.split('\t').slice(1).map(x => [x.slice(0, 2), x.slice(3)])) as Record<string, string>;

export function alignmentDetails(text: string, refs: { name: string; length: number }[] = []): AlignmentDetails {
  const lines = text.split('\n').filter(Boolean);
  const hd = tabs(lines.find(l => l.startsWith('@HD')) ?? '@HD');
  const sq = lines.filter(l => l.startsWith('@SQ')).map(tabs);
  const seqs = sq.length ? sq.map(f => ({ name: f.SN, length: Number(f.LN) || undefined })) : refs;
  const readGroups: ReadGroup[] = lines.filter(l => l.startsWith('@RG')).map(l => {
    const fields = l.split('\t').slice(1).map(x => [x.slice(0, 2), x.slice(3)] as [string, string]);
    const ds = fields.find(f => f[0] === 'DS')?.[1] ?? '';
    return {
      id: fields.find(f => f[0] === 'ID')?.[1] ?? '?',
      fields: fields.filter(f => f[0] !== 'ID' && !(f[0] === 'DS' && /\w=\S/.test(ds))),
      ds: /\w=\S/.test(ds) ? ds.split(/\s+/).filter(x => x.includes('=')).map(x => [x.slice(0, x.indexOf('=')), x.slice(x.indexOf('=') + 1)] as [string, string]) : [],
    };
  });
  const programs: ProgramLine[] = lines.filter(l => l.startsWith('@PG')).map(l => {
    const f = tabs(l);
    const key = `${f.PN ?? ''} ${f.ID ?? ''} ${f.CL ?? ''}`;
    const known = PROGRAMS.find(p => p.re.test(key));
    return { id: f.ID ?? '?', name: f.PN, version: f.VN, previous: f.PP, command: f.CL, description: f.DS, tool: known?.tool ?? null, role: known?.role ?? null };
  });
  const notes: string[] = [];
  for (const p of programs) {
    const cl = p.command ?? '';
    if (p.tool === 'minimap2' || /minimap2/.test(cl)) {
      const x = /(?:^|\s)-x\s*(\S+)/.exec(cl)?.[1];
      const presets: Record<string, string> = { 'map-ont': 'ONT genomic reads', 'map-hifi': 'PacBio HiFi reads', 'map-pb': 'PacBio CLR reads', 'lr:hq': 'accurate long reads (ONT Q20+, HiFi)', splice: 'spliced long reads (cDNA / direct RNA)', 'splice:hq': 'spliced accurate long reads (Iso-Seq, Q20+ cDNA)', sr: 'short genomic reads', asm5: 'assembly to reference (≤ 0.1 % divergence)', asm20: 'assembly to reference (≤ 5 %)' };
      if (x) notes.push(`minimap2 preset -x ${x}${presets[x] ? `: ${presets[x]}` : ''}`);
      if (/(^|\s)-y(\s|$)/.test(cl)) notes.push('minimap2 -y: the reads\' tags (methylation MM/ML) copied to the alignments');
    }
    if (p.tool === 'STAR') {
      if (/--twopassMode\s+Basic/.test(cl)) notes.push('STAR two-pass mode: junctions found in a first pass used in the second');
      const strand = /--outSAMstrandField\s+(\S+)/.exec(cl)?.[1]; if (strand) notes.push(`STAR --outSAMstrandField ${strand}`);
    }
    if (p.tool === 'BWA' || p.tool === 'BWA-MEM2') {
      if (/(^|\s)-M(\s|$)/.test(cl)) notes.push('BWA -M: split alignments marked secondary (Picard compatibility) instead of supplementary');
      if (/(^|\s)-Y(\s|$)/.test(cl)) notes.push('BWA -Y: soft clipping for supplementary alignments');
    }
    if (p.tool === 'Dorado') {
      const model = /(?:basecaller|duplex)\s+(\S+)/.exec(cl)?.[1]; if (model) notes.push(`Dorado model ${model}`);
      if (/--modified-bases|--modified-bases-models|5mCG|5mC_5hmC/.test(cl)) notes.push('Dorado: modified bases called (methylation MM/ML tags)');
    }
  }
  for (const rg of readGroups) {
    const model = rg.ds.find(d => d[0] === 'basecall_model')?.[1]; if (model) notes.push(`read group ${rg.id}: basecall model ${model}`);
    const mods = rg.ds.find(d => d[0] === 'modbase_models')?.[1]; if (mods) notes.push(`read group ${rg.id}: modified-base model ${mods}`);
  }
  return {
    format: { version: hd.VN, sort: hd.SO, group: hd.GO },
    contigs: contigSummary(seqs, sq.map(f => f.AS)),
    reference: { md5: sq.some(f => !!f.M5), uri: sq.find(f => f.UR)?.UR },
    readGroups, programs, comments: lines.filter(l => l.startsWith('@CO')).map(l => l.slice(4)), notes,
  };
}

/** Tools named by a VCF's header lines (their keys, or their values: ##source=…), with what they do. */
const VCF_TOOLS: { re: RegExp; tool: string; role: string }[] = [
  { re: /GATKCommandLine.*(HaplotypeCaller|GenotypeGVCFs|CombineGVCFs)|HaplotypeCaller|GenotypeGVCFs/i, tool: 'GATK HaplotypeCaller / GenotypeGVCFs', role: 'germline calling' },
  { re: /Mutect2|FilterMutectCalls/i, tool: 'GATK Mutect2', role: 'somatic calling' },
  { re: /VariantRecalibrator|ApplyRecalibration|ApplyVQSR|VQSLOD/i, tool: 'GATK VQSR', role: 'variant filtering' },
  { re: /GATKCommandLine/i, tool: 'GATK', role: 'processing' },
  { re: /DeepVariant/i, tool: 'DeepVariant', role: 'germline calling' },
  { re: /DRAGEN/i, tool: 'DRAGEN', role: 'calling (Illumina)' },
  { re: /Clair3/i, tool: 'Clair3', role: 'germline calling (long reads)' },
  { re: /Sniffles/i, tool: 'Sniffles', role: 'structural variant calling' },
  { re: /\bManta\b/i, tool: 'Manta', role: 'structural variant calling' },
  { re: /Strelka/i, tool: 'Strelka2', role: 'calling' },
  { re: /freeBayes/i, tool: 'freebayes', role: 'calling' },
  { re: /Octopus/i, tool: 'Octopus', role: 'calling' },
  { re: /Sentieon|DNAscope|DNAseq/i, tool: 'Sentieon', role: 'calling' },
  { re: /Parabricks|pbrun/i, tool: 'Parabricks', role: 'calling (GPU)' },
  { re: /^VEP|VEP-command-line|##VEP/i, tool: 'Ensembl VEP', role: 'consequence annotation' },
  { re: /SnpEff/i, tool: 'SnpEff', role: 'consequence annotation' },
  { re: /SnpSift/i, tool: 'SnpSift', role: 'annotation' },
  { re: /ANNOVAR/i, tool: 'ANNOVAR', role: 'annotation' },
  { re: /vcfanno/i, tool: 'vcfanno', role: 'annotation' },
  { re: /AnnotSV/i, tool: 'AnnotSV', role: 'structural variant annotation' },
  { re: /Nirvana|Illumina Connected Annotations/i, tool: 'Nirvana', role: 'annotation' },
  { re: /SpliceAI/i, tool: 'SpliceAI', role: 'splicing prediction' },
  { re: /bcftools_?(norm|csq)/i, tool: 'bcftools norm / csq', role: 'normalisation / consequences' },
  { re: /bcftools/i, tool: 'bcftools', role: 'processing' },
  { re: /vt_normalize|vt normalize/i, tool: 'vt', role: 'normalisation' },
  { re: /whatshap/i, tool: 'WhatsHap', role: 'phasing' },
  { re: /longphase|HapCUT2|shapeit|eagle|beagle/i, tool: 'phasing tool', role: 'phasing' },
];
export interface VcfDetails {
  fileformat?: string; fileDate?: string; sources: string[]; reference?: string;
  contigs: ContigSummary | null;
  tools: { tool: string; role: string }[];
  /** the provenance lines, as written (##source, ##…Command…, ##…Version, ##VEP…): key and value */
  provenance: { key: string; value: string }[];
  annotation: { key: string; tool: string; fields: number; notable: string[] } | null;
  /** the resources and their versions VEP names (##VEP="v110" … gnomADe="v4.1" …) */
  vepResources: [string, string][];
  predictors: { name: string; where: string }[];
  frequencies: { key: string; where: string; gnomad: boolean; description?: string }[];
  clinvar: string[];
  format: { id: string; description: string }[];
  filters: { id: string; description: string }[];
}
const SKIP = /^##(INFO|FORMAT|FILTER|ALT|contig|fileformat|fileDate|reference|source|SAMPLE|PEDIGREE|META|phasing)=/;
export function vcfDetails(h: VcfHeader): VcfDetails {
  const lines = h.raw;
  const val = (k: string) => lines.filter(l => l.startsWith(`##${k}=`)).map(l => l.slice(k.length + 3));
  const provenance = lines.filter(l => l.startsWith('##') && !SKIP.test(l) && l.includes('=')).map(l => {
    const i = l.indexOf('=');
    return { key: l.slice(2, i), value: l.slice(i + 1) };
  });
  const sources = val('source');
  // the tools: from the provenance lines and ##source; an INFO field's description names only annotation tools (a
  // field like VQSLOD says a filter ran upstream, not which pipeline wrote this file)
  const scan = [...provenance.map(p => `${p.key} ${p.value}`), ...sources.map(s => `source ${s}`)];
  const infoScan = [...h.info.values()].map(d => `${d.id} ${d.description}`);
  const tools: { tool: string; role: string }[] = [];
  for (const line of scan) for (const t of VCF_TOOLS) if (t.re.test(line) && !tools.some(x => x.tool === t.tool)) { tools.push({ tool: t.tool, role: t.role }); break; }
  for (const line of infoScan) for (const t of VCF_TOOLS) if (/annotation|prediction/.test(t.role) && t.re.test(line) && !tools.some(x => x.tool === t.tool)) { tools.push({ tool: t.tool, role: t.role }); break; }
  if (h.csq && !tools.some(t => t.tool === (h.csq!.tool === 'VEP' ? 'Ensembl VEP' : h.csq!.tool))) tools.push({ tool: h.csq.tool === 'VEP' ? 'Ensembl VEP' : h.csq.tool, role: 'consequence annotation' });
  const csqFields = h.csq?.fields ?? [];
  const where = (k: string, inCsq: boolean) => (inCsq ? `${h.csq!.key} sub-field ${k}` : `INFO ${k}`);
  const predictors: VcfDetails['predictors'] = [];
  for (const s of SCORES) {
    const c = csqFields.find(f => s.re.test(f)), i = [...h.info.keys()].find(k => s.re.test(k));
    if (c || i) predictors.push({ name: s.name, where: c ? where(c, true) : where(i!, false) });
  }
  if (h.info.has('SpliceAI') && !predictors.some(p => p.name === 'SpliceAI')) predictors.push({ name: 'SpliceAI', where: 'INFO SpliceAI (delta scores)' });
  // a file of gnomAD itself (its release VCFs name gnomAD in their contigs' assembly, or come from Hail): its INFO AF and
  // AF_grpmax / AF_popmax are gnomAD's frequencies
  const named = [...h.contigLengths.map(c => c.assembly ?? ''), ...val('reference')];
  const ofGnomad = named.some(n => /gnomad/i.test(n)) || provenance.some(p => /^hailversion$/i.test(p.key));
  const frequencies: VcfDetails['frequencies'] = [
    ...csqFields.filter(f => POP_FREQ.test(f) && !/_(ac|an|nhomalt)$/i.test(f)).map(f => ({ key: f, where: `${h.csq!.key} sub-field`, gnomad: /gnomad/i.test(f) })),
    ...[...h.info.values()].filter(d => (POP_FREQ.test(d.id) || (ofGnomad && d.id === 'AF')) && !/_(ac|an|nhomalt)$/i.test(d.id))
      .map(d => ({ key: d.id, where: ofGnomad ? 'INFO, a file of gnomAD itself' : 'INFO', gnomad: ofGnomad || /gnomad/i.test(d.id), description: d.description })),
  ];
  const clinvar = [...csqFields.filter(f => /clin_?sig|clinvar/i.test(f)).map(f => `${h.csq!.key} ${f}`), ...[...h.info.keys()].filter(k => /^CLNSIG$|clinvar/i.test(k)).map(k => `INFO ${k}`)];
  const notable = csqFields.filter(f => /^(SYMBOL|Feature|HGVSc|HGVSp|MANE(_SELECT)?|CANONICAL|EXON|INTRON|IMPACT|LoF|LoF_filter|Existing_variation|SIFT|PolyPhen|BIOTYPE)$/i.test(f));
  const vepLine = provenance.find(p => p.key === 'VEP')?.value ?? '';
  const vepResources = [...vepLine.matchAll(/(\S+?)="([^"]*)"/g)].map(m => [m[1], m[2]] as [string, string]);
  const vepVersion = /^"?(v\d+[^" ]*)/.exec(vepLine)?.[1];
  if (vepVersion) vepResources.unshift(['VEP', vepVersion]);
  return {
    fileformat: val('fileformat')[0], fileDate: val('fileDate')[0], sources, reference: val('reference')[0],
    contigs: h.contigs.length ? contigSummary(h.contigs.map(n => ({ name: n, length: h.contigLengths.find(c => c.name === n)?.length })), named) : null,
    tools, provenance,
    annotation: h.csq ? { key: h.csq.key, tool: h.csq.tool, fields: csqFields.length, notable } : null,
    vepResources, predictors, frequencies, clinvar,
    format: [...h.format.values()].map(d => ({ id: d.id, description: d.description })),
    filters: lines.filter(l => l.startsWith('##FILTER=<')).map(l => ({ id: /ID=([^,>]+)/.exec(l)?.[1] ?? '?', description: /Description="([^"]*)"/.exec(l)?.[1] ?? '' })),
  };
}
