/**
 * What the home page says is new in this release (HomePage.tsx), in reading order: a group is a lane of threads, a
 * feature a thread with its bubble and its picture. The pictures (src/assets/home) are the viewer's own SVG exports,
 * packed by the build (vite.config.ts, `home-shots`) and unpacked the first time the page shows them.
 */
import { gunzipSync, strFromU8 } from 'fflate';
import packed from 'virtual:home-shots';
import cnvShot from '../assets/home/cnv.avif';
import vcfPanelShot from '../assets/home/vcf-panel.avif';
import { fromBase64 } from './columnar';

export const RELEASE = 'v1.5';
export type FeatureGroup = 'Applications' | 'Variants' | 'Tracks' | 'Everywhere';
/** a lane's colours: on the navy of the threads, and on white */
export const GROUPS: { name: FeatureGroup; glow: string; tone: string }[] = [
  { name: 'Applications', glow: '#b79bff', tone: '#7c3aed' }, { name: 'Variants', glow: '#ff8095', tone: '#be123c' },
  { name: 'Tracks', glow: '#4cc3ff', tone: '#0369a1' }, { name: 'Everywhere', glow: '#4fe0ab', tone: '#0f766e' },
];

/** a picture: one of the packed SVGs, or an image */
export type Shot = { svg: string } | { src: string };
export interface HomeFeature {
  group: FeatureGroup;
  label: string;
  /** in the former releases too, and better in this one */
  improved?: boolean;
  /** the bubble's icon: a path in a 24 × 24 box */
  icon: string;
  title: string;
  lede: string;
  /** the first three on the page, all of them in the full view */
  points: string[];
  start: string;
  note?: string;
  shots: Shot[];
  /** the app it is: opened from here */
  app?: 'sv' | 'cnvs';
}

const EXAMPLE = 'Published BRCA1 variants in an invented sample.';
export const FEATURES: HomeFeature[] = [
  { group: 'Applications', label: 'SV browser', improved: true, app: 'sv', icon: 'M3 7h18M3 17h5c5 0 3-10 8-10M13 17h8', shots: [{ svg: 'sv' }],
    title: 'A rearrangement, drawn on its chromosome', lede: 'HGVS, ISCN or coordinates: the rebuilt chromosome, its names, its genes.',
    points: ['Deletions, duplications, inversions, insertions, complex events', 'HGVS, ISCN and junction names drafted for you, to check', 'Genes by LOEUF, impact or inheritance; gene panels', 'DGV Gold, ClinVar, ClinGen and AChro-Puce regions, TADs'],
    start: 'Apps → SV browser, then one of its examples.' },
  { group: 'Applications', label: 'CNVs', improved: true, app: 'cnvs', icon: 'M3 9h5v7h7V6h6', shots: [{ src: cnvShot }],
    title: 'Copy-number calls, classified and drawn', lede: 'Now for arrays, shallow WGS and a depth scan of your BAMs.',
    points: ['Array-CGH tables, WisecondorX and CNVkit .cnr files', 'CNV screen: read depth of your BAM / CRAM, GC corrected', 'ISCN, priority, DGV, recurrent regions, lab benign list', 'Patients compared on one window; trio inheritance'],
    start: 'Apps → CNVs, then one of its examples.', note: 'Built-in example, an invented patient.' },
  { group: 'Variants', label: 'VCF variants', icon: 'M12 3v11M12 14a3.5 3.5 0 1 0 .01 0M4 21h16', shots: [{ svg: 'vcf' }, { src: vcfPanelShot }],
    title: 'Your VCF, read and interpreted', lede: 'One track per sample under the gene, a panel for each variant.',
    points: ['HGVS c. and p. names, consequence on every transcript', 'NMD test on the transcript shown (50-nt rule)', 'gnomAD, CADD, SpliceAI and Pangolin in the panel', 'Filters by VAF, frequency and CADD', 'Structural variants drawn over their span', 'VEP annotations (CSQ) read when present'],
    start: 'Drop a .vcf, or a .vcf.gz with its index, then open a gene.', note: EXAMPLE },
  { group: 'Variants', label: 'Protein view', icon: 'M3 12h3M18 12h3M6 8.5h12v7H6zM9 8V4M15 16v4', shots: [{ svg: 'protein' }],
    title: 'ClinVar and your variants on the protein', lede: 'The coding sequence with its domains, variants drawn on it.',
    points: ['Drag the ClinVar or a VCF track onto the protein', 'Loss of function above, missense and in-frame below', 'NMD escape in orange, on the transcript shown', 'No introns or Equal introns for readable exons'],
    start: 'Show → Protein, then drag a track onto it.', note: EXAMPLE },
  { group: 'Variants', label: 'Known variants', improved: true, icon: 'M12 21s-6.5-5.6-6.5-11a6.5 6.5 0 0 1 13 0C18.5 15.4 12 21 12 21zM12 8v4M10 10h4', shots: [{ svg: 'known' }],
    title: 'Type or draw a variant, see it on every view', lede: 'c., g. or a VCF line: checked, named and placed.',
    points: ['Transcript names (NM_…:c.) now accepted, with g. and VCF lines', 'The bases you give are checked against the reference', 'Draw one: drag along the reference letters, right-click', 'Splicing predictions, gnomAD and CADD in its panel'],
    start: 'Known variants in the top bar → type or paste.' },
  { group: 'Variants', label: 'SpliceAI & Pangolin', icon: 'M3 18h4M17 18h4M7 18C8 3 16 3 17 18', shots: [{ svg: 'splicing' }],
    title: 'Splicing predictions on the view', lede: 'Scores from SpliceAI-lookup (Broad Institute), drawn at their sites.',
    points: ['Acceptor and donor, gain and loss', 'Reference probability behind, alternative in front', 'Masked or raw scores, distance up to 10 kb', 'Kept with the view they were made for'],
    start: 'Click a variant → Predict splicing.', note: 'BRCA1 c.4986+6T>C: scores returned by SpliceAI-lookup on 21 Dec 2026.' },
  { group: 'Tracks', label: 'Conservation & CADD', icon: 'M4 20v-6M8 20V6M12 20V10M16 20V4M20 20v-8', shots: [{ svg: 'conservation' }],
    title: 'Each base: how conserved, how deleterious', lede: 'phyloP or phastCons (100 vertebrates) and CADD 1.7, base by base.',
    points: ['Each base as tall as its conservation score', 'CADD: the three substitutions of each base', 'Up to 50 kb of displayed bases (exons only without introns)', 'Smooth while panning and zooming'],
    start: 'Tracks → phyloP 100 vert. / CADD.' },
  { group: 'Tracks', label: 'Multiz logo', icon: 'M4 19 8 5l4 14M5.5 14h5M20 8a4 4 0 1 0 0 7v-3h-2.5', shots: [{ svg: 'multiz' }],
    title: 'Amino-acid conservation across vertebrates', lede: 'Human and 20 species of the UCSC 100-way alignment, as a logo, codon by codon.',
    points: ['Residues coloured by physicochemical class', 'Clades unfold to their species, substitutions coloured', 'Region score after Capra & Singh (2007)', 'Read on the coding exons of the transcript shown'],
    start: 'Tracks → Multiz 20 vert., then “depth and clades”.' },
  { group: 'Tracks', label: 'Regulatory elements', icon: 'M3 17h18M6 17v-5h4v5M14 17V7h4v10', shots: [{ svg: 'regulatory' }],
    title: 'ENCODE candidate cis-regulatory elements', lede: 'Promoters and enhancers (registry v4) under the gene, GRCh38.',
    points: ['Promoter-like, proximal and distal enhancer-like', 'CTCF, TF and accessible-chromatin elements', 'Views up to 3 Mb'],
    start: 'Tracks → Regulatory.' },
  { group: 'Tracks', label: 'Signal tracks', icon: 'M3 18c3 0 3-12 6-12s2 9 5 9 2-5 4-5 2 8 3 8', shots: [{ svg: 'signal' }],
    title: 'bedGraph and bigWig, as tracks or samples', lede: 'Coverage, methylation, ChIP or any score, its kind read from the values.',
    points: ['Percentage, log-ratio, depth or score recognised', 'Scale, graph type and height per track', 'A bedGraph can stand as a sample of its own', 'Build checked from the chromosome lengths'],
    start: 'Drop a .bedGraph or .bigWig.', note: 'Simulated signals.' },
  { group: 'Tracks', label: 'Linked RNA conditions', icon: 'M9.5 14.5l5-5M11 7l2-2a4 4 0 0 1 6 6l-2 2M13 17l-2 2a4 4 0 0 1-6-6l2-2', shots: [{ svg: 'linked' }],
    title: 'Conditions of one patient as one analysis', lede: 'Untreated and cycloheximide (or any conditions), linked in the sample list.',
    points: ['Drag a sample onto another to link them', 'Drawn together, compared with the controls', 'Kept in sessions and exports'],
    start: 'BAM files in the top bar → drag a sample onto another.', note: 'Simulated RNA-seq.' },
  { group: 'Everywhere', label: 'Phone app', icon: 'M7.5 3h9v18h-9zM11 18h2', shots: [{ svg: 'phone' }],
    title: 'A variant in your pocket', lede: 'Open the page on a phone: type a gene or a variant, see it at once.',
    points: ['Gene, locus or variant (c., g., VCF line)', 'Protein, ClinVar, conservation and CADD around it', 'Hide introns, jump to an exon or a c. position', 'Pinch to zoom'],
    start: 'Open the viewer on a phone.' },
];

/** what the page reads, as its formats line and the drop screen say it */
export const FORMATS: { chip: string; name: string; ext: string; what: string; color: string }[] = [
  { chip: 'BAM CRAM', name: 'Alignments', ext: '.bam + .bai, .cram + .crai', what: 'files or a run folder; RNA or DNA, short or long reads', color: '#f59e0b' },
  { chip: 'VCF', name: 'Variants', ext: '.vcf, .vcf.gz + .tbi', what: 'SNVs, indels, SVs', color: '#8b5cf6' },
  { chip: 'GFF3 GTF BED', name: 'Annotations', ext: '.gff3, .gtf, .bed', what: 'gene models, regions', color: '#10b981' },
  { chip: 'bedGraph bigWig', name: 'Signal', ext: '.bedGraph, .bigWig', what: 'coverage, methylation, scores', color: '#0ea5e9' },
  { chip: 'FASTA', name: 'Reference', ext: '.fa + .fai, .gzi', what: 'custom genomes, CRAM', color: '#64748b' },
  { chip: 'CNV tables', name: 'CNVs', ext: '.txt .csv .xlsx .cnr .zip', what: 'array-CGH, WisecondorX, CNVkit', color: '#e11d48' },
  { chip: 'Session', name: 'Session', ext: '.json', what: 'files, views and options', color: '#0f766e' },
];

let shots: Record<string, string> | null = null;
/** a packed picture, as SVG text */
export const homeShot = (name: string) => (shots ??= JSON.parse(strFromU8(gunzipSync(fromBase64(packed)))) as Record<string, string>)[name] ?? '';
