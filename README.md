<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/logo/logo-lockup-dark.svg">
  <img src="docs/logo/logo-lockup.svg" alt="Sashimi viewer" height="64">
</picture>

**Sashimi plots and read-level evidence from your own BAM/CRAM files, in one HTML file, entirely in the browser.**
No server, no installation, no upload: the files stay on your computer, so it runs on a hospital PC with patient data.

[![build](https://github.com/benjamin-cogne/Sashimi-viewer/actions/workflows/build.yml/badge.svg)](https://github.com/benjamin-cogne/Sashimi-viewer/actions/workflows/build.yml)
[![release](https://img.shields.io/github/v/release/benjamin-cogne/Sashimi-viewer?label=release)](https://github.com/benjamin-cogne/Sashimi-viewer/releases/latest)
[![license: CC BY-NC 4.0](https://img.shields.io/badge/license-CC%20BY--NC%204.0-lightgrey.svg)](LICENSE)

> [!WARNING]
> Designed by a molecular geneticist and written with Anthropic's Claude models. Check the HGVS
> nomenclature, the predicted transcript and the NMD verdict before anything from it goes into a
> clinical report. Feedback and bug reports are welcome.
> — Benjamin Cogné, Nantes University Hospital (CHU de Nantes)

## Start

1. Open **https://benjamin-cogne.github.io/Sashimi-viewer/**, or download
   [`sashimi-viewer.html`](https://github.com/benjamin-cogne/Sashimi-viewer/releases/latest/download/sashimi-viewer.html)
   from the latest release and double-click it (Edge, Chrome or Firefox).
2. Drop BAM (+ `.bai`) or CRAM (+ `.crai`) files, or their run folder, on the page. The first is the primary
   sample, the others the comparison samples (controls, parents, other patients). Each chip shows the library
   type (RNA / DNA) read from the file header; click it to change it.
3. Type a gene (`NF1`, suggested from the third letter), an ENSG id or coordinates (`chr17:31,229,000-31,231,000`)
   and press **Open**.

Files on a web server can be opened without downloading them: **Add → From URL…**, one BAM/CRAM URL per line
(its index is looked for beside it: `x.bam.bai` or `x.bai`, `x.cram.crai` or `x.crai`; or give the index URL after
the file's, on the same line). Only the header, the index and the regions you look at are fetched, with HTTP Range
requests, as igv.js does. The server has to answer Range requests (`206 Partial Content`; nginx, Apache, IIS and S3
do for static files) without compressing the BAM on the fly. If the page is not served from the same server as the
files, the server must also allow it by CORS: `Access-Control-Allow-Origin` and `Range` in
`Access-Control-Allow-Headers` (`Content-Range` in `Access-Control-Expose-Headers` is optional: without it the size
comes from a `HEAD` request, or stays unknown, which BAM and CRAM do not need). Putting `sashimi-viewer.html` on
that server, next to the data, needs no CORS at all, and the server's own login keeps working. Local files are added
as before; sessions record URL samples by their URL and reopen them once their servers are confirmed.

GRCh38 or GRCh37, read from the files' headers. Gene models (RefSeq, MANE Select) come from the UCSC API, or from
Ensembl when it fails. Reference bases come from the same APIs, or from a FASTA (+ `.fai`) you add. Any other genome
(another organism or assembly) opens as **Custom**: its FASTA gives the bases and the sequence names, your GFF3, GTF or
BED files the genes (a whole-genome one bgzipped with its tabix index is read by region), which can also be added on a
human build to find your own regions by name. No data is
kept when the tab closes. The browser only remembers recent gene names, favourite GTEx tissues and, in Chromium,
a bookmark to the run folder.

## What it answers

| Clinical question | What the viewer shows |
|---|---|
| Does this intronic or synonymous VUS create a cryptic splice site or exon skipping? | A **red dashed arc** for a junction absent from the comparison samples; click it for donor/acceptor **c. positions**, the predicted transcript in **r. notation** and the reading frame; **🎬 Cartoon** gives the **NMD verdict** (55-nt rule, last-exon and start-proximal escape). |
| Would skipping this exon keep the reading frame? | A small red **frameshift sign** above every coding exon whose coding length is not a multiple of three (skipping it alone shifts the frame). The first and last coding exons carry none: skipping them removes the start or stop codon. Hover or click an exon for its coding length and codon phases. |
| Is the aberrant junction in *cis* with the variant? | **Reads** with mismatches (*reads of* the primary sample by default, any sample, or *all*), then **Collapsed**: two haplotypes per phase block, from the file's haplotags (HP/PS) or the page's read-based phasing. Each haplotype has its own junctions, and those the two use differently are flagged (Fisher's exact test). Or click the variant, **Phase with** → *⌖ Pick*, and click the arc: the junction's usage on each copy, a Fisher test and a verdict. |
| Are two variants in *cis* or in *trans*? | Click a site of the variants track, then **Phase with** `chr:pos; …`. The reads holding both sites (one read, a spliced read, two mates, a split read) give a 2×2 table, a verdict and a LOD. When no read holds both, the haplotags decide, or the reads phased between the two sites. |
| How much of the transcript is affected? | Per-sample **ψ** (rMATS-style inclusion) of the junction against its canonical alternative; **exon usage** from read depth compared across the open files (DEXSeq-style relative usage, robust z-score). |
| Is the gene on the minus strand? | With an RNA sample shown, the axis is reversed so the transcript reads 5′→3′ left to right (positions decrease to the right, unlike IGV), and the gene model carries a red **antisense gene** warning. A page of DNA samples only keeps the genomic orientation. |
| Is there intron retention or a cryptic exon? | The plot is on **genomic scale** by default: look at the intronic coverage and the **IR** pills. **Equal introns** (MISO / ggsashimi convention) is for exon-focused review. |
| My report says c.2033dup — where is that in the reads? | Type **`c.2033`** in the view's search box (next to the gene name). c./n. positions, intronic offsets (`c.288+1`), ranges (`c.123_125`) and whole variant descriptions (`c.234A>G`) move the window there and mark it. **`12`** or `exon 12` goes to that exon with its splice sites; `exons 3-5` frames the three. Both are read on the transcript drawn. |
| Is this an exon-level deletion or duplication? | Click an exon: its median depth relative to the gene's other coding exons, per sample, against the other open files. |
| Is this junction normal in some tissues? | **GTEx tissue tracks** (v10, v8 fallback; GRCh38 only) as reference splicing profiles. |
| Can I open it straight from the variant page of my interpretation tool? | **Deep links** (`#variant=NC_000017.11:g.43094464G>A&pad=100`) open the viewer on the variant ±100 bp with the variant marked; the BAM/CRAM files added afterwards appear as tracks. |
| Is this "mismatch" a known polymorphism? | **SNPs** track (dbSNP 155 common; AF ≥ 1 % by default, 0.1 or 5 %) and the **variant sites** scanned from every read of the window (★ on RNA, allele bars on DNA). Click a site for its reads, allele fraction and quality. |
| How long is this repeat expansion? | **Repeat inspector**, for the STRchive loci (a pill on the ruler) or any repeat selected with Shift+drag. Each read is sized between locus-specific anchors. The result is a histogram and a waterfall of the reads unit by unit, with the alleles called and a consensus per allele. |
| What does the protein look like afterwards? | **Splicing cartoon** (experimental): animated pre-mRNA, spliced mRNA, translation with UniProt/Pfam domains, NMD verdict, exportable as SVG/PNG. |
| Is this read-through or fusion transcript in frame? | Click the fusion or long-range arc: the reading frame from the two partners' CDS and the fused peptide across the junction; **🎬 Cartoon** shows the fused transcript, its translation, both genes' domains and whether it is degraded by NMD or makes an in-frame fusion protein. |

## What it shows

**RNA-seq**
- Sashimi plot on the MANE Select model (or any transcript): coverage, junction arcs with read counts or
  **% usage**, intron retention pills. Read-through and fusion junctions are named by gene (`GENEA exon 2 → GENEB exon 1`).
- Novel junctions in **HGVS c. / r.** notation with the reading frame; the **NMD** verdict in the splicing cartoon and for retained introns.
- **Exon usage** across the open files, **ψ** of a junction against its canonical form, **GTEx** tissues next to
  your samples.
- Stranded libraries: the orientation is inferred from the spliced reads. **Strands** draws the gene's strand
  above the baseline and the opposite strand mirrored below it.
- **Reads** with mismatches at the called sites (*Consensus*, on by default), mates joined, clipped and inserted
  bases. **Collapsed** gives two haplotypes, each with its own junctions, or consensus groups, one per haplotype ×
  isoform the reads support (short and long reads).

**Genomic DNA** (short or long reads)
- **Layers**: one colour-coded control, **C · V · M · R**, switches them for every DNA sample: coverage (on by
  default), variants, methylation and reads, always drawn in that order.
- A **variants track**: each site is a bar of its allele fraction over four quality cells (base quality or
  homopolymer, mapping quality, strand bias, read-position bias; green / amber / red), from an exact scan of the
  window in the background. Click a site for the reads' distributions. Phased files get two lanes, H1 and H2, with
  their phase sets. The track label sums up the common SNPs: heterozygous count, VAF range, *allele imbalance?* or
  *no heterozygous SNP (LOH / UPD?)*.
- Coverage drawn as the exact mean depth of every pixel, with a light band up to its highest base and a tick down to
  any base below half the mean: a narrow dropout stays visible on a whole-gene view.
- Reads and pairs, with discordant pairs coloured by orientation. The **two haplotypes** are drawn as consensus
  rows, from the file's haplotags (HP/PS from WhatsHap, LongPhase, HiPhase or DRAGEN) or from read-based phasing,
  and reads can be grouped by haplotype. Split reads are joined on one row, clipped sequences shown on a click, and
  the consensus of a clip cluster is ready for BLAT.
- Structural hints: deletions inside reads, split reads, discordant pairs, soft-clip clusters, duplicated stretches.
- **SV browser**: a rearrangement rebuilt from the picked arcs, or typed (HGVS, ISCN, `DEL 20:399240-599326`), drawn
  with its genes; a small variant (under 50 bp, `chr2:g.60461323del`, or on a transcript, `NM_022893.4:c.1592del`,
  placed on the genome by VariantValidator, else Ensembl's Variant Recoder) is marked on the reference with each ClinVar variant around it, (LOEUF, ClinGen dosage, PanelApp mode of inheritance and diseases) over DGV Gold population CNVs,
  AChro-Puce recurrent CNVs and ClinVar pathogenic / likely pathogenic SVs and SNVs.
- **CNVs**, an app of its own (Apps menu, or `#cgh`), for four kinds of patients:
  - **array-CGH / SNP arrays**: CytoGenomics interval tables and probe files (`CGH_Log_Ratio.txt`), other probe
    layouts (Agilent Feature Extraction-like, Illumina Log R Ratio, ChAS-like Log2Ratio), BED, VCF or zip files;
  - **shallow WGS** (WisecondorX `_bins.bed`, `_aberrations.bed`): the tool's calls as written, nothing recomputed;
  - **sequencing log ratios** (a bedGraph of log2 ratios, a CNVkit `.cnr`): bins of any size;
  - a **read-depth scan** sent by the viewer's CNV screen (from the loaded BAM/CRAM, with a per-sample GC correction).

  The add-samples window shows each sample with its build, sex, quality (DLRS for an array, bin noise for
  sequencing) and how many calls will be analysed. When a sequencing file states no genome build (WisecondorX and `.cnr` never do), it is
  chosen there (one choice for all), with a hint when the bins only fit one build; nothing is assumed, nothing is lifted over.
  A patient without a call table (a probe file alone, a bedGraph / `.cnr`, WisecondorX bins without
  `_aberrations.bed`) gets its calls from the page's own segmentation (CBS; at least 3 probes or bins, |mean log2|
  ≥ 0.25, its own minimum of bins in its tab; the CNV screen keeps its own minimums). Centromeres and
  heterochromatin are masked for sequencing bins (switch on the page); bins are drawn pooled or raw.
  One tab per patient or all in one table, a *Series* column counting each call's recurrence in the patients loaded,
  and a *Compare* tab: several patients (up to 8) stacked, or a trio whose index calls say *de novo?* or from which
  parent, their genomes and the call window drawn for all of them. Each call with its RefSeq genes, PanelApp green genes and modes of
  inheritance, ClinGen HI / TS and LOEUF, a review priority (HIGH / MODERATE / LOW, from listed rules: a
  prioritisation, not a classification), a classification entered by the reader, an ISCN 2024 line (`arr` for
  arrays, `seq` for sequencing bins, `sseq` for WisecondorX), its CNV-Hub page, and its probes or bins drawn over
  the genes in one shared window; for a scan, the reads at both ends of the call. The table is exported back with
  its Classification column (a patient without a call table as a new `.probe-calls.txt`, its source and detection
  settings in the header). Details in [`CNV.md`](CNV.md) and in the page's Methods. Implemented by Wallid Deb
  (CHU Nantes, [wallid.deb@chu-nantes.fr](mailto:wallid.deb@chu-nantes.fr)).

  > [!WARNING]
  > **The CNVs page is under development and has had limited testing.** Array-CGH reading is the most tested part
  > (a few real CytoGenomics exports). The shallow WGS entry was tried on a single real WisecondorX sample (female,
  > 10 kb bins); its `_segments.bed` reader has never seen a real file. The bedGraph entry was tried on a single real
  > file (capture bins, not shallow WGS); the `.cnr` reader on synthetic data only. The CNV screen, its GC correction,
  > the reads at the breakpoints and the reconstruction of a call were checked on synthetic data only. Tested in
  > Chromium only. The detection thresholds were set on arrays (about a 30-40 % mosaic for |log2| 0.25; WisecondorX's
  > beta = 1 and CNVkit's germline cut-offs, −0.415 / +0.322, are stricter). Copies and mosaic fractions use the
  > formula log2(1 ± f/2), with no correction for array compression: a one-copy gain read below +0.585 is labelled a
  > mosaic. Nothing on this page is a validated diagnostic method: confirm every call, its coordinates and its ISCN
  > line with your laboratory's validated pipeline before it goes into a report.
- **CpG methylation** of long reads (ONT, PacBio; MM / ML tags) in a panel under the coverage. A 5mC ribbon splits
  into HP1 / HP2 where both haplotagged copies are read (≥ 3 calls per CpG each, the minor ≥ 25 %, within one phase
  set) and joins elsewhere. The panel also shows the haplotypes' difference, the allele-specific stretches and the CpG
  islands (or the islands only), each island tagged with its difference to the primary (e.g. −26 %). Each read's CpGs
  are coloured in the reads track. Counted in the background at the reference's CpGs only, the modkit way (strands
  combined, primary alignments, 10th-percentile confidence filter per 100 kb block).

**Organising the work**
- One **view** per gene or locus (Shift+**Open** for a second), samples pooled into **groups**, **known variants**
  on every view, panels reordered by dragging.
- **Filters**: minimum MAPQ (all, 1, 10, 20, 30) and secondary alignments, for coverage, junctions, reads and sites.
- The other build's coordinates over the ruler (GRCh38 ⇄ GRCh37).
- **Sessions** (JSON, files by name or run folder). The **HTML export** carries each view's coverage, junctions
  and filters, plus its reads, methylation and phasing when they are shown, for readers without the BAM files.
- **Deep links** from another tool: `#variant=NC_000017.11:g.43094464G>A&label=BRCA1`. Other parameters are
  `locus`, `pad`, `gene`, `build`, `reads=1`, and `bam` / `cram` / `file` to open files from a URL
  (`&bam=data/P1.bam&name=P1`; `index` when it is not beside the file). `#sv=DEL%2020:399240-599326` opens the SV browser
  on a rearrangement (or coordinates, a chromosome, a gene); `#sv` opens the SV browser, `#cgh` its CNVs page.

[Full manual](docs/manual.md) ·
[Methods and validation](docs/algorithms.md) ·
[Deep links](docs/manual.md#variants-of-interest-and-deep-links) ·
[JSON configuration](docs/config.md) ·
[Deploying in a laboratory](docs/manual.md#deploying-in-a-clinical-laboratory) ·
[Troubleshooting](docs/manual.md#troubleshooting) ·
[Exported-page format](docs/embedded-format.md)

## Privacy

Files are read in the browser and never uploaded (files added by URL are read from their server, by ranges). The network serves gene models, reference bases and protein
domains (UCSC, Ensembl as fallback), common SNPs, GTEx values, gene-name suggestions and the other build's
coordinates. Requests carry a gene name, an interval or the letters typed, never reads, sample names or file names.
Details in the [manual](docs/manual.md#privacy).

## Build

```
npm ci
npm run build      # → sashimi-viewer.html, one self-contained file
npm run check      # the checks of scripts/*-check.ts (invented data), also run by the CI
```

Requirements and the layout of the sources are in the [manual](docs/manual.md#build-from-source).

## Cite

Cogné B. *Sashimi viewer: in-browser Sashimi plots from BAM/CRAM files.* Version 1.4, 2026.
https://github.com/benjamin-cogne/Sashimi-viewer — see [`CITATION.cff`](CITATION.cff).

Contact: Benjamin Cogné (CHU Nantes), [benjamin.cogne@chu-nantes.fr](mailto:benjamin.cogne@chu-nantes.fr). CNVs page: Wallid Deb
(CHU Nantes), [wallid.deb@chu-nantes.fr](mailto:wallid.deb@chu-nantes.fr).

## Licence

[CC BY-NC 4.0](LICENSE) © 2026 Benjamin Cogné, CHU Nantes. Free for non-commercial use with
attribution. Not a medical device: every observation must be checked in the alignments before it
enters a report.
