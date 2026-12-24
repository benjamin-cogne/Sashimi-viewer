<picture>
  <source media="(prefers-color-scheme: dark)" srcset="logo/logo-lockup-dark.svg">
  <img src="logo/logo-lockup.svg" alt="Sashimi viewer" height="64">
</picture>

# User manual · version 1.2

Sashimi plots and read-level evidence from your own BAM/CRAM files, in one HTML file that runs entirely in the
browser: no server, no installation, no upload. The [README](../README.md) is the short introduction.

> [!WARNING]
> A review tool for trained users, not a medical device. Check the HGVS nomenclature, the predicted transcript and
> the NMD verdict before anything from it goes into a clinical report.

This manual says what each feature shows and how to use it. **Every control and mark has a tooltip with the full
detail** (formulas, thresholds, what was counted): hover it when a number needs explaining. The methods, with their
validation and references, are in [Methods and validation](algorithms.md).

[Start](#start) · [The screen](#the-screen) · [RNA-seq](#rna-seq) · [Genomic DNA](#genomic-dna) ·
[Reads and phasing](#reads-haplotypes-and-phasing) · [Methylation](#methylation) ·
[Deep links](#variants-of-interest-and-deep-links) · [Sessions and export](#sessions-and-html-export) ·
[Builds](#reference-builds-and-lift-over) · [Privacy](#privacy) · [Deploying](#deploying-in-a-clinical-laboratory) ·
[Troubleshooting](#troubleshooting) · [Build](#build-from-source)

## Start

1. **Get the viewer**: open **https://benjamin-cogne.github.io/Sashimi-viewer/**, or download
   [`sashimi-viewer.html`](https://github.com/benjamin-cogne/Sashimi-viewer/releases/latest/download/sashimi-viewer.html)
   from the latest release (a versioned file to validate and keep) and double-click it. Edge, Chrome or Firefox.
2. **Add files**: drop BAM (+ `.bai`) or CRAM (+ `.crai`) files or a run folder on the page, or use **+ Add** ›
   *Run folder…* / *Files…*. The first file is the **primary sample** (★), the others comparison samples (controls,
   parents, other patients). Double-click a chip to rename it.
3. **Open a gene**: type a symbol (`NF1`), an ENSG id or coordinates (`chr17:31,229,000-31,231,000`) and press
   **Open**. Names are suggested from the third letter (HGNC symbols, aliases, previous symbols). Coordinates open the
   gene there (coding first, largest overlap); a stretch with no gene opens as the region itself, without a model: its
   gene row then lists the genes of the window as it pans and zooms (*genes · none at chr… · 2 genes in view*, or *no
   gene in view*), drawn as neighbouring genes.

**The home page.** Before a gene is opened, the page shows what it reads (hover a format for its extensions; the same
list shows while files are held over the page) and what is new in the release: one thread per feature, from the release
to its bubble. Click a bubble, or use the ← → keys, to see the feature with a picture of the viewer; *Full view* has all
its points, *Open it* opens the SV browser or the CNVs page. **CNV tables** (`.txt`, `.tsv`, `.csv`, `.cnr`, `.xls`,
`.xlsx`, `.zip`) dropped on the page, at any time, or picked with *Files…* open on the [CNVs page](#genomic-dna).

**Files.** Coordinate-sorted and indexed (the index is matched by name). RNA-seq must come from a spliced aligner
(STAR, HISAT2, `minimap2 -ax splice`, DRAGEN RNA): junctions are CIGAR `N` gaps. **CRAM needs its FASTA** (`.fa` +
`.fai`, or `.fa.gz` + `.gzi`) in the same drop; without one, bases come from the UCSC/Ensembl APIs: the reference of
the whole stretch about to be read is then asked at once (128-kb pieces fetched side by side, six at a time, cached),
rather than slice after slice as each is decoded. The FASTA remains the fastest: nothing waits on the network. Unmapped,
secondary, QC-fail and duplicate reads are left out, as by `samtools`; see [Read filters](#read-filters).

**Reading ahead.** A gene typed in a search box is first placed by UCSC's search (about a second), then its
transcript models arrive (two more rounds). As soon as it is placed, the alignments of the samples its view will show
are read over its default view, while the models are still on their way: the coverage is then drawn as soon as the
gene model is, instead of starting to read only then. The counts are the very ones the view asks for (identical,
checked against reading without it); a view asking for other counts (another option) stops the reading ahead first.

### On a phone

Opened on a phone (a touch screen less than 600 px on its short side), the page is a **phone app** that fits the
screen: no alignment files, one box, as the page's search box, for a **gene**, a **locus** or a **variant**.
- **Type** a gene (names suggested from the third letter, as on the page), coordinates (`chr17:43,057,065`, or a
  stretch), a transcript name (`NM_007294.4:c.5266dupC`), a genomic name (`NC_000017.11:g.43094464T>C`, `chr17:g.…`) or
  a VCF-like line (`17-43045712-T-C`), on GRCh38 or GRCh37 (**hg38 / hg19** beside the box: tap to switch). A variant
  is resolved as the *Known variants* box does. The logo goes back to the examples.
- **A card** over the view names what was asked, once: a variant's c. name, its transcript and genomic name, its gene;
  a gene's transcript, place and strand. The view does not repeat it (no Known variants track, no label over the
  locus: a dashed line marks a variant). **Hide introns** draws the view without its introns (the protein view's *No
  introns*), where it was; **Back to it** returns to the variant, **Whole gene** shows the gene. None of them reads the
  tracks again: what was read stays, as after a pinch or a pan.
- **Within the gene shown**, the box moves the view as the page's *Go to* box does: a c. position or range (`c.522`,
  `c.*30`, `c.234+5`) opens about fifteen codons around it, an exon number (`exon 12`, `12`, `exons 3-5`) the exon with
  its splice sites; **Exon…** on the card lists the gene's exons for a jump in one tap. Both are read on the transcript
  drawn: the gene's MANE Select, or, for a variant named on another transcript (`NM_007300.4:c.5329dupC`), that
  transcript, which the view opens on and the card and the box name (*c. and exons on NM_007300.4*). A transcript the
  gene models do not have is said on the card, and MANE Select is used.
- **The view** opens on the variant (about fifteen codons each side), the gene or the locus, at the screen's width
  (narrow margins, no legend): the gene model, the sequence and its amino acids, **phastCons**, the **Multiz** logo of
  the vertebrates' residues, **CADD** and **ClinVar on the protein** (with its domains).
- **Two fingers** pinch to zoom, **one finger** drawn sideways pans; up or down scrolls the page.
- **Full viewer** (at the bottom) opens the whole page instead (the choice is kept on that phone); `?view=phone` or
  `?view=desktop` after the page's address chooses either on any device. Exported pages and links open as they were
  made, phone or not.

### Files from a URL

**+ Add › From URL…** opens BAM and CRAM files that sit on a web server, without downloading them: one URL
per line, followed on the same line by the URL of its index when it is not beside the file (otherwise `x.bam.bai` or
`x.bai`, `x.cram.crai` or `x.crai` are tried there). Only the header, the index and the regions looked at are fetched,
by HTTP Range requests (128 kB blocks, 32 MB kept per file).
- The server must answer Range requests (`206 Partial Content`; nginx, Apache, IIS and S3 do for static files) and not
  compress the file on the fly.
- A page opened from disk, or from another server, needs CORS from the files' server: `Access-Control-Allow-Origin`, and
  `Range` in `Access-Control-Allow-Headers`. The viewer put on the same server as the data needs none, and that
  server's login keeps working.
- `Content-Range` in `Access-Control-Expose-Headers` is optional: without it the size comes from a `HEAD`, or stays
  unknown, which BAM and CRAM do not need.
- Each URL is checked before it is added, and a failure is said for that line: not found, access denied, Range
  ignored, compressed on the fly, or why the server could not be reached (CORS, mixed http / https, server down).
- Sessions record such samples by their URL and reopen them once asked: a session's servers are named first, *Open the
  files* or *Ignore* (a session file of unknown origin never reaches a server unasked). Deep links open them too: `bam=`, `cram=`,
  `file=` (see [Variants of interest and deep links](#variants-of-interest-and-deep-links)).

**Chips.** The badge says **RNA**, **DNA** or **?** (treated as RNA), read from the aligner in the header (`@PG`,
including DRAGEN and Oxford Nanopore basecalling models), else from the reads of the first multi-exon gene (≥ 2 %
spliced: RNA; < 0.2 %: DNA). RNA chips add the strandedness, **REV** (dUTP), **FWD** (QuantSeq FWD, ONT direct RNA),
**UNS**, or **±?** until a gene with ≥ 50 spliced reads is seen. Click a badge to set it; hover for the evidence.
Files of one name in different folders take the folders that tell them apart (`p1/Aligned.sortedByCoord.out`).

**Moving.** Drag to pan · Ctrl+drag zooms into a region · Ctrl+scroll zooms at the cursor · double-click resets ·
Shift+drag selects a stretch: its length shows as you drag and in the box it leaves, green with its codon count
when it is a multiple of 3, amber with the remainder when not (a loss or gain of it would shift the frame); when it
crosses an intron of the CDS shown, its coding bases (exonic, within the CDS) are counted too, as they decide a
deletion's frame. On a coding transcript the box also translates it: the residues its coding bases encode
(`Val11_Gln12 VQ`, *partial codons* when its ends cut a codon) and the protein change if it were deleted
(`p.(Val11Glufs*11)`, `p.(Ile15del)`; its c. name in the tooltip), computed as for a VCF deletion (HGVS 3′ rule);
the drag's label shows them as it goes. The box also inspects a repeat there · right-click a highlight removes it. The search box **inside the plot** (next to the
gene name) also takes positions on the transcript drawn: `c.234`, `c.-12`, `c.*30`, `c.288+1`, `c.234_267`, whole
descriptions (`c.2033dup`: the change is ignored), `n.412`, `12`, `exon 12`, `exons 3-5`. A position the transcript
does not have is refused with the reason (often a sign it was written against another transcript).

**Creating a variant on the reference.** Zoomed in until the reference row shows its letters (7 px a base), a click
on a base selects it (purple frame; again to unselect), a **drag along the letters selects a stretch** (it does not
pan there), Shift+click extends the selection to another base, and a right click on it opens the **variant editor** (a Shift+drag stretch has a *✎ Variant…* button for the same). It
offers a **substitution** (one base: the three other bases, + strand), a **deletion** or a **duplication** of the
selection, an **insertion after it** (after it on screen, which is 5′→3′ on the transcript, so before it on the genome
for a minus-strand gene drawn flipped) and a **deletion-insertion** (*Replace by*). On a minus-strand gene, typed bases
are read on the transcript's strand unless the box is unticked. The editor builds the VCF allele from the reference
(an indel anchored on the base before it) and names it as the variant panel does, with the same code: the c. and p.
names and consequence on the transcript shown (3′ rule, dup), the g. name on the chromosome's RefSeq accession, and
the VCF line. *+ Add to known variants* adds it to the variants of interest and **opens it in the variant panel** at once, labelled by its gene and c. (p.) name:
drawn in the Known variants track, opened in the variant panel with its CADD score, its **gnomAD frequency** (gnomAD API: v4.1, v2.1.1 on GRCh37) and splicing predictions, saved
with the session.

### Variant files (VCF)

Add a VCF like the other files (*Add › Files…*, or dropped on the page): bgzipped with its tabix (`.tbi`) or CSI
(`.csi`) index, it is read region by region, whatever its size. Without an index it is read whole once, its records
kept as the exported pages keep them (columnar blocks, each deflated, inflated only for the window drawn: some 15 to 20
times smaller than the text): up to 2 GB of text or 400 MB gzipped (gzip or bgzip) for a file of this computer, a note
counting the records read; up to 200 MB / 50 MB for one at a URL (downloaded whole). A larger file without its index
is not added, the message (in red) giving the commands (`bgzip`, then `tabix -p vcf` or `bcftools index -t`); an
index also opens a file at once. Its chip says how it is read, its samples and its annotation.

- **From a web server**: *Add › From URL…* takes a VCF URL as it takes a BAM's, its index found beside it
  (`x.vcf.gz.tbi`, then `.csi`) or given after it on the same line. An indexed file is read by HTTP Range requests,
  region by region; one without its index is downloaded whole, within the same limits (and only if the server gives
  its size). A link takes it too: `?vcf=https://server/run42/family.vcf.gz&locus=chr17:43044295-43125483`.
- **Sessions** keep the VCFs (name, size, path in the run folder, index; their URLs for those read from a server),
  the *Protein* switch and the consequence filters. Reopening a session reads the VCFs at URLs again once asked (as its samples); those
  of this computer are found with the samples in the run folder, else the note asks for them.
- **The HTML export** carries each VCF's records over each view's window and its transcript (at most 20,000 per file
  and view), with the reference bases around the transcript's exons and its protein's domains: the tracks, the protein
  view, the panel and the NMD test work in the exported page offline. The records are stored as the reads are: in
  columns (one per field, per INFO key, per FORMAT key; a VEP / SnpEff annotation nested, a column per sub-field),
  in deflated blocks the page inflates only for the window it draws, records shared by several views written once,
  and given back exactly as written. Over BRCA1, gnomAD's 14,701 exome sites take 9.3 MB in the page instead of 189 MB
  of text, and 1000 Genomes' 2,052 sites × 2,504 samples 0.23 MB instead of 26 MB
  ([embedded format § 7](embedded-format.md#7-variants-stream-vcf-records-variants-of-the-payload)).

- **Its samples are samples like the BAMs'**: the sample picker (*+ Add sample* / *N / M shown*) lists them under
  *Variants (VCF)* (a file without sample columns: one entry, its sites), searchable; a click shows the sample's
  variants as a track, a second click removes it, at any time; *Show all* / *Hide all* take them too. A file added shows
  all its samples up to 16 (a trio, a family), else the first only (a cohort: the others from the picker). The tracks
  stand under the transcript, above the alignments, which they do not depend on (a VCF is shown with or without BAM /
  CRAM), and can be dragged among the panels; sessions keep the samples shown.
- **Lollipops**: a disc per allele the sample carries, half filled when heterozygous, full when homozygous or
  hemizygous, dashed when its FILTER is not PASS; its colour is its consequence on the transcript shown (stop / start
  lost, frameshift, splice, missense, in-frame, synonymous, UTR, intron, other). The *VCF* section of the toolbar
  filters the consequences (with their counts in view; *protein-changing and splice* in one click). On the genome,
  each disc carries its **HGVS c.** name on the transcript shown in a band above the discs, joined to its disc by a
  dotted line: **horizontal**, in rows, when every name fits without touching in no more height than slanted names
  take; else **slanted**, 20 px apart (a closer neighbour left unnamed, the selected allele always named; past 22
  characters shortened: the tooltip and the panel give it whole). Zoomed in to the bases, the discs grow (up to ×1.9 at
  8 px a base); close discs stack, each on the lowest free level (up to twelve), never overlapping; the track grows to
  hold the stack and the names, none cut at its top;
  in the protein view, the p. names of the protein-changing ones. The panel's title gives the c. name first, then the p.
- **CADD** (Kircher 2014; v1.7, Schubach 2024): each allele's PHRED, the file's when it has one (VEP's `CADD_PHRED`,
  an INFO key `CADD`), else CADD 1.7's, read from the UCSC Genome Browser's CADD 1.7 tracks (hg38, hg19): SNVs from its
  four bigWigs (the PHRED of each position for each alternate base), indels from its pre-scored deletions and
  insertions, matched by their exact change at any of their equivalent positions in a repeat; an indel CADD did not
  pre-score, or a symbolic allele, has none. In the alleles' tooltips, the variant panel's *Predictions* (its source
  said) and its **CADD** column of the consequence table (each transcript's score in the file's annotation, else the
  allele's; amber from 20, red from 30) and the known variants' tooltips. CADD's own API cannot serve this page: it sends no CORS header (a browser
  refuses its answers to another site), scores SNVs only and ranges of 100 bases at most, and is not meant for
  thousands of variants; UCSC's tracks hold the same scores (identical on the 300 SNVs checked). Only the coordinates of
  windows of at most 10 kb around the alleles are sent, every track a window needs in one request, three requests at a
  time, the answers kept for the page's life: about 0.3 s for the alleles of an exon or a narrow view, 1 s for 100
  alleles over a gene of 80 kb, 7 s for 200 over 2 Mb (hg38, timed); the scores appear as they come.
  The **CADD ≥** filter (*VCF* section: all, 10, 15, 20, 25, 30) hides the alleles scored below it; those without a
  score are kept. Usual cut-offs: 10 (top 10 % of possible substitutions), 20 (top 1 %), 30 (top 0.1 %).
- **More filters** in the *VCF* section: *min VAF* (sample tracks: the allele's AD count over the sum of AD, else its
  AF / VAF field; a call without them is kept) and the *gnomAD AF* cursor (all, ≤ 5 %, ≤ 1 %, ≤ 0.1 %, ≤ 0.01 %): the
  highest population frequency the file gives the allele (VEP `gnomADe_AF` / `gnomADg_AF` / `MAX_AF`, INFO keys such
  as `gnomAD_AF` or `AF_popmax`; a list with a value per ALT, `Number=A`, read at the allele); an allele without one (absent from gnomAD, or a file not annotated) is kept. Each
  track says how many alleles the filters leave out; sessions keep the settings.
- **gnomAD API** (*VCF › gnomAD API*, on by default, GRCh38 and GRCh37): the alleles in view whose file gives no
  frequency are looked up in gnomAD through its API: v4.1 on GRCh38 (exomes and genomes joint: all samples), v2.1.1 on
  GRCh37 (the last release on that build; exomes and genomes together). The filter, the disc's tooltip and the panel
  (AF, AC / AN, homozygotes, exomes and genomes apart, a link to the variant's gnomAD page; or *Not in gnomAD*) use
  them. The API allows a few requests a minute and about 10,000 variants a region, so the alleles are looked up by
  stretches of at most 15 kb around them (a stretch too rich in variants split in two), the requests spaced to stay
  under the limit, the button counting the stretches read; only the stretches' coordinates are sent, never the alleles
  or the genotypes. What was read is kept for the page's life, and an HTML export carries it (the exported page needs
  no network for it). Alleles are matched as gnomAD names them: in their minimal representation (shared end bases
  trimmed), a deletion or an insertion left-aligned on the reference (as `bcftools norm` writes it), so an indel a VCF
  writes elsewhere in a repeat is still found; an indel the page cannot left-align (no reference read around it) is
  never called *Not in gnomAD*. The panel's gnomAD link names the allele the same way. A symbolic allele (`<DEL>`) is
  not looked up.
- **Many alleles** (more than a disc each can hold, as on a whole gene of gnomAD): the track is a histogram alone, of
  4-px bins stacked by consequence class (log height, so that a dense exon does not flatten the rest): no disc and no
  name. A bin's tooltip counts its alleles by class (and the sample's heterozygous / homozygous ones) and names its
  high-impact ones (stop, frameshift, splice donor / acceptor); a click zooms in to it. Zoomed in far enough, the discs
  come back.
- **Protein view** (*Gene view › Protein*, or *onto the protein* in a variant track's title): the same view on the transcript's own
  axis, not another picture. The axis stays the one chosen: the genome, *Introns: equal* or *none*; nothing is
  compressed unless asked. The **Protein** track, under the DNA
  sequence (right under it by default; its grip opens its menu but does not move it; another track can be dragged
  between the two, the known variants for instance), shows the protein of the transcript,
  each residue at its codon (so it is cut at the introns), its domains (InterPro / Pfam; a domain over several exons in
  pieces; a click zooms in to it) and the first residue of each exon. Every other track (gene model, coverage,
  junctions, reads) is drawn on the same axis: a ClinVar hot spot, a domain, a sample's variant and the reads over
  that exon line up, and zoom, pan and clicks work as on the genome. A variant in an intron or a UTR stays at its own
  place (with *Introns: none*, intronic ones gather at the exon joins).
- **The Protein track moves as any track** (its grip): right under the sequence until moved, then wherever it was
  dropped, with the variant tracks drawn on it or not; any track can stand above or below it.
- **Variants on the protein.** Switching *Protein* on puts every variant track shown on it: **ClinVar**, each **VCF**
  track and the **Known variants** (a track added later joins them). There is **one protein** (its exons' coding parts
  and its domains) and, on each side of it, one lane per track, named in the left margin: ClinVar's against the protein,
  then the VCF tracks', the known variants' the farthest. **Loss of function stands above** (ClinVar's LoF and
  NMD-escape marks; a VCF's stop / start, frameshift and splice alleles), **missense and in-frame hang below** (ClinVar
  counts its in-frame variants among the others), the other variants are on the protein itself (ClinVar's as diamonds, a VCF's
  synonymous, UTR and intronic alleles as small discs). Each allele's line runs from its lane to its residue, so
  the same variant in the patient, in ClinVar and among the variants of interest lines up.
  - **Labels**: on the genome, the three kinds of variant track name a variant by its HGVS **c.** name; on the protein by
    its **p.** name, on the transcript shown, a predicted change in parentheses (`p.(Arg1699Gln)`). A variant whose p. name
    is unknown (a splice or an intronic variant) keeps its c. name.
  - A lane is as tall as its marks and names, and absent when it has none on that side. A VCF's names stand beside their disc, so that a sample takes one thin row a side when its
    alleles leave room, a band of names only when they are crowded; the known variants carry their diamond and name; a dense view becomes the
    same split histogram.
  - Each track keeps its title at the top of the panel, with its counts. *off the protein* in it (or in the Protein
    track's grip menu) gives the track back its own place; *onto the protein*, *Draw on the protein* in its grip menu, or
    **dragging its grip onto the middle of the Protein track** (a dashed frame says *draw … on the protein*) puts it back.
    Dropped on the Protein track's upper or lower edge, a track is placed above or below it instead.
  - Sessions keep which tracks were taken off; switching *Protein* off and on again puts them all back.
- **Consequences**: from the file's own annotation when it has one for the transcript (VEP `CSQ`, SnpEff `ANN`, their
  sub-fields read from the header), else computed in the page on MANE Select and every other transcript of the gene:
  the transcript is built from the reference with the allele and translated (the splicing cartoon's model), HGVS c.
  and p. written from it. A file annotated on the Ensembl transcript that is the MANE match of the RefSeq one shown
  (VEP's `MANE_SELECT`) is read for it.
  - **HGVS**: a deletion or an insertion in a repeat is named at its most 3′ position on the transcript (the 3′ rule:
    a VCF holds it left-aligned on the genome, the 5′ end on a plus-strand gene), an insertion copying the bases before
    it is a `dup`; its consequence is read at that position too, so that the c. name, the p. name and the term agree
    (`c.1del` is a start loss). A stop brought by an in-frame indel is written `p.(Lys2_Cys3insTer)` /
    `p.(Ser4_Gln5delinsTer)`; a deletion across an exon's edge `p.?`. The 3′ rule needs the bases around the allele:
    the whole transcript is read up to 300 kb; beyond, its exons ± 150 bp (a deep intronic indel of a longer gene is
    named where the VCF puts it). Non-coding transcripts read their bases too: their n. names follow the same rule.
  - **Structural alleles** (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<CN0>`, with END, else SVLEN): the bases after POS
    (the padding base) up to END. Drawn on the track as a **bar over their span** (under the floor, two lanes when they
    overlap; on the protein, against its side), their disc at their middle, else at the middle of the part in view, so
    that a deletion stays when zoomed inside it, named by kind and length (`DEL 110 kb`; the tooltip gives the bases).
    Consequence in Ensembl VEP's terms for structural variants: the whole transcript deleted is *transcript ablation*
    (loss of function, the stop / start colour), duplicated *transcript amplification*; over exons *feature truncation*
    (deletion, inversion) or *feature elongation* (duplication, insertion), the exons named (*exons 10–11/23 deleted*,
    *exon 6/23 cut* for a breakpoint inside it). A deletion is also read for the protein: its start or stop codon
    deleted (*start lost*, *stop lost*), else whole coding exons removed between two introns, in frame or not by their
    lengths; a breakpoint inside a coding exon leaves the protein unpredicted, one that deletes only UTR bases of an
    exon is a *5′* or *3′ UTR variant*. The variant panel names it by the same bases
    (`chr17:43,030,001-43,140,000 <DEL>, 110 kb`); its **NMD test** is not computed (no sequence change to build the
    transcript from): the consequence says what it does.
    Variants are drawn left-aligned, as the VCF, ClinVar and known variants all put them (see Known variants).
  - **Splice terms** (Ensembl's): donor / acceptor, the two intronic bases; donor region +3 to +6, its 5th base apart;
    polypyrimidine tract −3 to −17; splice region, the exon's 3 bases and the intron's 3 to 8.
  - **Checked** against VEP's own HGVS on every gnomAD v4.1 exome allele of BRCA1 (minus strand, 14,701) and BRCA2
    (plus strand, 18,175) on their MANE transcripts: c. identical for all, p. for all but one (an insertion at an
    exon's first base); the terms differ only for indels in a repeat at an exon's edge, which VEP reads where the VCF
    puts them. `scripts/vcf-hgvs-check.ts` checks that an allele and its mirror image on the other strand get the same
    names and terms.
- **The panel** (a click on a disc), docked on the right of the viewer (the plot narrows beside it, and it stays in
  view while the page scrolls), closed by × or Esc: the call (QUAL, FILTER, GT, DP,
  GQ, VAF, AD as a bar, PS; the VAF is the *min VAF* filter's: the allele's AD over the sum of AD, so the alleles of a
  1/2 call add up to at most 100 %), the consequence on each transcript (the shown one, MANE Select and those the file
  annotates first, the others on demand; *VCF* or *calc.* says where each comes from), the scores and frequency the
  file carries (REVEL, AlphaMissense, CADD, SpliceAI's largest delta and where, PrimateAI, BayesDel, SIFT, PolyPhen;
  the population frequency the *gnomAD AF* filter reads, with its key; ClinVar's significance; each read at the allele
  when the INFO lists one value per ALT, `Number=A`, or per allele, `Number=R`; in a record of several ALTs, an
  undeclared list of another length is shown for no allele), every INFO and FORMAT field with the header's description, and links (gnomAD,
  ClinVar for an rs id).
- **Splicing predictions** (the panel's *Predict splicing*, GRCh38 / GRCh37): the variant's SpliceAI (Jaganathan
  K et al., Cell 2019) and Pangolin (Zeng T & Li YI, Genome Biol 2022) scores from SpliceAI-lookup (Broad Institute,
  github.com/broadinstitute/SpliceAI-lookup), for each GENCODE transcript it overlaps: SpliceAI's acceptor gain /
  loss and donor gain / loss, Pangolin's splice gain / loss, each with its Δ score (coloured from 0.2, 0.5 and 0.8,
  the usual cut-offs), its position from the variant and the site's probability with REF → ALT; the transcript shown
  first (by its RefSeq id), then MANE Select, MANE Plus Clinical, canonical. *masked* (default, for interpretation as
  the SpliceAI authors advise: a gain of an annotated site or a loss of an unannotated one counts 0) or *raw*;
  ±50 to 10,000 bp (default 500). Each variant studied gets a row in the **Splicing predictions** track: a title
  line (the variant, each model's largest Δ, the transcript), then one lane per model, each on the
  splice-site **probability** (0 to 1, upward, dashed at the cut-offs 0.2, 0.5, 0.8) with its name plate listing its Δ
  scores coloured by them: **SpliceAI** (AG acceptor gain, AL acceptor loss, DG donor gain, DL donor loss; acceptor
  teal, donor blue) and **Pangolin** (one splice-site probability, orange, in the tissue where it changes most). Each
  site is drawn with **both raw scores**: its probability with the **REF** allele as a grey bar behind, with the **ALT**
  allele as a narrower bar in its colour in front. A lost site is a tall grey bar with a short one inside and a **red
  arrowhead down**; a new (cryptic) site a bar rising out of a small grey one with a **green arrowhead up**; an
  intact site a bar as tall as its grey one. Every change of 0.05 or more is **named** with its kind and Δ (SpliceAI
  *DL −0.89*, Pangolin *gain +0.48*) in a green or red pill above the bars, laid out as the VCF tracks' names
  (horizontal when they fit, else slanted; the largest Δ first); its tooltip gives REF, ALT and Δ. Sites under 0.05 with
  both alleles are left out; the variant as a
  dashed violet line through both lanes; on the view's axis, so they line up with the sequence, the exons and an RNA-seq
  sample's junctions; *zoom* frames the variant and its sites, *remove* / *clear* drop rows. The answers are kept:
  a variant is never asked twice while the tab is open (the last 200 answers, in this tab only: not left in the browser
  for another page to read), sessions and HTML exports carry them (an exported page shows them offline). The
  servers are for interactive use only (blocked past about 150 variants in 7 minutes from an address): nothing is
  asked but what is clicked, one variant at a time, and their refusal is shown as it comes.
- **NMD test** on the transcript chosen (the one shown, or any row clicked): the transcript built with the allele and
  translated, its premature stop judged by the 50-nt rule of PVS1 (Abou Tayoun AN et al., Hum Mutat 2018: in the last
  exon, within 50 nt of the last junction, or within 150 nt of the start: escapes; else degraded; a stop 51–55 nt before
  the last junction is called NMD but marked *borderline*, as the ClinVar track's tooltip marks it), the protein change and the domains kept, lost or cut. A splice
  donor or acceptor allele is tested as the skipping of its exon (assumed, and said so: in frame or not, the stop it
  makes). *Play it in the splicing cartoon* shows it: splicing, the mRNA, translation, the verdict.
- Checked on BRCA1 (NM_007294.4, minus strand, GRCh38) with the reference from the UCSC API: c.2101A>T p.(Lys701\*) and
  c.3001del p.(Glu1001Lysfs\*23) degraded by NMD (13 junctions downstream), c.5533del p.(Tyr1845Thrfs\*10) in the last
  exon escaping it, c.301+1G>T read as the skipping of exon 5 (out of frame, NMD), c.5098_5100del p.(Thr1700del), and
  a VEP-annotated missense kept as the file writes it.

### Signal tracks (bedGraph, bigWig)

Add a **bedGraph** (`.bedGraph`, `.bedgraph`, `.bdg`, `.bg`, plain or gzipped; a `.bed` whose first rows are four
columns with a number in the fourth, or with a `track type=bedGraph` line, is one too) or a **bigWig** (`.bw`,
`.bigWig`) like the other files. Each is listed in the header, one pill a format (**BEDGRAPH**, **BIGWIG**, like
**BAM** and **VCF**: the file, its kind of data, its scale and how it is read).

- **A bedGraph is a sample.** It holds a patient's own data: depth, log2 ratios, methylation. Its pill counts samples
  (*BEDGRAPH 2 samples*).
  - Its track is drawn with the samples, after the alignments by default.
  - It takes the next sample colour (a coloured square before its name), except for log2 ratios and signed scores,
    which keep their two colours.
  - Its axis is in the margin, like the depth axis, with the kind written along it.
  - *Gene view* switches each bedGraph sample on and off.
- **A bigWig is a track** under the gene model, as a reference signal (ENCODE, a consortium's fold enrichment).
  *Annotations* switches each on and off.
- Either can be moved anywhere with its grip.

- **Reading.** A bedGraph is read whole up to 5,000,000 intervals (about 60 MB held: its intervals sorted by contig);
  past that, sort, bgzip and index it (`sort -k1,1 -k2,2n x.bedGraph | bgzip > x.bedGraph.gz && tabix -p bed
  x.bedGraph.gz`) and add it with its `.tbi`: it is then read by region in 1-Mb tiles, never held whole. A bigWig is read
  through its own index, and its zoom levels (each span's min, max and mean) for wide views: whole-chromosome views
  stay instant. Coordinates are 0-based, end excluded, as bedGraph defines them; a stretch no row covers is **no data**
  (a gap in the track), not 0. A `track` line's `name`, `color`, `altColor`, `viewLimits`, `autoScale` and `db` are read.
- **The genome build.** A bigWig's build is told from its chromosomes' lengths (as an alignment's header), a
  bedGraph's from its `track` line's `db=` (hg19, hg38) when it has one. A file on another build than the page's is
  named in an amber note under the header and marked **⚠** in its track's title: its values are not at their places
  (an hg19 bigWig on GRCh38 lies about 1.8 Mb off over BRCA1). Lift it over, or switch the page's build.
- **The kind of data, told from the values.** A sample of the values (200,000 spread over the file; a bigWig's raw
  values from a few stretches, as its zoom levels average them) says which kind it holds, and so its scale:

  | Kind | Told by | Scale |
  |---|---|---|
  | fraction (methylation β, allele fraction) | every value between 0 and 1 | fixed 0–1 |
  | percentage (Bismark methylation) | between 0 and 100, with both 0 and 100 piling up (each 5 % at least, 30 % together) or a name saying methylation; whole numbers that never reach 100 are counts | fixed 0–100 |
  | log2 ratio (CNV, fold change) | both signs, centred on 0, 99 % within ±8, a tight bulk (robust SD < 0.6) | fixed ± a round bound (±1, ±2, ±2.5, ±5) |
  | signed score (z-score, conservation) | both signs, wider than a log2 ratio | ± the view's largest |
  | −log10 p / q-value | positive, a name saying p- or q-value | 0 to the view's highest |
  | counts (depth) | positive whole numbers | 0 to the view's highest |
  | positive signal (CPM, fold enrichment) | positive values | 0 to the view's highest |

  A `track` line's `viewLimits` wins. Log2 ratios draw gains blue and losses red, as the CNV tracks of the page.
- **Drawing.** Each pixel column shows the mean of the values under it from the zero line, and their range (min to max)
  lighter behind it, so a peak or a dip narrower than a pixel stays seen (as the coverage draws its extremes); a value
  past a fixed scale is cut with a dark tick. Hover a column for its position and values. The track's grip menu sets
  its **scale** (*view*; the kind's *fixed* range; *shared* with the shown tracks of the same kind, for comparable
  heights), its **graph** (*bars*, *line*, *heatmap* strip) and its **height**; sessions keep them, and list the
  files (a session loaded without one says so). An exported page carries each file's values over its views' windows.

## The screen

**App bar**: logo · **Apps** (the 9-dot button) · the **files**, one pill per kind · **+ Add** · search box with the *GRCh 38 | 37* build
switch · **Save session** / **Load session** · **Export** (*Export HTML*, *SVG · N views*) · ⌃ folds it to one line.
Second line: the **Views** tabs, the **Known variants** button (their count; a click lists them), the reporting reminder.

**Apps** opens the page's applications in two sections, **DNA** (structural variants, copy number) and **RNA**
(splicing, expression), each a tile with what it does, a badge when it needs something first
(*needs BAM*, *human only*) and actions on what is open; a click on the tile runs its first action, and the footer
names the app opened last. An app holding data has an orange dot on its tile, and the Apps button one too; their
tooltips say what (the SV browser's last search, the patients loaded, the scans done):
- **SV browser**: *Open* (*Reopen* on its last search); *View as deletion* / *as duplication*: the SV browser on the view's span
  (`chrX:g.147907998_147955046del`), its genes lost or gained, the CNV's nomenclature and tracks.
- **CNVs** (array-CGH, shallow WGS, sequencing log ratios, read-depth scans): *Open* (its back control returns to the viewer); *Last scan* (the patient of the last CNV screen); the
  patients loaded.
- The **CNV screen** has no tile: it is launched from the CNVs page's bar (*CNV screen*, greyed out with *needs BAM*
  until a BAM or CRAM is loaded), which opens its panel, where the sample (one, or *All DNA samples*), the
  region and the depth's source are chosen.
- **The viewer's files in the CNVs page's bar.** The page lists, next to its own pills, what is loaded in the viewer
  that it can use, in the viewer's pill style:
  - **BAM / CRAM**: the DNA alignments. Each has **CNV screen**, which opens the scan panel on that sample.
  - **BEDGRAPH**: the bedGraphs whose values are log2 ratios. Each is added as a patient when the page opens (the usual
    import question asks its build and sex). A patient removed from the page is not added again, and its **Add**
    button adds it back. Once added, **Show** opens it.
  - The viewer's own bar and the *Apps* menu do not change.
- **Splicing signature** (RNA, *beta*, listed only where scorings are already held): *Open* (*Reopen* once scored) opens its page, full frame as the CNVs page;
  its last scores in its tooltip; once something is scored, a **Signature** tab after the views reopens it (*case-like*
  when a tested sample scores P(case) ≥ 0.5). See [Splicing signature](#splicing-signature).

**The files** are summed up in one pill per kind, however many are loaded: each alignment format (*BAM · 6 samples ·
4 DNA · 2 RNA*), *VCF · 2 files · 5 samples*, *GENES · 1 file · 3 genes*, *REF* (a FASTA): counts, the names in its list; a spinner while
files open, amber when one has a warning (another build, sequence names not in the reference). A click opens the list
of its files: for a sample, ★ makes it primary (drawn first), a click on its name renames it, *DNA / RNA* and the
strand switch with a click, ⓘ opens its details, × removes it; for a VCF, its samples, index and annotation, ⓘ, ×;
for gene models, their counts and warnings, ×. A list of more than eight has a filter.
**A file's details**: a click on its chip opens what its header says (a double-click still renames a sample).
- *BAM / CRAM*: the file and its index, the library type; the reference it was aligned on (the build from the
  chromosome lengths, the names' spelling: UCSC `chr1`, Ensembl `1`, RefSeq `NC_000001.11`; alternate, unplaced, decoy,
  HLA sequences; a CRAM's reference MD5s); the sort order; every program of the header (@PG) with its version, role
  (basecalling, alignment, duplicate marking, recalibration…) and command line, with the options worth saying in words
  (minimap2's preset, BWA -M / -Y, STAR two-pass, Dorado's model and modified bases); the read groups (@RG, Dorado's
  basecall model); the header as written. *Make primary*, *Rename*, *Remove*.
- *VCF*: how it is read, its samples, its reference (build from the ##contig lengths, names, ##reference); the tools
  that made and annotated it (##source, the command and version lines: GATK, DeepVariant, DRAGEN, Clair3, VEP,
  SnpEff, bcftools…, all lines readable as written) and VEP's resources with their versions; the consequence annotation
  (CSQ / ANN and its sub-fields); the **population frequencies** it carries (gnomAD ones marked; none: the *gnomAD API*
  switch fills them in; a file of gnomAD itself recognised); the predictors (REVEL, CADD, SpliceAI, AlphaMissense…)
  and ClinVar; the FORMAT fields (where the allele fraction comes from, phasing); the FILTER values.

**Views.** Each gene or locus opened is a tab with its own window, tracks and options. Searching one that has a view
switches to it; **Shift+Enter** (or Shift+click on *Open*) opens a second view on purpose. A tab is named by its gene,
with the locus searched (`BRCA1 · chr17:43,057,000`); a view opened from the **Known variants** list by its gene and
the variant's c. name (`BRCA1 · c.5266dup`), never by coordinates. A new view takes the options of the view shown, but
not its splicing predictions: only those of variants inside the new view's gene come along. × forgets a view; a lone view (no tabs shown) has a red × at the top right of its toolbar instead, which closes it (the files stay loaded).

**Samples and groups.** **n / N shown** shows or hides each loaded sample (*Show all*, *Hide all*, *Primary only*).
A track's *reads* chip shows its reads; *★ make primary* promotes it. **⋯** › *Sample groups…* defines groups; the
*⋯ › Draw › Groups* (RNA) draws one pooled track per group. RNA and DNA can share a view, not a group.

**Linked conditions (RNA-seq).** Several RNA-seq samples of one patient (untreated and cycloheximide, fibroblasts and
blood…) can be linked as the conditions of one analysis, in the header, with or without a view open.
- **Link:** open the alignments' pill (*BAM*, *CRAM*), drag a sample's row and drop it on another's ("⛓ link as a
  condition of …"). The sample dropped on is the **reference condition**; a sample dropped on any condition joins that
  analysis after the others. The conditions are listed under their reference, indented.
- **Rename or unlink:** each linked row says *⛓ reference · n conditions* or *⛓ condition of …* with the condition's
  label: a click on it renames the condition (by default, the sample's name; empty gives it back). **⛓̸** unlinks the
  sample (unlinking the reference: the next condition leads).
- **Display:** in the viewer, the conditions are drawn together, the reference first, joined by a bracket in the margin
  and sharing the analysis's colour. Showing one condition, or making it primary, shows the others with it.
- **Unique junctions:** when the primary sample is linked, its whole analysis is judged against the samples *outside*
  it: a junction is red in each of its conditions that has it, when no other sample has it. Its own conditions never
  count against it (a junction found in both untreated and CHX stays red). Junctions found in one condition and not in
  another of the same patient are not marked.
- **Splicing signature:** a condition of a tested sample is tested with it, never a control (see
  [Splicing signature](#splicing-signature)).
- Sessions and exported pages keep the links and the condition names.

The toolbar shows **one chip per category**, each naming what it has on (*Gene view · equal introns*,
*Annotations · ClinVar LP/P, dbSNP*, *Read filters · MAPQ ≥ 10*). A click on a chip opens its **card** under it: switches with a
one-line hint, its numbers and choices; a click outside or *Esc* closes it. The **pin** keeps a category open under
the chips as **one compact line**: its name, its controls side by side as small pills (the hints of the card put away;
their tooltips keep them), then a fold arrow (the line shrinks to its name and summary) and the pin to unpin it. Pinned
lines sit side by side when they fit, in the bar's order; a click on a pinned chip folds its line. The pinned categories are remembered by the browser.

| Category | Controls |
|---|---|
| **Gene view** | *All transcripts* · *Protein* · *Introns*: *real* (genomic scale) · *equal* · *none*, and each bedGraph sample |
| **Annotations** | *ClinVar*: *none* · *LP/P* · *all* (VUS too) · *phyloP 100 vert.* · *Multiz 20 vert.* · *CADD* · *Regulatory* (ENCODE cCREs, GRCh38) · one switch a signal file (bedGraph, bigWig) · *GTEx tissues* (the tissues added named under it) · *Known variants* + *go to…* · *dbSNP* + *AF ≥* |
| **VCF** (a VCF is loaded) | *Consequences* · *min VAF* · *gnomAD AF* · *CADD ≥* · *gnomAD API* |
| **RNA** (an RNA track is shown) | *Reads* · *Strands* · *Variants in reads* + *min VAF* · **Splice junctions**: *arc label* (*reads \| % usage*), *hide below* 3 reads or 1 %, *Intron retention (IR)* (with *% usage*) |
| **DNA** (a DNA track is shown) | The layers **C** Coverage · **V** Variants in reads · **M** Methylation · **R** Reads, for all DNA samples; *CpG islands only*; *min VAF* · **Structural variants**: *hide below* n reads for a structural hint: 3, or 20 on tracks deeper than 200× (*auto*) · *Breakpoint marks* |
| **Coverage scale** | *% of maximum* (default: shapes comparable, not depths) · *own scale* · *same scale* (heights comparable) · *height* · *Autoscale* |
| **Read filters** | *Minimum MAPQ*, *Secondary alignments*, *Minimum read length* |

The chips are always in this order: *Gene view* first, *Annotations* second, *Read filters* last. A view without an alignment has *Gene view* and
*Annotations* only (and *VCF* with a VCF); an RNA alignment adds *RNA*, *Coverage scale* and *Read filters*, a DNA one *DNA* and the same two, each in its
place. *Reads*, *min VAF* and the least number of reads are set **for each kind apart**: *Reads* of the RNA card shows an RNA
sample's reads, that of the DNA card a DNA sample's, each under its own coverage. (A session saved when they were one
setting opens with its values in both.) Each category has its colour
(Gene view blue, Annotations green, VCF violet, RNA indigo, DNA amber, Coverage scale grey, Read filters orange). Arcs hidden by their ×
(*n hidden · show*) and a picked structural event stay at the end of the bar, outside the cards. **Samples | Groups**
(one track per sample, or one pooled track per group) is in **⋯ › Draw**, with RNA samples only; while the groups are
drawn, a *Groups · n ×* chip in the header says so and goes back to the samples.

Layers are drawn in the order C, V, M, R under each DNA track; a layer switched off is no longer read.

### Read filters

- **Minimum MAPQ** (*all*, 1, 10, 20, 30; `samtools view -q`) applies to coverage, arcs, variant sites and scans,
  and reads. STAR scores 255 unique and 3/1/0 for 2, 3–4, ≥ 5 loci; HISAT2 60/1/0; bwa and minimap2 0–60. So **≥ 10
  keeps STAR's and HISAT2's unique reads**, ≥ 20–30 bwa's and minimap2's confident placements. Sessions saved with
  the former *Unique reads* switch open at ≥ 30.
- **Secondary alignments** also counts the other placements of multi-mapped reads (flag `0x100`), as IGV does, e.g.
  a variant of a paralogue then shows at both copies. Methylation stays on primary alignments. Aligners give
  secondaries MAPQ 0–3, so a threshold ≥ 1 removes most of them again.
- In the reads track, alignments with **MAPQ < 10 are drawn hollow**.

**Reads strip** (with the reads track): *RNA reads of*, *DNA reads of* (a sample or *all* of that
kind) · *window ≤* 100 kb (default) to 2 Mb ·
*Raw | Collapsed* · *group*, or *haplotypes* and *phase* · *colour* (*strand*, *1st-of-pair*: IGV's pink and
lavender) · *Pairs* · *Clipped* · *Inserted* · *Consensus* · *min VAF* (10 %, RNA and DNA each with its own) · *long reads* (20 %, tracks whose
median aligned length exceeds 1 kb).

**Panels** under the ruler (gene model, sequence strip, known variants, SNPs, transcripts, tracks) each have a
grip ⋮⋮ at their left: hovering it outlines the panel, **a click opens the panel's menu** (*Settings*: the toolbar card
that holds its options; *Show its reads* on an RNA sample; *Move up*, *Move down*, *Move to the top*, *Default order*;
*Hide the track*, or *Remove the track* for a sample; the gene model and the sequence strip stay), and a **drag moves
it**; double-click a grip to restore the order. Under the tracks, **Add a track** opens the Annotations card, and *All mouse
gestures* unfolds the list of what the mouse does where. The **sequence strip** under the gene model shows the bases and,
for every coding gene in view (the gene and its neighbours, one row each, named in the margin), its amino acids in
its own frame (start green, stop red), once for all tracks. The bases show from 1 pixel a base (about 1.4 kb on a wide window), the
amino acids from 2. With *Introns: equal* or *none*, only the width drawn counts: with no introns, several exons
show their bases and amino acids side by side, however long the introns between them.

## RNA-seq

The model is **MANE Select** (else RefSeq Select or the longest CDS). When the UCSC API cannot be reached (or does
not answer within 30 s), the lookup is tried again a second later, then taken from Ensembl (ENST identifiers, MANE
Select read from Ensembl's own flags); UCSC is asked again after 20 s (longer after each failure in a row, up to 5
min). A source that does not say which model is MANE Select is labelled *MANE status not given*, never *no MANE
Select*; so is every model on GRCh37, where MANE is not defined. With *All transcripts* on (its track always right
under the gene model; its grip opens its menu but does not move it), click a model to
make it the reference for exon numbers, HGVS and usage. **A minus-strand gene is drawn 5′→3′**: positions decrease
to the right (unlike IGV), with a red *antisense gene* warning. A page of DNA samples keeps genomic orientation.

| Mark | Meaning |
|---|---|
| Arc with a count | Spliced reads of a junction |
| **Red dashed arc** | Junction of the primary sample absent from all comparison samples |
| Purple arcs | Pseudo-exon (cryptic exon ≤ 500 bp) |
| Teal **IR** pill | Intron retention (*% usage*) |
| Dashed fuchsia arc | Long-range junction, one end outside the gene (read-through, fusion after a deletion); shown from its reads whatever *min* % |
| Solid fuchsia arc | Fusion junction from split and clipped reads (inversion, duplication-type, deletion-type between genes), with its reading frame |
| Fuchsia stem leaving by the top · `chr12 · ETV6 · 17` | Fusion junction with another chromosome (translocation): split reads leaving here, the partner gene and the reads at its tip; click for the frame and the cartoon |
| Violet, under the baseline | Opposite strand (*Strands*) |
| Red frameshift sign on an exon | Coding length not a multiple of 3: skipping it alone shifts the frame |

**Click an arc**: donor and acceptor in **c.** notation, the transcript in **r.** notation (`r.X_Ydel` for a skip,
`r.X_X+1ins…` for a pseudo-exon), the reading frame, and each sample's share against the canonical alternative.
Buttons: **Supporting reads** (the reads track on that arc's reads and mates, up to 300), **Hide arc** (still counted
in percentages), **A− / A+** (label size) and **🎬 Cartoon** (experimental): pre-mRNA, mRNA and protein with
UniProt/Pfam domains and the **NMD verdict** (a stop > 50 nt before the last exon junction is degraded, *borderline*
at 51–55 nt; in the last exon, within 50 nt of the last junction, or within 150 nt of the start codon it escapes), as
SVG/PNG.

**Click a fusion arc** (*GENEA exon 2 → GENEB exon 2*), a stem to another chromosome, or a dashed long-range arc whose two ends lie on exons of two
genes on one strand (a read-through such as *GLE1 exon 12 → SPTAN1 exon 2*): the supporting reads per sample, the fusion
transcript in HGVS notation (`NM_…:r.-87_1776::NM_…:r.-3_*328`) and the **reading frame**. From the two partners' coding
sequences it reads **in frame** (the 3′ partner's protein follows) or **frameshift**, or says the junction lies in a
UTR. The fused sequence is then translated across the junction from the reference: the peptide on each side
(`…QKLR[G]|VSCQ…`, the codon across the junction in brackets) and where the protein ends. That shows whether an
in-frame fusion carries the 3′ partner's protein to its own stop, or stops early (in its 5′ UTR, at the junction
codon). Both partners' models must be loaded: pan over the partner gene if the popover asks.

**🎬 Cartoon** on a fusion (experimental): the 5′ partner's transcript on top, the fused one below (its exons, then the
3′ partner's in teal), spliced, translated across the junction and judged like any transcript. The verdict is **in-frame
fusion protein** when translation reaches the 3′ partner's own stop codon; otherwise the stop is premature and the NMD
rules apply to the fused transcript. Both partners' UniProt/Pfam domains are drawn on the fusion protein: the 5′ one's
kept up to the junction, the 3′ one's carried when read in their frame. A junction in the 5′ partner's 5′ UTR uses the
3′ partner's start codon (promoter swap). The fusion protein's own stability is not predicted.

**% usage.** In *% usage*, an arc's label is its share of the reads competing at its intron, so one intron's labels sum
to 100 %: canonical, alternative 5′/3′ site, pseudo-exon (A + B)/2, skipping (2·S over the two introns), retention
(R5 + R3)/2 with *Intron retention* on. Hidden and off-screen arcs still count; junctions touching no annotated site show
`n=…`. The Groups view always uses percentages, and with ≥ 2 groups adds each difference in points.

**Click an IR pill**: the retained intron's HGVS (`NM_…:r.290_291ins290+1_291-1`), its effect on the protein (frame,
first stop, NMD likely unless last intron), and per sample the reads unspliced through each boundary, the canonical
junction, the rMATS-style ratio and an IRFinder-style IR ratio. Retention and cryptic exons are easiest to see at
genomic scale; *Introns: equal* (*Gene view*; *real* by default) compresses introns so exons and junctions dominate. *Introns: none*, with the protein view or not and for non-coding transcripts too, removes them: the exons touch, and
a pointer on the ruler marks each exon junction (its tooltip: the two exons, the intron removed). What lies in an intron
(a splice-site variant) stands at its junction; the arcs between neighbouring exons, without width, are not drawn, those
skipping an exon are. A view inside an intron opens on the bases around its junction. The flanks are compressed as
*equal* compresses them.

**Click an exon**: **ψ** (inclusion / (inclusion + skipping) junction reads) per sample, and the **depth-based
usage** (median exon depth over the gene's other coding exons) against the other samples, with a robust z-score from
5 controls. It points to exon-level deletions or duplications. It needs comparison samples.

**Strands** splits each stranded sample: the gene's strand above the baseline (arcs, usage, sites are its own), the
opposite strand in violet below. An opposite-strand arc's panel names the gene it joins, or says *likely the gene's
reads on the wrong strand* under 5 % of an intron with ≥ 20 reads (stranded kits leave about 0.5–3 % there).

**Conservation** (*Annotations › phyloP 100 vert.*, off by default, human builds; views up to 50 kb of displayed bases, as CADD and Multiz, see below): **phyloP across 100
vertebrates** (Pollard et al. 2010; UCSC's `phyloP100way` on hg38, `phyloP100wayAll` on hg19, through its API), each
base's own score: positive where it changed less than neutral evolution would (conserved), negative where it changed
more (accelerated). Zoomed in to the bases (7 px a base), each base is drawn as its **letter, as tall as its
conservation** (the transcript's strand, in the bases' colours): conserved above the line, up to +7.5; accelerated
below it, faded, down to −4; a splice site's GT…AG or a codon's 1st and 2nd bases stand out over its 3rd. Wider views
draw a bar a base, or a pixel's highest above and lowest below. phyloP rather than phastCons, which gives the
probability of lying in a conserved element smoothed over neighbouring bases (they would come out at much the same
height). Read in 10-kb tiles (the API answers a value a base: about 1 s for 100 kb), three at a time, the centre of the view first, each drawn as it arrives (a light band where one is still on its way); half a
view more around it (see *Loading the tracks*); the tiles kept follow the view.
The score is chosen beside the switch: **phyloP** (above) or **phastCons** (Siepel et al. 2005; `phastCons100way`), the
probability (0 to 1) that a base lies in a conserved element, smoothed over its neighbours: drawn above the line only,
from 0 to 1.

*Displayed bases.* The 50-kb limit of the base-wise tracks (phyloP / phastCons, CADD, Multiz) counts the bases the axis
draws at full scale, not the view's genomic span: on the genome they are the same; with *Introns: equal* or
*none*, the exons (and any intron or flank left uncompressed) only, so the coding exons of a large gene fit
though its introns do not. A compressed intron or flank is neither read nor drawn in these tracks (phyloP and CADD
read a 10-kb tile over its exons only; Multiz reads only its 1-kb tiles holding some), and their *reading…* bands cover
the exons still to come. Too wide, the status says *zoom in below 50 kb of displayed bases*; a view wholly inside a compressed intron
or flank says that nothing is read or drawn there (zoom onto an exon, or turn the compression off).

Zooming out, the base-wise tracks (phyloP / phastCons, CADD) follow the zoom without per-base marks (letters and
tooltips come back when it rests), and are rebuilt a few pieces a frame, so a fast zoom-out from the bases stays fluid.

**Multiz alignment** (*Annotations › Multiz 20 vert.*, off by default, human builds; views up to 50 kb of displayed bases, as phyloP and CADD): the **UCSC multiz
100-way vertebrate alignment** (Blanchette et al. 2004; `multiz100way` on hg38 and hg19) drawn as a **sequence logo**,
over **20 of its species**: the best characterised genomes, from the closest to human to the most distant (chimp,
gorilla, orangutan, rhesus, marmoset; mouse, rat, rabbit; pig, cow, dog, cat, horse; elephant; opossum, platypus;
chicken, anole lizard, *Xenopus tropicalis*, zebrafish). The alignment's blocks are read whole (their species come
together), the 20 kept from them: the logo, the counts and the rows are theirs.
- **Columns.** In the coding sequence of the transcript shown, a column is a **codon**: the residues the vertebrates
  have there, translated on the transcript's strand. A codon split by an intron at an exon's end is read whole: its
  other bases are read across the intron, in the next exon, and it is drawn over its longer piece. Outside the coding
  sequence (UTRs, introns, intergenic) the track draws **nothing** and reads nothing (a tile touching no coding exon of
  the transcript asks the network for nothing): a base's conservation is the conservation track's
  (phyloP or phastCons, computed from the same alignment with its tree), and its CADD score the CADD track's. The
  region score and the depth line take codons only (the region's neighbours are codons, found by their number in the
  protein, across the introns; the depth line joins each codon to the one before it).
- **Letters.** Stacked with the commonest on top, each as tall as its share; the stack as tall as the column's
  **information** (up to log2 20 = 4.3 bits for a codon, 2 bits for a base; Schneider's small-sample correction) times
  the share of vertebrates aligned there, so that a stretch only the mammals align (most introns) is not drawn as
  conserved as one aligned down to fish. Residues coloured by **physicochemical class**, WebLogo 3's "chemistry"
  scheme (Crooks et al. 2004): **hydrophobic** A V L I P W F M black, **polar** G S T Y C green, **amide** Q N purple,
  **basic** K R H blue, **acidic** D E red (the key is in the track's title line); bases in the bases' colours.
- **Human row** under the logo, its residues numbered every 10 codons.
- **Zoomed out** the logo stays a logo: its letters are squeezed to the codon's width down to 3 pixels a codon
  (letters under 2.5 px high left out); narrower, a codon is a bar half as tall as its information (an overview, lighter
  than the rows under it) in its commonest residue's colour; under a pixel a codon, one codon a pixel is drawn, the least conserved there (as CADD and phyloP keep
  a pixel's highest). The species' rows write their residues from 7 px a codon, a coloured cell under that; the depth line
  is left out under 2 px a codon (unreadable there). The alignment is read in 1-kb tiles, the view's from its centre out,
  then 5 kb (or half a view, if more) around it, the way the view moves first (see *Loading the tracks*); each tile's
  codons are computed once and kept while the tile is; zoomed out past 50 kb of displayed bases, the stretch
  read **stays drawn** (nothing more is read until the view is under 50 kb again).
- **Region and clades** (the **▸ depth and clades** button at the right of the track's title line, or its grip menu; off
  by default). Two readings, kept apart. **Region** (± 3 codons), a row of bars: each codon's conservation mixed with
  its neighbours', after Capra & Singh (Bioinformatics 2007;23:1875-82): half its own share of vertebrates keeping the
  human residue (times the share of the species read there that carry no deletion, their gap penalty: a codon deleted in
  7 of 18 vertebrates scores about 0.6 at most, not 1), half the mean of the codons within 3 on each side (read and aligned, found by their number across
  introns); the bar rises and darkens with it (the dashed line is half; its colour follows the cube of the score, most
  scores lying above 0.6). Tall and dark: a residue inside a stretch
  conserved all along; short and pale: conserved alone, or in a variable stretch. Then the conservation **between
  species**, a row per **clade** (Primates, Rodents & rabbit, Laurasiatherians, other mammals: elephant, opossum,
  platypus, Birds & reptiles, Amphibians, Fish), one cell a codon: **teal** where most of its species keep the human
  residue (darker, more of them), else its commonest residue written on **amber** (a conservative substitution,
  BLOSUM62 above 0, Henikoff & Henikoff 1992) or **red** (a radical one), **grey** for deletions. The **depth** is drawn on
  these rows: a **dark line** under the deepest clade keeping the human residue, from the primates down (a clade with
  nothing aligned there is passed over; over the primates when not even they keep it), each codon's step joined to its
  neighbour's: a pseudo-histogram, **the lower the line, the deeper the residue is kept**. The column's tooltip gives
  the region score, the codon's own, the depth and each clade's count. A click on a clade's name **unfolds it to its
  species** (folded by default; **▸ all species**, under the region, unfolds or folds them all at once), in the same code: a row each (nearest first), pale teal where it keeps the human residue
  (a dot for a synonymous codon), its own residue on amber or red, grey for a deletion, empty where not aligned.
- **Human residues most vertebrates lack** are boxed in orange in the human row (counted in the title line): more
  than half of the other vertebrates aligned there (10 at least) carry another residue (a strict majority, not merely
  the commonest one), which the column's tooltip names with its
  count. A residue of the human lineage: a variant restoring the vertebrates' residue is not to be read as
  conserved-damaging.
- Hover a column: the human residue, how many of the vertebrates aligned keep it and how many of all, the others with
  their counts, deletions, species not aligned, and the information. UCSC's API gives the blocks' places in the
  alignment files, read from UCSC by byte range (each block once, kept while used). Consecutive blocks are read
  together, about 1 MB a request (a request dropped by the connection is read again in halves): over BRCA1, a 3 kb view
  is 255 blocks and 1.9 MB in 2 requests, a 10 kb one 658 blocks and 4.5 MB in 9, the 100 species' rows being in the
  file (the 20 are kept from them).

**CADD** (*Annotations › CADD*, off by default, human builds; views up to 50 kb of displayed bases, as phyloP and Multiz, the view alone past 10 kb): the **CADD 1.7 PHRED** (Schubach et al.,
*Nucleic Acids Res* 2024) of **every possible substitution** of each base, from UCSC's `cadd1_7_A/C/G/T` tracks through
its API, the same scores as the variant panel's CADD column. PHRED 10 is the top 10 % of all possible substitutions of
the genome, 20 the top 1 %, 30 the top 0.1 %; the track is drawn up to **30**, higher scores cut there with a dark
tick (dashed lines at 10, 20 and 30). Each base is drawn as its **highest-scoring substitution**: how
sensitive it is to any change. Away from coding sequence its three substitutions score alike (over 10 kb of BRCA1,
mostly intronic: a median spread of 0.4 PHRED, under 3 at 96 % of the bases), so the highest is the base's score; in
a CDS they differ more (exon 5: median spread 3.7, a stop gain often on top), and the variant panel gives the exact
allele's score. The bar is **shared between the colours of the three new bases in proportion to
their scores** (each cut at 30; the highest at the bottom): three substitutions above 20 give three about equal
parts, two above 20 and one under 10 two large parts and a thin one. Zoomed in to the bases (7 px a base), the
highest one's letter is under the line and each part carries its letter when it has room (on the transcript's
strand, as the Conservation letters); hover a base for its three scores. Wider views draw the same shared bar a
base, or a pixel's highest (grey) past a base a pixel. Read in 10-kb tiles, the four tracks in one request (about 1 s and 3 MB a tile),
three at a time, the centre of the view first, each drawn as it arrives (a light band where one is still on its way), a quarter of a view more around it (see *Loading the tracks*); saved with sessions.

**Regulatory** (*Annotations › Regulatory*, off by default, GRCh38 only; views up to 3 Mb): ENCODE's **candidate
cis-regulatory elements** (cCRE registry v4; ENCODE Project Consortium, *Nature* 2020;583:699-710), read from the UCSC
Genome Browser's API (`cCREregistry`) in 500-kb tiles, the centre of the view first, each drawn as it arrives (a light band where one is still on its way). Each element is a box in ENCODE's colour
for its class, its code inside when it has room: **PLS** promoter-like (within 200 bp of an annotated TSS, high DNase
and H3K4me3), **pELS** / **dELS** proximal / distal enhancer-like (within / beyond 2 kb of a TSS, high DNase and
H3K27ac), **CA-H3K4me3**, **CA-CTCF**, **CA-TF** (accessible, with that mark or binding), **TF** (TF-bound, low DNase),
**CA** (accessible only); the promoter-like ones are drawn on top. The title counts the elements in view by class. A
box's tooltip gives its accession (EH38E…), span and its maximum DNase, H3K4me3, H3K27ac and CTCF Z-scores over the
biosamples ENCODE assayed: a cCRE is a candidate in some cell type, not necessarily active in the tissue studied. UCSC
has no registry on GRCh37, where the switch is absent. Only window coordinates leave the page; saved with sessions.

**GTEx** tissue tracks (v10, v8 fallback; hg38 only): the tissue's median junction reads as arcs and the usage (0–1)
of each exon of **GTEx's own gene model** (its collapsed exons) and of the exons its junctions imply outside it, from
the junction medians at each exon's two boundaries. Its arcs are classed against the same model: solid when both
ends are boundaries of its exons, dashed when one is not (a novel or cryptic site), without reading-frame marks. The
whole track (exon usage and arcs) is the same whichever transcript is shown.

**Variant sites** (*Variants in reads*, on by default): a background scan of every read (views ≤ 3 Mb); ≥ 3 alternate reads
and *min VAF*. A star and an allele bar mark each site; click for reads by strand, the **allelic balance** (binomial
test against 50 %: *balanced*, *tilted*, near-monoallelic; in RNA, NMD, silencing or imprinting tilt it), median
qualities, the quality cells, whether it is a common SNP, **Copy** chips (`chr1:5291`, `1-5291-C-A`,
`chr1:g.5291C>A`, `NM_…:c.281C>A`; indels not 3′-shifted) and [Phase with](#phase-with).

**Long reads**: a junction within 6 bp of one with ≥ 20× its reads is counted with it; a real cryptic site holding
≥ 5 % as many reads keeps its own arc. Short-read junctions are never merged.

### Splicing signature

*Apps › RNA › Splicing signature* (beta, not part of the release: the menu lists it only where a session or an exported page already holds scorings; GRCh38): a full page (its *← back* returns to the view; the **Signature** tab
in the Views row reopens it). **Validated splicing signatures** scored in the page's RNA-seq alignments, in three
steps, each as its authors define it; **every signature ticked is scored in the same pass** (each event counted once:
*MAP4K4* is in both RNU4-2 signatures). Research use: a biomarker under evaluation, not a
diagnostic test.

**1 · The signature.** Two are built in, those of **RNU4-2 (ReNU syndrome)** by Dawes et al. (*A cross-tissue splicing
signature as a quantitative biomarker for ReNU syndrome*, medRxiv 2026, doi:10.64898/2026.09.26.26364077), as published
with their scoring tool *renu-score* (`config/insT.toml`, `config/stem3.toml` of
github.com/Computational-Rare-Disease-Genomics-WHG/renu_splicing_signature):
- **RNU4-2 n.64_65insT** (T-loop): eleven alternative 5′ splice site (A5SS) events (*TOP1, PTBP3, CTDSP2, RAPGEF6,
  MAP4K4, NOSIP, STX16, RPS15A, GMPR2, KLHDC4, PHF3*);
- **RNU4-2 Stem III** (n.75–79, provisional): six (*SF1, PRRC2C, NUP98, GNB1, MAP4K4, HNRNPC*).

Each event has a **direction** (more, or less, use of the long exon form in cases) and a **LASSO weight**; the model an
**intercept**. They were selected in whole blood (Genomics England, 11 cases and 33 controls) and cultured lymphocytes
(Nava et al. 2025, 19 and 21), with rMATS-turbo 4.3.0 (`--libType fr-firststrand --anchorLength 1 --novelSS`, junction
counts), by significance and the same direction in both cohorts, then a LASSO logistic regression (glmnet, weights ≥ 0,
leave-one-case-out, λ 1-SE). *Load a signature file* reads another one in renu-score's form (TOML, `schema_version = 1`).
*Its events, source and limits* lists them.

**2 · The counts.** Each RNA sample is **tested**, **control** or *left out* (—), one click on its three-way switch;
*All samples:* sets them at once (*tested*, *controls*, *first tested, rest controls*). **Linked conditions** (one
patient's untreated and cycloheximide samples, linked in the header) are marked ⛓ (with the condition's label):
*first tested, rest controls*, and the roles the page opens with, make the first RNA sample **and its linked conditions**
tested; **a condition of a tested sample is never a control** — marked so by hand, an amber line names it and
*Score* waits until it is tested or left out. The **library orientation**
(rMATS's `--libType`) is one setting for all the samples, which come from one pipeline: it is **detected when the page
opens** from the first RNA sample's spliced reads over the signatures' genes (whose strand is known) — the share standing
for the gene's strand under the dUTP rule: ≥ 80 % *fr-firststrand* (dUTP / TruSeq Stranded), ≤ 20 % *fr-secondstrand*,
in between *unstranded*; at least 30 spliced reads, else it is left to be set by hand. The line under it says from which
sample and on how many reads; *detect* reads it again. *Count and score* reads each event's window (a few kilobases) in every sample and counts, **as rMATS-turbo counts
them** (its own code ported, rule by rule):
- **IJC** (inclusion, the long form): reads spliced from the long exon form to the flanking exon, plus unspliced reads
  across the short form's donor (at least one base on each side, ending within the long exon), the *junction counts*
  of rMATS (its JC file: these unspliced reads are in it);
- **SJC** (skipping, the short form): reads spliced from the short form to the flanking exon;
- read rules: **NH:i:1** only (a file without NH tags counts nothing, as with rMATS), proper pairs, **no insertion or
  deletion**, clipping at the ends allowed (`--allow-clipping`), on the gene's strand by the library type, any read length
  (`--variable-read-length`; a fixed length can be set); each mate counts on its own; duplicates are kept (rMATS does not
  remove them); MAPQ is not read.

**Speed**, the counts unchanged (each step checked to give byte-identical counts):
- **only the reads that can count are read**: every read rMATS counts for an A5SS event overlaps its long exon form
  (a junction to the flanking exon leaves or reaches it, a read across the short donor crosses it), so only that
  window is read, not the intron and the flanking exon (often as deep); checked on random reads of every shape;
- **a BAM is read straight from its bytes**: the index's chunks inflated a few BGZF blocks at a time, and no further
  than the window (a chunk runs to its bin's end); each record's start, flags, CIGAR and NH tag read in place, without a
  record object, and counted at once with no allocation per read (a CRAM, a plugin's file kind: their records);
- **in parallel, ahead of time**: a pool of Web Workers (one a core but one, at most six) is made when the page opens and
  kept while it is open; each sample has its workers, which open its file (header, index) as soon as it is marked
  tested or control; with fewer samples than workers, a sample's events are split between several; only the counts
  come back;
- **nothing counted twice**: the counts are kept by sample file, event and options for the page's life; changing
  roles or signatures re-scores at once (no read read again), a sample added counts only that sample; changing the
  library orientation, the clipping or the read length counts again;
- one worker a core (the page only waits while they count);
- the library orientation is detected from the BAM's bytes too.

On 6 synthetic samples (16 events, 14,000 reads a window, random bases and qualities, 4 cores): 2.4–3.0 s at first,
1.4 s with workers, **0.45 s** now (0.16 s for one sample), **0 s** to score again after a change of roles; the time of the last run shows next to the button.

The one difference from rMATS: it knows every exon of the gene from its GTF, the page only the event's three exons, so a
read whose rMATS encoding depends on another exon of the gene may count differently. Under the details table, the
reads left out by each rule.

**3 · The score**, as renu-score scores: per event the log ratio **log(2·IJC + 1) − log(2·SJC + 1)** (the logit of
(IJC + 0.5) / (IJC + SJC + 1)), **centred on the mean of the controls**, times the event's direction: its contribution.
**Uniform sum** = the sum of the contributions; **P(case)** = σ(intercept + Σ weight × contribution). A sample is scored
on the events it has reads for (*partial*), never imputed; *unavailable* without any. The controls must be of the same
tissue, library preparation, read length and aligner as the tested samples, **at least two** (the more, the better):
the signature's control means are not portable, they are recomputed from yours, as its authors do.

Results: **one plot for all the signatures**, as methylation episignatures are shown (EpiSign's score plot): the
signatures along the bottom, **P(case) up a linear axis from 0 to 1** with the 0.5 line, in each signature's column the
controls as grey dots spread across it and each tested sample as a larger dot of its own colour (a legend under the plot
names them; no label on the plot); beside it the **table of samples × signatures** (P(case), events used), each tested
sample with its colour. A click on a dot or a
cell shows that sample's events for that signature: IJC, SJC, the long form's share, log ratio, control mean,
contribution and weighted contribution (a bar). **A click on a gene opens the event in the viewer**, in a new view:
that sample and a control of the scoring picked at random as its two tracks, the event's window, the **long form**
(rose: its donor, its junction to the flanking exon) and the **short form** (blue) drawn out, the alternative stretch
shaded, the counts in the labels' tooltip. **scores.tsv** and **events.tsv** have renu-score's columns, a `signature`
column first.
*Or score rMATS's own counts*: its unfiltered `A5SS.MATS.JC.txt` (group 1 / 2: which holds the controls) is scored the
same way. The scorings are kept in the page and saved in the HTML export.

**Checking the counts against rMATS-turbo**: run rMATS-turbo 4.3.0 on the same BAM files with the signature's settings,
export *events.tsv* here, then `scripts/splice-signature-compare.py events.tsv A5SS.MATS.JC.txt --group1 … --group2 …`
lists every count that differs. `scripts/splice-signature-check.ts` checks each counting rule on invented reads.

**Limits**: the signatures were made for heterozygous de novo RNU4-2 variants of the T-loop and of Stem III;
individuals with biallelic RNU4-2 variants lack the 5′ splice site signature, and RNU5B-1 / RNU5A-1 variants have their
own (Nava et al. 2025). Stem III is provisional.

## Genomic DNA

**Coverage** is exact at any depth (nothing sampled); the view is counted first (*reading the view… N %*), then the
margins. Zoomed out, the line is each pixel's mean depth, a pale band its highest base, and a tick marks any base
below half the mean, so a narrow dropout stays visible on a whole gene.

**Variants track** (layer **V**): a background scan of every read (views ≤ 3 Mb). A site needs ≥ 3 alternate reads
and *min VAF* (10 %, *long reads* 20 %); every alternate base counts whatever its quality. Each site is a **bar** of
its allele fraction (50 % guide; base colour, purple insertion, black deletion), over four **quality cells**,
green pass · amber check · red likely artefact · grey too few reads:

| Cell | Measures | Amber | Red |
|---|---|---|---|
| **BQ** (SNV) | alternate bases with base quality < 20 | ≥ 25 % | ≥ 50 % |
| **HP** (indel) | reference homopolymer length | ≥ 6 (long reads ≥ 4) | ≥ 10 (≥ 7) |
| **MQ** | alternate reads with MAPQ < 20, vs other reads | ≥ 20 % and +15 points | ≥ 50 % and +30 points |
| **SB** | strand bias, alternate vs other reads (Fisher) | p < 0.001 | p < 1e-4 |
| **END** | alternate calls within 10 bases of a read end (Fisher) | p < 0.001 | p < 1e-4 |

They help judge a call (what GATK's hard filters and an IGV reviewer look at); they are not a caller's filter.
Click a site for the reads' distributions (strand, MAPQ, base quality, distance to end), Copy chips and *Phase with*.

**Haplotype lanes.** Haplotagged files (`HP`/`PS` from WhatsHap, LongPhase, HiPhase, DRAGEN) get lanes **H1** and
**H2**. A site goes on H1 when ≥ 70 % of HP 1 reads carry it and ≤ 20 % of HP 2 reads do (H2 likewise), on both when
both carry it at ≥ 70 %. **Dashed red circle**: *to check* (mosaic, artefact, mis-phasing, collapsed duplication);
**?**: on neither haplotype of its set; **grey dot**: not phased (< 3 reads per haplotype, or a red cell). Each phase
set is a band in its own hue; a red **⫽** means no read linked two sets. **HP 1 / HP 2 are the tool's labels, not a
parental origin**, arbitrary within each set, and need not match the `0|1` order of the pipeline's VCF.

**ClinVar track** (*Annotations › ClinVar*: *none*, *LP/P*, or *all*, which adds the variants of uncertain significance; *none* by default, human builds). ClinVar's pathogenic and likely pathogenic
short variants (under 50 bp; UCSC's ClinVar track through its API), drawn as the SV browser draws them: loss of
function (nonsense, frameshift, splice donor / acceptor, start lost) above the line, in orange when predicted to
escape NMD on the transcript shown (within 50 nt of the last exon junction, PVS1; red otherwise, a stop 51–55 nt
before it marked *borderline* in its tooltip), missense below it (triangles), the others on it
(diamonds); filled: pathogenic, hollow: likely pathogenic. The class and the NMD call are decided on the transcript
shown: a variant of its gene whose allele ClinVar gives takes the consequence computed on that transcript from the
allele (as a VCF allele's, once the transcript's sequence is read; its premature stop read from the transcript built
with it); otherwise ClinVar's p. name decides (a stop, a frameshift, p.Met1: loss of function; one residue for
another: missense; an in-frame indel or a lost stop: in frame), and only without a telling p. name ClinVar's molecular
consequence, which UCSC keeps for one transcript that may be another's. *Start lost* (no NMD) only for a variant on
codon 1 (c.1 to c.3) of the transcript shown. The tooltip of one variant says which decided. A mark gathers the variants within 3 px and says how many;
its tooltip lists them (classification, review stars, gene, p. and c. names, consequence; for one variant its
conditions, review status, origin and why it escapes NMD). A click on one variant (or on several at one place once
the view is 150 bp or less) opens it in the variant panel on the right, as a VCF variant: its ClinVar classification
(significance, review stars and status, conditions, origin, type, ClinVar's name and consequence, a link to its page)
instead of the call, then its consequence on each transcript computed from ClinVar's allele, the NMD test and the
**splicing predictions** (SpliceAI and Pangolin; the row goes to the Splicing predictions track); the mark picked is
ringed. A variant whose allele ClinVar does not give opens its ClinVar page; a mark gathering several zooms in to them. Zoomed in to the bases (more than a pixel a base), the marks, their
stems and the track grow, up to nearly twice their size at 8 pixels a base. Each single-variant mark is **named**
as a VCF allele is, by its c. name on the transcript shown computed from ClinVar's allele (the 3′ rule, dup; n. on a
non-coding transcript, by the same rule), else
ClinVar's own c. name, else its p. change, joined by a dotted line, in a band above the marks (loss of function,
other) or below them (missense), laid out as the VCF tracks' names: horizontal in rows when they all fit, else slanted
20 px apart (pathogenic named before likely pathogenic, before uncertain; the selected one always); the track grows
with its bands, no name cut. A mark gathering several variants keeps its count. With too many variants for a mark each (the VCF tracks' threshold), or past 1 Mb, the track is a histogram
alone, without marks or counts: loss of function above the line, missense below, log heights; a bin's tooltip counts
it, a click zooms in. It loads up to 4 Mb, in 100-kb tiles, three at a time, the centre of the view first (a light band
where a tile is still on its way), one tile more around it (see *Loading the tracks*); the tiles kept follow the view.
When no tile of the view could be read (offline, the API blocked), the title says *ClinVar not read* with the reason
and *retry*, never a count; when some could not, the count is a lower bound (*≥ N pathogenic / likely pathogenic*)
followed by how many tiles were not read.
*All* adds the variants of uncertain significance: grey, smaller, on a shorter
stem, at the place of their kind (conflicting, benign and likely benign classifications are never shown).
With the protein shown (*Gene view › Protein*), the ClinVar track is drawn on it (see *Variants on the protein* under the
VCF tracks); *off the protein* in its title gives it its own place again. The
track moves among the others by its grip; sessions keep both. An exported page reads ClinVar online, as it does the
common SNPs.

**Common SNP balance.** With *SNPs* and **V** on, the track label gives the heterozygous common SNPs (0.2–0.8) and
flags *allele imbalance?* (median deviation from 0.5 > 0.15 over ≥ 5 SNPs) or *no heterozygous SNP (LOH / UPD?)*
(≥ 8 homozygous, none heterozygous). A lead to check, not a copy-number call.

**Structural evidence**, always shown on DNA tracks, is evidence and never a call:
deletions inside reads (CIGAR `D` ≥ 50 bp, solid red); split reads (dashed green duplication, dashed blue
inversion, `→ chr` and `ins` pills); discordant pairs (coloured as in the reads track; the breakpoint lies within an
insert size of the arc's ends); soft-clip clusters (≥ 3 reads clipped ≥ 20 bases: teal ⇤ ⇥ pills). Click an arc for
its count in every DNA sample and a g. notation; a duplication's tooltip says whether its whole exons keep the frame.
Hover a track's *DNA* tag to see why an arc is missing.

**Joints from split reads.** In the SV cartoon (*🎬 rebuild the SV*), each junction seen in split reads gets a *joint*
line once the cartoon opens: the bases **inserted** between the two sides (orange; *templated* when they copy a stretch
within 5 kb of a breakpoint, either strand, at most one mismatch per 10 bases), or the bases **shared** by the two
sides (violet, microhomology: the breakpoint can sit anywhere along them), or *blunt*, with the split reads agreeing.
*▸ bases* shows the joint base by base under the reference at either side, with a hint at the repair (end joining,
microhomology-mediated, replication-based) that is not a call. A rebuilt junction's breakends sit where the reads put
them, a deletion or tandem duplication as far 3′ as the shared bases allow, and its inserted bases enter the draft HGVS
(`delinsTA`, `ins43249001_43249028`).

**Repeat inspector.** The 77 pathogenic repeat loci of STRchive get an orange ruler pill (*FMR1 CGG repeat ·
inspect ▸*); any other repeat opens with Shift+drag, then *⟲ Inspect repeat*. Long reads are sized between two
locus-specific anchors, drawn as a size **histogram** and a **waterfall** of units (pathogenic motif blue, benign
teal, interruption orange, e.g. FMR1's AGG), with up to two **alleles** (mode, P5–P95, category; *broad*: mosaicism
or stutter, not decided). Categories: FMR1 by ACMG (≤ 44, 45–54, 55–200, > 200), HTT by ACMG/ASHG (≤ 26, 27–35,
36–39, ≥ 40), others by STRchive. Under 20 spanning reads an amber banner warns and reads stopping inside count as
**lower bounds**: long alleles are spanned less often. Evidence, not a diagnostic call.

**CNVs (array-CGH and sequencing).** (Implemented by Wallid Deb, CHU Nantes: [wallid.deb@chu-nantes.fr](mailto:wallid.deb@chu-nantes.fr).) The **CNVs** tile of the Apps menu opens a page of its own, over the viewer. Esc
first folds the view (no call selected, its detail and call window closed, the whole genome folded back to its strip;
filters, tab, sort and the table's scroll kept). The call window follows the tab: a patient's tab shows that patient's
last call clicked, or none; *All patients* keeps the call clicked; Esc again, or the bar's **← back** control, asks *Leave CNVs and go back to the
view …?* (**Cancel** focused, Esc = Cancel; it counts the patients with unexported changes). The samples, classes and
notes stay while the tab is open; export to keep them in a file. An open menu, the quick guide and the import / column
questions take Esc first; in a search or note field Esc only leaves the field. **Reading the page.** Data stay in view, explanations come on demand: a small round **i** button beside a line or a
plot (Tab, then Enter; Esc or a click elsewhere closes it) opens the few lines that explain it, with a **Methods ›** link
that unfolds the **ⓘ Methods** panel card at the bottom of the page (smooth scroll) at the right section (Inputs, Calls & filters, Priority, ISCN,
Probes & DLRS, Probe calls, Copies & mosaic, CNV groups, Array format, Drawing; a table of contents on top, the
disclaimer always first). The plots carry a one-line legend of colour swatches instead of captions. Safety warnings stay
in view, each on one short line with a ⚠ icon and its detail in the tooltip, amber for caution (*Probes*, *Bins* or *Probes / bins: calls
detected by this page only*, *Incomplete ISCN*, *Build assumed*, *Partial analysis*, *Female reference?*,
*n rows ignored*, *log10 → log2*), red when there is no result (*Segmentation not performed*, *Segmentation failed*).
The count line reads *12 of 30 calls · 18 under minimums*; a call's card gives the patient, the ISCN (copy), the size,
the probes, the log ratio and the copies, the rest (p-value, how it is drawn, DLRS) behind its **i**; a call's detail
shows its priority on one line (the level and the first rule of that level, the full text in its tooltip), *+n more*
the other rules it meets. The **add-samples window** (the import question) puts the essentials first: an icon (an
array slide, or a log-ratio profile for sequencing), a status line under the title (*Choose the genome build of …*
when a sequencing file states none, else *5 samples · 11 of 11 calls will be analysed*, *calls being detected…* while
the page segments), then one row per sample (name, file, build, sex, array format or bin size, DLRS or bin noise,
calls, calls analysed), then the minimums on one line (*Analyse calls of* [probes / bins ≥] [size]), one line when the
page detects the calls itself (*Probes* / *Bins: calls detected by this page only*, with the detection
*settings*), the file warnings and the reading's notes folded under *details (n)*. **Examples ▾** (on the empty page and in the frame's bar) adds
invented patients through the import question, beside any patient loaded (× on a tab takes one off): EXAMPLE-DEL22Q11
(22q11.2 LCR22A-D deletion, HIGH), EXAMPLE-PIEV-DUP (1q21.1 distal duplication, AChro-Puce PIEV, MODERATE),
EXAMPLE-DER (terminal 16q24.3 loss breaking inside ANKRD11 and terminal 9p24.3 gain: the der() hint), each with its
invented probes' log ratios (a `CGH_Log_Ratio.txt` written when loaded: about 60k probes on GRCh37, noise SD 0.15, the
calls' probes at their mean log ratio; a sex-matched reference: a male's X and Y around 0, no chrY probe for a female; EXAMPLE-DEL22Q11's probes also carry a small 3p14.2 loss the table does not list,
a probe call *not in the file*), EXAMPLE-PROBES-ONLY, a probe file alone (7q11.23 loss, 15q11.2 gain): a
probes-only patient, and EXAMPLE-MOSAIC-T12 (a mosaic trisomy 12 as 12p and 12q gains with a nested call: a CNV
group). *All (five)* adds them together. **? Quick guide**, in the page's bar, is a short tour of the
page's big blocks, on the patients loaded (with none, it adds the 22q11.2 example and analyses it with the defaults).
Its 6 steps: the calls table (a row per call, click to open, classify, export), the whole genome and chromosome view
of the probes or bins, the call's probes or bins (one window with the genes below), the genes under the call (the SV
browser's own view, *Legend & notes*), the reads at the breakpoints and the reconstruction (a read-depth scan's patient
only; described without being pointed at for another patient) and the ⓘ Methods panel. The details are in the page's
**i** buttons and in the Methods. Each step outlines its target, dims the rest of the page and puts its box beside it,
never over it, with a pointer toward it; the box slides to its new place rather than jumping, keeps its place while a
target is redrawn, and goes to the bottom centre only when the target cannot be found. The tour does the actions itself
(opens the whole genome, a call, the Methods): only **Next** to click;
**Back**, ← → as well; the box can be dragged by its title; Esc or *Skip tour* ends it, not the page. **Add samples**, or drop files on the page: interval tables
exported per sample by Agilent CytoGenomics (`.txt`: `Genome hg19`, `Record Name`, then Chromosome, Start, Stop,
Cytoband, Gene Name, Size(kb), Type, #Probes, Mean Log Ratio, ISCN, Suppress, Classification; columns found by their
header), BED files (chrom, start, end, a name saying `del` / `dup`, `loss` / `gain` or `x1` / `x3`), or **zip files**,
one patient each: the interval tables and BED files inside are found by their content and read (one nested zip level; a file
already added is not added twice), the patient named by the table's Record Name, else by the zip. The other files of an
automated export (images, XML, QC tables…) are left aside, said in one line of the question (*ignored: n other files*);
a table whose columns are not recognised is only asked about when the zip holds no table read by itself (its probe file then waits with it and goes to the table once its columns are chosen, also when they are changed later with *columns…*). The probes' log
ratios (`CGH_Log_Ratio.txt`: `Probe Name`, `ChrName`, `Start`, `Stop`, …, `Normalized log ratio(<sample>)`) are kept in
memory with the zip's patient (read on first view); dropped alone, the file goes with the loaded
sample of that name, else it makes a **probes-only** patient (see *Probes only* below).
**Other probe files.** A probe-level table of another layout works the same way, one patient per log-ratio column. It is
recognised by its header (tab, `;` or `,`; `#` comments or `key: value` lines before it allowed): a chromosome column
(`Chr`, `ChrName`, `Chromosome`, `chrom`…), a position (`Position`, `Start`, `pos`…, with `Stop` / `End` if any) and
log-ratio column(s) (`LogRatio`, `Log2Ratio`, `log2`, `logR`, `LRR`, `Log R Ratio`, `log_ratio`, `value`…), at least
2,000 rows and no column of a calls table (type, size, number of probes, `num.mark`, `seg.mean`). Agilent
Feature Extraction-like tables, Illumina final reports (`<sample>.Log R Ratio`), Affymetrix ChAS-like tables (`Log2Ratio`
taken rather than `WeightedLog2Ratio`), CNVkit `.cnr` and DNAcopy / CBS inputs are read so. The sample is named by its
column (`S1.Log R Ratio`, `log2(S1)`), else by a `Sample:` line, else by the file name; several columns make several
patients. Chromosomes 1-22, X, Y with or without `chr`, 23 = X, 24 = Y; MT, XY and others left out; positions read as
1-based (CNVkit and `chromStart` as 0-based, moved to 1-based: the question says which); empty, NA, NaN, null cells kept
as missing probes; unsorted rows sorted; the build from a header line naming hg19 / hg38 (else GRCh37, said; a
CNVkit `.cnr` is sequencing: its build is chosen, see *Sequencing files*). A long
table whose columns are not recognised opens the column dialog, which first asks what the table holds: **Calls** or
**Probe log ratios (one row per probe)** (chosen first for 2,000 rows or more). In probe mode it asks the chromosome, the
position or start (end optional), one log-ratio column per sample (each named, its column's name by default), the probe
name (optional), 0-based positions and the build when the file states none; it reads only the first rows, then the whole
file is read in the background. The columns are remembered by the header's column names (never a row or a sample name).
The page then asks the
**minimum number of probes** (3 by default) and a minimum size: smaller calls, or calls with fewer probes, are not
analysed, neither listed nor annotated (a BED, without probe counts, is filtered on its size only). The size is set
with a log-scale slider (*any* at its left end, then 10 kb to 5 Mb) or typed with its unit (bp, kb, Mb; a value outside
the slider's span, 500 bp or 8 Mb, is kept), the same control in the list's filters. At most 200 calls
are annotated by themselves, over all patients, the largest first: when more pass the minimums, the question says so,
the others are listed with *not annotated* and an *annotate* button (or *annotate* in the count line, 200 a click).
Each patient's calls under the minimums are counted on a line under its calls (*+ N calls of … under minimums*): clicked, they are
listed (lighter, tagged *1 probe*) and annotated on demand; *− hide* folds them again. And
each patient's **sex** (read from a `Gender` / `Sex` header line when there is one; changed later in the patient's tab,
marked ♂ / ♀ on it). A male's chrX and chrY are drawn with one copy.

**Sequencing files.** Two kinds of sequencing patients are read beside the arrays (the pill *Sequencing* groups them):
- **WisecondorX** (shallow WGS; Raman L et al., *Nucleic Acids Res* 2019;47:1605-14): `<name>_bins.bed` (each bin's
  ratio and z-score) and `<name>_aberrations.bed` (the tool's calls), matched by the name before the suffix;
  `_segments.bed` joins a loaded patient, `_statistics.txt` is recognised and not read. The tool's ratios, z-scores
  and calls are shown as written, nothing recomputed. Bins without an aberrations file make a patient whose calls
  are detected by the page (below); an aberrations file added later replaces them (the note says the classes and
  notes of the page's calls are not carried over).
- **Sequencing log ratios**: a **bedGraph** (a `track type=bedGraph` line or a `.bedgraph` / `.bdg` / `.bg` name,
  four columns, 0-based starts; the patient named by the track's `name=`, else the file; the values taken as log2
  when that name or the file name says `log2`, `l2r` or `lrr`, else checked as any table, Methods *Signal type and
  build*) or a **CNVkit `.cnr`**: bins as the file gives them (normalised upstream), of any size (capture targets and
  off-target bins included), one patient per file; the calls are detected by the page.

WisecondorX files and a `.cnr` state no **genome build**, nor does a bedGraph whose track line names no hg19 / hg38:
it is chosen in the add-samples window (*choose the build…*; *all…* in the
column's head sets every file at once), with a hint under the choice from the bins' last positions (*bins fit GRCh37
only*, or *beyond chromosome ends: other build?* when the chosen build is too short); *Analyse* stays greyed until
each is chosen; nothing is assumed, nothing is lifted over. Their noise is the **bin noise** (1.4826 × the median
absolute difference of neighbouring bins with a value, divided by √2: the estimate the segmentation uses), never
the DLRS, an array score. A patient without a call table (WisecondorX bins alone, a bedGraph, a `.cnr`) gets its
calls from the page's segmentation of its bins (as *Probe calls*: CBS, sensitivity t = 8, at least 3 bins, |mean
log2| ≥ 0.25), with a **minimum of bins of its own**, set in the window and changed in its tab's **Filters** (*bins ≥*, with *≈
size* for fixed bins); the filter's *probes ≥* does not apply to these calls, and the detection *settings* then show no
minimum of their own (only *|log2| ≥*, the sensitivity and chrY, which do apply).
A WisecondorX patient with its aberrations file keeps the tool's calls; the page's segmentation of its bins is a
second opinion (*Bin calls*), whose events can be added to the calls (source *from CBS* in the export).
**Centromeres and heterochromatin** (UCSC cytobands acen, gvar, stalk, on the build chosen) are masked by default:
their bins are not drawn, not in the bin noise, not segmented, not counted; a call with half its length or more in
them is marked (*masked* / *shown* switch on the page). The bins are drawn **pooled** (means of fixed blocks: 1 Mb on
the whole genome, 100 kb on a chromosome, 50 kb in the call window; a block of variable bins is drawn when one bin
or more has a value) or **raw** (every bin, as an array's probes). The ISCN prefix is `sseq` for WisecondorX, `seq`
for a bedGraph, a `.cnr` or a read-depth scan. Exports: a WisecondorX patient as `<name>.wisecondorx-calls.txt`
(header: source, files, bin size, bins and noise, mask, sample, build as chosen, date; a *Call source* column, *from
CBS* for the page's calls; read back by the page), a bedGraph or `.cnr` patient as a `.probe-calls.txt` (columns
*#Probes* and *Mean Log Ratio* hold its bins and their mean log2, as said in its header). **Limits.** The detection
thresholds were set on arrays: |log2| 0.25 stands for about a 30-40 % mosaic; WisecondorX's `--beta 1` and CNVkit's
germline cut-offs (−0.415 / +0.322, CNVkit documentation, *call*) are stricter. Copies and mosaic fractions use
log2(1 ± f/2), indicative for sequencing, and with no correction of an array's compression (a one-copy gain read
below +0.585 is labelled a mosaic).

A table whose columns are not recognised (a CSV with `;` or `,`, French headers, other names, or no header row: its columns are then named *column 1, 2…*) is not refused: a **column mapping** dialog asks which column is the chromosome, start, end (or the **position in one column**, or an ISCN) and what the call is: a **type**, or one or several **log-ratio** columns (separate gain / loss columns, as Amplification / Gain / Loss / Deletion, each row taking the non-zero one, typed by the column's name when it says gain or loss), or a **copy number** (or an ISCN); the dialog names what is missing. With no type, the type comes from the copy number (below 2 a loss, above a gain; 1 is normal on a male's X outside the pseudo-autosomal regions, the sex read from a `Gender` header line, and on a Y; a chrX row at x1 is kept as a loss and one at x2 as a gain, with or without a sex in the file (said in the import question when there is none), and the one normal for the patient's current sex is not listed, so correcting the sex brings it back; a range, x2~3 or a male's X x1~2, is a gain when it reaches above the normal number, else a loss, never normal), else from the log ratio's sign; a row with neither (log ratio 0 or empty), or with the normal copy number, is skipped and counted in the import question. This is also the way in for interval tables, interval-based reports, BED or VCF files laid out otherwise, with the delimiter, header row and columns guessed from the names and the cells, and a preview; Type values that say neither loss nor gain get a choice (loss / gain / ignore). The choice is remembered in this browser by the header's column names (and the Type words given loss or gain) only, and only when the chosen header row looks like one (mostly words, no numbers or positions: else the dialog says it is not remembered), and **columns…** in the probe question re-opens it for any file. An exported mapped file keeps its delimiter, with Classification and Comment in its own or added columns.

Files read (also inside zips):

- **Text tables** (`.txt`, `.tsv`, `.csv`, a CytoGenomics `.xls` that is text): tab, `;` or `,`; UTF-8 with or without BOM, UTF-16 LE / BE (BOM, or recognised by its NUL bytes), else Windows-1252; CR LF, LF or CR alone; blank lines, trailing delimiters, quoted fields holding delimiters or line breaks.
- **CytoGenomics interval-based report** (*IntervalBasedReport*, often named `.xls` but tab-separated text; or an `.xlsx`), read without the mapping dialog: `Key: value` header lines (`Genome: hg19` gives GRCh37, `hg38` GRCh38; without a `Genome:` line, another header line naming the build, else GRCh37, said in the import question), the header `AberrationNo, Chr, Cytoband, Start, Stop, #Probes, Amplification, Gain, Loss, Deletion, pval, Gene Names`, then a line holding a sample's name before its calls (several samples possible; else the sample of `Array Design Info`). Each call's log ratio is the non-zero one of the four columns (the largest in absolute value if several), its type the column's (Amplification / Gain: gain; Loss / Deletion: loss), else the sign; the p-value is shown in the call's line above the browser. No copy number is given: no ISCN is written. Exported as it came, with Classification and Comment columns added.
- **`.xlsx`**: the first worksheet (shared and inline strings, numbers), read as a table; exported as tab-separated text (`.classified.txt`), never as `.xlsx`. An Excel 97-2003 binary `.xls` is refused: save it as `.xlsx`, `.csv` or tab-separated text.
- **BED**: `chr1`, `1`, `CHR1`, `Chr1`, `23` / `24` for X / Y; a 4th column saying the type (a BED of three columns is refused with that reason).
- **SV / CNV VCF** (`.vcf`, `.vcf.gz`): SVTYPE DEL / DUP / CNV (or ALT `<DEL>`, `<DUP>`, `<CNn>`) with END or SVLEN; the copy number from the first sample's CN; BND / INV / INS skipped and counted, records the sample does not carry (GT 0/0) skipped; the first sample read (a note when there are more); the build from `##reference` / `##contig`; no probe count, as for a BED. Exported with the class and the note in INFO (`CGH_CLASS`, `CGH_NOTE`, percent-encoded), read back on the next load.
- **Positions**: thousand separators (`,` `.` space `'`) read; a start after its end swapped, said in a note; one cell such as `chr1:72523846-72667555`, `1:72,523,846-72,667,555`, `chr1:72523846..72667555`, or an ISCN `arr[GRCh37] 1p31.1(72523846_72667555)x1`, which alone gives the chromosome, the positions, the copy number (and the build when the file states none).
- **Types**: del / deletion / loss / perte / délétion / CN loss / homozygous or hemizygous deletion, dup / duplication / gain / amplification / amp / triplication / CN gain / high copy gain; a copy number as `x1`, `1`, `CN=1`, `1 copy`. LOH / ROH / AOH / cnLOH rows and calls on chrM are skipped and counted.

The calls are listed in one table with **one tab per patient**, and an **All patients** tab with the sample as a column.
One **Filters** chip, as in the viewer's bar (its summary says what differs from the defaults; its card, which the pin keeps open,
holds probes, losses / gains, size, classified or not, lab list, series, suppressed calls); then a search box (a gene: the file's Gene Name or the
RefSeq genes read for the call, a band `16p11` or a chromosome). The table sorts by a click on a column's header (position, size, type,
probes, log R, series, priority, classification; a small triangle, solid on the column sorted by, ▲ ascending, ▼ descending; again, the other way). Under it, one line: the count of calls,
the page-calls warning when the page detected them, then the probe calls. Each row, on one line: band (a BED's read from the cytogenetic bands), position, size,
copy number from the ISCN (x0, x1, x3, amp), probes, mean log ratio (*Log R*, with the mosaic estimate), then what the
call holds, read on the file's build (GRCh37) by the SV browser's own routes. On a narrow screen the table scrolls
sideways, the classification and the links staying on the right. A column's width is set by dragging the right border
of its header (all columns then keep fixed widths, longer text cut with …); a double-click on a border goes back to
automatic widths; the widths are kept in the browser (column names and pixels only).

**Mosaicism.** For a call with a log ratio and a one-copy change (x1 loss, x3 gain; a male's chrX / chrY outside the PARs: x0 / x2), the
fraction of cells is estimated from the mean log ratio with the AChro-Puce calculator's formulas (<https://acpa-achropuce.com/calcul-du-mosaicisme/>, July 2025): a small amber
*mosaic ~63%* tag shows in the table below 80 %, and the call's detail gives the expected and observed log ratio and the
estimated fraction. Indicative only (no biological variability); chrX / chrY
outside the PARs need the sex.

**Copy number from the log ratio.** A call with a log ratio but no copy number (the interval-based report) gets one
from it: the n whose expected log2(n / 2) is nearest (x0 taken at −2, x1 −1, x3 +0.58, x4 +1; a loss is x0 below −1.5,
a gain x4 from +0.79; a male's X and a Y: normal 1, so x0 or x2), written as any copy number (*del x1* in the table's
Type cell, *copies x1* above the browser and in the call's detail, and in the ISCN). A one-copy change carried by fewer
than 80 % of cells by the AChro-Puce estimate (an autosomal loss above −0.74, a gain below +0.49) is shown *mosaic ~n%*,
its ISCN with the fraction in brackets; that is the only uncertainty shown.

**ISCN.** Each call's array ISCN follows the array ISCN of ISCN 2024: `arr[GRCh37] 22q11.21(18,894,835_21,505,417)x1`,
bands from pter to qter (one band written once) at the finest resolution of the build's cytogenetic bands (UCSC, e.g.
`7q11.23` where the file says `7q11`; the file's band only when the bands cannot be read or the call is not annotated), positions with thousands commas, the copy number (the file's, else from
the log ratio), a mosaic fraction in brackets (`x1[0.48]`), a whole chromosome as `(21)x3`. It stands on the call's card
above the browser and in its detail (each with *copy*), and in the row's tooltip; when the file gives its own ISCN and
it differs (positions, bands, copies, mosaic), the file's is shown beside it, marked *differs*. A patient's tab has a
**Patient ISCN** line (*copy*): its calls of the chosen classes (*from* P / LP / VUS by default, also PIEV, LB, B; kept in
the browser) joined by commas, chromosomes 1-22, X, Y then position. It is a small card titled *ISCN — patient*, under the
filters and above the table, with the line (*copy*), a sentence saying which classes it is built from (chips with full names
in tooltips) and, when no call of the ticked classes exists, the laboratory's normal result for the patient's sex:
`arr (1-22,X)x2` (female) or `arr (X,Y)x1,(1-22)x2` (male); with the sex not given, no line (*Set the patient's sex to
write the normal result*). Nothing in *All patients*. Inheritance (dn, mat, pat) is not written. An event of the ticked
classes that cannot be written (no band, no copy number, a reference mismatch) is never dropped silently: *Incomplete
ISCN: n event(s) omitted* stands beside the line (tooltip: each event and its reason), the copy button (*copy
(incomplete)*) copies the line with that note, and when none of the chosen events can be written there is no line at
all, in particular no normal result.

**Disclaimer.** Copy numbers are inferred from the log ratio with the thresholds stated. All numbers, calls and
nomenclature must be checked in the dedicated analysis software; the authors cannot be held responsible for any
misinterpretation of these data.

**Log ratio (probes).** When the patient's `CGH_Log_Ratio.txt` came with the calls, the call clicked shows, above the
browser, its probes: one dot per probe of the window (black within ±0.2, green above, red below; NaN left out), the
log ratio over ±1 by default (small buttons stacked left of the log-ratio axis: ±0.5 / ±1 / ±2, ⊖ further out to ±8,
⊕ back in: one setting for this panel, the whole genome and the chromosome view, kept in the browser; a probe beyond the range is a small triangle at the edge;
the colours stay at ±0.2) with guide lines and the ±0.2 thresholds dashed, a moving median over 3, 7 or 15
probes (dark blue), the call shaded with its mean log ratio (the file's; the probes' mean is written beside, over the
probes whose midpoint lies within the call, ends included: the file's number of probes). *show probes* off hides the
dots and keeps the median line, segments, call shading and bars (one setting for the three views, kept in the browser). The window
opens centred on the call with half its size on each side (at least 100 kb), as does the browser below, both centred
again at each call clicked; its own buttons (⊖ ⊕ ← →, a slider along the chromosome, a drag of the plot, Ctrl / ⌘ +
wheel to zoom, *whole chromosome*, *call*: back to that view) are not synced with the browser's. Hovering a dot gives the probe's name, position and log ratio; hovering the call's shading away from the
dots, the call's characteristics (sample, position, size, type, probes, mean log ratio, copies, class, priority; *from
probes* for a probe call). The **DLRS** (derivative log ratio spread) is given per patient in the import question and
beside the call: the DLRS is the standard deviation of the differences between consecutive probes' log2 ratios, divided by √2, as Agilent's guide describes the metric (an SD of probe-to-probe differences); a robust IQR variant was tried and not kept (it read lower than CytoGenomics' value on the arrays compared). Probes without a value are skipped; *N/A* under 10 differences; the quality word is below 0.2 excellent, 0.2 to 0.25 good, above 0.25 poor (0.25 is the laboratory's diagnostic standard, not a published Agilent value).
The probe file is read on first use, off the page in a background worker (61,000 probes: about a tenth of a second; *reading…* in the import question meanwhile).

**Probe calls.** A second opinion beside the file's calls, for each patient with probes: copy-number events detected
from the probes themselves, by circular binary segmentation (Olshen et al., *Biostatistics* 2004) with a fixed
threshold instead of permutations (about half a second for 61,000 probes, in a background worker: the page stays usable; a chromosome of more than 10,000 probes, as on 180k or 1M arrays, is searched first between blocks then exactly around the best one, at its ends and over every arc of up to two blocks, so a short event inside a block is still found and a 1M-probe array takes seconds, not hours; if the probe calls fail, *Segmentation failed* and the reason are shown on the patient's *Probe calls* line). The noise per probe is 1.4826 × the median absolute
difference between consecutive probes / √2: it assumes differences centred near zero (the median of |d|, not of
|d − median(d)|), Gaussian errors (the factor 1.4826) and independent consecutive errors of equal variance (the √2). A segment is an event
when it holds at least 3 probes and its mean log ratio is at least ±0.25; adjacent segments of one direction are merged
(a lone stray probe does not cut a gain in two); a probe call made of several segments lists them on its card (*n
segments merged in this probe call*: bounds, probes, mean each), for information only: they are not calls, are not
exported and change neither the call nor its ISCN. chrY is read only for a patient said male (its PAR probes are the chrX
ones; the PARs of the file's build, GRCh37 or GRCh38). Under the filters, *Probe calls* gives per patient *▸ n not in the file*: the events no file call matches (same
type, reciprocal overlap ≥ 50 %), listed in grey italics *from probes* with position, size, probes, mean log ratio and
the copies estimated from it; a click draws one like a call (probe panel and browser). The file's calls carry no mark
(they are made from the same probes). *settings ▾* changes the fewest probes, the |log ratio| and the sensitivity (high / normal /
low: the segmentation threshold 6 / 8 / 10), kept in the browser. The segments are the thin purple line of the probe
panel. Probe calls are never exported: a call worth keeping is made in CytoGenomics.

**Analysis status.** A list without event is a result only when the segmentation completed: the *Probe calls* line (and
a probes-only patient's empty table, ISCN card and export header) then says *No CNV detected within current settings*.
Otherwise it says *Segmentation not performed: reason* (no noise estimate: too few probes with a value, or a noise of
zero on flat data; no other noise is put in its place), *Partial analysis: reason* (a chromosome could not be
segmented; the others are kept) or *Segmentation failed: reason*, and no normal result is written. The tooltip and the
opened list give the coverage: the chromosomes analysed and those left out with the reason (chrY of a patient not
declared male, a chromosome with no value). The file's own calls are never touched by any of this.

**Missing values and invalid coordinates.** In a probe file an empty, blank or absent log-ratio cell (like NA / NaN)
is a probe without a value: kept at its place, left out of the DLRS, the plots' medians and the calls, never read as 0
(a written 0 stays 0). A row whose start or end is empty, not a whole number, negative, after its end, or beyond the
chromosome's end for the file's build is left out and never repaired; the import question counts them (*n rows
ignored: invalid coordinates*). A 0 start is a place only in a 0-based layout; two probes at one position are both
kept. Tables of calls leave out, and count, rows with a negative or non-integer position or one beyond the chromosome
(build stated in the file).

**Signal type (generic tables).** Every computation uses log2 ratios; CytoGenomics' own files are log2 and are not
asked. The column dialog (calls and probe modes) has a **Signal** choice: log2, log10 or linear ratio, converted once
when the file is read (log2 = log10 × 3.3219; the log2 of a ratio above 0, else no value); the original type is kept
with the file and said in the import question, and the export writes the file's own values back. When the log-ratio
header does not state it (a bare `LogRatio`, `Log Ratio`, `LR`, `ratio`; Agilent Feature Extraction's feature files
give log10) the dialog still opens, also for a probe table otherwise recognised by its header, for a table read by its
column names, and for columns mapped before the type was asked (the dialog then opens with the remembered columns);
headers saying log2, LRR, `Log R Ratio` or `Normalized log ratio`, and CytoGenomics' own `Mean Log Ratio`, stay log2
(one test for every reading). The answer is then prefilled
from the values, with the reason beside it (for instance *log10 suggested: noise 0.04, losses near −0.28*; with weak or
contradictory clues, *no clear evidence: log2 assumed*): check it, change it if needed, and confirm with *Use these
columns*; nothing is applied without that confirmation. The remembered mapping keeps the type you confirmed.

**Estimates not given.** The copy number from the log ratio and the mosaic fraction show *N/A* with the reason in the
tooltip, the call and any copy number given by its file left untouched: on chrX / chrY outside the PARs when the sex
is not given, or when the call crosses a PAR boundary where one and two copies are expected (a male's X or Y); when
the log ratio's sign contradicts the call's type. A fraction above 100 % is read as 100 % up to 130 % (a deletion at
−1.2: a plain x1); beyond, *no mosaic estimate (ratio beyond a one-copy change)*, the nearest copy number unchanged.

**Chromosome Y option.** *settings ▾* has *Include chromosome Y regardless of declared sex*, off by default (chrY is
read only for a patient declared male, and the coverage says it was left out). On, chrY is segmented by the same path
for the other patients too; its events are listed with no copy number and no mosaic estimate, *not interpretable with
the standard model (no Y expected for the declared sex)*: no Y baseline is assumed for an XX sample.

**Builds.** hg19 = GRCh37 and hg38 = GRCh38. A probe file is attached to the table of its name only when their builds
do not differ; otherwise it stays a separate probes-only patient with a *build mismatch* message in the import
question, nothing is computed across the two, and nothing is lifted over. A file stating no build shows a build choice
in the question (*GRCh37 assumed ▾*): assumed, not known, until chosen. A table stating no build whose probe file
states one takes that build (*build taken from the probe file*, in the same choice). Choosing there a build that
differs from the probe file's does not drop the probes: they become a separate probes-only patient, and go back to
their table when a build that fits is chosen again. A table already loaded with GRCh37 assumed never takes probes
stating GRCh38.

**Names.** A probe file goes to the table whose sample name is its own (the name in its header, *Normalized log
ratio(name)*), case and spaces around aside; never by a looser guess, so that no probes land on the wrong patient. Under
another name it stays a probes-only patient: its *settings ▾* then offer **attach its probes to…**, the patients of the same build
loaded from a table without probes; the one chosen takes the probes (its plots, copy numbers, DLRS) and the probes-only
patient closes, its probe calls with it (asked first). The same patient's table added twice (an interval table and its classified export, from
this page or a zip: one name, one build, the same calls) is **one patient**: the calls, classes and notes of the table
that has some, the probes of whichever came with them (said in the import question); tables whose calls differ stay two
patients. A classified interval-based report read again keeps its *Classification* and *Comment* columns.

**Probes only.** A `CGH_Log_Ratio.txt` (or another probe file, above) added with no loaded patient of its name (alone, or in a zip without a call table)
makes a patient of its own, named from its `Normalized log ratio(<name>)` header (else the file name), on the build of
its AMADID line (hg19 / hg38). Its calls are its probe calls with the current settings, recomputed when the settings or
the sex change (a class or a note stays on a call whose position is unchanged); they are the patient's table rows, with
*Probes*, *Log R* (the segment's mean), copies from the log ratio (mosaic tag), the band from the UCSC bands, then the
usual annotation, priority, ISCN, classification, note, filters, series, whole genome and probe panel. The question
shows the patient with its sex, the detection *settings* and the DLRS, and one line *Probes: calls detected by
this page only*; its tab carries a *probes only* tag (*bins only* for a bedGraph or `.cnr`, see
*Sequencing files*) and a banner: *Calls detected from the probes by this page (CBS), not by the array software: to confirm in the dedicated
software.* Its export is a new tab-separated file, `<name>.probe-calls.txt`: header lines (source probe file, build,
detection settings, date), then Chromosome, Start, Stop, Cytoband, Size(kb), Type, #Probes, Mean Log Ratio, Copies,
ISCN, Classification, Comment; the UCSC bands are read for every call before writing (a header line counts the rows left without one). A table of the same patient added later takes its probes and replaces the probes-only
patient when its question is accepted: the question says so, and that the classes and notes given to the probe calls are
not carried over (Cancel to export them first).

**CNV screen** (on the CNVs page's bar: *CNV screen*, GRCh38 / GRCh37). The read depth of a BAM or CRAM
sample along the chromosome of the view, or along chr1–22, X and Y, made into an array: one "probe" per bin, its log
ratio log2 of the sample's depth over the expected depth. The scan is a probes-only patient of the CNVs page,
`<sample> · depth` (above), and that page is the only place it is shown: once the scan is done the **CNVs page opens
on the patient's tab** (not the SV browser first). **All DNA samples** (the *Sample* list's last choice; with two DNA samples or more; samples marked RNA left out, every non-RNA one when none says DNA) scans
them in turn with the same settings, each a patient of its own, the normalisation each one's: its own median, the
median of the others, or one sample (itself on its own median); the progress names the sample (*HG002 (2/3): …*), a
sample that fails is named and the others still scanned, and the CNVs page opens on the last. From top to bottom: the patient's tab and its **scan strip**
(below), the calls' table with their band, copies, ISCN, genes, dosage, DGV, PanelApp, priority and classification
(the call's detail under its row); the whole-genome and chromosome plots (a scan of one chromosome opens on it); and,
once a call is clicked (its row, or its bar in a plot), the **call view**: the bins around the call and, under them on
the same window and x-axis, the **reads at the call** (below), then the page's call window.
- *Getting there and back.* The page's back control reads *← <view>* and returns to the view the scan was made from, as
  it was left, without a question (Esc on the page's base view still asks, naming the view). A shortcut stays in the views bar,
  **CNV screen ›** (no sample's name: they are in its tooltip): a click opens the page on the patient again, without scanning; × removes the shortcut
  (the patient stays on the page). *Open in the viewer* (in the call view) closes the page and moves that view to the
  call.
- *The scan strip*, on the patient's own tab: region, bin size, normalisation, sex, noise per bin, difficult bins left
  out, the calls' minimums, the number of calls, and the read check's counts (the whole in its tooltip); the **GC
  correction** switch (below) with its ⓘ; and *Check with reads (MAPQ ≥ 20)* with its progress (the check goes on when
  the page is left).
- *A scan run again* replaces the patient. The classes and the notes typed stay on the calls whose coordinates are
  unchanged (same chromosome, start and end); those of calls that no longer exist go with them, and the read check's
  own notes are made again. A CNV group's class is not carried over.
- *Pan and zoom in the call view.* The bins and the reads track share one window and move together: drag either;
  Ctrl / ⌘ + wheel, or a pinch (two fingers on a touch screen, or on a trackpad), zooms around the pointer; one finger drawn sideways on a touch screen pans; a sideways swipe or Shift + wheel moves; the buttons, the
  slider and the ideogram as on an array's panel. These gestures do not reach the page (no page zoom); a plain
  vertical wheel scrolls the page, as over the call window. Over a scan patient's whole genome, its chromosome view,
  the reconstruction and the reads panels, Ctrl / ⌘ + wheel never zooms the page (the chromosome view and the reads
  panels zoom themselves).
- *Chromosome view.* For a scan made from the index its log-ratio range is its own, **±0.2** by default (presets ±0.2 /
  ±0.5 / ±1 / ±2, kept in the browser); bins beyond are triangles at the edge. The whole genome and the call's bins
  keep the shared range (±1 by default), as do every view of an array patient and of a scan from counted reads.
On the CNVs page a scan patient has its own words, an array's probe file keeps its own: the tab carries *depth scan*
and the bin size (*98 kb bins*; no array format is deduced), the banner reads *Read-depth scan: calls detected by this
page from the read depth; to confirm by another method*, and the export's header gives the scan (source, region, bins,
normalisation, GC correction, sex, noise) and the settings its calls were detected with (*bins >= 5, |mean log2| >= 0.4*).
These minimums are the scan's own, set when scanning: the page's *settings* (*probes ≥*, *|log ratio| ≥*) do not change
them (its popover says so); its sensitivity and the sex do, and the calls are then detected again.
- **GC correction** (*Correct for GC content*, on by default, remembered). The checkbox decides the state a scan
  starts in; on the patient's strip, **GC correction: on | off** then shows the same scan with or without it (log
  ratios, noise, calls, export), without scanning again: the scan's depth bins are kept, the profile is made again
  and the calls detected again (about half a second for the whole genome the first time; a state seen before comes
  back at once). Classes and notes stay on the calls whose coordinates do not change. When the correction cannot be
  applied the switch is off and disabled, with the reason. Fragments of extreme GC content are
  under-represented, each library with its own curve (Benjamini Y, Speed TP. *Nucleic Acids Res* 2012;40(10):e72), so
  the depth follows the GC content: waves along the genome, and GC-rich chromosomes (16, 17, 19, 22, distal 1p) below
  the others when a sample is normalised by its own median. The method is this page's own and stands on published
  principles: each window's count multiplied by the overall median over the median of the windows of the same G+C
  percentage (Yoon S, Xuan Z, Makarov V, Ye K, Sebat J. *Genome Res* 2009;19(9):1586-92); the same factor on 1 kb bins
  of genomes, GC content in 1 % intervals (Garg P, et al. *Am J Hum Genet* 2026, doi:10.1016/j.ajhg.2026.04.013); a
  rolling median of the bins' log2 ratios ordered by GC content (CNVkit: Talevich E, Shain AH, Botton T, Bastian BC.
  *PLoS Comput Biol* 2016;12(4):e1004873).
  - *What is done*, each sample by itself: on its autosomal bins that are kept (not masked, not difficult, with reads
    and a GC value), the median of log2(depth / autosomal median) per 1 % GC class; classes under 100 bins are merged
    with their neighbours (a median of 100 bins errs by an eighth of the noise per bin; one event cannot hold half a
    class); each point is smoothed with its two neighbours; straight lines between the points, flat beyond the first
    and the last. Each bin's depth, chrX and chrY included, is divided by 2^curve(GC) before the normalisation. With
    reference samples, the sample and each reference are corrected by their own curve before the ratio. The sex is
    still guessed from the uncorrected depth.
  - *GC content*: G+C over A+C+G+T of the reference sequence in cells of 16,384 bp (the BAI grid), embedded in the page
    for GRCh38 (Broad `Homo_sapiens_assembly38.fasta`) and GRCh37 (Broad `Homo_sapiens_assembly19.fasta`, b37). A bin
    is the length-weighted mean of its cells; a bin off the grid (CRAM slices, counted reads) takes its two edge cells
    for their share of length. A bin with reads but under half of it sequenced in the reference has no value: left
    out, counted in the header. A bin without any read stays at 0 whatever its GC value: a homozygous deletion reads
    as without the correction (the floor against a reference).
  - *Said on the strip and in the header* (tab tooltip, bins table, export), never silent: the switch *on*; *off*;
    or *not applied* in amber (switch disabled), its reason in the tooltip and the ⓘ, in two cases: a
    curve of under 5 points (500 bins) in the sample or in any reference, as a scan of very large bins; or a file
    whose header gives chr1–22, X or Y another length than the table's (*the file's chr1 is 249,250,621 bp, the GRCh38
    table's 248,956,422: not the same assembly*; chromosomes absent from the file are ignored; a header that cannot be
    read stops nothing). The sample and every reference are corrected, or none is. And the noise per bin, *0.094
    (0.114 before GC correction)*.
  - *The curve's figures* (the ⓘ beside the switch, with a small plot of the curve, flat ends dashed; and the
    line *GC curve* of the bins table and of the export): points, GC range, bins behind the fit, lowest and highest
    value of the curve (log2), bins beyond its ends (held flat), bins without GC value, bin size against the table's
    cells (flagged when smaller than a cell or off the grid: GC approximate), the table and the settings (classes of
    1 %, 100 bins, 5 points). To read: they reject nothing.
  - *Limits.* A correction per bin of a bias that acts per fragment, on GC content alone: not QDNAseq's method (a LOESS
    surface of the counts on GC content and mappability, Scheinin I et al. *Genome Res* 2014;24(12):2022-32).
    Mappability is not modelled: it is handled by leaving out masked bands, segmental duplications and the blacklist.
    With the index, the depth is the bytes of compressed reads per bin (indexcov's method), so the curve also absorbs
    what compression owes to sequence composition; *The reads, counted* gives exact counts. Large or many CNVs can
    pull the curve (its medians resist isolated ones). Validated on a synthetic genome only so far. It
    removes the GC-related part only, not replication timing nor the other biases of a protocol: a reference sample of
    the same protocol, or several, remains better. The most GC-poor and GC-rich bins (50 to 100 at each end) lie beyond
    the curve's end points and can stay under-corrected. One curve for the whole genome, a chromosome is never centred
    on itself: a trisomy keeps its level (a trisomy of a GC-rich chromosome fills part of the top classes and reads
    slightly low: +0.55 for +0.58 on simulated bins).
  - *On a simulated genome* (invented reads over GRCh38, their density following the GC table through a curve falling
    on both sides of 42 % GC; 98 kb bins from the BAI, own median, 5 bins, |log2| 0.4): 56 calls without the
    correction, 53 of them false, mostly losses on chr16, 17, 19, 22 and at GC-rich chromosome ends; 4 with it: the
    planted 2 Mb loss (−0.95), 3 Mb gain (+0.53) and trisomy 21 (+0.56), and one false 688 kb loss at the GC-rich end
    of 16p (−0.46). Noise per bin 0.114, then 0.094.
- **Reads at the call.** A track under the call's bins, for a patient made by a scan (a patient from imported files
  has none): the depth, and the junctions the reads show as arcs, with the viewer's own evidence (split reads,
  discordant pairs; every read counts, as in the viewer by default).
  - *What is loaded.* Only what the call needs: the call with its margins when that is 300 kb or less; else two windows,
    one around each end of the call, each ± 1.5 bins (10 kb at least, 250 kb wide at most; two windows closer than the
    reader's own gap, 100 kb or a window's width, are read as one). A call's ends are known to ± one bin, so the
    breakpoints lie in these windows. Files of this computer are read when the call is clicked; for a file at a URL
    the button says how much there is to download, by the index (*Load reads (≈ 45 MB to download)*), and reads it
    when clicked. Another call clicked stops the reading; what was read is kept until the page is closed.
  - *Depth over the whole call.* Where no read was loaded, the depth comes from the index, in a lighter tint (*depth
    from the index*): the bytes of reads in each bin of the index (16 kb for a BAI; a CRAM's slices), no read decoded.
    It is put on the same × axis as the counted depth by the windows read: the mean depth counted there divided by
    the mean index value there. An estimate, not counted reads (its tooltip says so). An index that gives no depth
    (a .csi) leaves that part hatched, with the reason.
  - *Load all reads* reads the call whole, with its margins (250 kb on each side at most): counted depth everywhere
    and the junctions of the whole call. The button gives the size by the index; it is offered up to 250 MB of reads
    and 5 Mb (the reader's largest window), and says why when it is not. Never run by itself.
  - *Drawing.* Arcs join the two ends of a junction, from one window to the other when need be: red deletion-type, green
    tandem duplication-type, blue inversion; the number is the split reads plus the discordant pairs behind the arc
    (3 or more shown, 1 or more for a shallow scan; ends 1 kb or more apart); dashed when pairs alone carry it (ends
    within an insert size). Marks under the arcs: clipped reads not placed, mates or split reads on another chromosome.
    Tooltips give the class, the coordinates, the size and the counts.
  - *Breakpoints from the reads.* Under the track: among the junctions of the call's type (loss: deletion-type; gain:
    tandem duplication-type) whose two ends each lie within 1.5 bins of the call's ends, the best supported, with its
    coordinates, size and counts, and a *copy* button. Shown only: the call keeps its coordinates, copies, ISCN and
    class. *No junction found* is common and says little by itself: ends in repeats or segmental duplications, a gain
    not in tandem (inserted elsewhere), too few reads across the junction (a shallow scan rarely shows one), ends
    outside the windows read. A junction of the call's type with one end only near the call's is named beside (a call
    cut short by its bins, or another event). Evidence for the reviewer, to check in the reads below.
  - *Reconstruction from the junctions.* Under the breakpoints, when the reads show a junction with an end within
    1.5 bins of one of the call's ends. One line by default: the rebuilt chromosome, what is lost or gained, the
    verdict of the read depth, *Open in the SV browser*; *details ▸* opens the rest (opened by itself when the depth
    does not fit, when there is a choice of junctions, or on a warning). In the details: the junctions are listed with a tick box each (any class: deletion-type, tandem
    duplication-type, inversion; the one that gives the breakpoints is ticked at first; a junction with an end outside
    the reads loaded waits for *Load all reads*). Those ticked are given to the SV browser's model: they cut the
    stretch read into segments A, B, C…, the rebuilt chromosome is written as a path (*der(20) = A · C*, *der(21) =
    A · B · B · C*), and a table gives per segment its position, its place on the rebuilt chromosome (kept, lost,
    2 times, inverted), the copies expected, the copies observed ± their standard error, the bases the depth was
    measured on, and whether it fits. The copies observed come from the counted depth of the reads loaded (bins of
    1 kb at most, 300 bp left out at each breakpoint) over the median depth of the two flanks, taken as 2 copies (1 on
    a male's X and Y); while only the ends are loaded, a segment is measured on its part that was read. *Fits*:
    observed and expected within 0.25 copy or 3 standard errors. *on one copy of the chromosome / each copy* changes
    the copies expected only. *Open in the SV browser* gives the event to the SV browser's search box as an HGVS
    description built on the breakpoints from the reads (several junctions ticked: the allele form, when they do not
    overlap). No junction: no reconstruction, the line says so with the possible reasons. Shown only: the call
    keeps its coordinates, copies, ISCN, class and priority.
  - *Reads at the two ends.* Under the reconstruction, two panels of the reads viewer itself, side by side on a wide
    screen: the alignments on 3 kb around each end of the call (centred on the breakpoint the reads give; without
    one, on the call's end, known to ± one bin), with the split reads and their clipped part, the discordant pairs
    coloured by orientation, and the viewer's own arcs and coverage. Each panel zooms and moves on its own (⊖ ⊕ ← →,
    *centre*; drag, Ctrl + wheel) and reads only its window; *viewer ›* leaves for the full viewer on that window.
    Shown by itself for files of this computer (*hide* is remembered); for a file at a URL, *Show the reads* says
    how much there is to download first.
  - *Words.* A scan patient's table, filters, call card and plots say *bins* where an array patient's say *probes*
    (*bins ≥*, the *Bins* column, *Log ratio (bins)*, *show bins*, *bin calls*); with patients of both kinds in *All
    patients*: *probes / bins*. The exported file keeps the column name *#Probes*, which the page reads back.
- **Specificity.** Two things keep the false calls of read depth away, both measured on GIAB HG002 (60×, whole genome):
  - *Leave out segmental duplications and the ENCODE blacklist* (on by default): a bin half covered or more by the
    UCSC `genomicSuperDups` track (1 kb or more at 90 % identity, Bailey JA et al., *Science* 2002) or `encBlacklist`
    (Amemiya HM et al., *Sci Rep* 2019) is left out; reads map there ambiguously and the depth follows the paralogues'
    copies. About 3,400 of 31,000 bins.
  - *Calls* need a number of consecutive bins in one CBS segment (*Calls ≥ n consecutive bins*, 2 to 100, 5 by default,
    remembered; the smallest call it allows is shown beside it) and a mean |log2| of 0.3 against a reference sample,
    0.4 against the sample's own median (an array's 0.25): with the index, bins are not independent probes (the waves
    of GC and mappability span several). A one-copy loss (−1) or gain (+0.58) passes; a mosaic under about 40 % does
    not. Fewer bins see smaller events and give more false calls: on a simulated 0.1× genome in 20 kb bins, 3 bins
    added an 80 kb false loss to the three planted events, 5 and 15 bins found these alone. A scan asking for fewer
    bins than the table's *probes ≥* filter (*bins ≥* for a scan patient) lowers it, so that its calls are listed.
  - HG002: 76 calls before (own median, array settings), 39 with the call settings, 2 with the mask; against HG001,
    26, 13, then 1 (IGL, 22q11.22, the cell lines' own rearrangement).
  - Recurrent CNVs between duplications stay seen, as their unique sequence is kept: the 22q11.2 (LCR22A–D), 7q11.23,
    15q13.3 deletions and the 16p11.2 (BP4–BP5) and 17p12 duplications planted in HG002's depth were all called, with
    and without the mask, against its own median or HG001; the mask trims their ends to the unique sequence.
- **Check with reads (MAPQ ≥ 20).** The index counts every read, multi-mapping ones too, and knows no mapping quality.
  The check reads each call's own reads: 8 windows of 2 kb inside it and 4 on each side (in a flank half as long as the
  call, 100 kb to 2 Mb, out of masked stretches), counting the reads of MAPQ 20 or more.
  - *The change and its z-score*: each window's log2 count (over the reference samples' in the same window, when the
    scan has one); the change is the mean inside minus the mean in the flanks, its standard error from the windows'
    own spread (Welch), never under the reads' Poisson error; z is the change over its standard error.
  - *Verdict*, in the call's note (a note of yours is kept; exported with the calls), with the change ± its error and z:
    *confirmed* when the change goes the call's way by half a copy or more (log2 −0.42 for a loss, +0.32 for a gain;
    a male's X: −1 / +0.58) and |z| is 3 or more; *uncertain* when it is that large but the windows disagree too much;
    *not confirmed*; *low mappability* when under half of the reads inside map uniquely; *no reads* when there is no
    read inside and no reference (a gap or heterochromatin as much as a homozygous deletion).
  - *By itself*: after a scan against a reference sample, when *Check the calls with their reads when done* is ticked
    (the default, remembered), the check runs as soon as the calls are made, for files of this computer, and from URLs
    when there are 300 MB or less to download; else the button says how much (*Check with reads (≈ 705 MB to
    download)*; a window is counted as a BAI's 16 kb tile at the file's bytes per bp, a CRAM's median slice). Without a reference it never runs by itself (below).
  - *Measured* (GIAB HG002, 60×; HG001, 300×; 29 stretches of 500 kb of unique sequence): the z-scores have a
    standard deviation of 1.10 alone and 0.99 against HG001, and none reached 3 (the largest 2.35 and 2.51). One-copy
    changes put in the same windows' reads were confirmed: a loss 29 of 29 alone and against HG001, a gain 27 and 29
    of 29; a 50 % mosaic loss 16 and 19 of 29. HG002's call against HG001 with the mask (IGL, 22q11.22): confirmed,
    log2 +0.86 ± 0.13, z +6.5, by itself in 11 s and 63 MB from URLs.
  - *Without a reference the check is not independent of the scan*: it compares the call with its flanks in the same
    sample, so a stretch whose depth differs from its flanks in every genome (segmental duplications, pericentromeric
    repeats) is "confirmed" too: 30 of HG002's 39 calls on its own median without the mask, nearly all such stretches.
    It then tells that the depth change is in the reads of good mapping quality (not an artefact of the index), and the
    panel says so. Against a reference sample the flanks' differences cancel.
  - *Download and time*: about 15 MB per call and sample at 60× from a URL (39 calls: 210 s and 705 MB), 0.4 s per call once read
    (the speed of a local file). It tells whether the difference is in the reads, not whether it is pathogenic or
    polymorphic.
- **Depth from the reads (shallow sequencing).** *Depth from: The reads, counted* decodes every read and counts it
  where it starts, in bins of the size given (*bins … kb*, 1 to 10,000 kb; 100 kb by default), with a mapping quality
  of the value given or more (*MAPQ ≥*, 20 by default); duplicates, QC failures, secondary and supplementary records
  are left out, as QDNAseq counts low-pass genomes (Scheinin I et al., *Genome Res* 2014;24:2022-32). Exact counts and
  independent bins of any size, for 0.1–2× genomes (NIPT-like or CNV-seq libraries), whose index says little: a BGZF
  block holds hundreds of kb of reads at 0.1×.
  - The whole genome is counted even when one chromosome is shown: the other chromosomes give its level (a trisomy
    stays at +0.58) and the sex. The size of the reads, from the indexes, is shown before scanning (*n MB of reads to
    decode*);
    past 4 GB it is not shallow sequencing and the index scan is the way.
  - Normalisation, masks, calls and the CNVs view are the index scan's. The read check is not offered: the
    counts are the reads' already, with their mapping quality.
  - Measured on two simulated 0.1× GRCh38 genomes (2 million reads each, 5 % of MAPQ 0): a male patient with a trisomy
    21, a 22q11.2 deletion (2.55 Mb) and a 7q11.23 duplication (1.42 Mb), and a female reference. In 100 kb bins, on
    its own median: the three found (log2 +0.58, −1.04, +0.51), nothing else; against the reference (noise 0.26
    instead of 0.18, two samples' counts): trisomy and deletion found, the duplication not. chr21 alone in 50 kb bins:
    the trisomy (+0.55); chr22 alone in 20 kb bins: the deletion (−1.18). 4–5 s for both genomes.
- **From the index alone**, no read decoded, the method of indexcov (Pedersen BS et al., *GigaScience* 2017;6:1-6): a
  BAI's linear index gives the file offset of the first read of each 16 kb window, so the compressed bytes of each
  window's reads. That offset is a BGZF block and a place inside it once inflated: both are used, the place inside at the
  file's compressed bytes per inflated byte (from 24 of its blocks' headers), so a window is measured to the byte rather
  than rounded to whole blocks (≈ 20 of them a 16 kb window at 30×: rounding added 2.7 % of error per window on a
  simulated 30× genome, 0.2 % now, as noisy as the exact read count). The bytes become **reads** with the number of mapped
  reads the BAI keeps for each chromosome (indexcov's normalisation: the same whatever the reads' length, qualities or
  compression), when every chromosome has it. A CRAI lists the slices, which hold a fixed number of reads (10,000 by default), so the slices per bp
  are the depth (their bytes follow how well the bases and qualities compress: on a 30× CRAM, a noise of 0.16 log2 per
  98 kb bin by bytes against 0.02 by slices). A 30× or 60× genome takes about 2 s, from disk or from a URL. A CSI index
  has no linear index: index the BAM as `.bai` (`samtools index -b`).
- **Bins**: 16 kb on one chromosome, **33 kb** over the genome (two windows, 32,768 bp: about 94,000 bins), for a BAM; a CRAM's are at least twice its median
  slice span (about 100 kb at 30×), as a bin smaller than a slice shares its reads with the next one.
- **Normalise**: by the sample's own autosomal median, or by another loaded sample at the same bins, or the median of
  all the others. Samples of the same protocol cancel the waves of GC content and mappability and the segmental
  duplications, as the reference of a CNV caller does (CNVkit, Talevich E et al. *PLoS Comput Biol* 2016). On GIAB
  HG002 (60×) against HG001: 21 calls, against 76 on its own median. (measured with the former 98 kb bins of whole blocks). On the same pair, the noise
  per bin (log2): 0.037 at 98 kb by whole blocks, 0.025 at 98 kb and 0.033 at 33 kb to the byte on its own median;
  against HG001, 0.016 at 98 kb by whole blocks, 0.023 at 33 kb to the byte — far under the calls' 0.3. A call of 5 bins
  is ≈ 160 kb, against ≈ 490 kb before. HG002 against HG001 with today's calling, default settings: 1 call at 98 kb (the
  22q11.22 immunoglobulin lambda locus, a rearrangement of the cell line), 5 at 33 kb — the same, the 14q32.33
  immunoglobulin heavy-chain locus (393 kb, the same kind), an 8p11.22 duplication (164 kb, a common polymorphism in DGV),
  a mosaic loss in Yq11.223 (AZFc, segmental duplications) and an 18q23 loss (262 kb, 2 % in DGV). A chromosome whose first
  windows hold no read (chrY, the acrocentrics' short arms) has offset 0 in them, not a place in the file: they count no
  bytes.
- **Sex**: from the depth of chrX against the autosomes (under 0.75: one X), or chosen. A male's X and Y outside the PARs
  are doubled, so that a normal male X lies at 0 as with a sex-matched array reference, and the copies read one copy as
  normal. chrY is compared with male references only (none: the sample's own median), and left out for a female.
- **Left out**: the bands `acen`, `gvar` and `stalk` of the UCSC cytobands (centromeres, heterochromatin, acrocentric
  arms), the PARs, bins without reads (without a reference: a gap cannot be told from a homozygous deletion), bins
  where the reference has none. A bin without reads inside a covered stretch, against a reference, is taken as −4.
- **Limits**: an estimate. One-copy changes over 5 bins or more are seen (about 80 kb on one chromosome, 500 kb over the
  genome); a CNV lying within a segmental duplication is left out with the mask (keep them to see it);
  lymphoblastoid lines show their immunoglobulin and T-cell receptor loci (2p11.2, 14q11.2, 14q32.33, 22q11.22). An
  RNA-seq sample's depth is expression, not copy number. Calls to confirm by the reads in the viewer, or another method.

**Whole genome.** Under the table, where the call's window stands, the *Whole genome* panel shows one patient (the tab's;
in *All patients* a patient list in the panel): chromosomes 1-22, X, Y, sizes from their GRCh37 lengths, every probe
drawn as one mark per pixel cell (same colours as the probe panel, the log-ratio range of the probe panel, a probe beyond
it a triangle at the edge), the median of each pixel line as a dark blue line (the only line drawn when *show probes* is off; in *vertical*, the range
buttons stand at the foot of the first column, by the log-ratio axis), the patient's calls listed by the filters
(loss red, gain blue) and its probe calls (purple) as bars. *horizontal*: the chromosomes side by side, the bars above.
*vertical* (as CytoGenomics' genome view): one column per chromosome, position going down from pter, heights from the
lengths, log ratio across (−range left, + right), the bars beside each column; one row, or two when the panel is narrower
than 1,000 px; the layout is kept in the browser. A male's X and Y lie near −1: not normalised. A click on a call bar opens the call; on a chromosome elsewhere
opens it in the panel, always horizontal and drawn as the call's probe panel is (the same code: every probe as a dot, the
moving median of 3 / 7 / 15 probes (3 by default, one setting for every probe plot), the probe-call segments, ⊖ ⊕ ← →, slider, drag, Ctrl / ⌘ + wheel), with the call bars above
the plot and the chromosome's **ideogram** under it (the SV browser's bands and colours, band names where they fit, the
centromere marked *cen*, the window boxed: a click or a drag on it moves the window; the call's probe panel has one too,
the window boxed in grey and the call itself drawn inside it in its colour, red loss, blue gain, marked by a triangle);
← → beside the name for the neighbours, *whole genome* back; a click on a call bar opens the call as its row
does. Hovering gives a probe's name, position and log ratio, or a call's characteristics. A patient
without a probe file (an interval table, a BED, a VCF, the examples) gets a short panel instead: its listed calls as
bars over the chromosomes drawn to scale, a click on a bar opening the call; no log-ratio axis, range or layout, no
chromosome view. Without a probe file there is also no probe panel, no *Probe calls* line and no DLRS; a table column the
files leave empty (*Probes*, *Log R* for a BED) and the minimum of probes, when no file gives a count, are not shown. Once a call is opened the panel folds to a strip *▸ Whole genome — patient*;
opened again, it folds the call's window into a strip *▸ Call — …* in turn (one of the two at a time). The page's **ⓘ Methods** card (the last element of the page)
describes the methods (DLRS, probe calls, copy number, mosaic, ISCN, this view; the disclaimer first) in sections,
saying, when no probe file is loaded, that the probe methods do not apply.

**Compare patients (stacked, trio).** With two patients or more, a tab **Compare** beside *All* compares them, as IGV
stacks its samples, each patient in **its own colour** (neutral hues, none read as a sex). Its bar, **above the
calls**, chooses *stacked* (the patients picked, up to 8, one 8-array slide, on one genome build; none until picked)
or *trio* (an **index**, a **mother**, a **father**). The **calls table** then lists the compared patients' calls (the
patient's name in its colour); in a trio, the **index's calls** alone, its first column **Inheritance**: each call
matched against all the calls of each parent (same type, same chromosome, reciprocal overlap ≥ 70 %, as the series
counts; the overlaps in its tooltip): *in both parents*, *from the mother*, *from the father*, or *de novo?* when in
neither (the bar counts them). A **duo** (one parent chosen, the other left on —): a call not in that parent reads
*not in the mother (father not tested)*, or the other way round, never *de novo?*. The **Whole genome** panel opens on the compared patients: **each one's own whole
genome, as its tab shows it** (every probe / bin, its legend, *horizontal* or *vertical*), one under the other in a
frame of its colour, its role, sex as declared (♀ / ♂), name, kind and noise (DLRS or bin noise) above it; **grouped** sums each patient up in
one strip (*vertical*: a column side by side in each chromosome), each pixel the mean log ratio of its probes / bins
there, its calls as bars. A chromosome clicked in any of them opens in all of them on **one shared window** (drag,
Ctrl / ⌘ + wheel and the buttons move them all). A **call clicked in the table** opens the **call window** (the genome
folds, as for one patient): under the call's own plot, the plot of each other patient compared, on the same window as
the genes below. Calls-only patients (no probe file) show their calls as bars. *de novo?* is a question, not a
verdict: a call the parents' files miss (too few probes there, a lower quality) can be inherited all the same; look at
their plots. *All* or a patient's tab leaves the comparison (its choices are kept for the page's session); **reset**,
on its bar, drops the patients picked and the trio's roles.

**Series.** With several patients in the series, the *Series* column counts, for each call, the patients having a call of the same type on the same
chromosome with a reciprocal overlap of at least 70 %, **this one included** (every call of every patient counts, whatever the tab and the minimums):
*2/4* = this patient and 1 other, of 4 patients; the tooltip and the call's detail name the others with their overlap. The series is every patient seen
since the page was emptied: a patient closed **stays in it** (marked *closed*; the count does not fall), a patient added joins it; *recount from the loaded
patients* (in the call's detail, when one was closed) or **Clear** counts again from the patients loaded only. The *series* filter (in the *Filters* chip) compares the number of **other** patients carrying the call
to a value: *any*, *=*, *≥*, *≤*, *>*, *<* and a number (*= 0*: in no other patient; *≥ 2*: in at least 2 others). Not written to the export.
A sample name loaded twice (trimmed, any case) is one patient: never its own recurrence, and the import question says so (*26X0001 loaded twice (file A, file B)*).

- **AChro-Puce**: the recurrent CNVs of the network's sheets matched as in the SV browser (their GRCh37 coordinates, or
  their critical genes); a region the sheets place by its gene only (2p16.3, NRXN1) is matched when the call takes exons
  of that gene.
- **ClinGen dosage regions**: the curated recurrent regions of the ClinGen dosage track (ISCA-… ids: 17p12 HNPP/CMT1A, MECP2, ...) the call overlaps are listed with the share of each region it covers; a call holding a whole region of score 3 is HIGH (ACMG/ClinGen 2A; a region whose ends are the call's counts as whole), 80-99 % of it MODERATE (*partial overlap (2B): check the critical region / causative gene is included*, as 2B scores 0 when they are not); a score-2 region 80 % covered or more is MODERATE; a smaller overlap is only listed as LOW. The SV browser is unchanged.
- **ClinGen recurrent CNVs (list v2.0)**, in the call's detail: the regions of ClinGen's recurrent CNV list sharing
  half of the call and half of themselves at least, with the share of each (of the region, of the call; *PIEV* when
  AChro-Puce classes that type of CNV of the region a susceptibility CNV), and whether each end of the call lies in a
  breakpoint / LCR segment of the list (within 50 kb, as arrays have few probes inside LCRs): *Ends in LCR22A and
  LCR22D: consistent with an LCR-mediated recurrent CNV*, one end only, or neither. Not a priority rule.
- **DGV Gold**: a medallion after the type when a population CNV of DGV Gold of the same type (or of both types)
  shares 80 % of the call or more (the common stretch over the call's length, with the record's inner or outer extent,
  the one sharing more; a call wholly inside a DGV CNV shares 100 %), or lies inside the call whatever its share. One
  medallion per way they lie, with the best share and how many: the call inside a DGV CNV, the call holding one (at any
  share), or the two overlapping on one side; each record's frequency,
  samples and studies in its tooltip and under the row. It does not change the priority.
- **Position tag** (Band cell): *ter* when the call starts or ends within 500 kb of a chromosome end (arrays have no probes in the telomeric repeats), *arm* when it covers 90 % of an arm or more, *chr* for 90 % of both arms (an acrocentric's q arm alone); the cytobands come over the network, nothing is shown before. A patient with a terminal loss and a terminal gain (each of 500 kb or more: small subtelomeric calls are common) on different chromosome ends gets a **possible** derivative of an unbalanced translocation hint on both calls (same chromosome, opposite ends: possible recombinant of a pericentric inversion; a gain adjacent to a terminal loss: possible inverted duplication-deletion), to check by parental karyotype / FISH. It does not change the priority.
- **Lab benign CNVs (BED)…** (header bar): the laboratory's list of benign CNVs (chrom, start 0-based, end, optional name that may say del / dup / loss / gain, else the entry applies to both types; other columns ignored, `chr` optional, `track` / `browser` / `#` lines skipped; the chip says how many lines were read and skipped). It is a laboratory reference, not patient data: it is kept in this browser (localStorage, unless above ~2 MB; × removes it) for the next sessions. A call sharing 80 % of itself with an entry of its type gets a grey-violet *lab benign* tag (entry and share in the tooltip and the detail), a *lab list* filter, and, if unclassified, a **→ Benign?** button that sets the class on click: a suggestion only, never applied by itself, and the priority is unchanged.
- **Genes**: the RefSeq NM_ genes of the interval (UCSC `ncbiRefSeqCurated`). The file's *Gene Name* is used only when
  they cannot be read, and the cell then says *file*. For a gene the call cuts, the detail's *In the call* cell reads
  the principal transcript taking the call's first and last probes as breakpoints (theoretical: the true ones lie
  between probes): the exons wholly inside (*exons 45–50 of 79*), a breakpoint inside an exon (frame undetermined), the
  frame of an intragenic loss or tandem gain from the coding bases inside (*in frame* / *out of frame*, *start / stop
  codon lost*, *non-coding exons (UTR)*), the 5′ or 3′ part of a gene the call reaches past (truncated, or a partial
  copy), or *intronic (between exons N and N+1)*; the transcript and coding bases are in its tooltip. It does not change the priority.
- **PanelApp**: every gene of the call is asked of PanelApp (Genomics England, every panel; up to 1,000 genes per call,
  25 genes a request, one request at a time, as PanelApp refuses bursts; a batch not answered is asked again twice),
  then listed by its best rating, green first (with their modes of inheritance:
  AD, AR, AD/AR, XLR, XLD), then amber, then red (counted).
- **Dosage**: the ClinGen haploinsufficiency (losses) or triplosensitivity (gains) scores of 3 and 2, and the lowest
  gnomAD LOEUF (v2.1.1 on GRCh37).
- **CNV groups**: when several calls of one patient, all losses or all gains, together cover a whole chromosome arm or
  a whole chromosome (≥ 90 % of the arm's probes when the patient has a probe file; without one, ≥ 90 % of the arm's
  length outside the centromere, heterochromatin (`gvar`), stalks, the acrocentric p arms and the PARs; small gaps between calls tolerated), they are shown as one outlined block: a summary row (the span,
  the probes and the mean log ratio weighted by probes, calls nested inside a larger one listed but not counted twice,
  the copies and mosaic fraction, the arms covered, the ISCN such as `arr[GRCh37] (8)x3[0.29]` or an arm by its
  bands) with a **suggestion** in words (*trisomy 8*, *mosaic trisomy 8 (~29 %)*, *partial monosomy 4p*; on X and Y
  read against the sex given, a sex mismatch with the reference named: a female's whole-X loss near −0.9 reads
  *monosomy X (45,X) — or a sex mismatch*, a male's whole-X gain *XXY?*; a male's whole-X loss near −0.9, or his Y far
  above 0, is what a normal male gives against a female reference: the group and its calls then show *x1 = normal male
  (female reference?)*, a *female ref.?* tag, no mosaic fraction and no ISCN, since those assume a sex-matched reference), then its calls as usual rows. The group has
  its own class and note (**→ calls** gives the class to its calls); a classified group replaces its calls in the
  patient's ISCN. **ungroup** splits it back for this session (**group** restores it). Sorting and filters keep its
  calls together; it is shown when one of them passes. The whole genome outlines its bars. The export adds a column
  *CNV group (Sashimi viewer)* to each call of a group (VCF: INFO `CGH_GROUP`). A suggestion, never a class.
- **Priority**, a proposal for the order of review, not a class: **HIGH**, **MODERATE**, **LOW** or *none*, the highest
  level among the rules the call meets (listed under the table and in `src/components/sashimi/cnvScore.ts`). It is a
  prioritisation score for the review, not a clinical interpretation nor a variant classification: a CNV's class does
  not depend on the patient's sex or referral, only its priority for this patient does (an X-linked recessive gene:
  HIGH in a male, MODERATE in a female carrier). Losses:
  HIGH for exons of a gene with a ClinGen HI score of 3 (the whole gene, its 5′ coding end, or coding exons beyond the
  last one: 2A / 2C-1 / 2D-4; when only its UTR exons (2C-2 / 2D-1) or only its last exon (2D-2 / 2D-3) are lost, from
  the exons of its principal transcript, MODERATE, also for the PanelApp rule below; genes read from the file only stay HIGH), of a PanelApp green gene with a monoallelic mode that is
  haploinsufficient (ClinGen HI 2 or 3) or LoF-intolerant (else MODERATE: its disease may not come from a loss), both copies
  (x0) of a green biallelic gene, a green X-linked recessive gene lost in a male (or x0), an AChro-Puce recurrent
  deletion of class 5 or 4, or 35 protein-coding genes or more; MODERATE for an HI score of 2, a LoF-intolerant gene
  (LOEUF under the threshold recommended by the gnomAD documentation: < 0.35 in v2.1.1, < 0.45 in v4; or pLI ≥ 0.9; losses only; the LOEUF metric itself: Karczewski et al., Nature 2020), one copy of a green biallelic gene (look for a
  second variant), one copy of a green X-linked recessive gene in a female or when the sex is not given, a green gene without a mode
  or an amber monoallelic one, a PIEV region, 25 to 34 genes, or more than 1 Mb (the size alone, below); LOW for other exons lost, genes cut without an exon,
  or an AChro-Puce region of class 3, 2 or 1 (said, never lowering a higher level).
  Gains: HIGH for a whole gene with a TS score of 3, an AChro-Puce duplication of class 5 or 4, or 50 genes or more;
  MODERATE for a TS score of 2, a breakpoint inside an HI 3 or green monoallelic gene, a PIEV region, 35 to 49 genes,
  or more than 1 Mb;
  LOW otherwise (an AChro-Puce region of class 3, 2 or 1 included). A call meeting no HIGH or MODERATE rule is LOW.
  **Size alone** (losses and gains): a call of more than 1 Mb is MODERATE by its size, never HIGH (*more than 1 Mb: a
  minor argument*; AChro-Puce guidelines: size is a minor evidence; one major and two minor, or two major, are needed
  for class 4). **No protein-coding gene**: when RefSeq's genes were read and none lies in the call, the call is LOW
  whatever its size (*no protein-coding gene*: ACMG/ClinGen 1B; AChro-Puce: gene content, an argument towards class 2),
  and the size rule does not raise it; a higher rule it meets (a ClinGen dosage region, an AChro-Puce sheet) still
  applies, the no-gene reason then listed without lowering the level. When the genes could not be read (the source
  failed, or the file's gene names only), they are unknown, not none: the size rule gives MODERATE and the badge is
  incomplete. AChro-Puce guidelines: Pebrel-Richard C, Kuentz P, Tabet AC, et al. French Guidelines of the AchroPuce Network for the Interpretation and Reporting of Constitutional Copy Number Variants. Clin Genet 2025. doi:10.1111/cge.70027 (its Table 1: classification evidences; Table 2: coordinates of recurrent
  CNVs, GRCh37 and GRCh38). The evidence is weighed as in the ACMG / ClinGen technical standards for CNVs (Riggs et al., Genet
  Med 2020;22:245-57, sections 1 to 3). A dashed badge with *?* is incomplete: a source did not answer, or PanelApp
  is still being asked.
**Retry.** A source that did not answer (RefSeq genes, PanelApp per gene, ClinGen dosage / regions and gnomAD, DGV Gold, cytogenetic bands; an unexpected error included) shows **↻ retry (n)** in its column's header (Genes, PanelApp, Dosage, Type for DGV Gold, Band), n the listed calls (PanelApp: genes) of the patient to ask again: in *All patients* it opens one button per patient. Only those sources are asked again for those calls (PanelApp 25 genes a request); genes read again bring their dosage, exons, AChro-Puce and PanelApp along. The call's detail lists each *Not available* source with its own *retry*; the *?* goes once every source has answered.

Click a row (↑ ↓ for the next one; click it again to fold its detail): its genes are listed under it, PanelApp green first, then amber, then red (whole
or cut, HI, TS, LOEUF and pLI, PanelApp rating, modes and diseases) with the rules it meets and the AChro-Puce regions it matches, and the call is drawn below
as `DEL` / `DUP` on the file's build (a file stating no build is read as GRCh37), in the SV browser's own browser with
its tracks (genes on the rebuilt chromosome, DGV Gold, ClinVar SV / SNV, AChro-Puce, PanelApp, and **ClinGen CNV
regions**; the same browser as the SV browser's and the SV cartoon's, the event shaded through the tracks in all three).
**ClinVar SV** (in every browser): with an event of losses or gains, only the pathogenic / likely pathogenic ClinVar SVs
that are the same event are drawn: same type (a loss for a loss, a gain for a gain) and a reciprocal overlap of 50 % or
more (the shared part at least half of each); *matching (n/m)* beside the track name shows all m, and back.
**ClinGen CNV regions** (its own toggle, on by default here as in the SV browser and the SV cartoon, beside the PanelApp CNV regions): the ClinGen dosage regions
scored HI 3 (red) or TS 3 (blue; both: half and half), click one for its ClinGen page; folded by default; *▸ show recurrent CNVs / LCRs* under them adds the regions of the ClinGen recurrent
CNV list v2.0 (hatched orange) and its breakpoint / LCR segments (thin grey, named: BP1-BP4, LCR22A-H, ...), so one sees
whether a call's ends fall in the expected LCRs; a *PIEV* tag (*PIEV del* / *PIEV dup* when one type only) on a region
AChro-Puce classes PIEV (≥ 80 % reciprocal overlap with the sheet's coordinates, same type), to tell susceptibility
regions (15q11.2 BP1-BP2, 1q21.1, 16p11.2, 15q13.3) from high-penetrance syndromes. Its data are embedded (UCSC tracks
clinGenHaplo / clinGenTriplo and the ClinGen FTP BED files, read 2026-11-20): no request; the priority rules still read
the dosage regions live. A gain is drawn as a
tandem duplication (the array gives the copy number, not where the extra copy lies), a loss of both copies (x0) as
homozygous; the call is shaded through the tracks, its breakpoints in bold, and the card above the browser gives its
array ISCN on one line (see *ISCN* above; the positions alone when there is no band). Each row has its **classification**, from one list: Benign, Likely benign, Uncertain
significance, Likely pathogenic, Pathogenic, PIEV, Male Reference, Female Reference, NS (non significant: recurring
technical artifact / atypical log ratio); a class already written in the file is read into that list when its words are
recognised (*probablement pathogène*, *bénin*, *non significatif*, *témoin féminin*…). The **✎** of a row opens a
**note** on the call. Each row also links to the call's **CNV-Hub** page
(`cnvhub.net/CNV/Result/hg19-chr1-72523846-72667555-loss`, Dijon University Hospital's platform; hg19 only, the address
carries the call's position and type). Classes and notes are kept in the tab only: **Export classified table** writes
each file of the tab back unchanged but for its Classification column (a class the file already had and left as it is
is written as it was, not in the list's words; mixed line endings kept) and a Comment column holding the notes (added
after the last column when the table has none; a BED gets them and the ISCN as three last columns), plus an ISCN column,
named *ISCN (Sashimi viewer)*, when the file has none (a CytoGenomics interval table keeps its own; a VCF: INFO `CGH_ISCN`; read
back, that column is not taken for the file's own ISCN and is rewritten at the next export); the button is marked • while
the patients listed have classes or notes not exported, and closing the tab with any not exported asks first.
With several files in the tab, the button opens a list: one **export** per file (one download, its patients marked exported) and **export all**, one file after another a moment apart, each marked as its download starts (the browser may ask to allow several downloads).

## Reads, haplotypes and phasing

**Reads track**: mismatches, indels and splice gaps, IGV-style, up to the *window ≤* width; up to 2,500 reads per
track, sampled evenly (*downsampled, zoom in for all*). **Consensus** (on) draws mismatches and indels only at called
sites; indels ≥ 50 bp are always drawn. Lower *min VAF* or turn *Consensus* off for changes in few reads (RNA editing,
subclonal variants).
- **Pairs** share a row. Discordant pairs, on DNA: green ← → (duplication type), red → ← far apart (deletion type),
  blue same strand (inversion type); amber: mate on another chromosome or pair not proper (the only class on RNA).
- **Clipped** draws soft-clipped bases, dimmed where they match the reference, and joins the parts of a split read on
  one row; **Inserted** writes inserted bases. **Click a read** for its clipped and inserted sequences, its other
  parts, and *Fetch from the primary record* for a supplementary one. **Click a soft-clip pill** for a consensus to
  paste into BLAT.
- While you drag or zoom, the reads are packed once over a stretch twice the view's width and slide with it; the
  header, the height and the variant sites stay those of the view where it started. They are packed again for the
  view itself as soon as it stops (0.2 s).

**Collapsed** folds the reads (up to 40,000 decoded, in the background):
- *haplotypes: 2 phased*: one consensus row per haplotype and phase set; coloured bases are variants carried by ≥ half
  its reads. **H1 of one phase set is unrelated to H1 of the next.** Sites the two do not split (80/20) are listed on a
  *not split* row (mis-phasing, mosaic, third haplotype, collapsed duplication).
- *phase: HP tags* uses the file's haplotags (untagged reads counted, left out); *phase: reads* phases the window in
  the page (heterozygous sites at 25–75 %, linked by ≥ 2 fragments, ≤ 20 % disagreeing; a read and its mate are one
  fragment).
- **RNA**: each haplotype row carries its junctions. A junction whose use differs between them (Fisher p < 0.001 and
  ≥ 20 points) is drawn in each haplotype's colour and counted in the header: a splice change **in cis** with that
  haplotype's variant.
- *haplotypes: any*: consensus groups, one per local haplotype × splice pattern; small groups fold into a minor
  bucket; ambiguous rows read `H1|H2 ?`.

**Group** (raw reads): *phased here* (the page's phasing, up to 10,000 reads) or *HP tags*. Each read takes its
**phase set's hue** (HP 1 darker, HP 2 lighter), the same as the variant lanes and methylation.

### Phase with

Cis or trans for two variants (a possible compound heterozygote), or which copy uses a junction (allele-specific
splicing). Click a site, then in **Phase with** type positions separated by `;` (`chr:pos`, `pos`, `chr:pos:A>G`,
`chr:pos:+2`, `1-55051215-G-GA`) and press **Phase**, or **⌖ Pick** and click sites (Esc stops). On RNA, pick a
junction arc or an *IR* label, or type the intron `chr:first-last` (1-based, as STAR's `SJ.out.tab`).
- **Evidence**, in order: the reads holding both sites, joined by name however far apart (long read, spliced read,
  mates, split read); else the haplotags, if both sites share a phase set; else, without haplotags, the reads of the
  stretch between the sites, phased. The verdict names its evidence; haplotags contradicting the reads give *conflicting*.
- **Verdict**: ≥ 3 informative fragments with ≤ 20 % against give **in cis** / **in trans**; more against,
  **conflicting** (mosaic, paralogue, third haplotype, chimeras); fewer, **undetermined**. The LOD is shown, not
  deciding. A site under 25 % VAF counts only the fragments carrying it; over 75 % it is homozygous.
- **Variant × junction**: the junction's usage on each copy and a Fisher test. **on the variant's copy** when ≤ 20 % of
  the fragments using it carry the reference allele, **on the other copy** when ≤ 20 % carry the variant, else **on
  both copies**. NMD under-counts the degraded copy; short reads link a variant and a junction only within a fragment.
- The panel draws the **map of the two copies**, the reads by haplotag and each fragment; several positions give a
  matrix of pairs. Switch the sample at the top: in a trio, the parents' reads answer for themselves.

## Methylation

Layer **M**, for long-read DNA with `MM`/`ML` tags (ONT, PacBio), views ≤ 2 Mb, reference needed. A panel under each
such track shows:
- a **header**: CpG islands (green) and the 5mC fraction per haplotype, the phased share, CpGs and calls;
- a **ribbon**, blue unmethylated to red methylated, that **splits into HP 1 / HP 2** where each haplotype has ≥ 3
  calls per CpG and the less covered holds ≥ 25 % of the tagged calls, and is one band elsewhere (no heterozygous
  variant, a missing copy, between phase sets). It works within **one phase set** at a time (a strip in its hue, a
  red **⫽** where the set changes); each pixel pools the calls of the CpGs under it, pale under 3 calls;
- the **HP 1 − HP 2 difference** (its sign means nothing across sets) and **allele-specific methylation** framed in
  purple: ≥ 5 consecutive CpGs differing by ≥ 50 points with ≥ 10 calls per haplotype (imprinting, X inactivation);
- **island differences** with ≥ 2 long-read samples: one tag per island, primary vs the others' mean (e.g. **−26 %**),
  blue less, red more, grey under 10 points, bold from 20.

*CpG islands only* restricts every figure to the islands. With the reads track on a view ≤ 30 kb, each read's CpGs
are red or blue, grey below the confidence threshold. Counting follows `modkit pileup --cpg --combine-strands`:
reference CpGs, strands combined, 5hmC not counted as 5mC, primary alignments, and calls under the **10th-percentile
confidence** filtered, the threshold estimated per **100 kb block** (a CpG's value never depends on the zoom).

## Variants of interest and deep links

The app bar shows **Known variants** with their **count** (a red badge), not the variants themselves: a click opens
their **list**, with the box that adds one under it. Each variant is shown the same way whatever was typed (an
`NM_…:c.` name, an `NC_…:g.` or `chr…:g.` name, a VCF-like line): its **transcript name** (`NM_007294.4:c.5266dup`),
its **genomic name** under it (`NC_000017.11:g.43057065dup`), and its **gene** on the right. A variant typed by its
genomic name is named on its gene's MANE Select transcript, by the 3′ rule; a deletion or a duplication is named
without its bases, as HGVS recommends (`c.5266dupC` is shown `c.5266dup`). A transcript name typed otherwise than HGVS
writes it is listed as HGVS writes it, with what was typed under it (`NM_007294.4:c.5265_5266insC` is listed
`NM_007294.4:c.5266dup`, *typed as c.5265_5266insC*); the label, the view's tab and the splicing row use that name too.
A label given when adding it follows the transcript name; a position without an allele says so. A variant a session or
a link brought whose bases the reference contradicts, or whose genomic name is of the other build, stays where its text
puts it, with the reason in red under it and in its tooltip. **Save session** keeps each variant's text as typed and
the name it is listed by, so a session loaded again lists `NM_007294.4:c.5266dup`, *typed as c.5265_5266insC*, as before. A filter past 8 of them; a click on one opens its locus;
× removes it; *clear all*.
Every known variant that names its bases (a substitution or an indel, typed or created on the reference) is looked
up in **gnomAD** as soon as it is added (gnomAD API, once each: v4.1 exomes and genomes joint, v2.1.1 on GRCh37):
its allele frequency, count and homozygotes show in its tooltip and in the variant panel, or *Not in gnomAD*.

**Known variants** (app bar): a locus, interval, HGVS g. (`chr19:g.54189435G>A`, `NC_000019.10:g.54189435G>A`),
an HGVS name on a RefSeq transcript (`NM_024298.5:c.-101C>T`, `NM_007294.4(BRCA1):c.68_69del`, `n.` for a
non-coding one) or VCF-like line (`19-54189435-G-A`), with a label (`BRCA1 p.Glu23Asp`; for a transcript name, its
gene and c. by default). A transcript name is mapped to the genome on the page's build (GRCh38 / GRCh37) by the RefSeq
model of that very accession and version (UCSC's NCBI RefSeq track); when UCSC lacks that version, for an Ensembl transcript (`ENST…:c.`) or a notation it does not read, by
Ensembl's Variant Recoder (rest.ensembl.org, slower). Its genomic name follows HGVS: the indel at its most 3′ position
on the + strand, a duplication named `dup` (`NM_007294.4:c.68_69del` → `NC_000017.11:g.43124030_43124031del`, as
Ensembl). **The bases a name gives are checked against the reference** before it is added, whatever the notation: a
substitution's REF (`chr17:g.43124028G>A`, `17-43045712-A-C`, `NM_007294.4:c.5558G>A`), the bases a `del`, `dup` or
`delins` names and their number (`NM_007294.4:c.68_69delTT`, `g.43124027_43124028delGGGG` over 2 bases), read on the
transcript's strand for a c. name; a mismatch is refused with what the reference holds there (*the reference there is
C, not G (the other build?)*, *the transcript's bases there are AG, not TT (another transcript version, or the other
build?)*); an `N` given as a base stands for any base and takes the reference's (`17-43124028-N-T` is named
`g.43124028C>T`). A genomic name on the other build's accession (`NC_000017.10:g.…` on a GRCh38 page) is refused,
substitutions and indels alike, with the build to switch the page to. The variant is **drawn where a normalised VCF puts it**: an indel in a repeat left-aligned on the genome and
anchored on the base before (as `bcftools norm` and `vt normalize` write it; Tan et al., *Bioinformatics* 2015), which is
where ClinVar's track, gnomAD and a sample's VCF call put the same allele, whichever way it was typed (a g. name at the
genome's 3′ end, a c. name at the transcript's 3′ end, which is the genome's 5′ end on a minus-strand gene, a VCF line or
the variant editor anywhere in the repeat). Its names stay HGVS names (the 3′ rule). A deletion, substitution or delins
covers the bases it changes; an insertion or a duplication the two bases around its point, as ClinVar's marks. The
same allele typed twice is listed once; variants a link or a session brought (saved before this rule too) are realigned
once the reference answers. Each is drawn on every view; *go to…* (Annotations) centres on one. In the **Known variants** panel each variant is a **red
diamond with its name in a tag** beside it (on the left where it would leave the plot), *predict splicing* after it; the
variants are on rows under the title, a row holding the diamonds and tags that do not touch (in screen order, a
minus-strand gene's flipped axis included), a dashed line from each diamond down to the tracks, where its guide line
continues; intervals are bands on rows of their own with their tag after them, the ones off-screen edge arrows. A
variant naming its bases is named as a VCF allele is, by its **c. name on the transcript shown** (the 3′ rule, dup:
`c.68_69del` whether typed as `17-43124027-ACT-A` or `NM_007294.4:c.68_69del`), its label, text, genomic name, CADD and
gnomAD frequency in the tooltip; the others by their label. The variant open in the panel has a filled tag. The panel
grows with the rows, no name cut. A click on a variant naming its bases
opens it in the variant panel on the right, as a VCF or ClinVar variant: its names (as typed, its label, on the
transcript, on the genome, as VCF) instead of the call, then its c. and p. names and consequence on each transcript,
the NMD test and the splicing predictions (the marker picked is ringed; one off-screen is brought into view); a
locus or interval alone centres the view on it. A variant naming its bases (a substitution, an
indel, a transcript name, a VCF-like line) has *predict splicing* next to its label: SpliceAI and Pangolin as for a
VCF variant (±500 bp, masked), its row in the **Splicing predictions** track. Saved with sessions (with its genomic name
and allele) and exports.

**Deep links** open the viewer on a variant from another tool (MobiDetails, a report). Parameters go in the fragment
(`#…`, never sent to a server) or the query string. The page opens on the variant with its marker; BAM/CRAM files
added afterwards appear as tracks there. It works the same from a file share.

```
https://benjamin-cogne.github.io/Sashimi-viewer/#variant=NC_000017.11:g.43094464G>A&label=BRCA1%20c.5266dupC&pad=100
```

| Parameter | Meaning | Default |
|---|---|---|
| `variant` | HGVS g. with `NC_` accession (its version sets the build), `chr17:g.43094464G>A`, `17-43094464-G-A`, `chr17:43094464:G:A` or `chr17:43094464`; comma-separated; ≥ 50 bp deletions/duplications draw as bands | `variant` or `locus` |
| `locus` | Position or interval to show instead | |
| `pad` | Flank in bp on each side | 100 |
| `label` | Text per marker, comma-separated. A `+` before a digit or `*` stays a plus (`c.157+5G>A`); other `+` read as spaces; `%2B` is always a plus | the g. notation |
| `gene` | Symbol used only when no RefSeq gene covers the window | from the position |
| `build` | `GRCh38` / `GRCh37` (`hg38` / `hg19`), when no accession says it | GRCh38 |
| `reads` | `1` opens with the reads track on | off |
| `bam`, `cram`, `file` | A file at a URL, read by Range requests (see [Files from a URL](#files-from-a-url)); repeat for several, the first is the primary sample. Relative to the page's address (`bam=data/P1.bam`). Percent-encode a URL that has its own `?…&…` (a pre-signed link) | none |
| `vcf` | A VCF at a URL (bgzipped with its `.tbi` / `.csi` beside it, or a small one read whole): one variant track per sample; `index` gives its index when it is not beside it | none |
| `index` | The index of each file, in the same order, when it is not beside it | `x.bam.bai`, `x.bai` |
| `name` | The sample name of each file, in the same order | the file name |

Files on the page's own server open at once; files on another server open after the user clicks **Open the files** in a
notice naming that server, so a link cannot show another server's data as the patient's unnoticed. A link with
files and no `variant` or `locus` only loads them. With the viewer hosted beside the data:

```
https://ngs.lab/sashimi-viewer.html#variant=chr17:g.43094464G>A&bam=run42/P1.bam&name=P1&bam=run42/mother.bam&name=Mother
```

Template: `href="…/#variant={{ hg38_g_hgvs | urlencode }}&label={{ c_hgvs | urlencode }}&pad=100"`. A GRCh37
laboratory sends the hg19 accession or `build=GRCh37`; deep-intronic variants need a larger `pad` or a `locus`.

**Nomenclature of a rebuilt rearrangement.** The box under a rebuilt SV gives drafts to check before any report:
HGVS (allele form on the `NC_` accession), and ISCN 2024 for sequencing in its two formats (§4.7): the karyotype
format (bands, short system for one deletion, duplication or inversion, `t(A;B)(…;…)` for a balanced reciprocal
translocation, else the detailed system with `→`, derivatives named after the chromosome giving the centromere,
then the HGVS description) and the microarray format (each stretch gained or lost with its copy number, `×1`, `×3`;
heterozygous unless the cartoon says homozygous). The junction line is the viewer's own and is left out of the copy.

**Links to the SV browser.** `#sv=` opens the page on the SV browser with what its box takes, no alignment needed:
a rearrangement (HGVS; ISCN 2024 with positions, `seq[GRCh38] del(20)(p12.2p12.2) NC_000020.11:g.10489766_10783340del`
or `seq[GRCh38] 20p12.2(10,489,766_10,783,340)×1`; the viewer's junction line; or `DEL` / `DUP` / `INV` before
coordinates), a small variant (under 50 bp,
genomic `chr2:g.60461323del` or on a transcript `NM_022893.4:c.1592del`, moved to the genome by VariantValidator,
or by Ensembl's Variant Recoder when VariantValidator fails or gives no answer in 10 s: marked on the reference, no rebuilt chromosome, the view on its gene, ClinVar variants each at its place),
coordinates (opened with
a quarter of the interval on each side, the interval highlighted), a chromosome or a gene. `build=GRCh37` for hg19
positions. `#sv` alone opens the SV browser without a search, and `#cgh` its **CNVs** page (also typed in the
address bar while the viewer is open). The address follows the page shown: `#sv=…` with the SV browser's last search
(or `#sv`), `#cgh` on the CNVs page, nothing once back in the viewer; it can be bookmarked, and **🔗 copy link**
copies it.

```
…/sashimi-viewer.html#sv=DEL%2020:399240-599326
…/sashimi-viewer.html#sv=20:399240-599326&build=GRCh37
…/sashimi-viewer.html#sv
…/sashimi-viewer.html#cgh
```

## Sessions and HTML export

**Save session** downloads a JSON file (`sashimi-session-GENE-DATE.json`): the build, the run folder and each file's
path in it, sample names and order, the FASTA, every view with its options, groups, panel order and known variants.
**Load session**: Chrome and Edge reopen the files from the browser's bookmark of the folder after one click; Firefox
and Safari ask for the folder (*Choose the folder*, or drop it). *Open with the files present* starts with a subset;
moved files and a missing FASTA are named. Add files as a **run folder** so sessions can find them.

**Export › Export HTML** writes one page with the data of every view embedded, for readers without the alignments.
The dialog sets the **window** (the view · the view with half its width on each side, recommended · the widest the
viewer loads: 2 Mb of coverage, the reads window for reads) and the **reads per sample** (as displayed, up to 20,000 ·
dense, 100,000 · all, up to 500,000, sampled evenly beyond: the memory of the export). Each view carries its gene models; every sample's coverage, junctions and retention counts
**with the view's own filters** (MAPQ, secondary); the **reads** of views whose reads track is on (mates joined,
clips, haplotags; names replaced by numbers); the **methylation** and reads' CpG calls of views with **M** on; and the
**page's phasing** of views grouped *phased here*. The reader can switch views, zoom and pan within the windows, click
arcs and exons, collapse reads. Not carried: depth-based exon usage (add the BAM/CRAM), reads of views without the
reads track, anything outside the windows (*not in this exported file*). Keep the tab open during the export; it
needs the built page. The **apps' data** go with it: the SV browser's last search (*Reopen* on its tile), and the CNVs
page whole: its patients (array-CGH, shallow WGS, bedGraph / `.cnr`, the CNV screen's scans) with their calls, classes, notes, sexes and
groups, the annotations read, and their probes or bins as compressed columns (Parquet's layout: deltas, byte planes).
The exported page's Apps menu marks them; the scan's strip (GC switch, read check) needs the alignment and is not
carried, its bins and calls are. Format: [`embedded-format.md`](embedded-format.md).

**SVG**: *Export › SVG · N views* stacks every view on one vector page; **⋯** › *Export this view as SVG* saves one.

## Reference builds and lift-over

The *GRCh 38 | 37* switch (GRCh38 by default) must match the alignments. The first file whose header gives its build
(`@SQ AS` or chromosome lengths) sets it while no view is open; a file on another build, or one without annotation
here (T2T-CHM13), raises an amber bar. With views open, switching asks:
- **Keep the views on GRCh38, add the GRCh37 coordinates** (default): a second coordinate line over the ruler, both
  builds at the pointer, and the other build's window in the header (click to copy; ≈ when partly unmapped);
- **Move everything to GRCh37**, for files aligned on it: every view is lifted and reopened.

Lift-over uses Ensembl's assembly map; only the window's coordinates are sent. GTEx is hg38 only.

### Custom genome and your own gene models

**Custom** (third choice of the switch) is for any other genome: another organism, another assembly, a construct.
It is set by itself when the FASTA's sequences (or, without a FASTA, the BAM headers', or the ##FASTA section of a
GFF3) match no human build, unless they look like a stretch cut from one (every name a human chromosome's, none a whole
chromosome over 10 Mb: a `chr1` of 40 kb stays GRCh38, a mouse's `chr1` of 195 Mb or a fly's `chr2L` set Custom); a file
whose header names a human build added later sets that build back. Files named the NCBI way (RefSeq
GCF_000001405: `NC_000001.11` … `NC_000024.10`, `NC_012920.1`) are human: the accession's version gives the build
(`.11` for chr1 is GRCh38, `.10` GRCh37), and `chr1`, `1` or `NC_000001.11` typed reads the same sequence; mates and
split reads elsewhere are named `chrN`.
- The **FASTA** (`.fa` + `.fai`, bgzipped with `.gzi`) gives the bases (mismatches, CRAM decoding, splice motifs) and
  the sequence names. Coordinates are typed on them as written there: `NC_045512.2:100-2,000`, `contig_1:5,000`, or a
  sequence name alone for its first megabase.
- **Gene models** come from annotation files added with the alignments (*Add › Files…*, or a drop): **GFF3**
  (gene → mRNA/transcript → exon/CDS; a gene with exons or CDS of its own; a feature with neither parent nor children,
  a region of interest, is a one-exon model), **GTF** (grouped by `transcript_id` under `gene_id`, the CDS extended by
  the stop codon) and **BED** 3–12 (column 4 the name, thickStart/thickEnd the CDS, blocks the exons), each plain or
  gzipped. They are read in the page, line by line, never uploaded. A gene is found by its name, ID or a transcript
  ID; the model drawn is the one tagged canonical (`Ensembl_canonical`, `MANE_Select`), else the longest CDS, else
  the longest transcript; *All transcripts* lists the others. Each file is a chip (*genes · file · count*, × removes
  it), amber when some of its sequence names are not in the reference (exact, then `chr` added or dropped, `M`/`MT`,
  then case). BED files found inside a run folder are not read as genes (they are mostly capture targets): add them on
  their own.
- **How the models meet the FASTA.** Validated base by base against an independent reading (pysam) of the UCSC
  annotations of SARS-CoV-2, *Saccharomyces cerevisiae* (sacCer3, 6,600 coding transcripts) and *Drosophila*
  (dm6, 30,717), as GTF and as GFF3: every CDS identical.
  - Sequence names are matched exactly, then with `chr` added or dropped, `M`/`MT`, ignoring case, then through the
    names a GFF3's `region` rows give (`ID=NC_000001.11;Name=1;chromosome=1`), so a NCBI GFF3 meets an Ensembl or UCSC
    FASTA. GFF3 escapes (`seq%7C1`) are read.
  - A CDS starting with a phase of 1 or 2 (incomplete at its 5′ end) is read from its first whole codon.
  - `transl_table=` (GFF3 or GTF) sets the genetic code of the amino acids, NMD and frames (NCBI tables 1–33:
    mitochondria, Mycoplasma, ciliates…); the standard code otherwise.
  - Two blocks overlapping in part are kept apart: a programmed ribosomal frameshift (SARS-CoV-2 ORF1ab reads one base
    twice).
  - Exons and CDS written without a `Parent` (some tools do) go to the gene holding them, the lines sharing an ID
    together; where genes overlap on one strand it is a best guess, which the file's chip says. A gene whose children
    are not transcripts (a TF binding site) is a one-block model; those children show in its track.
  - A GFF3 carrying its sequence after `##FASTA` (Prokka, Bakta, NCBI) is its own reference when no FASTA is given;
    genes are also found by `locus_tag`, `gene`, `Alias`, `gene_synonym`.
- **Large files** (a whole-genome GTF or GFF3: GENCODE, Ensembl, RefSeq, hundreds of MB of text) are best given
  bgzipped with their **tabix index**, the two together:
  ```
  (grep '^#' x.gtf; grep -v '^#' x.gtf | sort -k1,1 -k4,4n -S 2G) | bgzip > x.gtf.gz
  tabix -p gff x.gtf.gz          # x.gtf.gz.tbi (-C for a .csi, for contigs over 512 Mb); -p bed for a BED
  ```
  The file is then never loaded: the genes of a window are read from the index when it is drawn (the rows of a gene
  reaching past the window bring its whole span, so a window inside DMD shows all of DMD), and the names to search by
  are read once in the background, in a worker (the chip shows *indexed · names 45 %*; windows and coordinates work
  meanwhile, and a gene already known, a view reopened or a neighbour clicked, is found from its window). On the UCSC
  hg38 RefSeq GTF (830 MB, 4.9 million lines): the file opens in under 0.1 s, a window's genes take ~0.1 s, the names
  ~20 s in Chromium, and ~50 MB stay in memory, against ~50 s and ~270 MB to read it whole. A large bgzipped file
  given without its index is read whole, with a note saying how to index it; an index given afterwards replaces it.
- **The gene model and its file are one panel.** When the gene shown comes from an annotation file (or no gene is shown
  and a file's track is), the gene row and that file's track are drawn as one panel: the file's header (count,
  *unfold*, *hide*), the gene's model on the first row (numbered exons, CDS, frameshift signs, click an exon), its
  sub-entities (a TF binding site, a promoter) on the same line, then the file's other entities. *hide* gives back the
  usual gene row. A RefSeq model on GRCh38 / GRCh37 keeps its own row, the files their tracks.
- **Each annotation file is also a track** under the ruler, on any build: every entity of the file in the window, of any
  type (genes, repeat_region, enhancer, regions of interest, BED lines), in the file's colour (BED `itemRgb`, GFF3
  `color=`), else genes in the gene colours (same strand / antisense of the gene shown) and other types in a colour of
  their own. *unfold* gives each transcript its row (folded: one row per gene, its transcripts' exons merged); *hide*
  removes the track and the **⋯** menu shows it again; its grip moves it among the other panels. Hover an entity for its
  type, coordinates, strand, score and attributes; click it to zoom to it. Up to 10 rows folded, 40 unfolded, a note says
  how many more; windows over 10 Mb are not drawn. GFF3 rows that span a whole sequence (`region`, `chromosome`…) are
  left out. Sessions keep each track's visibility, folding and place; HTML exports carry the entities of each view's
  window (20,000 at most per view).
- A locus with no gene opens as the region itself, without a model; its gene row lists the genes of the window.
- The annotations of the human genome are off: SNPs, ClinVar, gnomAD, GTEx, PanelApp, STR catalogue, cytobands and
  lift-over. The SV browser keeps its own human build.

On **GRCh38 / GRCh37** the same files can be added: their genes come first (searched by name, drawn as neighbours),
then RefSeq's.

Sessions keep the genome, the FASTA and the annotation files with their indexes (by name and run-folder path, found in the
run folder like the samples; Chromium keeps the run folder's handle, no longer each file's: their names were readable
by any page opened from this computer). An HTML export of a custom genome carries the gene models of its views and the reference bases of their
windows (up to 5 Mb each), so it opens offline.

## Privacy

BAM/CRAM/FASTA files are read with the browser's File API and decoded on the machine
([`@gmod/bam`](https://github.com/GMOD/bam-js), [`@gmod/cram`](https://github.com/GMOD/cram-js),
[`@gmod/indexedfasta`](https://github.com/GMOD/indexedfasta-js)); no byte of them leaves it. Requests go only to the
annotation hosts listed below and carry a gene name, a genomic interval or the letters typed in a search box, never
reads, sample names or file names. The browser keeps the last genes opened, the folded bar, favourite GTEx tissues
and, in Chrome and Edge, a bookmark (a permission, not a copy) of the folders and files added. **Session files and
exported pages are patient data**: a session names files and samples, an exported page holds reads and coverage. Array-CGH
interval tables and zips are read in the page as well; their calls and classes stay in the tab (never in the browser's
storage). The genes, scores and PanelApp entries of a call are asked with its interval and gene names only, as the SV
browser asks them, and only a click on *CNV-Hub ↗* sends a call's position and type, to cnvhub.net.

## Deploying in a clinical laboratory

The viewer is a static file: deploy it as you would a PDF.

| Option | How | When |
|---|---|---|
| **Shared drive / intranet** | Copy `sashimi-viewer.html` from a release to a network folder or intranet server | A validated, versioned copy, independent of github.com |
| **GitHub Pages** | *Settings → Pages*: *Deploy from a branch*, or *GitHub Actions* (`pages.yml`) | An always-current URL |
| **Release asset** | `git tag v1.2.0 && git push --tags`: the build workflow attaches the viewer to a release | Traceable versions for a quality system |

**Network**: the browser must reach `api.genome.ucsc.edu` (models, MANE, sequence, protein domains, dbSNP 155 common
SNPs), `rest.ensembl.org` and `grch37.rest.ensembl.org` (fallback, aliases, ENSG ids, lift-over),
`clinicaltables.nlm.nih.gov` (gene-name suggestions), `gtexportal.org` (GTEx) and, for the Multiz track,
`hgdownload.soe.ucsc.edu` (the alignment files, read by byte range).
**Browsers**: current Edge, Chrome or Firefox. **Limits**: coverage ≤ 5 Mb, variants ≤ 3 Mb, methylation ≤ 2 Mb,
SNPs ≤ 1 Mb, reads window ≤ 2 Mb (100 kb by default), 2,500 reads drawn per track.
**Scope**: splicing, ψ, exon usage, NMD, phasing and methylation figures come from the reads and the model in view;
confirm findings with your validated pipeline before reporting.

## Troubleshooting

| Symptom | Cause → fix |
|---|---|
| "No index found for X" | Drop the `.bai` / `.crai` with its file, named alike (`x.bam` + `x.bam.bai` or `x.bai`) |
| "Gene lookup failed" | Check the symbol and the build, and that the proxy lets the browser reach `api.genome.ucsc.edu` / `rest.ensembl.org` |
| "… did not answer within 30 s", "… stopped sending for 60 s" | The host took the request and never answered, or stopped half-way through its answer (a stalled proxy or link) → click *retry* on the track, or search again |
| CRAM slow or failing | No reference → add the alignment FASTA (+ `.fai`, + `.gzi` if bgzipped) |
| Coverage but no arcs | Unspliced aligner, sample taken as **DNA** (click its badge), or *min* reads too high |
| Variant sites missing, reference error on the track | No FASTA and a UCSC/Ensembl request failed → move the view to retry, or add the FASTA |
| "zoom in below … to load reads" | View wider than the reads window → zoom in, or raise *window ≤* |
| No methylation panel | Not long-read DNA with `MM`/`ML` tags, view > 2 Mb, or no reference |
| Exon usage without *vs controls* or z | One sample only, or fewer than 5 controls → add comparison samples |
| *Strands* inactive, badge **±?** | Orientation unknown → open a multi-exon gene with ≥ 50 spliced reads, or set the badge |
| *Phase with*: *undetermined* | < 3 informative fragments (sites beyond a fragment, no haplotags, two phase sets) |
| A session finds no files | Moved files, or Firefox/Safari → drop the run folder or *Choose the folder* |
| "not in this exported file" | Outside the exported window → re-export wider, or add the alignments |
| "≈ 1 read in k" on counts | A page exported by an older version that sampled deep windows → re-export from the files |
| No structural arcs | Fewer reads than the *structure* minimum of the *DNA* card (3, or 20 on tracks deeper than 200×), or the sample taken as **RNA** → lower *min*, or click its badge |
| "This file is the development entry" | `index.html` opened from disk → open `sashimi-viewer.html` |

**Loading the tracks.** Every track read by tiles (phyloP / phastCons, CADD, Multiz, regulatory elements, ClinVar,
common SNPs) follows one rhythm: once the view rests (0.2 s), its tiles from its centre out, three at a time per
track, then a stretch around the view, **the way the view moved first** and longer on that side (half as long on the
side it left; after a zoom, evenly around the centre), so that the next stretch is read before it is reached. Nothing is asked while the view moves: a request
sent cannot be taken back, and the place landed on would wait behind the stretches passed over. The tiles that land
together redraw the view once (at most every 80 ms). No track asks for its stretch around the view before every
track shown has its view in (the centre of all of them first). phyloP's and CADD's answers (some MB of JSON a CADD tile)
are read off the page's thread, in a worker; so are ClinVar's, fetched there and read as they arrive, one variant at a
time (a 100-kb tile over BRCA1 is 9 MB on the wire and 195 MB of JSON: parsed whole on the page it froze it for half a
second, five on a phone, with 270 MB of memory; now the page receives only the variants, and its memory stays near
40 MB). The tiles read are kept for the page (about 100 MB of them, the least recently used let go first): a track
switched off and on, a second view of the region, a tab returned to or a gene searched again reads nothing again.
A request that gets no answer is given up after 30 s (60 s for a heavy tile: a CADD tile, a megabyte of alignment),
and so is an answer that stops coming for as long (ClinVar's after 30 s without a byte): the track then says *not
read* with the reason and *retry*, and a gene lookup goes to Ensembl. An answer still coming is never cut, however
slow the link. phyloP and CADD keep 10-kb tiles, the size their
sources are read in (smaller tiles would only mean more requests for the same data); what they compute and draw is
the view and half a view on each side, never the whole gene. phyloP and CADD are drawn as map tiles are: by chunks
of 1,024 px at a zoom level (a power of 2), each built once and only moved after: a pan builds none, a zoom within
the level none, a tile coming in only the chunks over it.

**Panning and zooming with many tracks.** The tracks drawn base by base or pixel by pixel (conservation, CADD,
Multiz, regulatory elements, common SNPs, ClinVar: its marks, names and histogram laid out once) are drawn once over two views (the view and half a view each side) and only
shifted while the view pans; they are redrawn when the pan passes a quarter of a view, when data arrive, or once a zoom rests
(0.15 s): during a zoom gesture their drawing is only stretched to the view, never rebuilt a step. Zoomed out, a base
narrower than a pixel is read for its pixel's value alone (CADD's highest substitution, phyloP's highest and lowest),
without the parts drawn for a base up close. The
Multiz columns are built once per alignment window read, not per frame, and drawn as one path a colour (its letters
and tooltips only where a codon is wide enough to read them): zooming out from 1 to 7 kb with every clade unfolded,
main-thread long tasks went from 747 ms (40,000 SVG nodes) to 262 ms (350 nodes); ClinVar's NMD call is made once per variant
and transcript. Measured in headless Chromium over BRCA1 (a 30× BAM, every track of *Annotations* on), main-thread work
per pan frame went from 70–90 ms to 24–37 ms (one BAM alone: about 10 ms); a signal track (bigWig, bedGraph) adds
about 2.5 ms, ClinVar 5–15 ms (its marks and names follow the view).

## Build from source

Node.js ≥ 20 (`.nvmrc` pins 22).

```bash
npm ci               # exact versions from package-lock.json
npm run build        # tsc + vite → one self-contained sashimi-viewer.html (in dist/ and at the root)
npm run dev          # development server at http://localhost:3000/
npm run typecheck    # tsc only
```

Everything is inlined in one file (`vite-plugin-singlefile`) so it opens from a file share. The root
`sashimi-viewer.html` is tracked: commit it rebuilt with source changes. `build.yml` warns when it is stale and
attaches it to a release on a `v*` tag; `pages.yml` publishes `main`, and `dev` under `/dev/` with a DEV MODE banner.
The page shell and data sources are in `src/standalone/`, the viewer in `src/components/`.

## Citation and licence

Cogné B. *Sashimi viewer: in-browser Sashimi plots from BAM/CRAM files.* CHU Nantes, 2026.
https://github.com/benjamin-cogne/Sashimi-viewer (see [`CITATION.cff`](../CITATION.cff)). The methods, their validation
and references (Sashimi plot, MANE, rMATS, IRFinder, NMD rules, GTEx, WhatsHap, modkit, STRchive, ACMG) are in
[Methods and validation](algorithms.md).

[CC BY-NC 4.0](../LICENSE) © 2026 Benjamin Cogné, CHU Nantes. Free for non-commercial use with attribution, which
covers diagnostic and research use in public hospitals and academic laboratories. Contact the author for commercial
licensing.
