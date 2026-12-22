# Opening the viewer on a JSON configuration

A page of a laboratory (a LIMS, a report, a variant database) opens the viewer on a sample with a link to a small JSON
file, whose words are those of [igv.js](https://igv.org/doc/igvjs/): `genome`, `locus`, `tracks`, `url`, `indexURL`.

```
https://ngs.lab/sashimi/sashimi-viewer.html#config=/runs/42/P1.json
```

```json
{
  "genome": "hg38",
  "locus": "BRCA1",
  "tracks": [
    { "name": "Patient",  "type": "alignment", "format": "bam", "url": "P1.bam", "indexURL": "P1.bam.bai", "library": "rna" },
    { "name": "Control",  "url": "C1.cram" },
    { "url": "family.vcf.gz" }
  ],
  "sashimi": {
    "introns": "none",
    "protein": true,
    "clinvar": true,
    "minJunctionReads": 5,
    "knownVariants": ["NM_007294.4:c.5123C>A"]
  }
}
```

**To try it**, download the repository: [`docs/example`](example) holds this configuration with simulated BRCA1 RNA-seq
and variants. In the repository's folder, `npx http-server -p 8080` then
`http://localhost:8080/sashimi-viewer.html#config=docs/example/config.json`. (`python3 -m http.server` does not answer
Range requests, so BAM files do not open from it.)

To show it inside another page, put the same address in a frame:
`<iframe src="/sashimi/sashimi-viewer.html#config=/runs/42/P1.json" style="width:100%;height:900px;border:0"></iframe>`.

## The configuration

| Key | Meaning |
|---|---|
| `genome` | **Required.** `"hg38"` (`"GRCh38"`) or `"hg19"` (`"GRCh37"`). igv.js's `"reference": { "id": "hg38" }` is read too. Another genome is refused |
| `locus` | A gene (`"BRCA1"`) or a place (`"chr17:43,044,295-43,125,483"`); a list opens a view each, the first one shown. Without it, the first known variant is shown; without either, the files are only loaded |
| `tracks` | The files, in order; the first BAM or CRAM is the primary sample. All of them are shown |
| `sashimi` | The viewer's own options, below |

**A track**

| Key | Meaning |
|---|---|
| `url` | **Required.** The BAM, CRAM or VCF file. A relative address is taken **from the configuration's own address** (igv.js takes it from the page's) |
| `indexURL` | Its index; without it, `x.bam.bai` then `x.bai` (`.crai`, `.tbi`, `.csi`) are looked for beside it |
| `format` | `"bam"`, `"cram"` or `"vcf"`: needed only when the URL has no extension (`/files/1234`), with its `indexURL` |
| `name` | The sample's name (else the file's). A VCF's tracks are named after the samples it holds |
| `library` | `"rna"` or `"dna"`; without it, read from the file |
| `strand` | `"reverse"` (dUTP), `"forward"` or `"unstranded"`; without it, read from the spliced reads |

**`sashimi`** (each one optional; without it, the viewer's default)

| Key | Values |
|---|---|
| `introns` | `"real"`, `"equal"` (Equal introns), `"none"` (No introns) |
| `protein` | `true`: the Protein track, with the variant tracks on it |
| `knownVariants` | A list of variants, typed as in the *Known variants* box, or `{ "variant": "…", "label": "…" }` |
| `clinvar` | `true`, or `"vus"` with the variants of uncertain significance |
| `conservation` | `true`, `"phylop"` or `"phastcons"` |
| `multiz`, `cadd`, `regulatory`, `commonSnps` | `true`: that track |
| `allTranscripts` | `true`: every transcript under the gene model |
| `transcript` | The transcript shown (`"NM_007294.4"`), else MANE Select |
| `reads`, `strands`, `methylation`, `secondary`, `intronRetention` | `true` / `false`, as the switches of these names |
| `minJunctionReads` | The least reads of a junction drawn |
| `minUsage` | The least usage of a junction drawn, % |
| `arcLabels` | `"reads"` or `"usage"` |
| `depthAxis` | `"shared"`, `"own"` or `"relative"` |
| `minMapq` | 0, 1, 10, 20 or 30 |

**What is wrong is said.** A value that cannot be right stops the opening, every error listed by its path
(`tracks[1].url: missing`). An option the viewer does not have (`height`, `color`, `roi`…), or a track of another kind
(bigWig, GFF3…), does not: the rest opens and a line lists what was not used. A file that cannot be read is named with the
reason, the others open.

## One configuration, several links

A place typed beside the configuration replaces its `locus`, so one file per patient serves every variant of the report:

```
…#config=/runs/42/P1.json&locus=TP53
…#config=/runs/42/P1.json&variant=chr17:g.43106487A>C&label=c.181T>G
```

The variant is a genomic name (`g.`), `17-43106487-A-C`, or a transcript name (`NM_007294.4:c.181T>G`), read on the
configuration's genome. One that cannot be placed is said, and one whose accession is of the other build is refused. The other
parameters of the [deep links](manual.md#variants-of-interest-and-deep-links) (`pad`, `gene`, `bam`…) work beside it too.

Changing what follows the `#` for another configuration, in a tab or a frame already open, loads the page again, so nothing
of the patient before stays.

A session saved by the viewer can be given as `config` as well. A configuration can also be opened by hand, with *Load
session* or by dropping it on the page: its URLs then have to be whole (`https://…`).

## The server

- **Simplest: the viewer, the configurations and the files on one server.** No CORS is needed, and the server's login
  (cookies) protects all three.
- The files' server must answer **Range** requests (`206 Partial Content`; nginx, Apache and S3 do for static files) and
  must not compress BAM, CRAM and their indexes on the fly.
- On another server, it has to allow the viewer's page by CORS: `Access-Control-Allow-Origin`, and `Range` in
  `Access-Control-Allow-Headers`.
- Access tokens and request headers (`headers`, `oauthToken` in igv.js) are not read yet: a file asking for them is
  answered *access denied*. Use the server's own login, or pre-signed URLs.

**Another server's files are opened only once the user agrees**, the server named: a link could otherwise show another
server's data as the patient's. Files on the page's own server open at once.

The reads and the variants stay in the browser. The gene models, the reference and the annotation tracks switched on are
asked for online by position (see [Privacy](manual.md#privacy)).
