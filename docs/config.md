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

There are three ways to use it: a **link** (above), a **frame** in a page
(`<iframe src="/sashimi/sashimi-viewer.html#config=/runs/42/P1.json" style="width:100%;height:900px;border:0"></iframe>`), or
[**JavaScript**](#in-a-web-page-with-javascript), as igv.js is used, when the page also has to drive the viewer.

**To try them**, download the repository: [`docs/example`](example) holds this configuration with simulated BRCA1 RNA-seq
and variants. In the repository's folder, `npx http-server -p 8080` then
`http://localhost:8080/sashimi-viewer.html#config=docs/example/config.json` for the link, and
`http://localhost:8080/docs/example/page.html` for the JavaScript. (`python3 -m http.server` does not answer Range requests, so
BAM files do not open from it.)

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

## In a web page, with JavaScript

`sashimi.js`, beside `sashimi-viewer.html` in the repository, gives a page the calls of igv.js. Put both files in one folder of
the page's server.

```html
<div id="viewer"></div>
<script src="/sashimi/sashimi.js"></script>
<script>
  sashimi.createBrowser(document.getElementById('viewer'), {
    genome: 'hg38',
    locus: 'BRCA1',
    tracks: [{ name: 'Patient', url: '/runs/42/P1.bam', library: 'rna' }]
  }).then(browser => {
    browser.on('locuschange', frames => console.log(frames[0].locus));
    browser.search('NM_007294.4:c.5123C>A');
  });
</script>
```

`createBrowser(element, configuration, settings)` takes the configuration described above, or the address of its JSON file.
**Relative addresses start from the page**, as in igv.js (from the JSON file when its address is given). `settings` is optional:
`height` (`800`, `'70vh'`; else the element's own height, else 800 pixels) and `viewer`, the address of `sashimi-viewer.html` when
it is not beside `sashimi.js`.

It resolves to the browser once the files and the view are open. A configuration that is wrong rejects with every error; the
viewer stays in the page, showing them, as `error.browser`. **A file that cannot be read does not reject**: the others open, and
`browser.problems` lists what is missing. Check it when a missing file matters. `browser.ignored` lists what was not used.

| Call | |
|---|---|
| `browser.search(text)` | Goes to a gene, a place, `c.123`, `exon 12` or a variant's name (`NM_…:c.`, `chr17:g.`); resolves to `false` when it is not found, the view staying where it is |
| `browser.goto(chr, start, end)`, `zoomIn()`, `zoomOut()` | |
| `browser.currentLoci()` | `["chr17:43,044,295-43,125,364"]` |
| `browser.loadTrack(track)`, `loadTrackList(tracks)` | Resolves to the track, or tracks; rejects with the reason when one cannot be read |
| `browser.removeTrack(track)`, `removeTrackByName(name)` | |
| `browser.tracks`, `findTracks('name', 'Patient')` | Each track: `id`, `name`, `type` (`"alignment"`, `"variant"`), `format`, `url`, `library` |
| `browser.setOptions(options)` | Changes the options listed under `sashimi` above; `knownVariants` replaces the variants marked |
| `browser.toSVG()` | Resolves to the plot, as the text of an SVG file |
| `browser.on(event, listener)`, `off(event, listener)` | |
| `sashimi.removeBrowser(browser)`, `removeAllBrowsers()`, `getAllBrowsers()` | |

| Event | Given to the listener |
|---|---|
| `locuschange` | A list of one place: `chr`, `start` (0-based, as in igv.js), `end`, `gene`, `locus` (the text shown, 1-based) |
| `trackclick` | A variant (VCF, ClinVar, known) or a junction clicked: the track, the lines to show (`[{ name, value }]`), and the details: `type`, `chr`, then `pos`, `ref`, `alt` for a variant or `start`, `end` (the intron, 0-based) and `reads` per sample for a junction |
| `trackremoved`, `trackorderchanged` | The track removed; the names in their new order |

**What differs from igv.js:**

- Every call answers with a promise, `removeTrack` and `toSVG` included, because the viewer runs in a frame. Calls are run one after
  the other, in the order made.
- What a `trackclick` listener returns is not used: the viewer's own panel opens too.
- One place is shown at a time. The views the user opens are tabs; the calls act on the one in front.
- The page has to be **on the viewer's own server** (same protocol, host and port). The viewer does not answer to another
  site's page, which could otherwise open files with the user's login. Files on other servers then open without a question,
  since a page of the viewer's own server chose them.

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
