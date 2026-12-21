/**
 * The UCSC multiz 100-way vertebrate alignment (Blanchette M et al., Genome Res 2004; hg38 and hg19 `multiz100way`)
 * over a window, a base of each species under each human base. UCSC's API answers the track's index only (each block:
 * its span, the file it is in, its byte offset); the blocks themselves are read from the MAF files UCSC serves
 * (hgdownload, /gbdb/<db>/multiz100way/maf/<chrom>.maf, which answers byte ranges to any page), each block once
 * (kept, the most recent ones). A block holds every species aligned there: about 10–20 kB per 100 bp, so windows are
 * kept to MULTIZ_MAX_BP. Only the 20 species of MULTIZ_SELECTED are kept from it (the download is the same: a block's
 * lines come together).
 */
import type { GenomeBuild } from './ensembl';
import { fetchTimed, isTimeout, TIMEOUT_LONG } from './net';
import { memoTile } from './tileMemo';

/** the widest window read: 10 kb is about 4.5 MB of alignment on a well-aligned coding gene, read in a few requests */
export const MULTIZ_MAX_BP = 10_000;
/** blocks follow each other in the file: they are read together, a request about this size */
const RUN_BYTES = 1 << 20;
const API = 'https://api.genome.ucsc.edu/getData/track';
const MAF = 'https://hgdownload.soe.ucsc.edu/gbdb';
const PARALLEL = 4, BLOCKS_KEPT = 2000;

/** One window of the alignment: per human base of [start, end), each species' base (A C G T N), `-` where the species has a deletion, a space where it is not aligned. */
export interface MultizWindow {
  chrom: string; start: number; end: number;
  /** the other species, as the alignment orders them (the tree, nearest first), by their assembly names */
  species: string[];
  /** a string per species, one character per human base */
  rows: Record<string, string>;
  /** the human bases (upper case) */
  human: string;
}

interface Block { start: number; end: number; rows: Map<string, { text: string }>; humanText: string }
const blocks = new Map<string, Block>();

let inFlight = 0;
const waiting: (() => void)[] = [];
async function turn<T>(f: () => Promise<T>): Promise<T> {
  if (inFlight >= PARALLEL) await new Promise<void>(res => waiting.push(res));
  inFlight++;
  try { return await f(); } finally { inFlight--; waiting.shift()?.(); }
}

/** One MAF block's text: its `s` lines by species (the assembly name before the dot). */
export function parseMafBlock(text: string, human: string, keep: Set<string> | null = SELECTED): Block | null {
  const rows = new Map<string, { text: string }>();
  let start = -1, humanText = '';
  for (const line of text.split('\n')) {
    if (!line.startsWith('s ')) continue;
    const f = line.split(/\s+/);
    if (f.length < 7) continue;
    const sp = f[1].split('.')[0];
    if (sp === human) { start = Number(f[2]); humanText = f[6]; }
    else if (!keep || keep.has(sp)) rows.set(sp, { text: f[6] });
  }
  if (start < 0) return null;
  let n = 0;
  for (const c of humanText) if (c !== '-') n++;
  return { start, end: start + n, rows, humanText };
}

async function readBlock(url: string, offset: number, guess: number, human: string, signal?: AbortSignal): Promise<Block> {
  const key = `${url}#${offset}`, kept = blocks.get(key);
  if (kept) { blocks.delete(key); blocks.set(key, kept); return kept; }
  let size = Math.max(4096, guess);
  for (;;) {
    const r = await turn(() => fetchTimed(url, { headers: { Range: `bytes=${offset}-${offset + size - 1}` }, signal }, TIMEOUT_LONG));
    if (!r.ok && r.status !== 206) throw new Error(`UCSC multiz100way: HTTP ${r.status}`);
    const text = await r.text();
    const cut = text.indexOf('\n\n');
    if (cut >= 0 || text.length < size) {
      const b = parseMafBlock(cut >= 0 ? text.slice(0, cut) : text, human);
      if (!b) throw new Error('UCSC multiz100way: a block without the human row');
      blocks.set(key, b);
      while (blocks.size > BLOCKS_KEPT) blocks.delete(blocks.keys().next().value!);
      return b;
    }
    size *= 4;
    if (size > 16 << 20) throw new Error('UCSC multiz100way: a block too long to read');
  }
}

/**
 * The blocks at these offsets (increasing), each once: the ones not kept yet are read in runs, consecutive blocks of the
 * file together, a request of about RUN_BYTES each (a block ends where the next begins; the last of a run is read with a
 * margin and ends at its blank line), four requests at a time. Hundreds of blocks in a few requests rather than one each.
 */
async function readBlocks(url: string, offsets: number[], human: string, signal?: AbortSignal): Promise<Block[]> {
  const out: (Block | null)[] = offsets.map(o => { const k = blocks.get(`${url}#${o}`); return k ?? null; });
  const runs: number[][] = [];
  offsets.forEach((o, i) => {
    if (out[i]) return;
    const run = runs[runs.length - 1], last = run?.[run.length - 1];
    if (run && last === i - 1 && o - offsets[run[0]] < RUN_BYTES) run.push(i); else runs.push([i]);
  });
  // a run whose request fails (a dropped connection over a slow link) is read again as two halves, down to single blocks
  const readRun = async (run: number[]): Promise<void> => {
    try { await readRunOnce(run); } catch (e) {
      // a host that did not answer in time is not asked again piece by piece (each piece would wait as long)
      if (signal?.aborted || (e as Error).name === 'AbortError' || isTimeout(e) || /HTTP/.test((e as Error).message)) throw e;
      if (run.length === 1) { await readRunOnce(run); return; }
      const h = run.length >> 1;
      await Promise.all([readRun(run.slice(0, h)), readRun(run.slice(h))]);
    }
  };
  const readRunOnce = async (run: number[]) => {
    const first = offsets[run[0]], lastI = run[run.length - 1];
    const next = offsets[lastI + 1], end = next != null && next > offsets[lastI] && next - offsets[lastI] < 4 << 20 ? next : offsets[lastI] + (64 << 10);
    const r = await turn(() => fetchTimed(url, { headers: { Range: `bytes=${first}-${end - 1}` }, signal }, TIMEOUT_LONG));
    if (!r.ok && r.status !== 206) throw new Error(`UCSC multiz100way: HTTP ${r.status}`);
    // one character a byte (the file is ASCII), so that the blocks' byte offsets are the text's
    const text = new TextDecoder('latin1').decode(await r.arrayBuffer());
    for (const i of run) {
      // a block runs to the next one's offset; the last of the run, to its blank line (none in the margin: cut short)
      const a = offsets[i] - first, nx = offsets[i + 1];
      const z = i < lastI || (nx != null && nx - first <= text.length) ? (nx ?? end) - first : (k => (k < 0 ? -1 : k + 2))(text.indexOf('\n\n', a));
      const piece = z > a ? text.slice(a, z) : text.slice(a), cut = piece.indexOf('\n\n');
      const b = parseMafBlock(cut >= 0 ? piece.slice(0, cut) : piece, human);
      // a last block longer than the margin: read by itself
      out[i] = b && (cut >= 0 || i < lastI) ? b : await readBlock(url, offsets[i], 64 << 10, human, signal);
      if (out[i]) blocks.set(`${url}#${offsets[i]}`, out[i]!);
    }
  };
  await Promise.all(runs.map(readRun));
  while (blocks.size > BLOCKS_KEPT) blocks.delete(blocks.keys().next().value!);
  return out as Block[];
}

/** The alignment over [start, end) (0-based half-open, at most MULTIZ_MAX_BP), a base of every species under each human base. */
export { readBlocks as readMafBlocks };

export function multizWindow(build: GenomeBuild, chrom: string, start: number, end: number, signal?: AbortSignal): Promise<MultizWindow> {
  if (end - start > MULTIZ_MAX_BP) return Promise.reject(new Error(`zoom in below ${MULTIZ_MAX_BP.toLocaleString('en-US')} bp`));
  // kept for the page (tileMemo): another view or a tab returned to does not ask UCSC's index again
  return memoTile(`multiz|${build}|${chrom}|${start}-${end}`, () => readWindow(build, chrom, start, end),
    w => 256 + (w.species.length + 1) * (w.end - w.start) * 2, signal);
}

async function readWindow(build: GenomeBuild, chrom: string, start: number, end: number, signal?: AbortSignal): Promise<MultizWindow> {
  const db = build === 'GRCh38' ? 'hg38' : 'hg19', ucscChrom = /^chr/i.test(chrom) ? chrom : `chr${chrom}`;
  const r = await fetchTimed(`${API}?genome=${db};track=multiz100way;chrom=${ucscChrom};start=${start};end=${end}`, { signal });
  const body = await r.json().catch(() => null);
  if (!r.ok || !body) throw new Error(`UCSC multiz100way: ${body?.error ?? `HTTP ${r.status}`}`);
  const index = ((body.multiz100way ?? []) as { chromStart: number; chromEnd: number; offset: number }[]).sort((a, b) => a.offset - b.offset);
  const url = `${MAF}/${db}/multiz100way/maf/${ucscChrom}.maf`;
  const got = await readBlocks(url, index.map(b => b.offset), db, signal);
  const n = end - start, rows: Record<string, string[]> = {}, human = Array<string>(n).fill('N');
  // every kept species has a row (not aligned anywhere here: all spaces), in the selection's order
  const species = MULTIZ_SELECTED.map(([, a]) => a.find(x => got.some(b => b.rows.has(x))) ?? a[0]).sort((x, y) => (ORDER.get(x) ?? 99) - (ORDER.get(y) ?? 99));
  for (const sp of species) rows[sp] = Array<string>(n).fill(' ');
  for (const b of got) {
    // walk the block's columns: a column where human has a base is a human position; the others are insertions in a species (not drawn)
    let pos = b.start;
    for (let c = 0; c < b.humanText.length; c++) {
      const h = b.humanText[c];
      if (h === '-') continue;
      if (pos >= start && pos < end) {
        human[pos - start] = h.toUpperCase();
        for (const [sp, row] of b.rows) { if (!rows[sp]) continue; const x = row.text[c]; rows[sp][pos - start] = x === '-' ? '-' : x.toUpperCase(); }
      }
      pos++;
    }
  }
  return { chrom, start, end, species, human: human.join(''), rows: Object.fromEntries(Object.entries(rows).map(([k, v]) => [k, v.join('')])) };
}

/**
 * The species the track keeps: 20 of the alignment's, chosen among the best characterised genomes (reference assemblies
 * of model and domestic species, well annotated), from the closest to human to the most distant, so that the rows read
 * as a walk down the tree: great apes and monkeys, rodents and rabbit, the main laurasiatherians, an afrotherian,
 * marsupial and monotreme, then a bird, a reptile, an amphibian and a fish. Each with its assemblies in hg38's
 * alignment and in hg19's.
 */
export const MULTIZ_SELECTED: [string, string[]][] = [
  ['Chimp', ['panTro4', 'panTro2']], ['Gorilla', ['gorGor3']], ['Orangutan', ['ponAbe2']], ['Rhesus', ['rheMac3']], ['Marmoset', ['calJac3']],
  ['Mouse', ['mm10']], ['Rat', ['rn6', 'rn5']], ['Rabbit', ['oryCun2']],
  ['Pig', ['susScr3']], ['Cow', ['bosTau8', 'bosTau7']], ['Dog', ['canFam3']], ['Cat', ['felCat8', 'felCat5']], ['Horse', ['equCab2']],
  ['Elephant', ['loxAfr3']], ['Opossum', ['monDom5']], ['Platypus', ['ornAna1']],
  ['Chicken', ['galGal4']], ['Anole lizard', ['anoCar2']], ['Xenopus tropicalis', ['xenTro7', 'xenTro3']], ['Zebrafish', ['danRer10', 'danRer7']],
];
const SELECTED = new Set(MULTIZ_SELECTED.flatMap(([, a]) => a));
/** the species' clades in the tree's order, for the clade rows of the track (each unfolds to its species) */
export const MULTIZ_CLADES = ['Primates', 'Rodents & rabbit', 'Laurasiatherians', 'Other mammals', 'Birds & reptiles', 'Amphibians', 'Fish'];
const CLADE_OF: Record<string, string> = { Primates: 'Primates', Euarchontoglires: 'Rodents & rabbit', Laurasiatheria: 'Laurasiatherians', Afrotheria: 'Other mammals', Xenarthra: 'Other mammals',
  Marsupials: 'Other mammals', Monotremes: 'Other mammals', Birds: 'Birds & reptiles', Reptiles: 'Birds & reptiles', Amphibians: 'Amphibians', Fish: 'Fish' };
/** the clades' names in the track's margin (the full name in the tooltip) */
export const CLADE_SHORT: Record<string, string> = { 'Rodents & rabbit': 'Rodents', Laurasiatherians: 'Laurasiath.', 'Other mammals': 'Other mam.', 'Birds & reptiles': 'Birds/rept.' };
/** a species' clade (its assembly name) */
export const cladeOf = (sp: string) => CLADE_OF[MULTIZ_SPECIES[sp]?.[1] ?? ''] ?? 'Other mammals';
const ORDER = new Map(MULTIZ_SELECTED.flatMap(([, a], i) => a.map(x => [x, i] as const)));

/** The 100-way species: common names and clades, by assembly (hg38's alignment; hg19's uses the same assemblies, a few versions older). */
export const MULTIZ_SPECIES: Record<string, [string, string]> = {
  panTro4: ['Chimp', 'Primates'], panTro2: ['Chimp', 'Primates'], gorGor3: ['Gorilla', 'Primates'], ponAbe2: ['Orangutan', 'Primates'], nomLeu3: ['Gibbon', 'Primates'],
  rheMac3: ['Rhesus', 'Primates'], macFas5: ['Crab-eating macaque', 'Primates'], papAnu2: ['Baboon', 'Primates'], papHam1: ['Baboon', 'Primates'], chlSab2: ['Green monkey', 'Primates'],
  calJac3: ['Marmoset', 'Primates'], saiBol1: ['Squirrel monkey', 'Primates'], otoGar3: ['Bushbaby', 'Primates'],
  tupChi1: ['Chinese tree shrew', 'Euarchontoglires'], speTri2: ['Squirrel', 'Euarchontoglires'], jacJac1: ['Lesser Egyptian jerboa', 'Euarchontoglires'],
  micOch1: ['Prairie vole', 'Euarchontoglires'], criGri1: ['Chinese hamster', 'Euarchontoglires'], mesAur1: ['Golden hamster', 'Euarchontoglires'],
  mm10: ['Mouse', 'Euarchontoglires'], rn6: ['Rat', 'Euarchontoglires'], rn5: ['Rat', 'Euarchontoglires'], hetGla2: ['Naked mole-rat', 'Euarchontoglires'],
  cavPor3: ['Guinea pig', 'Euarchontoglires'], chiLan1: ['Chinchilla', 'Euarchontoglires'], octDeg1: ['Degu', 'Euarchontoglires'],
  oryCun2: ['Rabbit', 'Euarchontoglires'], ochPri3: ['Pika', 'Euarchontoglires'],
  susScr3: ['Pig', 'Laurasiatheria'], vicPac2: ['Alpaca', 'Laurasiatheria'], camFer1: ['Bactrian camel', 'Laurasiatheria'], turTru2: ['Dolphin', 'Laurasiatheria'],
  orcOrc1: ['Killer whale', 'Laurasiatheria'], panHod1: ['Tibetan antelope', 'Laurasiatheria'], bosTau8: ['Cow', 'Laurasiatheria'], bosTau7: ['Cow', 'Laurasiatheria'],
  oviAri3: ['Sheep', 'Laurasiatheria'], capHir1: ['Goat', 'Laurasiatheria'], equCab2: ['Horse', 'Laurasiatheria'], cerSim1: ['White rhinoceros', 'Laurasiatheria'],
  felCat8: ['Cat', 'Laurasiatheria'], felCat5: ['Cat', 'Laurasiatheria'], canFam3: ['Dog', 'Laurasiatheria'], musFur1: ['Ferret', 'Laurasiatheria'],
  ailMel1: ['Panda', 'Laurasiatheria'], odoRosDiv1: ['Pacific walrus', 'Laurasiatheria'], lepWed1: ['Weddell seal', 'Laurasiatheria'],
  pteAle1: ['Black flying-fox', 'Laurasiatheria'], pteVam1: ['Megabat', 'Laurasiatheria'], eptFus1: ['Big brown bat', 'Laurasiatheria'],
  myoDav1: ["David's myotis", 'Laurasiatheria'], myoLuc2: ['Microbat', 'Laurasiatheria'], eriEur2: ['Hedgehog', 'Laurasiatheria'],
  sorAra2: ['Shrew', 'Laurasiatheria'], conCri1: ['Star-nosed mole', 'Laurasiatheria'],
  loxAfr3: ['Elephant', 'Afrotheria'], eleEdw1: ['Cape elephant shrew', 'Afrotheria'], triMan1: ['Manatee', 'Afrotheria'], chrAsi1: ['Cape golden mole', 'Afrotheria'],
  echTel2: ['Tenrec', 'Afrotheria'], oryAfe1: ['Aardvark', 'Afrotheria'], dasNov3: ['Armadillo', 'Xenarthra'],
  monDom5: ['Opossum', 'Marsupials'], sarHar1: ['Tasmanian devil', 'Marsupials'], macEug2: ['Wallaby', 'Marsupials'], ornAna1: ['Platypus', 'Monotremes'],
  colLiv1: ['Pigeon', 'Birds'], falChe1: ['Saker falcon', 'Birds'], falPer1: ['Peregrine falcon', 'Birds'], ficAlb2: ['Collared flycatcher', 'Birds'],
  zonAlb1: ['White-throated sparrow', 'Birds'], geoFor1: ['Medium ground finch', 'Birds'], taeGut2: ['Zebra finch', 'Birds'], taeGut1: ['Zebra finch', 'Birds'],
  pseHum1: ['Tibetan ground jay', 'Birds'], melUnd1: ['Budgerigar', 'Birds'], amaVit1: ['Puerto Rican parrot', 'Birds'], araMac1: ['Scarlet macaw', 'Birds'],
  anaPla1: ['Mallard duck', 'Birds'], galGal4: ['Chicken', 'Birds'], melGal1: ['Turkey', 'Birds'],
  allMis1: ['American alligator', 'Reptiles'], cheMyd1: ['Green sea turtle', 'Reptiles'], chrPic1: ['Painted turtle', 'Reptiles'], chrPic2: ['Painted turtle', 'Reptiles'],
  pelSin1: ['Chinese softshell turtle', 'Reptiles'], apaSpi1: ['Spiny softshell turtle', 'Reptiles'], anoCar2: ['Anole lizard', 'Reptiles'],
  xenTro7: ['Xenopus tropicalis', 'Amphibians'], xenTro3: ['Xenopus tropicalis', 'Amphibians'], latCha1: ['Coelacanth', 'Fish'],
  tetNig2: ['Tetraodon', 'Fish'], fr3: ['Fugu', 'Fish'], takFla1: ['Yellowbelly pufferfish', 'Fish'], oreNil2: ['Nile tilapia', 'Fish'],
  neoBri1: ['Princess of Burundi', 'Fish'], hapBur1: ["Burton's mouthbrooder", 'Fish'], mayZeb1: ['Zebra mbuna', 'Fish'], punNye1: ['Pundamilia nyererei', 'Fish'],
  oryLat2: ['Medaka', 'Fish'], xipMac1: ['Southern platyfish', 'Fish'], gasAcu1: ['Stickleback', 'Fish'], gadMor1: ['Atlantic cod', 'Fish'],
  danRer10: ['Zebrafish', 'Fish'], danRer7: ['Zebrafish', 'Fish'], astMex1: ['Mexican tetra', 'Fish'], lepOcu1: ['Spotted gar', 'Fish'], petMar2: ['Lamprey', 'Fish'],
};
