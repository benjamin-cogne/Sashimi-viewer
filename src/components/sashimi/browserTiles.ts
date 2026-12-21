/**
 * Data of a genome browser by tiles: the chromosome is cut into tiles of a size chosen from the span in view (1, 4, 16
 * or 64 Mb), each fetched once. The tiles in view are asked for first, the centre's before the edges', a few at a time;
 * once all are in and the view rests, the tiles `ahead` of it on each side (one ring by default); a move drops what was
 * not asked for yet (stop). The cache follows the view: the view, its ring and about two views' worth more to go back
 * to, the tiles farthest from the view dropped first. While a tile loads, the tiles of another size already loaded over
 * the same stretch stand in for it, so zooming never shows an empty track.
 *
 * A `clip` (want, collect) narrows each tile to the runs worth reading (the bases an axis draws at full scale): a tile
 * with none is neither read nor a gap, a tile in part is read over its runs only (one fetch a run, its items together)
 * and kept under its own key, the tile read whole standing for it whenever it is in.
 */

export const TILE_SIZES = [1_000_000, 4_000_000, 16_000_000, 64_000_000] as const;
/** The tile size for a span in view: the smallest tile holding it (the view then touches two or three tiles). */
export const tileSizeFor = (span: number): number => TILE_SIZES.find(s => s >= span) ?? TILE_SIZES[TILE_SIZES.length - 1];

interface Entry<T> { size: number; i: number; items: T[] | null; error: string | null; runs?: [number, number][] }
/** the runs [a, b) of the tile [start, end) to read, in order and inside it: none, the whole tile, or parts of it */
export type TileClip = (start: number, end: number) => [number, number][];

/** the caches of each group (see `group`) */
const GROUPS = new Map<string, Set<TileCache<any>>>();

export class TileCache<T> {
  private entries = new Map<string, Entry<T>>();
  private queue: { size: number; i: number; k: string; runs?: [number, number][] }[] = [];
  /** the runs of each tile the view reads (null: whole tiles) */
  private clip: TileClip | null = null;
  private busy = 0;
  private view: { start: number; end: number; size: number; ahead: number } | null = null;
  /** the way the view last moved (-1 left, 1 right, 0 not yet): the ring is asked that way first, longer on that side */
  private dir = 0;
  /** the ring is still to be asked for (the view rests and was not left) */
  private ringDue = false;
  /** bumped whenever a tile arrives or fails: what a React memo can depend on */
  version = 0;
  constructor(
    private fetcher: (start: number, end: number, size: number) => Promise<T[]>,
    private length: number,
    /** tiles kept at least (the view, its ring and two more views' worth are kept whatever this is) */
    private cap: number,
    private onChange: () => void,
    private parallel = 3,
    /** caches of one group (the viewer's tracks) ask their rings only once every one of them has its view in */
    private group: string | null = null,
  ) { if (group) { let g = GROUPS.get(group); if (!g) GROUPS.set(group, g = new Set()); g.add(this); } }

  /** taken out of its group (the track switched off, the chromosome changed): it holds no other ring back */
  dispose(): void { this.stop(); if (this.group) { GROUPS.get(this.group)?.delete(this); this.kick(); } }
  /** its view's tiles all in (or nothing asked now): it holds no ring back */
  private viewIn(): boolean {
    const v = this.view;
    return !v || !this.ringDue || this.tiles(v.start, v.end, v.size).every(i => { const p = this.part(v.size, i, this.clip); if (!p) return true; const e = this.entry(v.size, i, p.k); return !!e && !!(e.items || e.error); });
  }
  /** the group's other caches given a chance to ask their rings */
  private kick(): void { if (this.group) for (const c of GROUPS.get(this.group) ?? []) if (c !== this) c.pump(); }

  private key = (size: number, i: number) => `${size}:${i}`;
  /** the tile's key and runs under a clip: null when it has nothing to read, no runs when read whole */
  private part(size: number, i: number, clip: TileClip | null): { k: string; runs?: [number, number][] } | null {
    const k = this.key(size, i);
    if (!clip) return { k };
    const a = i * size, b = Math.min(this.length, (i + 1) * size), runs = clip(a, b);
    if (!runs.length) return null;
    return runs.length === 1 && runs[0][0] <= a && runs[0][1] >= b ? { k } : { k: `${k}@${runs.map(r => r.join('-')).join(',')}`, runs };
  }
  /** the tile's entry under a key: the tile read whole first (it holds every part) */
  private entry(size: number, i: number, k: string): Entry<T> | undefined {
    const whole = this.entries.get(this.key(size, i));
    return whole?.items ? whole : this.entries.get(k) ?? whole;
  }
  /** the indices of the tiles of `size` over [start, end), the view's centre first */
  private tiles(start: number, end: number, size: number, lead = 0): number[] {
    const out: number[] = [];
    for (let i = Math.max(0, Math.floor(start / size)); i * size < end && i <= Math.floor((this.length - 1) / size); i++) out.push(i);
    const c = (this.view ? (this.view.start + this.view.end) / 2 : (start + end) / 2) + lead;
    return out.sort((a, b) => Math.abs((a + 0.5) * size - c) - Math.abs((b + 0.5) * size - c));
  }
  private ask(start: number, end: number, size: number, lead = 0): void {
    for (const i of this.tiles(start, end, size, lead)) {
      const p = this.part(size, i, this.clip);
      if (p && !this.entries.has(p.k) && !this.entries.get(this.key(size, i))?.items) this.queue.push({ size, i, ...p });
    }
  }

  /**
   * The view rests on [start, end) at `size`: its tiles asked for, centre first, then `ahead` bp more on each side;
   * under a `clip`, only the runs it gives of each tile.
   */
  want(start: number, end: number, size: number, ahead = size, clip: TileClip | null = null): void {
    this.clip = clip;
    // the way the view moved: a pan sets it; a zoom (another span) clears it, the ring then grows evenly around the centre
    const c = (start + end) / 2, v = this.view, was = v ? (v.start + v.end) / 2 : c;
    if (v && Math.abs((v.end - v.start) - (end - start)) > (end - start) * 0.01) this.dir = 0;
    else if (c !== was) this.dir = Math.sign(c - was);
    this.view = { start, end, size, ahead };
    this.queue = [];
    this.ringDue = true;
    this.ask(start, end, size);
    this.evict();
    this.pump();
  }

  /** The view moves: nothing more is asked for (what is on its way still lands) until the next `want`. */
  stop(): void { this.queue = []; this.ringDue = false; }

  /** The failed tiles asked for again. */
  retry(): void {
    for (const [k, e] of this.entries) if (e.error) this.entries.delete(k);
    if (this.view) this.want(this.view.start, this.view.end, this.view.size, this.view.ahead, this.clip);
  }

  private pump(): void {
    const v = this.view;
    // the ring once this view is in, and every view of the group (the centre of every track before any track's edges)
    if (!this.queue.length && this.ringDue && v && this.viewIn() && (!this.group || [...(GROUPS.get(this.group) ?? [])].every(c => c.viewIn()))) {
      this.ringDue = false;
      // the ring as a wave the way the view moves: that side first and whole, the side left behind half as long
      const back = this.dir ? v.ahead / 2 : v.ahead;
      this.ask(v.start - (this.dir > 0 ? back : v.ahead), v.end + (this.dir < 0 ? back : v.ahead), v.size, this.dir * (v.end - v.start) / 2);
    }
    while (this.busy < this.parallel && this.queue.length) {
      const { size, i, k, runs } = this.queue.shift()!;
      if (this.entries.has(k)) continue;
      const entry: Entry<T> = { size, i, items: null, error: null, runs };
      this.entries.set(k, entry);
      this.busy++;
      (runs ? Promise.all(runs.map(([a, b]) => this.fetcher(a, b, size))).then(parts => parts.flat()) : this.fetcher(i * size, Math.min(this.length, (i + 1) * size), size))
        .then(items => { entry.items = items; }, err => { entry.error = String(err?.message || err); })
        .finally(() => {
          this.busy--;
          if (this.entries.get(k) === entry) { this.version++; this.evict(); this.onChange(); }
          this.pump();
          this.kick();
        });
    }
  }

  /** Past the cap, the tiles farthest from the view dropped first (never one of the view or its ring, nor one loading). */
  private evict(): void {
    const v = this.view;
    if (!v) return;
    const keep = new Set(this.tiles(v.start - v.ahead, v.end + v.ahead, v.size).map(i => this.key(v.size, i)));
    const cap = Math.max(this.cap, 3 * keep.size);
    if (this.entries.size <= cap) return;
    const c = (v.start + v.end) / 2, far = (e: Entry<T>) => Math.abs((e.i + 0.5) * e.size - c);
    const done = [...this.entries.entries()].filter(([, e]) => (e.items || e.error) && !keep.has(this.key(e.size, e.i))).sort((a, b) => far(b[1]) - far(a[1]));
    for (const [k] of done.slice(0, this.entries.size - cap)) this.entries.delete(k);
  }

  /**
   * The items over [start, end) at `size`, a tile not loaded yet replaced by the loaded tiles of other sizes over it.
   * `loading`: some of the stretch is still on its way (`gaps`: those tiles' stretches); `error`: the last failure met,
   * `failed`: how many of the stretch's tiles failed (of `tiles`). Under a `clip` (the one the view was asked with), a
   * tile with nothing to read is left out, and a gap is the runs still to come.
   */
  collect(start: number, end: number, size: number, clip: TileClip | null = null): { items: T[]; loading: boolean; error: string | null; gaps: [number, number][]; failed: number; tiles: number } {
    const out: T[] = [], gaps: [number, number][] = [];
    let error: string | null = null, failed = 0, tiles = 0;
    const last = Math.floor((this.length - 1) / size);
    for (let i = Math.max(0, Math.floor(start / size)); i * size < end && i <= last; i++) {
      const p = this.part(size, i, clip);
      if (!p) continue;
      const e = this.entry(size, i, p.k);
      tiles++;
      if (e?.items) { out.push(...e.items); continue; }
      const a = i * size, b = (i + 1) * size;
      if (e?.error) { error = e.error; failed++; } else if (p.runs) gaps.push(...p.runs.map(r => [...r] as [number, number])); else gaps.push([a, Math.min(b, this.length)]);
      // standing in: the tiles of another size over it, or the parts of this one read under another clip
      for (const o of this.entries.values()) if (o.items && o !== e && (o.size !== size || o.runs) && o.i * o.size < b && (o.i + 1) * o.size > a) out.push(...o.items);
    }
    return { items: out, loading: gaps.length > 0, error, gaps, failed, tiles };
  }
}
