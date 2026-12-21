/**
 * A UCSC `getData/track` answer read as it streams in, one item at a time, instead of parsed whole. A ClinVar tile of
 * 100 kb over BRCA1 is about 9 MB on the wire and 195 MB of JSON once inflated (13,000 items, most of it ClinVar's table
 * of HGVS names of each variant): parsed whole it costs hundreds of MB of memory and half a second of one thread. Read
 * this way, only one network chunk and one item are held at a time, and an item can be passed over before it is
 * parsed. Run in the UCSC worker (ucscWorker.ts), or on the page when no worker starts.
 */
import { parseClinvarItem, type ClinvarVariant } from '../components/sashimi/clinvar';
import { TIMEOUT_IDLE, TimeoutError } from './net';

/**
 * Splits the text of a track answer into its items, fed piece by piece (any cut, even inside a string or an escape).
 * The items are the objects in the arrays under the answer's key `track` (`{track: [...]}` or `{track: {chr1: [...]}}`),
 * or in the answer itself when it is a bare array; each is handed over as its JSON text. A top-level `error` is kept.
 */
export class TrackItemSplitter {
  private buf = '';
  private i = 0;
  /** the open containers: '{' or '[' */
  private stack: number[] = [];
  private inStr = false;
  /** the next quote and backslash at or after i (−1 none; −2 to look again) */
  private nq = -2;
  private nb = -2;
  /** where the string being read starts (top level only: its keys), −1 none */
  private strStart = -1;
  /** the top level's key whose value comes next */
  private key: string | null = null;
  private lastStr: string | null = null;
  /** the depth of the track's value (the container under its key), 0 outside it */
  private trackDepth = 0;
  /** the item being read: where it starts in buf, and its depth */
  private itemStart = -1;
  private itemDepth = 0;
  /** the answer's top-level `error`, when it has one */
  error: string | null = null;
  items = 0;

  constructor(private track: string, private onItem: (json: string) => void) {}

  push(chunk: string): void {
    // what is still needed of the text read: the item being read, or the top-level string being read
    const keep = this.itemStart >= 0 ? this.itemStart : this.strStart >= 0 ? this.strStart : this.i;
    const from = Math.min(keep, this.i, this.buf.length);
    this.buf = this.buf.slice(from) + chunk;
    this.i -= from;
    if (this.itemStart >= 0) this.itemStart -= from;
    if (this.strStart >= 0) this.strStart -= from;
    this.nq = this.nb = -2;
    this.scan();
  }

  private scan(): void {
    const s = this.buf, n = s.length, st = this.stack;
    let i = this.i;
    while (i < n) {
      if (this.inStr) {
        if (this.nq !== -1 && this.nq < i) this.nq = s.indexOf('"', i);
        if (this.nb !== -1 && this.nb < i) this.nb = s.indexOf('\\', i);
        if (this.nb !== -1 && (this.nq === -1 || this.nb < this.nq)) { i = this.nb + 2; continue; }   // an escape: the next character is not the end
        if (this.nq === -1) { i = n; break; }
        const q = this.nq;
        this.inStr = false;
        i = q + 1;
        if (this.strStart >= 0) {
          const raw = s.slice(this.strStart, q);
          this.strStart = -1;
          if (this.key === null) this.lastStr = raw;
          else if (this.key === 'error') { try { this.error = JSON.parse(`"${raw}"`); } catch { this.error = raw; } }
        }
        continue;
      }
      const c = s.charCodeAt(i);
      if (c === 34) {   // "
        this.inStr = true;
        if (st.length === 1 && this.itemStart < 0) this.strStart = i + 1;
      } else if (c === 123 || c === 91) {   // { [
        const parent = st.length ? st[st.length - 1] : 0;
        st.push(c);
        const d = st.length;
        if (!this.trackDepth && ((d === 1 && c === 91) || (d === 2 && this.key === this.track))) this.trackDepth = d;
        else if (c === 123 && this.trackDepth && d > this.trackDepth && parent === 91 && this.itemStart < 0) { this.itemStart = i; this.itemDepth = d; }
      } else if (c === 125 || c === 93) {   // } ]
        if (this.itemStart >= 0 && st.length === this.itemDepth) {
          this.items++;
          this.onItem(s.slice(this.itemStart, i + 1));
          this.itemStart = -1;
        }
        if (st.length === this.trackDepth) this.trackDepth = 0;
        st.pop();
      } else if (st.length === 1) {
        if (c === 58) { this.key = this.lastStr; this.lastStr = null; }   // :
        else if (c === 44) this.key = null;   // ,
      }
      i++;
    }
    this.i = i;
  }
}

/** UCSC's answer to a failed request: its status and its `error` (a JSON body), as the page's other requests word it. */
export class TrackFetchError extends Error {
  constructor(msg: string, public network: boolean) { super(msg); }
}

/**
 * The items of a track answer at `url`, read as they come (`onItem` gets each one's JSON text). A request that gets no
 * byte for TIMEOUT_IDLE ms is cancelled (a TimeoutError). Network failures and 5xx answers are `network` errors.
 */
export async function streamTrackItems(url: string, track: string, onItem: (json: string) => void, idleMs = TIMEOUT_IDLE): Promise<void> {
  const ctl = new AbortController();
  let timer = 0 as unknown as ReturnType<typeof setTimeout>, timedOut = false;
  const arm = () => { clearTimeout(timer); timer = setTimeout(() => { timedOut = true; ctl.abort(); }, idleMs); };
  const host = (() => { try { return new URL(url).host; } catch { return 'the server'; } })();
  arm();
  try {
    let r: Response;
    try { r = await fetch(url, { headers: { Accept: 'application/json' }, signal: ctl.signal }); }
    catch { throw timedOut ? new TimeoutError(host, idleMs) : new TrackFetchError('UCSC API unreachable: network down or blocked', true); }
    if (!r.ok) {
      let detail = '';
      try { const j = await r.json(); detail = j?.error ? `: ${String(j.error).slice(0, 200)}` : ''; } catch { /* no body */ }
      throw new TrackFetchError(`UCSC API ${r.status}${detail}`, r.status >= 500);
    }
    const split = new TrackItemSplitter(track, onItem), dec = new TextDecoder();
    // the start of the answer, kept to say what it was when it held no item (an error, another shape)
    let head = '';
    try {
      if (r.body) {
        const reader = r.body.getReader();
        for (;;) {
          arm();
          const { done, value } = await reader.read();
          if (done) break;
          const text = dec.decode(value, { stream: true });
          if (head.length < 4096) head += text.slice(0, 4096 - head.length);
          split.push(text);
        }
      } else { const text = await r.text(); head = text.slice(0, 4096); split.push(text); }
      split.push(dec.decode());
    } catch (e) {
      if (timedOut) throw new TimeoutError(host, idleMs);
      if (e instanceof TrackFetchError || !(e instanceof TypeError || (e as Error)?.name === 'AbortError')) throw e;
      throw new TrackFetchError('UCSC API: the answer was cut off', true);
    }
    if (!split.items && split.error) throw new TrackFetchError(`UCSC API: ${String(split.error).slice(0, 200)}`, false);
    if (!split.items && !/^\s*[[{]/.test(head)) throw new TrackFetchError('UCSC API: not a JSON answer', false);
  } finally { clearTimeout(timer); }
}

/** the items worth parsing: classified pathogenic, likely pathogenic or of uncertain significance (parseClinvarItem keeps no other) */
const KEPT = /"_clinSignCode"\s*:\s*"(?:PG|LP|VUS)"/i;

/**
 * The ClinVar variants of a track answer (pathogenic, likely pathogenic and uncertain significance: the caller leaves
 * out the last when not asked), read as it streams; the other items (benign, conflicting…) are passed over unparsed.
 */
export async function streamClinvar(url: string, track: string, idleMs = TIMEOUT_IDLE): Promise<ClinvarVariant[]> {
  const out: ClinvarVariant[] = [];
  await streamTrackItems(url, track, json => {
    if (!KEPT.test(json)) return;
    let it: Record<string, unknown>;
    try { it = JSON.parse(json); } catch { return; }
    const v = parseClinvarItem(it, true);
    if (v) out.push(v);
  }, idleMs);
  return out;
}
