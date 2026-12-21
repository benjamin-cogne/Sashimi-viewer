/**
 * Requests that cannot hang: a host that takes a request and never answers (a stalled proxy, a half-open connection)
 * would otherwise leave a lookup or a track waiting for ever, holding the slots of its queue. Every request to the
 * annotation services (UCSC, Ensembl, the MAF files) goes through fetchTimed: past its deadline it is cancelled and
 * fails as a network error does (the gene lookup then falls back on Ensembl, a track shows its "not read … retry").
 *
 * The deadlines are on silence, not on the whole transfer, and generous: the page may run behind a slow link, where a
 * 10-kb CADD tile (3 MB) or a megabyte of alignment takes minutes; they are there to end a wait that will never end,
 * not to hurry a slow answer that is still coming.
 */

/** A small answer (a search, gene models, a reference chunk, a track over a gene): 30 s to begin, 30 s between pieces. */
export const TIMEOUT_SHORT = 30_000;
/** A heavy one (a base-wise tile of several MB, a megabyte of alignment): 60 s to begin, 60 s between pieces. */
export const TIMEOUT_LONG = 60_000;
/** A streamed answer read as it comes (the ClinVar tiles): failed when no byte came for this long, however long it is in all. */
export const TIMEOUT_IDLE = 30_000;

/** The request was cancelled because its host did not answer in time, or stopped sending its answer half-way. */
export class TimeoutError extends Error {
  readonly timeout = true;
  constructor(host: string, ms: number, midAnswer = false) {
    super(midAnswer ? `${host} stopped sending for ${secs(ms)} s` : `${host} did not answer within ${secs(ms)} s`);
    this.name = 'TimeoutError';
  }
}

const secs = (ms: number) => String(Math.round(ms / 100) / 10);
const hostOf = (url: string) => { try { return new URL(url).host; } catch { return url.replace(/[?#].*/, ''); } };
/** statuses whose Response cannot be given a body */
const NULL_BODY = new Set([101, 103, 204, 205, 304]);

/**
 * fetch with a deadline on silence, and the caller's own signal still obeyed: the answer has `ms` to begin, then its
 * body never waits more than `ms` for its next piece, however long it takes in all (a 3 MB tile on a slow link loads
 * slowly; it is not cut off while it comes). Past a deadline the request is aborted and rejects with a TimeoutError, as
 * does reading its body; an abort by the caller rejects as fetch does (AbortError). Once the body is read, or the
 * request failed, the timer and the listener on the caller's signal are let go.
 */
export async function fetchTimed(url: string, init: RequestInit = {}, ms = TIMEOUT_SHORT): Promise<Response> {
  const ctl = new AbortController(), caller = init.signal, host = hostOf(url);
  let timer: ReturnType<typeof setTimeout> | undefined, timeout: TimeoutError | null = null;
  let sc: ReadableStreamDefaultController<Uint8Array> | null = null, reader: ReadableStreamDefaultReader<Uint8Array> | null = null;
  const settle = () => { clearTimeout(timer); caller?.removeEventListener('abort', onAbort); };
  // a failure while the body is read errors the body handed out at once (the source's own reading may never return)
  const fail = (e: unknown) => {
    settle();
    ctl.abort(e);
    if (sc) { try { sc.error(e); } catch { /* closed already */ } sc = null; reader?.cancel(e).catch(() => {}); }
  };
  const arm = (midAnswer: boolean) => { clearTimeout(timer); timer = setTimeout(() => fail(timeout = new TimeoutError(host, ms, midAnswer)), ms); };
  function onAbort() { fail(caller?.reason ?? new DOMException('aborted', 'AbortError')); }
  if (caller?.aborted) onAbort(); else caller?.addEventListener('abort', onAbort, { once: true });
  arm(false);
  let r: Response;
  try { r = await fetch(url, { ...init, signal: ctl.signal }); }
  catch (e) { settle(); throw timeout ?? e; }
  if (!r.body || NULL_BODY.has(r.status) || r.status < 200) { settle(); return r; }
  const src = r.body.getReader();
  reader = src;
  arm(true);
  const body = new ReadableStream<Uint8Array>({
    start(c) { sc = c; },
    async pull(c) {
      try {
        const { done, value } = await src.read();
        if (sc !== c) return;   // failed meanwhile
        if (done) { settle(); sc = null; c.close(); return; }
        arm(true);
        c.enqueue(value);
      } catch (e) { if (sc === c) fail(timeout ?? e); }
    },
    cancel(reason) { settle(); sc = null; return src.cancel(reason); },
  });
  return new Response(body, { status: r.status, statusText: r.statusText, headers: r.headers });
}

/** The error is a timeout of fetchTimed (thrown by the request or by the reading of its body). */
export const isTimeout = (e: unknown): boolean => e instanceof TimeoutError || (e as { name?: string })?.name === 'TimeoutError';
