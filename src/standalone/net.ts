/**
 * Requests that cannot hang: a host that takes a request and never answers (a stalled proxy, a half-open connection)
 * would otherwise leave a lookup or a track waiting for ever, holding the slots of its queue. Every request to the
 * annotation services (UCSC, Ensembl, the MAF files) goes through fetchTimed: past its deadline it is cancelled and
 * fails as a network error does (the gene lookup then falls back on Ensembl, a track shows its "not read … retry").
 *
 * The deadlines are generous: the page may run behind a slow link, where a 10-kb CADD tile (3 MB) or a megabyte of
 * alignment takes tens of seconds; they are there to end a wait that will never end, not to hurry a slow answer.
 */

/** A small answer (a search, gene models, a reference chunk, a track over a gene): 30 s. */
export const TIMEOUT_SHORT = 30_000;
/** A heavy one (a base-wise tile of several MB, a megabyte of alignment): 60 s. */
export const TIMEOUT_LONG = 60_000;
/** A streamed answer read as it comes (the ClinVar tiles): failed when no byte came for this long, however long it is in all. */
export const TIMEOUT_IDLE = 30_000;

/** The request was cancelled because its host did not answer in time. */
export class TimeoutError extends Error {
  readonly timeout = true;
  constructor(host: string, ms: number) { super(`${host} did not answer within ${Math.round(ms / 1000)} s`); this.name = 'TimeoutError'; }
}

const hostOf = (url: string) => { try { return new URL(url).host; } catch { return url.replace(/[?#].*/, ''); } };

/**
 * fetch with a deadline over the whole exchange (the answer's body included: it is read under the same signal), and the
 * caller's own signal still obeyed. Past the deadline the request is aborted and rejects with a TimeoutError, as does
 * reading its body; an abort by the caller rejects as fetch does (AbortError).
 */
export async function fetchTimed(url: string, init: RequestInit = {}, ms = TIMEOUT_SHORT): Promise<Response> {
  const ctl = new AbortController(), caller = init.signal;
  let timedOut = false;
  const timer = setTimeout(() => { timedOut = true; ctl.abort(new TimeoutError(hostOf(url), ms)); }, ms);
  const onAbort = () => { clearTimeout(timer); ctl.abort(caller?.reason); };
  if (caller?.aborted) onAbort(); else caller?.addEventListener('abort', onAbort, { once: true });
  try {
    const r = await fetch(url, { ...init, signal: ctl.signal });
    // the body is read later under ctl.signal: the timer stays armed for it, and is let go with the body (a few
    // timers at most: an aborted request whose body was read already changes nothing)
    return r;
  } catch (e) {
    clearTimeout(timer);
    caller?.removeEventListener('abort', onAbort);
    if (timedOut) throw new TimeoutError(hostOf(url), ms);
    throw e;
  }
}

/** The error is a timeout of fetchTimed (thrown by the request or by the reading of its body). */
export const isTimeout = (e: unknown): boolean => e instanceof TimeoutError || (e as { name?: string })?.name === 'TimeoutError';
