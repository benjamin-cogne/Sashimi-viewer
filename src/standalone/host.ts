/**
 * The viewer driven by the page it is framed in, through sashimi.js (at the root of the repository), which gives that page
 * igv.js's calls: createBrowser, search, loadTrack, on… docs/config.md describes them for users.
 *
 * sashimi.js opens `sashimi-viewer.html#embed`. The viewer says hello to the page around it; the page answers with a
 * configuration and one end of a MessageChannel; everything goes through that channel from then on. Only a page of the
 * viewer's own server is listened to: another site framing the viewer could otherwise open files on it with the user's
 * login, and read the places they look at. Calls are run one after the other, in the order made.
 */
export const HOST_PROTOCOL = 1;

/** the page is framed by one that means to drive it (`#embed`) */
export const HOSTED = typeof window !== 'undefined' && window.parent !== window && /(^#|&)embed(&|$)/.test(window.location.hash);
/** that page is of the viewer's own server */
export const HOST_TRUSTED = HOSTED && (() => { try { return window.parent.location.origin === window.location.origin && window.location.origin !== 'null'; } catch { return false; } })();

/** A track as the page sees it: a sample (BAM, CRAM) or a file of variants. */
export interface HostTrack { id: string; name: string; type: 'alignment' | 'variant'; format: string; url?: string; library?: string }
/** The place shown: `start` 0-based and `end` exclusive, as igv.js's reference frames hold them. */
export interface HostLocus { chr: string; start: number; end: number; gene?: string }

/** What the page can ask for; an Error thrown is the page's promise rejected with its message. */
export interface HostCalls {
  /** the first call: opens a configuration (its text, and the address its relative URLs start from) */
  open: (text: string, base: string) => Promise<unknown>;
  search: (text: string) => Promise<boolean>;
  zoom: (factor: number) => Promise<void>;
  /** loads tracks written as a configuration writes them: the id of each, null for one not loaded, and what went wrong */
  load: (tracks: unknown[], base: string) => Promise<{ ids: (string | null)[]; problems: string[] }>;
  remove: (id: string) => Promise<void>;
  options: (options: unknown) => Promise<void>;
  svg: () => Promise<string>;
}

let port: MessagePort | null = null;
/** the last value of each of the states told, so that nothing is said twice */
const told = new Map<string, string>();

const post = (event: string, value: unknown) => port?.postMessage({ event, value });
/** Tells the page a state (the tracks, the place) when it changed. */
export function tellHost(event: 'tracks' | 'locus', value: unknown) {
  if (!HOST_TRUSTED) return;
  const key = JSON.stringify(value);
  if (told.get(event) === key) return;
  told.set(event, key);
  post(event, value);
}
/** Tells the page what was clicked. */
export function tellClick(value: unknown) { if (HOST_TRUSTED) post('click', value); }

/** Says hello to the page around and answers its calls. `calls` is read at each call: the page's latest closures. */
export function connectHost(calls: () => HostCalls) {
  if (!HOST_TRUSTED) return;
  let queue: Promise<unknown> = Promise.resolve();
  const answer = (id: number, call: keyof HostCalls, args: unknown[]) => {
    queue = queue.then(async () => {
      try {
        const f = calls()[call] as ((...a: unknown[]) => Promise<unknown>) | undefined;
        if (!f) throw new Error(`this viewer does not know "${call}"`);
        port!.postMessage({ id, value: await f(...args) });
      } catch (e: any) { port!.postMessage({ id, error: String(e?.message ?? e) }); }
    });
  };
  const onInit = (e: MessageEvent) => {
    if (e.source !== window.parent || e.origin !== window.location.origin || e.data?.sashimi !== 'connect' || !e.ports[0]) return;
    window.removeEventListener('message', onInit);
    port = e.ports[0];
    port.onmessage = m => answer(m.data.id, m.data.call, m.data.args);
    for (const [event, value] of told) post(event, JSON.parse(value));
  };
  window.addEventListener('message', onInit);
  window.parent.postMessage({ sashimi: 'hello', protocol: HOST_PROTOCOL }, window.location.origin);
}
