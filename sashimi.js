/**
 * sashimi.js: puts the Sashimi viewer in a web page and drives it, with igv.js's calls.
 *
 *   <div id="viewer"></div>
 *   <script src="/sashimi/sashimi.js"></script>
 *   <script>
 *     sashimi.createBrowser(document.getElementById('viewer'), {
 *       genome: 'hg38', locus: 'BRCA1',
 *       tracks: [{ name: 'Patient', url: '/runs/42/P1.bam', library: 'rna' }]
 *     }).then(browser => browser.on('locuschange', frames => console.log(frames[0].locus)));
 *   </script>
 *
 * The viewer, sashimi-viewer.html, stays the same single file: it is opened in a frame, from this file's own folder unless
 * `viewer` says where. It has to be on the server of the page that calls it. Everything is described in docs/config.md.
 */
(function (root) {
  'use strict';
  const PROTOCOL = 1;
  /** how long the viewer's page may take to answer once loaded */
  const ANSWER_MS = 10000;
  const script = typeof document !== 'undefined' && document.currentScript && document.currentScript.src;
  const browsers = new Set();
  const grouped = n => n.toLocaleString('en-US');

  /** The place shown, one as the viewer has one view at a time: igv.js's fields, and the text the search box takes. */
  const frameOf = l => {
    const locus = `${l.chr}:${grouped(l.start + 1)}-${grouped(l.end)}`;
    return { chr: l.chr, start: l.start, end: l.end, gene: l.gene, locus, getLocusString: () => locus };
  };

  /** What was clicked, as the lines igv.js gives a `trackclick`. */
  const linesOf = c => (c.type === 'variant'
    ? [['Position', `${c.chr}:${grouped(c.pos)}`], ['Ref', c.ref], ['Alt', c.alt], ['Name', c.label], ['ClinVar', c.id], ['Sample', c.sample]]
    : [['Intron', `${c.chr}:${grouped(c.start + 1)}-${grouped(c.end)}`], ['Gene', c.gene], ...c.reads.map(r => [r.sample, `${r.count} reads`])]
  ).filter(x => x[1] != null && x[1] !== '').map(([name, value]) => ({ name, value }));

  class Browser {
    constructor(frame) {
      /** the frame holding the viewer */
      this.root = frame;
      /** the tracks shown, in order: { id, name, type, format, url, library } */
      this.tracks = [];
      /** what went wrong while opening (a file not found, a variant not placed), a sentence each; the viewer shows it too */
      this.problems = [];
      /** what the configuration held that the viewer does not use */
      this.ignored = [];
      this._listeners = new Map();
      this._waiting = new Map();
      this._next = 1;
      this._locus = null;
      this._port = null;
    }

    // ---- where it is ----
    /** Goes to a gene, a place, `c.123`, `exon 12` or a variant's name; false when it is not found (the view stays, and says why). */
    search(text) { return this._call('search', String(text)); }
    goto(chr, start, end) { return this.search(`${chr}:${start}-${end == null ? start : end}`); }
    zoomIn() { return this._call('zoom', 0.5); }
    zoomOut() { return this._call('zoom', 2); }
    /** ["chr17:43,044,295-43,125,483"] */
    currentLoci() { return this._locus ? [frameOf(this._locus).locus] : []; }

    // ---- tracks ----
    /** Loads a track written as in a configuration; resolves to it, rejects with the reason when it cannot be read. */
    async loadTrack(track) { return (await this.loadTrackList([track]))[0]; }
    async loadTrackList(tracks) {
      const { ids, problems } = await this._call('load', plain(tracks), document.baseURI);
      if (ids.some(id => !id)) throw new Error(problems.join('\n') || 'not loaded');
      return ids.map(id => this.tracks.find(t => t.id === id));
    }
    async removeTrack(track) { if (track && this.tracks.some(t => t.id === track.id)) await this._call('remove', track.id); }
    async removeTrackByName(name) { for (const t of this.findTracks('name', name)) await this.removeTrack(t); }
    /** The tracks of which `property` is `value`, or for which a function answers true. */
    findTracks(property, value) { return this.tracks.filter(typeof property === 'function' ? property : t => t[property] === value); }

    // ---- the viewer's own ----
    /** Changes the options a configuration has under `sashimi` ({ introns: 'none', clinvar: true }), the view staying where it is. */
    setOptions(options) { return this._call('options', plain(options)); }
    /** The plot as drawn, once loaded: the text of an SVG file. */
    toSVG() { return this._call('svg'); }

    // ---- events ----
    on(event, listener) { if (!this._listeners.has(event)) this._listeners.set(event, new Set()); this._listeners.get(event).add(listener); }
    /** without a listener: every one of that event */
    off(event, listener) { if (!listener) this._listeners.delete(event); else if (this._listeners.has(event)) this._listeners.get(event).delete(listener); }

    dispose() {
      browsers.delete(this);
      this._listeners.clear();
      if (this._port) this._port.close();
      this._port = null;
      this._fail('the viewer was removed');
      this.root.remove();
    }

    _fail(why) { for (const w of this._waiting.values()) w.reject(new Error(why)); this._waiting.clear(); }
    _call(call, ...args) {
      if (!this._port) return Promise.reject(new Error('the viewer was removed'));
      return new Promise((resolve, reject) => {
        const id = this._next++;
        this._waiting.set(id, { resolve, reject });
        this._port.postMessage({ id, call, args });
      });
    }
    _fire(event, ...args) {
      // a listener that fails must not stop the others
      for (const f of [...(this._listeners.get(event) || [])]) try { f(...args); } catch (e) { console.error(e); }
    }
    _heard(m) {
      if (m.id) {
        const w = this._waiting.get(m.id);
        this._waiting.delete(m.id);
        if (w) if (m.error != null) w.reject(new Error(m.error)); else w.resolve(m.value);
      } else if (m.event === 'locus') { this._locus = m.value; this._fire('locuschange', [frameOf(m.value)]); }
      else if (m.event === 'click') {
        const c = m.value, name = c.file || c.sample;
        const track = c.file ? this.tracks.find(t => t.type === 'variant' && t.id === `v${c.file}`) : undefined;
        this._fire('trackclick', track || { name: name || { clinvar: 'ClinVar', known: 'Known variants' }[c.source] || 'junctions', type: c.type }, linesOf(c), c);
      } else if (m.event === 'tracks') {
        const before = this.tracks, order = l => l.map(t => t.id).join('\n');
        // a track stays the same object while it is there, so that it can be kept and given back to removeTrack
        this.tracks = m.value.map(t => { const have = before.find(b => b.id === t.id); return have ? Object.assign(have, t) : t; });
        for (const t of before) if (!this.tracks.includes(t)) this._fire('trackremoved', t);
        if (order(before) !== order(this.tracks)) this._fire('trackorderchanged', this.tracks.map(t => t.name));
      }
    }
  }

  /** what can be sent: functions and the like left out, as in a JSON file */
  const plain = x => JSON.parse(JSON.stringify(x === undefined ? null : x));

  /**
   * Opens the viewer in `div` on a configuration: an object, or the address of a JSON file. Resolves to the browser once its
   * files and its view are open. A configuration that is wrong rejects with every error; the viewer stays, saying them, as
   * `error.browser`. A file that cannot be read does not reject: the others open and `browser.problems` says so.
   *
   * settings: { viewer: address of sashimi-viewer.html, height: 800 or '70vh' (else the div's own height, else 800 pixels) }
   */
  async function createBrowser(div, config, settings) {
    if (!div || !div.appendChild) throw new Error('createBrowser: the first argument is the element to put the viewer in');
    const { viewer, height } = settings || {};
    const url = new URL(viewer || 'sashimi-viewer.html', viewer ? document.baseURI : script || document.baseURI);
    if (!/^https?:$/.test(location.protocol)) throw new Error('the page has to be on a web server: one opened from this computer cannot drive the viewer');
    if (url.origin !== location.origin) throw new Error(`the viewer (${url.origin}) has to be on the same server as this page (${location.origin})`);
    url.hash = 'embed';
    // a configuration given by its address: its own relative URLs start from there
    let text, base = document.baseURI;
    if (typeof config === 'string') {
      const at = new URL(config, base), res = await fetch(at, { cache: 'no-cache' });
      if (!res.ok) throw new Error(`the configuration ${at}: ${res.status === 404 ? 'not found (HTTP 404)' : `HTTP ${res.status}`}`);
      text = await res.text(); base = res.url || at.href;
    } else text = JSON.stringify(config || {});

    const frame = document.createElement('iframe');
    frame.title = 'Sashimi viewer';
    frame.allow = 'clipboard-write; fullscreen';
    frame.style.cssText = 'display:block;width:100%;border:0';
    frame.style.height = height != null ? (typeof height === 'number' ? `${height}px` : height) : div.clientHeight ? '100%' : '800px';
    frame.src = url.href;
    const browser = new Browser(frame);
    browsers.add(browser);
    let timer = 0, heard;
    try {
      await new Promise((resolve, reject) => {
        browser._waiting.set(0, { reject });
        heard = e => {
          if (e.source !== frame.contentWindow || e.origin !== location.origin || !e.data || e.data.sashimi !== 'hello') return;
          if (e.data.protocol !== PROTOCOL) { reject(new Error('sashimi.js and sashimi-viewer.html are of different versions: take both from the same one')); return; }
          const channel = new MessageChannel();
          browser._port = channel.port1;
          channel.port1.onmessage = m => browser._heard(m.data);
          frame.contentWindow.postMessage({ sashimi: 'connect' }, location.origin, [channel.port2]);
          resolve();
        };
        addEventListener('message', heard);
        frame.addEventListener('load', () => { timer = setTimeout(() => reject(new Error(`no answer from ${url.origin}${url.pathname}: is it the Sashimi viewer, of a version sashimi.js can drive?`)), ANSWER_MS); });
        div.appendChild(frame);
      });
    } catch (e) { if (browsers.has(browser)) browser.dispose(); throw e; } finally { clearTimeout(timer); removeEventListener('message', heard); browser._waiting.delete(0); }
    try { Object.assign(browser, await browser._call('open', text, base)); } catch (e) { e.browser = browser; throw e; }
    return browser;
  }

  root.sashimi = {
    createBrowser,
    removeBrowser: browser => browser.dispose(),
    removeAllBrowsers: () => { for (const b of [...browsers]) b.dispose(); },
    getAllBrowsers: () => [...browsers],
  };
})(typeof window !== 'undefined' ? window : globalThis);
