/**
 * Getting the files of a session back without asking for each of them again.
 *
 * A page never sees a file's path, so a session names its files relative to a *run folder*. In
 * every browser the user can drop or pick that folder, and the page finds each file by its
 * relative path (only metadata is enumerated; a BAM is read on demand as always). Chromium
 * browsers (Chrome, Edge, Opera) also hand over FileSystemHandle objects for picked or dropped
 * files and folders: a handle is a small bookmark, not a copy, and kept in IndexedDB it reopens
 * the folder in a later page load after one permission click. Firefox and Safari expose no
 * handles, so there the folder is dropped or picked again.
 */
import { kindExtensions } from './fileKinds';

/** Minimal typing of the WICG permission methods, which lib.dom does not declare. */
type Permissioned = { queryPermission?(o: { mode: 'read' | 'readwrite' }): Promise<PermissionState>; requestPermission?(o: { mode: 'read' | 'readwrite' }): Promise<PermissionState> };
export type FSHandle = FileSystemFileHandle & Permissioned;
export type FSDirHandle = FileSystemDirectoryHandle & Permissioned;

export const hasFileSystemAccess = (): boolean => typeof (window as any).showDirectoryPicker === 'function' && typeof indexedDB !== 'undefined';

/** A file with its path relative to the run folder ("run42/patient.bam"), when it came from a folder. */
export interface PathedFile { file: File; path?: string }

// ---------------- IndexedDB bookmarks (Chromium) ----------------

const DB = 'sashimi-viewer', STORE = 'handles';

function openDb(): Promise<IDBDatabase> {
  return new Promise((resolve, reject) => {
    const req = indexedDB.open(DB, 1);
    req.onupgradeneeded = () => { if (!req.result.objectStoreNames.contains(STORE)) req.result.createObjectStore(STORE, { keyPath: 'key' }); };
    req.onsuccess = () => resolve(req.result);
    req.onerror = () => reject(req.error);
  });
}
async function put(rows: { key: string; handle: FileSystemHandle; size?: number }[]): Promise<void> {
  if (!rows.length) return;
  const db = await openDb();
  await new Promise<void>((resolve, reject) => {
    const tx = db.transaction(STORE, 'readwrite');
    for (const r of rows) tx.objectStore(STORE).put({ ...r, saved: Date.now() });
    tx.oncomplete = () => resolve(); tx.onerror = () => reject(tx.error);
  });
  db.close();
}
async function get(key: string): Promise<any | null> {
  try {
    const db = await openDb();
    const row = await new Promise<any>((resolve, reject) => {
      const req = db.transaction(STORE, 'readonly').objectStore(STORE).get(key);
      req.onsuccess = () => resolve(req.result ?? null); req.onerror = () => reject(req.error);
    });
    db.close();
    return row;
  } catch { return null; }
}

export const rememberFolder = (name: string, handle: FSDirHandle) => put([{ key: `folder:${name}`, handle }]).catch(() => {});
export const recallFolder = async (name: string): Promise<FSDirHandle | null> => (await get(`folder:${name}`))?.handle ?? null;
/**
 * Files' handles are no longer kept: their names (often a patient's) were readable by any page opened from this computer
 * (file:// pages share one origin). Only the run folder's is kept; the files' kept by earlier versions are let go here.
 */
async function forgetFiles() {
  const db = await openDb();
  await new Promise<void>((resolve, reject) => {
    const tx = db.transaction(STORE, 'readwrite'), st = tx.objectStore(STORE), keys = st.getAllKeys();
    keys.onsuccess = () => { for (const k of keys.result) if (String(k).startsWith('file:')) st.delete(k); };
    tx.oncomplete = () => resolve(); tx.onerror = () => reject(tx.error);
  });
  db.close();
}
if (hasFileSystemAccess()) forgetFiles().catch(() => { /* no IndexedDB */ });
export const recallFile = async (name: string): Promise<FSHandle | null> => (await get(`file:${name}`))?.handle ?? null;

/** Read permission on a handle; `ask` lets the browser prompt (needs a user gesture). */
export async function permitted(h: Permissioned, ask: boolean): Promise<boolean> {
  try {
    let state: PermissionState = 'granted';
    if (h.queryPermission) state = await h.queryPermission({ mode: 'read' });
    if (state !== 'granted' && ask && h.requestPermission) state = await h.requestPermission({ mode: 'read' });
    return state === 'granted';
  } catch { return false; }
}

// ---------------- Pickers (Chromium) ----------------

export async function pickFolder(): Promise<FSDirHandle> {
  return (window as any).showDirectoryPicker({ mode: 'read' });
}
export async function pickFiles(): Promise<{ file: File; handle: FSHandle }[]> {
  const handles: FSHandle[] = await (window as any).showOpenFilePicker({
    multiple: true,
    types: [{ description: 'Alignments, indexes, reference, gene models, variants, signal tracks', accept: { 'application/octet-stream': ['.bam', '.bai', '.cram', '.crai', ...kindExtensions(), '.fa', '.fasta', '.fna', '.gz', '.bgz', '.fai', '.gzi', '.gff', '.gff3', '.gtf', '.bed', '.vcf', '.tbi', '.csi', '.bedgraph', '.bdg', '.bg', '.bw', '.bigwig'] } }],
  });
  return Promise.all(handles.map(async h => ({ file: await h.getFile(), handle: h })));
}

const KEEP = /\.(bam|bai|cram|crai|fa|fasta|fna|fai|gzi|gz|bgz|gff|gff3|gtf|bed|vcf|tbi|csi|bedgraph|bdg|bg|bw|bigwig)$/i;
/** a file the viewer reads: alignments, indexes, reference, gene models, variants (VCF), and the files of registered kinds (asked each time: plugins register at load) */
const keep = (name: string) => KEEP.test(name) || kindExtensions().some(x => name.toLowerCase().endsWith(x));
/** a file dropped by itself (not found in a dropped folder, where a .db is often something else): a variant database too */
const keepDropped = (name: string) => keep(name) || /\.(db|sqlite3?)$/i.test(name);
/**
 * How deep a folder is walked and how many of its files are listed. Depth counts the folders under the one given: a
 * MinKNOW experiment holds its BAMs five levels down (sample / run / bam_pass / barcode01 / …bam), which a depth of 4
 * missed when the experiment folder was dropped. A walk that stops at FOLDER_MAX_FILES says so (main.tsx).
 */
const MAX_DEPTH = 8;
export const FOLDER_MAX_FILES = 20000;
const MAX_FILES = FOLDER_MAX_FILES;

/**
 * Alignment-related files of a folder handle with their relative paths (metadata only; bounded depth and count). A file
 * or sub-folder the browser cannot open is left out and its path added to `failed` (on Windows, a path longer than 260
 * characters: see unreadableNote); the folder itself unreadable throws.
 */
export async function filesInFolder(dir: FSDirHandle, failed: string[] = []): Promise<PathedFile[]> {
  const out: PathedFile[] = [];
  const walk = async (d: FileSystemDirectoryHandle, prefix: string, depth: number) => {
    for await (const [name, h] of (d as any).entries() as AsyncIterable<[string, FileSystemHandle]>) {
      if (out.length >= MAX_FILES) return;
      if (h.kind === 'directory') {
        if (depth < MAX_DEPTH) { try { await walk(h as FileSystemDirectoryHandle, `${prefix}${name}/`, depth + 1); } catch { failed.push(`${prefix}${name}/`); } }
      } else if (keep(name)) {
        try { out.push({ file: await (h as FileSystemFileHandle).getFile(), path: `${prefix}${name}` }); } catch { failed.push(`${prefix}${name}`); }
      }
    }
  };
  await walk(dir, '', 0);
  return out;
}

/**
 * What to say of files a folder walk could not open. Windows refuses paths longer than 260 characters to the browser
 * (MAX_PATH): deep run folders whose file names repeat a long sample alias (MinKNOW: <flowcell>_pass_<alias>_<run>_<n>.bam)
 * reach it. The page sees only paths relative to the folder given, so it says what it can: the longest one.
 */
const SHORT_PATH = 'a drive letter on it, in a command prompt (net use X: \\\\server\\share\\…\\folder for a network drive: `net use` alone shows the server and share behind its letter; subst X: "C:\\…\\folder" for a local disk)';
export function unreadableNote(folder: string, failed: string[]): string {
  const longest = failed.reduce((a, b) => (b.length > a.length ? b : a), '');
  return `${failed.length.toLocaleString('en-US')} file${failed.length === 1 ? '' : 's'} of ${folder} could not be opened by the browser (${failed.slice(0, 3).join(', ')}${failed.length > 3 ? '…' : ''}). `
    + `On Windows this is most often a path longer than 260 characters (here ${folder}/${longest} is already ${folder.length + 1 + longest.length} characters, before the path of ${folder} itself): `
    + `give the folder a short path: ${SHORT_PATH}, then drop X:\\; or copy it to a shorter path.`;
}

/** One file of a folder handle by relative path, or null. */
export async function fileInFolder(dir: FSDirHandle, relPath: string): Promise<File | null> {
  try {
    const parts = relPath.split('/').filter(Boolean);
    let d: FileSystemDirectoryHandle = dir;
    for (const p of parts.slice(0, -1)) d = await d.getDirectoryHandle(p);
    return await (await d.getFileHandle(parts[parts.length - 1])).getFile();
  } catch { return null; }
}

// ---------------- Folder input and drops (every browser) ----------------

/** Files of a `webkitdirectory` input: the folder name and paths inside it. */
export function filesFromFolderInput(list: FileList): { folder: string | null; files: PathedFile[] } {
  const files: PathedFile[] = [];
  let folder: string | null = null;
  for (const f of Array.from(list)) {
    const rel = (f as any).webkitRelativePath as string | undefined;
    if (rel && rel.includes('/')) {
      const [top, ...rest] = rel.split('/');
      folder = folder ?? top;
      if (keep(f.name)) files.push({ file: f, path: rest.join('/') });
    } else if (keep(f.name)) files.push({ file: f });
  }
  return { folder, files };
}

/**
 * Files of a drop: plain files as they are; a dropped folder is walked (every browser, through
 * webkitGetAsEntry) and its files carry their relative paths. Chromium also gives the handles.
 */
export async function filesFromDrop(dt: DataTransfer): Promise<{ folder: string | null; folderHandle: FSDirHandle | null; files: PathedFile[]; fileHandles: Map<string, FSHandle>; /** dropped files that are not alignments: session files (.json) */ others: File[]; /** files of dropped folders the browser could not open (paths from the folder dropped) */ unreadable: string[] }> {
  const unreadable: string[] = [];
  const files: PathedFile[] = [];
  const fileHandles = new Map<string, FSHandle>();
  const others: File[] = [];
  let folder: string | null = null, folderHandle: FSDirHandle | null = null;
  // Everything the DataTransfer can give is taken now, synchronously: browsers (Chrome first) empty the item list
  // and `dt.files` as soon as the drop handler yields, so a getAsFile() after an await returns null.
  const items = Array.from(dt.items || []);
  const entries = items.map(it => (typeof it.webkitGetAsEntry === 'function' ? it.webkitGetAsEntry() : null));
  const plain = items.map(it => (it.kind === 'file' ? it.getAsFile() : null));
  const fallback = Array.from(dt.files || []);
  const handlePromises = items.map(it => (typeof (it as any).getAsFileSystemHandle === 'function' ? (it as any).getAsFileSystemHandle().catch(() => null) : Promise.resolve(null)));
  const readDir = (d: FileSystemDirectoryEntry): Promise<FileSystemEntry[]> => new Promise((resolve, reject) => {
    const reader = d.createReader(); const all: FileSystemEntry[] = [];
    const step = () => reader.readEntries(batch => { if (!batch.length) resolve(all); else { all.push(...batch); step(); } }, reject);
    step();
  });
  const toFile = (e: FileSystemFileEntry): Promise<File> => new Promise((resolve, reject) => e.file(resolve, reject));
  const failed: string[] = [];
  const walk = async (e: FileSystemEntry, prefix: string, depth: number) => {
    if (files.length >= MAX_FILES) return;
    if (e.isDirectory) {
      if (depth < MAX_DEPTH) {
        let children: FileSystemEntry[];
        try { children = await readDir(e as FileSystemDirectoryEntry); } catch { failed.push(`${prefix}${e.name}/`); return; }
        for (const c of children) await walk(c, `${prefix}${e.name}/`, depth + 1);
      }
    } else if (keep(e.name)) {
      try { files.push({ file: await toFile(e as FileSystemFileEntry), path: `${prefix}${e.name}` }); } catch { failed.push(`${prefix}${e.name}`); }
    }
  };
  // the handles (Chromium) are waited for a moment only: a drop never hangs on one that does not come
  const handles = await Promise.race([
    Promise.all(handlePromises),
    new Promise<null[]>(res => setTimeout(() => res(items.map(() => null)), 3000)),
  ]);
  for (let i = 0; i < items.length; i++) {
    const e = entries[i], h = handles[i];
    if (e?.isDirectory || h?.kind === 'directory') {
      const name = e?.name ?? h!.name;
      folder = folder ?? name;
      if (h && h.kind === 'directory' && !folderHandle) folderHandle = h as FSDirHandle;
      // paths are relative to the dropped folder itself. Listed through its handle where the browser gives one
      // (Chromium), whose route failed less than the entry API's readEntries() (EncodingError); the entries otherwise
      // (Firefox, Safari), and as the fallback. A file neither can open (on Windows, a path past 260 characters) is
      // left out and reported (unreadable), the others kept.
      // the two routes: the handle's (Chromium) first; the entries' when there is no handle, when the handle could not
      // list the folder, or opened none of its files
      type Route = { files: PathedFile[]; failed: string[] } | { error: unknown };
      const viaHandle = async (): Promise<Route> => {
        const failedHere: string[] = [];
        try { return { files: await filesInFolder(h as FSDirHandle, failedHere), failed: failedHere }; } catch (error) { return { error }; }
      };
      const viaEntries = async (): Promise<Route> => {
        const at = files.length, failedAt = failed.length;
        try {
          for (const c of await readDir(e as FileSystemDirectoryEntry)) await walk(c, '', 0);
          return { files: files.splice(at), failed: failed.splice(failedAt) };
        } catch (error) { files.length = at; failed.length = failedAt; return { error }; }
      };
      const a: Route | null = h && h.kind === 'directory' ? await viaHandle() : null;
      const b: Route | null = e?.isDirectory && (!a || 'error' in a || (!a.files.length && a.failed.length)) ? await viaEntries() : null;
      const ok = [a, b].filter((r): r is { files: PathedFile[]; failed: string[] } => !!r && !('error' in r)).sort((x, y) => y.files.length - x.files.length)[0];
      if (!ok) {
        const failure = (a && 'error' in a ? a.error : null) ?? (b && 'error' in b ? b.error : null);
        const text = `${(failure as Error)?.name ?? ''} ${(failure as Error)?.message ?? failure}`;
        const long = /not be found|NotFound|malformed|Encoding/i.test(text);
        throw new Error(`the folder ${name} could not be listed (${(failure as Error)?.message || failure}).${long ? ` On Windows this is most often a path longer than 260 characters: give the folder a short path: ${SHORT_PATH}; or copy it to a shorter path.` : ''} Drop it again, or choose it with Add › Folder…`);
      }
      files.push(...ok.files);
      unreadable.push(...ok.failed);
    } else {
      const f = plain[i];
      if (!f) continue;
      if (keepDropped(f.name)) { files.push({ file: f }); if (h && h.kind === 'file') fileHandles.set(f.name, h as FSHandle); }
      else others.push(f);
    }
  }
  if (!items.length) for (const f of fallback) { if (keepDropped(f.name)) files.push({ file: f }); else others.push(f); }
  return { folder, folderHandle, files, fileHandles, others, unreadable };
}
