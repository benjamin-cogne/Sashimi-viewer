/**
 * What a patient made from an alignment (the CNV screen's read-depth scan) adds to its tab on the CNVs page: a strip
 * under the tab's banner (the scan's summary, its GC correction and its switch, the check of the calls with their
 * reads), drawn by who made the scan and registered here under the patient's key. The module knows it only as a node:
 * it imports nothing of the reads viewer. A patient from imported files has none.
 */
import type { ReactNode } from 'react';

export interface CghScanExtra {
  /** the strip of this patient, shown on its own tab */
  strip: () => ReactNode;
}
const extras = new Map<string, CghScanExtra>();
export const cghScanExtras = {
  register(key: string, x: CghScanExtra) { extras.set(key, x); },
  drop(key: string) { extras.delete(key); },
  of: (key: string | null | undefined): CghScanExtra | undefined => (key ? extras.get(key) : undefined),
};
