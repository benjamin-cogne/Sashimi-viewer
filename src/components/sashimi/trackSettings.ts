import type { ViewerSettings } from '../SashimiViewer';

/** reads a junction arc or a structural hint needs, unless set otherwise */
export const MIN_READS_DEFAULT = 3;

/** What a kind of alignment track (RNA, DNA) is read with: each has its own. */
export type TrackKind = 'rna' | 'dna';
/** The DNA tracks' own settings; the RNA tracks' are the fields of ViewerSettings (reads, readsAll, readsSample, minVafPct, minJunctionReads). */
export interface DnaTrackSettings {
  reads: boolean; readsAll: boolean; readsSample: number | null; minVafPct: number;
  /** reads a structural hint needs */
  minReads: number;
  /** minReads was typed by the user and applies as it is; false = the default, which asks 20 on a track deeper than 200× */
  minReadsSet?: boolean;
}
/** The DNA tracks' settings of a state; one saved before they were separate shared a single set with the RNA tracks. */
export const dnaSettingsOf = (s: Partial<ViewerSettings>): DnaTrackSettings => s.dna ?? {
  reads: !!s.reads, readsAll: !!s.readsAll, readsSample: s.readsSample ?? null, minVafPct: s.minVafPct ?? 10,
  minReads: s.minJunctionReads ?? MIN_READS_DEFAULT,
  // sessions from before the flag: a value other than the default was typed
  minReadsSet: s.minJunctionReadsSet ?? (s.minJunctionReads != null && s.minJunctionReads !== MIN_READS_DEFAULT),
};
/** Whether a state shows the reads of its tracks of a kind. */
export const readsOnFor = (s: Partial<ViewerSettings>, kind: TrackKind) => (kind === 'dna' ? dnaSettingsOf(s).reads : !!s.reads);
