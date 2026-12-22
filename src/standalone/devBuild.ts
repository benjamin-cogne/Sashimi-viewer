/**
 * What is not part of a release (unreleased): shown in the build published under /dev/ (.github/workflows/pages.yml),
 * and where a plugin asks for it (showUnreleased, as it loads).
 */
export const DEV_BUILD = import.meta.env?.VITE_DEV_MODE === '1';
let shown = DEV_BUILD;
export const unreleased = () => shown;
export const showUnreleased = () => { shown = true; };
