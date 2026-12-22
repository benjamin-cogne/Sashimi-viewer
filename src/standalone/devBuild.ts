/** the unreleased build published under /dev/ (.github/workflows/pages.yml): what is not part of a release shows there only */
export const DEV_BUILD = import.meta.env?.VITE_DEV_MODE === '1';
