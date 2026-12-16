/** The project mark (docs/logo): three exons, canonical arcs, and a dashed red arc skipping the middle exon. */
export function Logo({ size = 28 }: { size?: number }) {
  // exons and canonical arcs in a light teal: the mark sits on the dark app bar
  const ink = '#93d2c9';
  return (
    <svg width={size} height={size} viewBox="0 0 64 64" aria-hidden="true" className="shrink-0">
      <path d="M11 46 Q21.5 14 32 46 M32 46 Q42.5 14 53 46" fill="none" stroke={ink} strokeWidth="3.5" strokeLinecap="round" />
      <path d="M11 46 Q32 -26 53 46" fill="none" stroke="#f87171" strokeWidth="3.5" strokeLinecap="round" strokeDasharray="5 4" />
      <path d="M18 51 H25 M39 51 H46" stroke={ink} strokeWidth="2.5" strokeLinecap="round" />
      <rect x="4" y="46" width="14" height="10" rx="1.5" fill={ink} />
      <rect x="25" y="46" width="14" height="10" rx="1.5" fill={ink} />
      <rect x="46" y="46" width="14" height="10" rx="1.5" fill={ink} />
    </svg>
  );
}
