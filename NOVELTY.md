# Novelty check (2026-12-29, before computing and repeated before publishing)

Problem: Erdős #1108 — let A be the set of sums of distinct factorials
(positive indices). Does A contain only finitely many k-th powers (k>=2)?
Does A contain only finitely many powerful numbers (every prime divisor
occurs with exponent >= 2)? Status: open; no prize found in the sources
checked.

What was already known / claimed (December 2026):
- Perfect-power half: exhaustive to {0!,...,30!} (EPAD submission aw2ehd,
  VERIFIED 2026-12-27): exactly 21 perfect powers including 0. That
  submission explicitly leaves the powerful half untouched, saying
  powerful numbers (OEIS A115645) were feasible exhaustively only to
  N<=15 and left for future work.
- EPAD day article on #1108 reports an enumeration of all nonempty
  subsets of {1!,...,20!} finding 18 perfect powers and 7 further
  powerful numbers (25 in total excluding 1; 26 including 1). This is
  the strongest prior exhaustive powerful range we found.
- Hexagon/alphaXiv preprint (Pineda Montoya, 15-16 Dec 2026): perfect
  powers through index 86; powerful finiteness only under truncated
  Vojta / for signed sums of few terms. No exhaustive powerful census
  beyond 20! found there.
- Zenodo/DataCite title searches for "Erdos 1108 powerful factorial"
  returned the above items and valuation/counting results, no
  exhaustive powerful census beyond 20!.
- OEIS: A115645 is the associated sequence (per erdosproblems.com tags
  via secondary notes). We could not retrieve the OEIS page/b-file
  directly in this session (search did not return it); this is a
  declared gap. The EPAD statements above are our frontier evidence.
- teorth/community database: not retrieved directly in this session
  (declared gap); EPAD board/status and the submissions above were used.
- Own repositories (davidbp87-droid): no #1108 repository exists.

Conclusion: an exhaustive powerful census for {1!,...,22!} extends the
prior exhaustive range (20!) by two indices / a factor 4 in subsets.
Negative searches are not a proof of priority.
