---
name: citing-a-source
description: The citation standard for cynistruct — edition and page or equation number, a resolving identifier, an explicit paywall note, and "could not determine" where a check failed. Use when adding or editing any formula, constant, material property, joint rate, or reference-case number, and when touching docs/references.md.
---

# Citing a source

**The bar is what a thesis committee would accept.** If a citation would not
pass in a student project, it does not pass here. The owner of this project cares
more about citing sources well than about being credited for the code.

## The four requirements

### 1. Edition and location, not author-year

"See Cook" is not a citation. "Cook, Malkus, Plesha & Witt, 4th ed., §2.10" is.
Give the edition, and the page, section or equation number. For a numbered
equation, note whether the number is stable across editions — `docs/formulation.md`
carries exactly such a note, and it is honest rather than lazy.

### 2. The identifier must resolve

Prefer a DOI. **Check it** — resolve it against the CrossRef API and confirm the
returned author, year and title match what you are claiming:

```bash
curl -s "https://api.crossref.org/works/10.1061/JSDEAG.0000997" \
  | python3 -c "import json,sys; m=json.load(sys.stdin)['message']; \
    print(m['author'][0]['family'], m['issued']['date-parts'][0][0], m['title'][0])"
```

Do **not** verify a DOI by fetching `doi.org/...` with curl. ASCE, ASME, AIAA and
ASTM all return `403` to a bare client, and a 403 says nothing about whether the
DOI exists. Do not verify one from a search-result snippet either — writing this
repository's bibliography caught a DOI, copied from a plausible-looking snippet,
that belonged to an entirely unrelated paper.

Where no DOI exists (pre-war journals, 19th-century monographs, books), give an
identifier that does resolve: an ISBN with the publisher's page, an NTRS record,
a named archive.

### 3. State the paywall

If a source is behind a paywall, the entry says so. A reader who follows a link
and hits a paywall you knew about has been wasted; a reader who was told will
find another route. `docs/references.md` uses `open` / `paywalled` / `library`.

### 4. "Could not determine", with what you checked

Where something could not be established, write **could not determine** and name
what you did check. `docs/references.md` has a section of exactly these, and
`docs/validation_reference_cases.md` records, for instance, that CSI's Problem
1-001 was scanned in full for `copyright|reserved|reproduc|permission` with zero
hits — which is evidence about the search, not a licence grant.

Never round "I could not check this" up to "verified".

## Confidence flags

Existing documents carry `verified` / `probable` / `uncertain` from earlier
research passes. Keep them, and keep them honest:

- **verified** — checked against a primary or authoritative record.
- **probable** — the method or venue is corroborated but the primary document was
  not opened, or a detail (exact page, author list, paper number) is unconfirmed.
- **uncertain** — existence or attribution is in doubt.

A `probable` detail must not be relied on for a coefficient, a pagination or an
author list without confirming it first.

## Where new sources go

`docs/references.md`, in the section matching what the source is used for, with
an access flag and a note saying where in the code it is used. If it is cited
nowhere in the code, ask whether it belongs.
