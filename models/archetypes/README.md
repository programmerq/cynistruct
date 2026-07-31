# Archetype library

cynistruct is a **general** space-frame / body-structure solver: the numeric core
carries no application-domain vocabulary. A body structure enters the tool as an
ordinary input deck (see [`../../README.md`](../../README.md) → "Input-YAML
schema"). An **archetype** is a body-structure family expressed as one such deck:

| Archetype | What it is | Status |
|---|---|---|
| `2door` | generic 2-door greenhouse (rockers, A/B pillars, roof rails, floor + roof rings, cross-bracing) | reference fixture today: [`../2door_generic.yaml`](../2door_generic.yaml) |
| `pickup` | cab + open bed | planned (topology TBD by the spaceframe session) |
| `truck` | body-on-frame ladder | planned (adds `body_mount` joint class) |

**Invariant — adding an archetype requires zero solver change.** Each archetype
is just a deck the existing loader reads; the parametric generator
(`include/loadpath/frame_gen.hpp`) remains for sweeps, but committed static decks
are the analyzer's regression corpus.

## The relocation is deferred (on purpose)

The design spec relocates fixtures into `models/archetypes/<name>.yaml` (with a
companion `<name>.expect.yaml` role manifest per archetype). That physical move is
**deferred** in this build phase to avoid breaking the test/CLI/HTML paths that
reference `models/2door_generic.yaml` today — the relocation is a separate,
mechanical follow-up commit. This directory currently documents the **concept**
and the intended layout; the reference 2-door deck still lives one level up.

Follow-up (tracked): move `2door_generic.yaml` → `archetypes/2door.yaml`, add the
`pickup` / `truck` decks, and author each `<name>.expect.yaml` role
manifest (the companion completeness/archetype analyzer diffs a model's `role:`
tags against that manifest).

## The semantic seam (why decks carry `archetype:` / `role:` / `tags:`)

These optional, **solver-ignored** hooks (parsed into `ModelDoc` side-tables,
never into the numeric `Model`) are what let the companion analyzer reason about
completeness without the solver encoding any archetype prior:

```yaml
archetype: 2door
nodes:
  - {id: FL, x: 700, y: -700, z: 0, role: front_ring, tags: [corner, front]}
members:
  - {id: rockerL, from: FL, to: ML, section: rail, material: al, role: rocker}
```

A deck carrying them solves **byte-identically** to one without — enforced by the
`test_vehicle_agnostic` guard. Untagged decks stay valid; the analyzer falls back
to geometry heuristics. See `include/loadpath/diagnostics.hpp` for the
matrix-side completeness checks the analyzer consumes.
