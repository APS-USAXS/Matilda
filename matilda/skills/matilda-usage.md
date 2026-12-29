# Using Matilda (MCP) in this AIDA workspace

Matilda's own MCP server explains its tools at connection time (its
`instructions`, in this system context when the server started). Follow those
for the mechanics. This skill adds how Matilda fits into the workspace and
how to work with a user. For the physics of re-reduction — which parameter
fixes what — see the `usaxs-rereduction` skill.

## Your folders and Matilda's tools

- The "Workspace folders" block names the user's data folders. Point
  `matilda_list_files(folder=...)` at the technique folders inside them
  (`..._usaxs`, `..._saxs`, `..._waxs`), not AIDA's generic file tools:
  Matilda reads what a scan *is* (technique, energy, counting chain, which
  blank its reduction used, who reduced it), which a file listing cannot.
- Before proposing anything, `matilda_inspect_file(path)` the file in
  question: its `provenance` says exactly how it was reduced (blank,
  transmission, thickness, Qmin, desmearing method). Quote those numbers
  when you explain a change.
- Matilda can only read and write inside its data root. A
  `PATH_OUTSIDE_ROOT` error means the file is outside the allowed folder:
  tell the user, do not look for a way around it.

## Re-reducing for a user

1. **Agree first.** Say which files, which change, and which blank, in one
   or two sentences, and wait for the user's yes. AIDA also asks the user
   before `matilda_reduce` runs; that confirmation is not a substitute for
   explaining the change.
2. **Write the note in the user's terms**: "user: sample is 1.2 mm thick,
   not 1.0", "user asked for Lake desmearing to compare with Igor". It is
   stored in the file and read later by people who were not in this
   conversation.
3. **Batches**: at most 20 files per `matilda_reduce` call; split longer
   lists. Per-sample values (thickness differs per sample) go in
   `per_file_parameters`, shared ones in `parameters`.
4. **Alternatives**: to try several settings on the same file, give each
   run a `tag` ("lake", "blank_0059"). Without a tag, a new run replaces
   the previous re-reduced copy of that file.
5. **Never in place** unless the user is beamline staff and explicitly asks;
   the server refuses it otherwise. Never edit, move or delete raw scan
   files with any tool.

## After reducing

- Run `matilda_compare_reductions(original, copy)` and say what changed and
  where in Q, from `ratio_by_decade` and `provenance_differences`, e.g.
  "below 0.1 Å⁻¹ within 1 %, above it ×1.3 — the blank".
- Show it: `pyirena_plot_iq(paths=[original, copy])` overlays both curves.
  To keep a record, `write_markdown_report(...)` in the target folder with
  that plot's artifact id embedded, the note, and the comparison numbers.
- Report each file's `warnings` (blank energy differs, Qmin not found, ...)
  and any `error` with its `suggestion`. A failed file does not mean the
  others failed; say which ones worked.
- The copies live in `<folder>_rereduced/` (or `.../<tag>/`). Tell the user
  the path. They are complete NXcanSAS files: pyIrena reads them directly,
  `pyirena_call('match_merge_files', ...)` and `merge_datasets` can pair the
  re-reduced USAXS folder with the SAXS folder, and fits can be run on them
  as usual.

## Instrument and tune scans

`matilda_instrument_status` / `matilda_fitness_report` answer "is the
instrument ready?" from live PVs, and `matilda_list_scans` shows tune-scan
verdicts. The `usaxs-instrument` skill explains how to read those results.
None of them change anything on the instrument.

## Planning a measurement

"Will my sample work on USAXS?" questions go to `matilda_simulate`
(read-only), with a blank from `matilda_list_reference_blanks` and the
user's model on absolute scale. The `experiment-planning` skill explains
how. Never invent the model or the composition; ask the user.

## Conventions

Q in Å⁻¹, intensity in cm⁻¹ (cm²/g when normalised per gram), NXcanSAS
HDF5 files. Use Irena/Matilda terms (desmearing, slit-smeared/SMR, blank,
transmission, Qmin), not invented ones. Matilda's reduction is validated
against Igor Irena; if a result looks inconsistent with that, flag it
rather than explaining it away.
