# Consolidate Islet Explorer into `main`, then update the full cohort

**December 2 handoff.** The owner approved the 20-donor v33 inputs. The release session can use the [approved snapshot and rebuild instructions](v33_pubapp_handoff_20261202.md).

**Git cleanup can proceed while v33 finishes. The cohort rebuild and PubApp rollout wait for the completed 20-donor handoff.** This session is in read-only Plan Mode. Saving the repository file, creating commits, opening PRs, and merging are pending.

## 1. Save the plan and preserve outstanding work

- First save this plan to `docs/full_dataset_v33_pubapp_plan_20261202.md` in a documentation-only commit.
- Inventory both independent checkouts. The home checkout has 8 registered worktrees and the `/data` checkout has 57, including 7 whose directories are already absent. Record branch and detached tips, stashes, staged and unstaged changes, untracked source, and any data or release process that depends on a worktree path.
- Preserve unique work before cleanup. The two stashes point to the same commit, and the v27 and v29 worktrees carry the same 19-file patch. Reconcile that patch once, including its four pipeline files. Keep manuscript drafts, chat archives, and unpublished outputs recoverable locally. Leave the active v33 worktree available to its current session.

## 2. Create, review, and merge focused PRs

- Reconcile the recorded production app at `281f978` with the published release branch in a fresh integration worktree. GitHub `main` is 381 commits behind production. The December 1 fixes have patch-equivalent copies, but the production and GitHub-facing trees still differ across 26 files. Verify trajectory rooting, Singles handling, donor controls, Spatial filtering, and distance smoothing against production. [Merged PR #13](https://github.com/smith6jt-cop/Islet-Explorer/pull/13)
- Group the remaining unique changes into focused commits and PRs for the verified production baseline, analysis code and tests, and documentation or tooling. Finalized v33 methods get their own PR after handoff. Inspect the commits and files each PR would make public before pushing.
- Review each PR’s complete diff, run the relevant R, Python, browser, and release checks, resolve findings, then merge into `main` in dependency order. Both existing draft PR heads are ancestors of production. Verify their coverage on merged `main`, then close any superseded drafts with a reference to the integrating PR. [PR #11](https://github.com/smith6jt-cop/Islet-Explorer/pull/11) · [PR #12](https://github.com/smith6jt-cop/Islet-Explorer/pull/12)
- Retire redundant branches and worktrees after verifying that their work is merged or recoverable and their paths are free of active dependencies. Finish with a disposition for every branch, worktree, stash, and dirty change, plus links to the merged PRs.

## 3. Verify the finalized v33 cohort and its edge cases

- On completion handoff, pin the exact source, registered images, calibration, saved QuPath hierarchies, and native structure masks. Reopen and verify that snapshot before producing scientific outputs.
- Match prior edge-case decisions by donor and object UUID. The earlier audit measured the **5 µm inset from the TIFF rectangle**, which leaves the reported black-margin cases unverified. Check all sides and corners of all 20 images against acquisition coverage and registered raw channels. Overlay the acquired field, Tissue outline, inset, and flagged objects. Review long, thin edge objects alongside genuine slender structures. Correct confirmed offsets and record each affected UUID, disposition, and downstream count change. [Prior edge audit](</data/panc_CODEX/Islet-Explorer/output/app_hypotheses_20261104/shared/edge/edge_manifest.json:21>)
- Preserve reviewed object outlines and cell assignments. Apply the area rule to the full calibrated core outline before cell QC. Below **962 µm²** becomes `Cluster_N`; at or above it becomes `Islet_N`. Preserve Singles and issue an old-to-new name crosswalk. Use the established eligibility decisions requiring a QC-passing endocrine cell in the core and a QC-passing cell in the peri band. QC-excluded cells contribute only to the existing physical footprint.

## 4. Rebuild the analyses and release the PubApp

- Remove four- and ten-cell restrictions throughout cohort selection, feature generation, graph fitting, root selection, summaries, and exports. Replace count-defined size comparisons with area classes or continuous core area. Rebuild affected spatial and trajectory analyses, H1–H10, Maigan/Data Clinic, peri-beta, PancFloyd, and JI outputs, including their figures, tables, and methods.
- Remove **Pseudotime by Donor Annotation** and its dedicated controls and renderers from Trajectory. Rename the Spatial neighborhood card and its download labels to **Immune Cell Prevalence**, preserving the existing prevalence calculation.
- Reconcile UUIDs, eligibility, classes, counts, and downloads from QuPath through the packaged app. Test the exact 962 µm² boundary, minimally populated eligible objects, empty regions, corrected image margins, renamed-object links, and both UI changes. Verify the immutable app and data package on development, then promote that same package to production with rollback available.
