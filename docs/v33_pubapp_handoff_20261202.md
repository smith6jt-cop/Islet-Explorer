# Approved v33 input for the PubApp release

The owner approved the 20-donor v33 QuPath project on December 2, 2026. The approved structure and marker methods are in commit `6c1626cdded0a5f8683513ab9914396c9523ae88`. The release session can begin the cohort rebuild from the pinned copy in the shared workspace.

## Inputs

The private bundle is `data/development/v33-pubapp-handoff/` in the shared analysis checkout. Its scientific-input checksum list, `snapshot.sha256`, has SHA-256 `0cf5619e2bf0294ad3049f2111d0d5d8b8858a080cff5d8dd8a0bb0481d708a5`. It pins the project, corrected measurements, calibrations, native masks and QuPath readback receipts. The private approval record also pins the registered OME image manifest and its full-file checksums. The handoff in that directory gives the absolute paths and verification commands for a separate release worktree. The earlier project verification receipt records its build-time candidate status. The dated approval applies to the snapshot identified here.

| Bundle path | Role in the release |
| --- | --- |
| `qupath-snapshot/project.qpproj` | Saved hierarchies, reviewed Tissue and endocrine outlines, object UUIDs and cell assignments |
| `registered_images.json` and `donor_inputs.json` | Registered image paths and hashes, native shape, X/Y calibration, marker planes, object gate and hierarchy digests per donor |
| `native_masks/<donor>/` and `native_masks.json` | Native pixel masks for Lymphatic (PDPN), Capillary (CD31), CD34 sensitive, Nerve and Collagen IV |
| `physical-marker-measurements/cells/<donor>.parquet` | Corrected PDPN and HLADR measurements, keyed by donor and original cell UUID (`object_id`) |
| `reviewed_cores.tsv` | Original reviewed core names, UUIDs, classes and calibrated areas for the release crosswalk |
| `saved_polygon_readback.json` | Fresh QuPath readback of five saved layers per donor, matching all 100 native masks |

Use the named marker channels in each registered image. For the five donors listed in the acquisition audit, the corrected project and tables already assign C9 to PDPN and C10 to HLADR. A second swap would reverse the correction. The per-cell QC flag identifies the calibration population. Join the release session’s revised eligibility and typing outputs by donor and UUID. The saved project retains the reviewed cell phenotypes. Use the saved **Lymphatic annotations** for vessel geometry. Supported PDPN has priority on a qualifying CD34 structure. CD31 and CD34 can share blood-endothelial pixels, and collagen IV is independent. The reviewed Tissue outline bounds all structure layers. The classifier has no muscular-wall exclusion.

## Release session

1. Integrate this merge into `prepare/v33-cohort-20261202`. Its reviewed-core exporter and UUID crosswalk are in `c154ec7`. Verify the input manifests before exporting scientific results.
2. Match previous edge decisions by donor and UUID. Inspect all four sides and corners against registered acquisition coverage, including black margins and thin objects. The historical 5 µm inset used the TIFF rectangle. Record each changed UUID and its disposition.
3. Classify the complete calibrated core outline before cell QC. Assign areas below 962 µm² to Cluster and areas at or above 962 µm² to Islet. Preserve Singles and issue the old-to-new name crosswalk. Eligibility requires a QC-passing endocrine cell in the core and a QC-passing cell in the peri band. QC-excluded cells contribute only to the physical footprint.
4. Rebuild the affected analyses and app package using those decisions. Reconcile UUIDs, classes, eligibility, exported counts and downloads through development. Promote the same validated package to production with rollback available. The remaining analysis and release scope is in the [full-cohort release plan](full_dataset_v33_pubapp_plan_20261202.md).
