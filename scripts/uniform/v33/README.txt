QuPath v33 native structure methods

Use the approved QuPath hierarchies and matched per-cell measurements for release
exports. The release handoff is in docs/v33_pubapp_handoff_20261202.md.

The saved project contains the classifier, native polygonizer, per-donor input
masks, calibration, Tissue geometry and reference digests in review/. The QuPath
script "Create native structure objects.groovy" runs review/method/create_v33.py
and compares all five resulting pixel masks to their saved review receipts.
The entry point selects the acquisition-based implementation for inputs marked
baseline_kind=physical_acquisition and the archived baseline for the other donors.

The classifier runs on median-filtered physical PDPN and applies the donor-specific
object mean and area gates. Supported PDPN takes priority on qualifying CD34.
CD31 and CD34 can coincide within blood endothelium. Collagen IV is independent.
The reviewed Tissue outline is the boundary. Smooth-muscle proximity is unused.
For a release readback, run verify_saved_masks.py on a copy of the saved project.
It reads saved polygons and writes a separate JSON receipt.

Reconstruction from the stored intermediate inputs uses approved_pdpn.py,
create_v33.py, create_acquisition_objects.py and the files in review/method.
Use a fresh output directory for a replay. The complete private review-field
references used by review_fields.py are in data/development/v33-pubapp-handoff/review_fields.
Historical cohort preparation scripts require the v32 archive and its review
references. The per-donor acquisition audit and physical-marker-measurements/
manifest.json identify the historical measurement sources and the outputs.

For reconstruction on another checkout, set V33_ARCHIVE_ROOT to the checkout
holding the restored acquisition and calibration archives, and V33_QUPATH to
the QuPath executable. Run the Python entry points with the analysis interpreter.
The historical typing reader accepts V33_PHYSICAL_CHANNEL_SOURCES as the path
to physical-marker-measurements/physical_channel_sources.json inside the private
handoff. The measurement builder accepts --raw-root, --archive and --channel-audit.
