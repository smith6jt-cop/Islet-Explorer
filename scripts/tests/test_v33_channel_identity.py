"""The historical channel correction is bound to the acquisition file identity."""

import json
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/typing"))
import codex_typing as typing


class ChannelIdentityTest(TestCase):
    def test_historical_corrected_and_unrelated_files(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            image = root / "original.tif"
            image.write_bytes(b"source")
            stat = image.stat()
            source = {"path": str(image), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
            (root / "physical_channel_sources.json").write_text(json.dumps({"ND_6356": source}))

            def names(path, pair):
                entry = {"entry_id": 1, "image_name": "ND_6356", "image_path": str(path)}
                (root / "project_manifest.json").write_text(json.dumps({"entries": [entry]}))
                channels = [{"name": n} for n in [*"abcdefgh", *pair]]
                server = root / "qupath/data/1/server.json"
                server.parent.mkdir(parents=True, exist_ok=True)
                server.write_text(json.dumps({"metadata": {"channels": channels}}))
                return typing.channels(root, 1)[8:10]

            historical = ["HLADR", "PDPN"]
            corrected = ["PDPN", "HLADR"]
            with patch.dict(os.environ, {"V33_PHYSICAL_CHANNEL_SOURCES": str(root / "physical_channel_sources.json")}):
                self.assertEqual(names(image, historical), corrected)
                self.assertEqual(names(image, corrected), corrected)
                self.assertEqual(names(root / "reprocessed.tif", historical), historical)
                with self.assertRaises(ValueError):
                    names(image, ["CD31", "HLADR"])
                image.write_bytes(b"changed source")
                with self.assertRaises(ValueError):
                    names(image, historical)
