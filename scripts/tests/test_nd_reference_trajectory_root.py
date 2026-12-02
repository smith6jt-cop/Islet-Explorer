"""The trajectory starts at an observed beta-preserved ND object in both engines."""
from pathlib import Path
import shutil
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from test_live_trajectory_features import COMPONENT_LABELS, feature_table, fit, reset_module, trajectory


def reference_example():
    # Low-beta T1D and ND objects occur at both diameter endpoints. The inner
    # beta-preserved profiles are 0, .25, .5, .75 for A, 6 for B and 9 for C.
    # Equal donor weights place their center at 5.125, whose nearest member is B.
    members = [
        (-100, "T1D", "T1", 0), (-99, "ND", "A", 1), (-98, "ND", "B", 0),
        (99, "ND", "C", 0), (100, "T1D", "T2", 0),
        (0, "ND", "A", 10), (.25, "ND", "A", 10), (.5, "ND", "A", 10), (.75, "ND", "A", 10),
        (5.125, "ND", "B", 2), (9, "ND", "C", 3),
        (6, "T1D", "T1", 4), (6, "ND", "B", 4), (6, "ND", "B", 4),
    ]
    x, status, donor, beta = zip(*members)
    profiles, inv = np.unique(x, return_inverse=True)
    d = pd.DataFrame({
        "case_id": donor, "donor_status": status,
        "islet_id": [f"islet_{i:02}" for i in range(len(members))],
        "n_core_Beta cell": beta, "n_endocrine_core": 10,
    })
    d.loc[d.index[-3:], "islet_id"] = ["a_non_ND", "z_ND", "b_ND"]
    dm = np.column_stack([np.ones(len(profiles)), profiles])
    return dm, np.array([1., .8]), inv, d


class NDReferenceRoot(unittest.TestCase):
    def test_donor_balanced_upper_quartiles_pick_an_observed_nd_member(self):
        dm, ev, inv, d = reference_example()
        expected = (int(inv[-1]), "b_ND", "B")
        self.assertEqual(trajectory._nd_reference_root(dm, ev, inv, d), expected)

        # Neither resampling a participant's profiles nor relabeling other
        # disease groups may change the selected reference or the tie-break.
        indices = np.r_[np.arange(len(inv))[::-1], np.repeat([5, 9], 100)]
        repeated = d.iloc[indices].copy().reset_index(drop=True)
        repeated["donor_status"] = repeated.donor_status.replace("T1D", "Aab+")
        self.assertEqual(trajectory._nd_reference_root(-dm, ev, inv[indices], repeated), expected)

    def test_distances_use_multiscale_diffusion_coordinates(self):
        # The donor centers average to (0, 0). Raw Euclidean distance would
        # choose A, while B is closest in the slower, more heavily weighted mode.
        dm = np.array([[1, -3, 0], [1, 1, 4], [1, 2, -4]], dtype=float)
        d = pd.DataFrame({"islet_id": ["islet_A", "islet_B", "islet_C"],
                          "case_id": ["A", "B", "C"], "donor_status": "ND",
                          "n_core_Beta cell": 8, "n_endocrine_core": 10})
        result = trajectory._nd_reference_root(dm, np.array([1., .9, .1]), np.arange(3), d)
        self.assertEqual(result, (1, "islet_B", "B"))

    def test_missing_or_invalid_reference_returns_an_error(self):
        dm, ev, inv, d = reference_example()
        d["n_core_Beta cell"] = 0.
        d["n_endocrine_core"] = 10.
        nd_rows = d.index[d.donor_status == "ND"]
        d.loc[nd_rows[:7], "n_core_Beta cell"] = [np.nan, -1, 11, np.inf, 1, 1, -1]
        d.loc[nd_rows[4:7], "n_endocrine_core"] = [0, np.nan, -10]
        d.loc[nd_rows[-2:], "n_core_Beta cell"] = 5.
        d.loc[nd_rows[-2:], "case_id"] = [None, ""]
        for data in (d, d.assign(donor_status="T1D"), d.drop(columns="n_core_Beta cell")):
            with self.subTest(columns=list(data), groups=list(data.donor_status.unique())):
                with self.assertRaisesRegex(ValueError, "(?i)ND|beta"):
                    trajectory._nd_reference_root(dm, ev, inv, data)
                graph = SimpleNamespace(n_obs=len(dm), obsm={"X_diffmap": dm}, uns={"diffmap_evals": ev})
                sc = SimpleNamespace(tl=SimpleNamespace(diffmap=lambda *args, **kwargs: None))
                ctx = dict(sc=sc, A=graph, sub=data, inv=inv)
                with patch.object(trajectory, "_context", return_value=ctx):
                    result = trajectory.compute_pseudotime()
                self.assertRegex(result["error"], "(?i)ND|beta")
                self.assertNotIn("pseudotime", result)

    @unittest.skipUnless(shutil.which("Rscript"), "R needed for destiny selector parity")
    def test_destiny_selector_matches_python_on_the_same_diffusion_embedding(self):
        dm, ev, inv, d = reference_example()
        source = Path(trajectory.__file__).resolve().parents[1] / "R/barlow_pseudotime.R"
        code = """
args <- commandArgs(TRUE)
source(args[1])
d <- read.csv(file.path(args[2], "objects.csv"), check.names = FALSE, colClasses = c(case_id="character"))
dm <- as.matrix(read.csv(file.path(args[2], "coords.csv")))
r <- barlow_nd_reference_root(dm, c(1, .8), d$profile, d)
stopifnot(inherits(try(barlow_nd_reference_root(dm, c(1, .8), d$profile,
  transform(d, donor_status = "T1D")), silent = TRUE), "try-error"))
cat(r$profile - 1L, r$islet_id, r$donor, sep="|")
"""
        with tempfile.TemporaryDirectory() as directory:
            d.assign(profile=inv + 1).to_csv(Path(directory) / "objects.csv", index=False)
            pd.DataFrame(dm).to_csv(Path(directory) / "coords.csv", index=False)
            result = subprocess.check_output(["Rscript", "-e", code, str(source), directory], text=True)
        self.assertEqual(result, "|".join(map(str, trajectory._nd_reference_root(dm, ev, inv, d))))

    def test_real_scanpy_dpt_keeps_its_named_root_at_zero(self):
        data = feature_table(COMPONENT_LABELS)
        self.addCleanup(reset_module)
        with tempfile.TemporaryDirectory() as directory:
            result, ctx = fit(data, directory, "reference")
        self.assertNotIn("error", result)
        row = data.set_index("islet_id").loc[result["root_islet_id"]]
        self.assertEqual(row.donor_status, "ND")
        self.assertEqual(str(row.case_id), result["root_donor"])
        self.assertGreater(row["n_core_Beta cell"], 0)
        self.assertEqual(result["pseudotime"][result["islet_id"].index(result["root_islet_id"])], 0.)
        np.testing.assert_array_equal(result["pseudotime"], ctx["A"].obs["dpt_pseudotime"].to_numpy()[ctx["inv"]])

    def test_beta_increasing_along_raw_dpt_does_not_reverse_the_scale(self):
        dm, ev, inv, d = reference_example()
        root, root_id, donor = trajectory._nd_reference_root(dm, ev, inv, d)
        distance = np.abs(dm[:, 1] - dm[root, 1])
        raw = distance / distance.max()
        graph = SimpleNamespace(n_obs=len(dm), obs=pd.DataFrame(index=range(len(dm))),
                                obsm={"X_diffmap": dm}, uns={"diffmap_evals": ev})
        d["core_Beta cell"] = raw[inv]

        def dpt(graph):
            self.assertEqual(graph.uns["iroot"], root)
            graph.obs["dpt_pseudotime"] = raw

        sc = SimpleNamespace(tl=SimpleNamespace(diffmap=lambda *args, **kwargs: None, dpt=dpt))
        ctx = dict(sc=sc, A=graph, sub=d, inv=inv, features=["x"], n_without_inputs=0)
        with patch.object(trajectory, "_context", return_value=ctx):
            result = trajectory.compute_pseudotime()
        np.testing.assert_array_equal(result["pseudotime"], raw[inv])
        self.assertEqual(result["root_islet_id"], root_id)
        self.assertEqual(result["root_donor"], donor)


if __name__ == "__main__":
    unittest.main()
