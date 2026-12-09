"""group_col: the build step's check, and folds and intervals by group.

Run: python -m unittest discover -s tests -v
"""

import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from jsonschema import Draft202012Validator

from diagnostics.common import row_groups
from diagnostics.compare import paired_results
from diagnostics.group_gains import paired_group_gains
from diagnostics.groups import group_scores
from diagnostics.residual import evaluate, predictions
from shared import build
from shared.data import ROOT, get_dataset_info, load_dataset
from shared.probe import choose_alpha, difference, probe, resamples
from shared.split_hash import split_hash


def clustered(n_groups, size, seed, noise=.5):
    """Rows in groups: a group's rows share one feature vector and one group
    effect on the target, as the variants of one exon share their exon."""
    rng = np.random.default_rng(seed)
    centre = rng.normal(size=(n_groups, 3))
    effect = centre[:, 0] + rng.normal(scale=noise, size=n_groups)
    groups = np.repeat([f"g{seed}_{i}" for i in range(n_groups)], size)
    x = np.repeat(centre, size, axis=0) + rng.normal(scale=.01, size=(n_groups * size, 3))
    y = np.repeat(effect, size) + rng.normal(scale=.01, size=n_groups * size)
    return x, y, groups


def sequence(number):
    """A sequence that no other number gives."""
    return "".join("ACGU"[number // 4 ** place % 4] for place in range(8)) + "A" * (number % 5)


def bundle(group_col="exon"):
    tables, vectors = {}, {}
    for seed, (split, n_groups) in enumerate((("train", 30), ("val", 10), ("test", 12))):
        x, y, groups = clustered(n_groups, 8, seed)
        tables[split] = pd.DataFrame({"id": [f"{split}:{i}" for i in range(len(y))],
                                      "sequence": [sequence(1000 * seed + i) for i in range(len(y))],
                                      "label": y, "exon": groups,
                                      "library": [str(i % 3) for i in range(len(y))]})
        vectors[split] = x
    info = {"seq_col": ["sequence"], "label_col": "label", "task_type": "Regression"}
    if group_col:
        info["group_col"] = group_col
    return {"tables": tables, "vectors": vectors, "info": info, "provenance": {"source": "test"}}


class ResampleTests(unittest.TestCase):
    def test_without_groups_the_draws_are_unchanged(self):
        target = np.arange(30.)
        expected = np.random.default_rng(0).integers(30, size=30)
        np.testing.assert_array_equal(next(resamples("continuous", target)), expected)

    def test_with_groups_a_draw_takes_whole_groups(self):
        groups = np.array(["b", "a", "c", "a", "b", "b", "d"])
        target = np.arange(7.)
        sizes = {"a": 2, "b": 3, "c": 1, "d": 1}
        with patch("shared.probe.RESAMPLES", 50):
            for rows in resamples("continuous", target, groups):
                drawn, counts = np.unique(rows, return_counts=True)
                for group in set(groups[drawn]):
                    members = np.flatnonzero(groups == group)
                    # Every row of a drawn group, each as often as the group.
                    self.assertTrue(set(members) <= set(drawn))
                    self.assertEqual(len(set(counts[np.isin(drawn, members)])), 1)
                self.assertEqual(sum(sizes[g] * (rows == np.flatnonzero(groups == g)[0]).sum()
                                     for g in sizes), len(rows))

    def test_needs_two_groups_and_one_group_per_row(self):
        with self.assertRaises(ValueError):
            next(resamples("continuous", np.arange(4.), np.array(["a"] * 4)))
        with self.assertRaises(ValueError):
            next(resamples("continuous", np.arange(4.), np.array(["a", "b"])))


@patch("shared.probe.RESAMPLES", 300)
class ProbeTests(unittest.TestCase):
    def test_group_interval_is_wider_when_rows_are_clustered(self):
        (xa, ya, ga), (xb, yb, gb) = clustered(30, 8, 0), clustered(12, 8, 2)
        by_row = probe("continuous", (xa, ya), None, (xb, yb))
        by_group = probe("continuous", (xa, ya), None, (xb, yb), groups={"train": ga, "test": gb})
        value, low, high = by_group["scores"]["spearman"]
        row_value, row_low, row_high = by_row["scores"]["spearman"]
        # 96 rows are 12 independent groups: the row interval is too narrow.
        self.assertGreater(high - low, 2 * (row_high - row_low))
        self.assertEqual((by_group["n_train_groups"], by_group["n_test_groups"]), (30, 12))
        self.assertIsNone(by_row["groups"])

    def test_folds_hold_whole_groups(self):
        x, y, groups = clustered(30, 8, 0)
        seen = []
        from sklearn.model_selection import GroupKFold

        class Recording(GroupKFold):
            def split(self, X, y=None, groups=None):
                for fit_rows, held_rows in super().split(X, y, groups):
                    seen.append((set(groups[fit_rows]), set(groups[held_rows])))
                    yield fit_rows, held_rows

        with patch("shared.probe.GroupKFold", Recording):
            choose_alpha("continuous", x, y, None, groups=groups)
        self.assertEqual(len(seen), 5)
        self.assertTrue(all(not (fit & held) for fit, held in seen))

    def test_classification_folds_by_group(self):
        x, y, groups = clustered(30, 8, 0)
        label = (y > np.median(y)).astype(int)
        (xb, yb, gb) = clustered(12, 8, 2)
        result = probe("binary", (x, label), None, (xb, (yb > np.median(yb)).astype(int)),
                       groups={"train": groups, "test": gb})
        self.assertGreater(result["scores"]["auroc"][0], .7)

    def test_too_few_groups_for_cross_validation(self):
        x, y, groups = clustered(4, 8, 0)
        with self.assertRaisesRegex(ValueError, "at least 5 groups"):
            choose_alpha("continuous", x, y, None, groups=groups)

    def test_difference_needs_the_same_groups(self):
        (xa, ya, ga), (xb, yb, gb) = clustered(30, 8, 0), clustered(12, 8, 2)
        grouped = probe("continuous", (xa, ya), None, (xb, yb), groups={"train": ga, "test": gb})
        other = probe("continuous", (xa[:, :1], ya), None, (xb[:, :1], yb),
                      groups={"train": ga, "test": gb})
        value, low, high = difference(grouped, other)
        self.assertTrue(low <= value <= high)
        by_row = probe("continuous", (xa, ya), None, (xb, yb))
        with self.assertRaisesRegex(ValueError, "same groups"):
            difference(grouped, by_row)


class BuildTests(unittest.TestCase):
    entry = {"seq_col": ["sequence"], "label_col": "label", "group_col": "exon"}

    def tables(self, test_groups=("c", "d")):
        return {"train": pd.DataFrame({"sequence": ["AC", "GU"], "label": [0., 1.], "exon": ["a", "b"]}),
                "test": pd.DataFrame({"sequence": ["AA", "CC"], "label": [0., 1.],
                                      "exon": list(test_groups)})}

    def test_passes_disjoint_groups_and_no_group_col(self):
        build.check_groups(self.tables(), self.entry)
        build.check_groups(self.tables(("a", "a")), {**self.entry, "group_col": None})
        build.check_groups(self.tables(("a", "a")), {"seq_col": ["sequence"], "label_col": "label"})

    def test_stops_on_a_group_in_two_splits(self):
        with self.assertRaisesRegex(SystemExit, "'a' of exon is in train and in test"):
            build.check_groups(self.tables(("a", "c")), self.entry)

    def test_stops_on_a_missing_column_or_value(self):
        tables = self.tables()
        tables["test"] = tables["test"].drop(columns="exon")
        with self.assertRaisesRegex(SystemExit, "test has no column exon"):
            build.check_groups(tables, self.entry)
        with self.assertRaisesRegex(SystemExit, "rows without a group"):
            build.check_groups(self.tables((None, "c")), self.entry)
        with self.assertRaisesRegex(SystemExit, "a sequence or label column"):
            build.check_groups(self.tables(), {**self.entry, "group_col": "label"})

    def test_schema_takes_group_col_and_the_built_dataset_keeps_it(self):
        """A dataset with group_col goes through the build step, and the
        diagnostics read the field back with get_dataset_info."""
        recipe = ("import pandas as pd\n"
                  "def build(raw_dir):\n"
                  "    def table(first):\n"
                  "        return pd.DataFrame({'sequence': ['ACGU' * (i + 1) for i in range(6)],\n"
                  "                             'label': [float(i) for i in range(6)],\n"
                  "                             'exon': [f'e{first + i // 2}' for i in range(6)]})\n"
                  "    return {'train': table(0), 'test': table(3)}\n")
        entry = json.loads((ROOT / "datasets" / "planted_gc" / "dataset.json").read_text())
        entry.update(dataset_name="grouped", task_type="Regression", label_categories=None,
                     splits=["train", "test"], group_col="exon")
        collection = json.loads((ROOT / "datasets" / "collection.json").read_text())
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "datasets" / "grouped"
            folder.mkdir(parents=True)
            (folder / "recipe.py").write_text(recipe)
            (folder / "dataset.json").write_text(json.dumps(entry))
            (folder / "source.json").write_text("[]")
            scope = {}
            exec(recipe, scope)
            (folder / "split_hashes.json").write_text(json.dumps(
                {split: split_hash(table, ["sequence"]) for split, table in scope["build"](None).items()}))
            (folder.parent / "collection.json").write_text(json.dumps(collection))
            with patch("shared.build.DATASETS", folder.parent), \
                    patch.dict(os.environ, {"HACKATHON_DATA": str(Path(work) / "data")}), \
                    patch("sys.argv", ["shared.build", "grouped"]):
                build.main()
                info = get_dataset_info(collection["collection"], "grouped")
                rows = load_dataset(collection["collection"], "grouped", "test")
        self.assertEqual(info["group_col"], "exon")
        self.assertEqual(rows.exon.tolist(), ["e3", "e3", "e4", "e4", "e5", "e5"])

    def test_schema_rejects_a_group_col_that_is_not_a_column_name(self):
        schema = json.loads((ROOT / "schemas" / "metadata.schema.json").read_text())
        field = {"$defs": schema["$defs"], **schema["$defs"]["datasetEntry"]["properties"]["group_col"]}
        validator = Draft202012Validator(field)
        self.assertTrue(validator.is_valid("exon") and validator.is_valid(None))
        self.assertFalse(validator.is_valid(["exon", "library"]))


@patch("shared.probe.RESAMPLES", 100)
class DiagnosticsTests(unittest.TestCase):
    def test_residual_uses_the_declared_groups(self):
        grouped, results, _ = evaluate(bundle())
        plain, by_row, _ = evaluate(bundle(group_col=None))
        self.assertIsNone(row_groups(plain))
        self.assertIsNone(by_row["embedding"]["groups"])
        self.assertEqual(grouped["provenance"]["n_groups"], {"train": 30, "val": 10, "test": 12})
        self.assertEqual(results["embedding"]["n_test_groups"], 12)
        # The same fit and score; only the interval's unit differs.
        self.assertEqual(results["embedding"]["scores"]["spearman"][0],
                         by_row["embedding"]["scores"]["spearman"][0])
        width = lambda r: r["embedding"]["scores"]["spearman"][2] - r["embedding"]["scores"]["spearman"][1]
        self.assertGreater(width(results), width(by_row))
        table = predictions(grouped, results)
        self.assertEqual(table.columns[:3].tolist(), ["id", "label", "exon"])
        self.assertNotIn("exon", predictions(plain, by_row))

    def test_a_missing_group_is_refused(self):
        b = bundle()
        b["tables"]["test"].loc[0, "exon"] = None
        with self.assertRaisesRegex(ValueError, "group_col exon"):
            evaluate(b)

    def test_subgroup_scores_resample_groups_within_the_subgroup(self):
        grouped, results, _ = evaluate(bundle())
        scores = group_scores(grouped, results, "library", min_size=5)
        self.assertTrue((scores.status == "ok").all())
        # A subgroup that is one exon has no group to resample.
        per_exon = group_scores(grouped, results, "exon", min_size=5)
        self.assertEqual(set(per_exon.status), {"too_few_groups"})

    def test_saved_runs_are_compared_by_group(self):
        grouped, results, _ = evaluate(bundle())
        with tempfile.TemporaryDirectory() as work:
            records = []
            for name in ("a", "b"):
                folder = Path(work) / name
                folder.mkdir()
                table = predictions(grouped, results)
                if name == "b":
                    table["embedding"] = table["qc_features"]
                table.to_csv(folder / "predictions.tsv", sep="\t", index=False)
                records.append((folder, {"diagnostic": "residual", "model": name, "variant": "default",
                                         "settings": {}, "provenance": {**grouped["provenance"],
                                                                        "task_type": "Regression",
                                                                        "group_col": "exon"}}))
            paired = paired_results(records, "spearman")
            direct = difference(results["embedding"], results["qc_features"], "spearman")
            np.testing.assert_allclose(
                paired.loc[0, ["difference_first_minus_second", "ci_low", "ci_high"]].to_numpy(float),
                direct)
            records[1][1]["provenance"]["group_col"] = None
            with self.assertRaisesRegex(ValueError, "group_col"):
                paired_results(records, "spearman")

    def test_group_gains_take_the_unit_column(self):
        grouped, results, _ = evaluate(bundle())
        table = predictions(grouped, results)
        table["library"] = grouped["tables"]["test"]["library"].to_numpy()
        by_row = paired_group_gains(table, "library", "continuous", min_size=5)
        by_exon = paired_group_gains(table, "library", "continuous", min_size=5, unit_column="exon")
        np.testing.assert_allclose(by_row.value, by_exon.value)
        self.assertFalse(np.allclose(by_row.ci_low, by_exon.ci_low))


class ResultsFolderTests(unittest.TestCase):
    def run_groups(self, root, *options):
        from diagnostics import groups
        loaded = {**bundle(), "probe_options": {}}
        with patch.dict(os.environ, {"HACKATHON_DATA": str(root)}), \
                patch("diagnostics.groups.load", lambda args: loaded), \
                patch("shared.probe.RESAMPLES", 50), \
                patch("sys.argv", ["groups", "m", "c", "d", "--min-size", "5", *options]):
            groups.main()
        return sorted(p.parent.relative_to(root / "results").as_posix()
                      for p in (root / "results").glob("*/*/*/*/*/run.json"))

    def test_group_runs_do_not_replace_each_other(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            self.run_groups(root, "--group", "library")
            # Without --group: the dataset's group_col.
            self.run_groups(root)
            folders = self.run_groups(root, "--group", "library", "--held-out", "1")
            self.assertEqual(folders, ["groups-exon/m/default/c/d",
                                       "groups-library-held_out-1/m/default/c/d",
                                       "groups-library/m/default/c/d"])
            run = json.loads((root / "results" / folders[0] / "run.json").read_text())
            self.assertEqual((run["diagnostic"], run["group_column"]), ("groups", "exon"))
            # The report still finds them: the folder depth is unchanged.
            from shared.report import join_results
            join_results([root / "results" / f / "results.tsv" for f in folders], root / "all.tsv")

    def test_group_is_required_without_group_col(self):
        from diagnostics import groups
        loaded = {**bundle(group_col=None), "probe_options": {}}
        with patch("diagnostics.groups.load", lambda args: loaded), \
                patch("sys.argv", ["groups", "m", "c", "d"]), \
                patch("sys.stderr"), self.assertRaises(SystemExit):
            groups.main()


if __name__ == "__main__":
    unittest.main()
