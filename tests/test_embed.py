"""Checks for the runner's --layers option and where it finds each layer's output."""

import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from shared import embed as embed_module
from shared.embed import ROOT, embed, layer_output, lock_problem, parse_layers


class ParseLayersTests(unittest.TestCase):

    def test_list_is_resolved(self):
        self.assertEqual(parse_layers("rna_fm", "default", "6,12"), [6, 12])
        self.assertEqual(parse_layers("rna_fm", "default", "-1"), [12])

    def test_duplicates_are_dropped(self):
        # -1 and 12 are the same layer
        self.assertEqual(parse_layers("rna_fm", "default", "12,-1,6"), [12, 6])

    def test_all(self):
        self.assertEqual(parse_layers("rna_fm", "default", "all"), list(range(13)))

    def test_all_means_the_available_layers(self):
        self.assertEqual(parse_layers("birna_bert", "default", "all"), [12])

    def test_model_without_layers(self):
        self.assertEqual(parse_layers("kmer", "default", "-1"), [None])
        self.assertEqual(parse_layers("kmer", "default", "all"), [None])

    def test_refuses_impossible_layers(self):
        with self.assertRaises(ValueError):
            parse_layers("rna_fm", "default", "6,13")
        with self.assertRaises(ValueError):
            parse_layers("rna_fm", "default", "abc")


class LayerOutputTests(unittest.TestCase):

    def test_layer_folder(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            (out / "layer_6").mkdir()
            self.assertEqual(layer_output(out, 6, [6, 12]), out / "layer_6")

    def test_plain_file_for_one_layer(self):
        # an adapter that writes one embeddings.npz without a layer folder
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            (out / "embeddings.npz").touch()
            self.assertEqual(layer_output(out, None, [None]), out)

    def test_plain_file_is_not_guessed_for_several_layers(self):
        # with two layers asked for, one plain file can't be told apart
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            (out / "embeddings.npz").touch()
            self.assertEqual(layer_output(out, 6, [6, 12]), out / "layer_6")


class LevelCheckTests(unittest.TestCase):

    def test_stops_for_a_level_the_variant_lacks(self):
        # stops before loading any data or starting the adapter
        with self.assertRaises(SystemExit):
            embed("kmer", "denbi-rna-fm", "planted_gc", "default", "nucleotide", "-1", "cpu")
        with self.assertRaises(SystemExit):
            embed("structrfm", "denbi-rna-fm", "planted_gc", "mean", "nucleotide", "-1", "cpu")



class LockTests(unittest.TestCase):

    def test_current_lock_is_fine(self):
        self.assertIsNone(lock_problem("kmer"))

    def test_out_of_date_lock_is_named(self):
        # kmer's lock under a pyproject.toml that asks for nothing: out of date
        with tempfile.TemporaryDirectory() as root:
            model = Path(root) / "models" / "stale"
            model.mkdir(parents=True)
            shutil.copy(ROOT / "models" / "kmer" / "uv.lock", model / "uv.lock")
            (model / "pyproject.toml").write_text(
                '[project]\nname = "stale"\nversion = "0"\nrequires-python = ">=3.12"\n'
                'dependencies = []\n\n[tool.uv]\npackage = false\n')
            with mock.patch.object(embed_module, "ROOT", Path(root)):
                problem = lock_problem("stale")
            self.assertIn("models/stale/uv.lock is out of date", problem)
            self.assertIn("uv lock --project models/stale", problem)


if __name__ == "__main__":
    unittest.main()
