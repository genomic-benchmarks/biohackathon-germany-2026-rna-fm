"""Checks for the layer in the embedding cache path."""

import unittest

from shared.cache import entry_path, resolve_layer


class ResolveLayerTests(unittest.TestCase):

    def test_negative_counts_from_the_end(self):
        self.assertEqual(resolve_layer("rna_fm", "default", -1), 12)
        self.assertEqual(resolve_layer("rna_fm", "default", -13), 0)

    def test_positive_stays(self):
        self.assertEqual(resolve_layer("rna_fm", "default", 0), 0)
        self.assertEqual(resolve_layer("rna_fm", "default", 6), 6)
        self.assertEqual(resolve_layer("rna_fm", "default", 12), 12)

    def test_model_without_layers(self):
        self.assertIsNone(resolve_layer("kmer", "default", -1))

    def test_refuses_impossible_layers(self):
        with self.assertRaises(ValueError):
            resolve_layer("rna_fm", "default", 13)
        with self.assertRaises(ValueError):
            resolve_layer("rna_fm", "default", -14)
        with self.assertRaises(ValueError):
            resolve_layer("kmer", "default", 3)
        with self.assertRaises(ValueError):
            resolve_layer("rna_fm", "nope", -1)


class EntryPathTests(unittest.TestCase):

    def test_layer_folder_comes_after_level(self):
        parts = entry_path("rna_fm", "default", "sequence", 12,
                           "c", "d", "1", "train", "seq").parts
        self.assertEqual(parts[parts.index("sequence") + 1], "layer_12")

    def test_model_without_layers(self):
        parts = entry_path("kmer", "default", "sequence", None,
                           "c", "d", "1", "train", "seq").parts
        self.assertEqual(parts[parts.index("sequence") + 1], "layer_none")


if __name__ == "__main__":
    unittest.main()