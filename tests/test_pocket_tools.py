"""Synthetic arithmetic controls, independent of any chemistry runtime."""
import unittest
from chemflow.custom import component_extent
from chemflow.study_plan import check_site_atom


class PocketTools(unittest.TestCase):
    def test_maximum_axis_in_original_frame(self):
        center = (7, -4, 3)
        points = [(6, -4, 5), (9, -8, 2), (6, 0, 2)]
        self.assertEqual(component_extent(iter(points), center), 4)
        with self.assertRaises(ValueError):
            component_extent([], center)
        with self.assertRaises(ValueError):
            component_extent([(1, 2)], center)

    def test_atom_site_is_bound_to_model_row_slot_and_frame(self):
        m = {"rows": [["B", 1, ["N", "C"], 1000, -2000, 0, 3000, 4000, 5000]]}
        check_site_atom(m, [3., 4., 5.], 0, 1)
        for row, atom in ((0, 0), (1, 1), (-1, 1), (0, -1), (0, True), (0, None), (0, 2)):
            with self.subTest(row=row, atom=atom), self.assertRaises(ValueError):
                check_site_atom(m, [3., 4., 5.], row, atom)
        with self.assertRaises(ValueError):
            check_site_atom(m, [3., 4., 5.1], 0, 1)
