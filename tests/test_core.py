"""Fast geometry and configuration checks; no benchmark execution."""
import json
import unittest
from pathlib import Path
from random import Random

from packing3d_tuned import Item, Instance, Packing, Placement, load_thpack9, validate
from group_solver_tuned import repack, move
from run_extended import check

ROOT = Path(__file__).resolve().parents[1]


class GeometryTests(unittest.TestCase):
    def setUp(self):
        self.instance = Instance(999, (4, 4, 4), (
            Item(0, 1, (2, 2, 2)), Item(1, 1, (2, 2, 2))))

    @staticmethod
    def placement(uid, x, bin_id=0, dims=(2, 2, 2)):
        return Placement(uid, 1, bin_id, (x, 0, 0), dims)

    def test_face_contact(self):
        p = self.placement
        validate(self.instance, Packing([[p(0, 0), p(1, 2)]], 1))

    def test_invalid_packings(self):
        p = self.placement
        invalid = [
            Packing([[p(0, 0), p(1, 1)]], 1),
            Packing([[p(0, 0), p(1, 3)]], 1),
            Packing([[p(0, 0), p(0, 2)]], 1),
            Packing([[p(0, 0)]], 1),
            Packing([[p(0, 0), p(1, 2, dims=(1, 2, 2))]], 1),
            Packing([[], [p(0, 0, 1), p(1, 2, 1)]], 2),
        ]
        for packing in invalid:
            with self.subTest(packing=packing), self.assertRaises(AssertionError):
                validate(self.instance, packing)

    def test_repack(self):
        p = self.placement
        base = Packing([[p(0, 0)], [p(1, 0, 1)]], 2 - .2 * .125**2)
        best, status = repack(self.instance, base, Random(0))
        validate(self.instance, best)
        validate(self.instance, base)
        self.assertEqual((status, best.bin_count, base.bin_count), ('success', 1, 2))

    def test_operator_selection(self):
        for ps, pi, expected in [(1, 0, 'swap'), (0, 1, 'insert'), (0, 0, 'rotation')]:
            order, hints, op = move(self.instance, [0, 1], [0, 0], Random(0), 25,
                                    {'p_swap': ps, 'p_insert': pi})
            self.assertEqual(op, expected)
            self.assertEqual(sorted(order), [0, 1])
            self.assertEqual(len(hints), 2)


class ConfigurationTests(unittest.TestCase):
    def test_benchmark_cases(self):
        instances = load_thpack9(ROOT / 'thpack9.txt')
        self.assertEqual([i.number for i in instances], list(range(1, 48)))
        self.assertEqual([i.number for i in instances if i.repairs], [18, 19, 20])

    def test_configuration_candidates(self):
        config = json.loads((ROOT / 'tuning_config.json').read_text(encoding='utf8'))
        defaults = config['defaults']
        check(defaults)
        self.assertEqual(len(defaults), 18)
        stages = config['shared_stages'] + config['repack_stages']
        self.assertEqual(len(stages), 17)
        for stage in stages:
            options = stage.get('options')
            if options is None:
                options = [{stage['name']: v} for v in stage['values']]
            for option in options:
                with self.subTest(stage=stage['name'], option=option):
                    check({**defaults, **option})
        groups = [set(config[k]) for k in ('tuning_seeds', 'confirmation_seeds', 'final_seeds')]
        self.assertEqual([len(x) for x in groups], [2, 3, 10])
        self.assertTrue(all(not a & b for i, a in enumerate(groups) for b in groups[i+1:]))
        self.assertEqual(len(set(config['development_cases'])), 10)
        self.assertFalse(set(config['development_cases']) & {18, 19, 20})


if __name__ == '__main__':
    unittest.main()
