"""Small regression checks for the publication audit, with no study data."""
import unittest
from manuscript_notebook_support import numerical_tokens, matches_number, notebook_source_hash


class NumericalAuditTests(unittest.TestCase):
    def test_terminal_decimals_and_versions_are_not_lost(self):
        text = 'p = .429. Change −1.86, age 19–32; version 2.1.0; 2,097,152 signs (14).'
        self.assertEqual(numerical_tokens(text), ['.429', '-1.86', '19', '32', '2.1.0', '2,097,152'])

    def test_scientific_notation_and_explicit_sign(self):
        self.assertEqual(numerical_tokens('error 7.55 × 10⁻¹⁵ nats.'), ['7.55e-15'])
        self.assertTrue(matches_number('7.55e-15', 7.549516567451064e-15))
        self.assertTrue(matches_number('1.62', -34/21))  # unsigned reduction
        self.assertFalse(matches_number('+1.62', -34/21))
        self.assertFalse(matches_number('.021', .053))

    def test_execution_state_does_not_change_source_hash(self):
        nb = {'cells': [{'cell_type': 'code', 'source': ['print(1)\n'], 'outputs': []}]}
        digest = notebook_source_hash(nb)
        nb['cells'][0]['outputs'] = [{'output_type': 'stream', 'text': '1\n'}]
        self.assertEqual(digest, notebook_source_hash(nb))
        nb['cells'][0]['source'] = 'print(2)\n'
        self.assertNotEqual(digest, notebook_source_hash(nb))


if __name__ == '__main__': unittest.main()
