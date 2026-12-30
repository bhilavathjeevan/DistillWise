import unittest
from src.column import Column

class ColumnTests(unittest.TestCase):
    def setUp(self): self.c=Column(100,.45,.95,.05,2.4,30)
    def test_mass_balance(self):
        c=self.c
        self.assertAlmostEqual(c.distillate+c.bottoms,c.feed_kmol_h)
        self.assertAlmostEqual(c.distillate*c.distillate_light_fraction+c.bottoms*c.bottoms_light_fraction,c.feed_kmol_h*c.feed_light_fraction)
    def test_equilibrium_inverse(self):
        for x in [.05,.25,.45,.95]: self.assertAlmostEqual(self.c.equilibrium_inverse(self.c.equilibrium(x)),x)
    def test_reflux_tradeoff(self):
        c=self.c; low=c.solve(1.1*c.minimum_reflux); high=c.solve(2.5*c.minimum_reflux)
        self.assertGreater(low["fractional_stages"],high["fractional_stages"])
        self.assertLess(low["reboiler_kw"],high["reboiler_kw"])
        # Fenske is the total-reflux lower bound; fractional stepping is approximate.
        self.assertGreaterEqual(high["fractional_stages"],c.fenske_minimum_stages-.1)
    def test_invalid_reflux(self):
        with self.assertRaises(ValueError): self.c.solve(self.c.minimum_reflux)

if __name__=="__main__": unittest.main()
