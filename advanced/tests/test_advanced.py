import unittest
from advanced.model import RaoultVLE, ConstantAlphaVLE, Column

class AdvancedTests(unittest.TestCase):
    def test_bubble_dew_roundtrip(self):
        model=RaoultVLE(.65)
        for x in (0,.05,.2,.45,.8,.95,1):
            t,y=model.bubble(x)
            td,xd=model.dew(y)
            self.assertAlmostEqual(x,xd,places=8)
            self.assertAlmostEqual(t,td,places=7)
            self.assertAlmostEqual(x*model.light.psat(t)+(1-x)*model.heavy.psat(t),.65,places=8)
    def test_invalid_property_pressure(self):
        with self.assertRaises(ValueError):
            RaoultVLE(1.5)
    def test_q_line_intersection_and_internal_flows(self):
        for q in (.6,1,1.2):
            c=Column(RaoultVLE(.65),q=q)
            r=2*c.minimum_reflux
            mr,br,ms,bs,x,y=c.operating_lines(r)
            self.assertAlmostEqual(q*x+(1-q)*y,c.zf,places=8)
            self.assertAlmostEqual(mr*x+br,ms*x+bs,places=8)
            lr,vr,ls,vs=c.flows(r)
            self.assertAlmostEqual(ls-lr,q*c.feed_kmol_h)
            self.assertAlmostEqual(vr-vs,(1-q)*c.feed_kmol_h)
            self.assertAlmostEqual(ls-vs,c.bottoms)
    def test_mass_balance(self):
        c=Column(RaoultVLE(.65))
        self.assertAlmostEqual(c.distillate+c.bottoms,c.feed_kmol_h)
        self.assertAlmostEqual(c.distillate*c.xd+c.bottoms*c.xb,c.feed_kmol_h*c.zf)
    def test_original_constant_alpha_regression(self):
        c=Column(ConstantAlphaVLE(2.4))
        self.assertAlmostEqual(c.minimum_reflux,1.352092352,places=7)
        s=c.solve(2*c.minimum_reflux)
        self.assertAlmostEqual(s["fractional_stages"],10.34394743,places=6)
        self.assertAlmostEqual(s["reboiler_kw"],1371.92026081,places=5)
    def test_reflux_boundary(self):
        c=Column(RaoultVLE(.65))
        s=c.minimize_reflux(18)
        self.assertLessEqual(s["whole_stages"],18)
        below=c.solve(s["reflux_ratio"]*(1-1e-5))
        self.assertGreater(below["whole_stages"],18)
    def test_stage_energy_tradeoff(self):
        c=Column(RaoultVLE(.65))
        a=c.minimize_reflux(12);b=c.minimize_reflux(18)
        self.assertGreater(a["reflux_ratio"],b["reflux_ratio"])
        self.assertGreater(a["reboiler_kw"],b["reboiler_kw"])
    def test_feed_quality_changes_vapor_loads(self):
        c=Column(RaoultVLE(.65),q=.6)
        r=c.solve(2*c.minimum_reflux)
        self.assertGreater(r["condenser_kw"],r["reboiler_kw"])

if __name__=="__main__":
    unittest.main()
