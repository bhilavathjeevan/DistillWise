"""Ideal binary McCabe–Thiele model for a saturated-liquid feed (q=1).

This is a teaching model, not a plant or Aspen Plus simulation.
Inputs are illustrative and deliberately independent of any commercial simulator.
"""
from dataclasses import dataclass
import math

@dataclass(frozen=True)
class Column:
    feed_kmol_h: float
    feed_light_fraction: float
    distillate_light_fraction: float
    bottoms_light_fraction: float
    relative_volatility: float
    latent_heat_kj_mol: float

    def __post_init__(self):
        if not 0 < self.bottoms_light_fraction < self.feed_light_fraction < self.distillate_light_fraction < 1:
            raise ValueError("Require 0 < xB < zF < xD < 1")
        if self.relative_volatility <= 1 or self.feed_kmol_h <= 0 or self.latent_heat_kj_mol <= 0:
            raise ValueError("Positive feed, latent heat and alpha > 1 are required")

    @property
    def distillate(self):
        return self.feed_kmol_h*(self.feed_light_fraction-self.bottoms_light_fraction)/(self.distillate_light_fraction-self.bottoms_light_fraction)

    @property
    def bottoms(self):
        return self.feed_kmol_h-self.distillate

    def equilibrium(self,x):
        a=self.relative_volatility
        return a*x/(1+(a-1)*x)

    def equilibrium_inverse(self,y):
        a=self.relative_volatility
        return y/(a-(a-1)*y)

    @property
    def minimum_reflux(self):
        # Saturated-liquid (vertical q-line) feed pinch for ideal constant-alpha VLE.
        z=self.feed_light_fraction
        xD=self.distillate_light_fraction
        yp=self.equilibrium(z)
        slope=(xD-yp)/(xD-z)
        return max(0.0,slope/(1-slope))

    def operating_lines(self,reflux):
        if reflux <= self.minimum_reflux:
            raise ValueError("Reflux must exceed minimum reflux")
        m=reflux/(reflux+1); b=self.distillate_light_fraction/(reflux+1)
        z=self.feed_light_fraction
        y_intersection=m*z+b
        ms=(y_intersection-self.bottoms_light_fraction)/(z-self.bottoms_light_fraction)
        bs=self.bottoms_light_fraction*(1-ms)
        return m,b,ms,bs,y_intersection

    def solve(self,reflux,max_steps=1000):
        """Count equilibrium contacts, including the equilibrium reboiler but excluding the total condenser."""
        m,b,ms,bs,yi=self.operating_lines(reflux)
        xD=self.distillate_light_fraction; xB=self.bottoms_light_fraction; z=self.feed_light_fraction
        x_prev=xD; y=xD; trace=[(xD,xD)]; feed_contact=None
        for stage in range(1,max_steps+1):
            x=self.equilibrium_inverse(y)
            if x>=x_prev-1e-12:
                raise RuntimeError("Staircase stalled")
            # Interpolate final horizontal step to report an approximate fractional contact.
            if x<=xB:
                fraction=(x_prev-xB)/(x_prev-x)
                stages=(stage-1)+fraction
                trace.append((xB,y))
                break
            trace.append((x,y))
            if x<z and feed_contact is None:
                feed_contact=stage
            y=m*x+b if x>=z else ms*x+bs
            trace.append((x,y))
            x_prev=x
        else:
            raise RuntimeError("Too many stages; operating point is near pinch")
        vapor_flow=(reflux+1)*self.distillate # CMO, saturated-liquid feed
        duty=vapor_flow*self.latent_heat_kj_mol*1000/3600  # kmol/h -> mol/h -> kJ/s
        return {"reflux_ratio":float(reflux),"fractional_stages":float(stages),
            "whole_stages":int(math.ceil(stages)),"feed_contact":feed_contact,
            "reboiler_kw":float(duty),"condenser_kw":float(duty),
            "vapor_kmol_h":float(vapor_flow),"trace":trace}

    @property
    def fenske_minimum_stages(self):
        """Total-reflux theoretical stage count for ideal constant relative volatility."""
        xD=self.distillate_light_fraction; xB=self.bottoms_light_fraction
        return math.log((xD/(1-xD))*((1-xB)/xB))/math.log(self.relative_volatility)
