"""Binary equilibrium-stage screening with variable VLE and arbitrary feed quality.

Educational ideal-mixture calculation, not a rigorous enthalpy balance or plant design.
Antoine coefficients: NIST Chemistry WebBook, pressure in bar, temperature in K.
"""
from dataclasses import dataclass
from functools import lru_cache
import math


@dataclass(frozen=True)
class Antoine:
    name: str
    a: float
    b: float
    c: float
    t_min: float
    t_max: float

    def psat(self, temperature):
        if not self.t_min <= temperature <= self.t_max:
            raise ValueError(f"{self.name}: temperature outside coefficient range")
        return 10 ** (self.a - self.b / (temperature + self.c))


# Benzene: Eon, Pommier et al. (1971); toluene: Willingham et al. (1945).
BENZENE = Antoine("benzene", 4.72583, 1660.652, -1.461, 333.4, 373.5)
TOLUENE = Antoine("toluene", 4.07827, 1343.943, -53.773, 308.52, 384.66)


def bisect_root(func, left, right, tolerance=1e-10, iterations=80):
    """Bisection on a continuous, bracketed scalar function."""
    fl, fr = func(left), func(right)
    if fl == 0:
        return left
    if fr == 0:
        return right
    if fl * fr > 0:
        raise ValueError("Root outside bracket; do not extrapolate property correlations")
    for _ in range(iterations):
        mid = (left + right) / 2
        fm = func(mid)
        if abs(right-left) <= tolerance or fm == 0:
            return mid
        if fl * fm <= 0:
            right, fr = mid, fm
        else:
            left, fl = mid, fm
    return (left + right) / 2


@dataclass(frozen=True)
class RaoultVLE:
    pressure_bar: float
    light: Antoine = BENZENE
    heavy: Antoine = TOLUENE

    def __post_init__(self):
        if self.pressure_bar <= 0:
            raise ValueError("Pressure must be positive")
        lo, hi = self.temperature_bounds
        if lo >= hi:
            raise ValueError("Antoine sets have no shared temperature interval")
        # Both pure component bubble points must be in the overlap.
        if not (max(self.light.psat(lo), self.heavy.psat(lo)) <= self.pressure_bar <=
                min(self.light.psat(hi), self.heavy.psat(hi))):
            raise ValueError("Pressure causes a pure-component boiling point outside valid Antoine ranges")
        for t in (lo, (lo + hi)/2, hi):
            if self.light.psat(t) <= self.heavy.psat(t):
                raise ValueError("Selected light component must be more volatile")

    @property
    def temperature_bounds(self):
        return max(self.light.t_min, self.heavy.t_min), min(self.light.t_max, self.heavy.t_max)

    @lru_cache(maxsize=16000)
    def bubble(self, x):
        """Given liquid light fraction, return (bubble T [K], equilibrium y)."""
        if not 0 <= x <= 1:
            raise ValueError("Liquid fraction outside [0, 1]")
        p = self.pressure_bar
        t = bisect_root(lambda t: x*self.light.psat(t)+(1-x)*self.heavy.psat(t)-p,
                        *self.temperature_bounds)
        y = x*self.light.psat(t)/p
        return t, min(1.0, max(0.0, y))

    @lru_cache(maxsize=16000)
    def dew(self, y):
        """Given vapor light fraction, return (dew T [K], equilibrium x)."""
        if not 0 <= y <= 1:
            raise ValueError("Vapor fraction outside [0, 1]")
        p = self.pressure_bar
        t = bisect_root(lambda t: p*(y/self.light.psat(t)+(1-y)/self.heavy.psat(t))-1,
                        *self.temperature_bounds)
        x = y*p/self.light.psat(t)
        return t, min(1.0, max(0.0, x))

    def y(self, x):
        return self.bubble(x)[1]

    def x(self, y):
        return self.dew(y)[1]


@dataclass(frozen=True)
class ConstantAlphaVLE:
    """Comparison model, used to regress against the original calculation."""
    alpha: float

    def __post_init__(self):
        if self.alpha <= 1:
            raise ValueError("alpha must exceed 1")

    def y(self, x):
        return self.alpha*x/(1+(self.alpha-1)*x)

    def x(self, y):
        return y/(self.alpha-(self.alpha-1)*y)


@dataclass(frozen=True)
class Column:
    vle: object
    feed_kmol_h: float = 100
    zf: float = .45
    xd: float = .95
    xb: float = .05
    q: float = 1
    latent_heat_kj_mol: float = 30

    def __post_init__(self):
        if not 0 < self.xb < self.zf < self.xd < 1:
            raise ValueError("Require 0 < xB < zF < xD < 1")
        if self.feed_kmol_h <= 0 or self.latent_heat_kj_mol <= 0 or not .5 <= self.q <= 1.3:
            raise ValueError("Feed/latent heat must be positive; selected q range is 0.5–1.3")

    @property
    def distillate(self):
        return self.feed_kmol_h*(self.zf-self.xb)/(self.xd-self.xb)

    @property
    def bottoms(self):
        return self.feed_kmol_h-self.distillate

    @lru_cache(maxsize=128)
    def pinch(self):
        # q*x + (1-q)*y = zF is numerically stable at q=1.
        return bisect_root(lambda x:self.q*x+(1-self.q)*self.vle.y(x)-self.zf,0,1)

    @property
    def minimum_reflux(self):
        xp = self.pinch()
        yp = self.vle.y(xp)
        if not self.xb < xp < self.xd or not xp < yp < self.xd:
            raise ValueError("Feed pinch is outside the specified separation")
        slope = (self.xd-yp)/(self.xd-xp)
        # Additional physical condition Vstrip = Vrect - (1-q)F > 0.
        vapor_bound = (1-self.q)*self.feed_kmol_h/self.distillate-1
        return max(0, slope/(1-slope), vapor_bound)

    def flows(self, reflux):
        if not math.isfinite(reflux) or reflux <= self.minimum_reflux:
            raise ValueError("Reflux must exceed the minimum")
        d, f = self.distillate, self.feed_kmol_h
        lr, vr = reflux*d, (reflux+1)*d
        ls, vs = lr+self.q*f, vr-(1-self.q)*f
        if min(lr,vr,ls,vs) <= 0:
            raise ValueError("Internal flows must be positive")
        return lr,vr,ls,vs

    def operating_lines(self, reflux):
        lr,vr,ls,vs = self.flows(reflux)
        mr,br = lr/vr, self.distillate*self.xd/vr
        ms,bs = ls/vs, -self.bottoms*self.xb/vs
        xi = (br-bs)/(ms-mr)
        yi = mr*xi+br
        if not self.xb < xi < self.xd or not 0 < yi < 1:
            raise ValueError("Operating intersection outside target region")
        return mr,br,ms,bs,xi,yi

    def solve(self, reflux, max_stages=500):
        lr,vr,ls,vs=self.flows(reflux)
        mr,br,ms,bs,xi,yi=self.operating_lines(reflux)
        xprev, y, feed_contact = self.xd,self.xd,None
        trace=[(self.xd,self.xd)]
        for stage in range(1,max_stages+1):
            x=self.vle.x(y)
            if x >= xprev-1e-11:
                raise RuntimeError("Pinch/stalled stage stepping")
            if x <= self.xb:
                frac=(xprev-self.xb)/(xprev-x)
                n=stage-1+frac
                trace.append((self.xb,y))
                break
            trace.append((x,y))
            if x < xi and feed_contact is None:
                feed_contact=stage
            y=(mr*x+br) if x>=xi else (ms*x+bs)
            trace.append((x,y))
            xprev=x
        else:
            raise RuntimeError("Stage count exceeds computation limit")
        factor=self.latent_heat_kj_mol*1000/3600
        return {"reflux_ratio":reflux,"fractional_stages":n,"whole_stages":math.ceil(n),
                "feed_contact":feed_contact,"reboiler_kw":vs*factor,"condenser_kw":vr*factor,
                "rectifying_vapor_kmol_h":vr,"stripping_vapor_kmol_h":vs,"trace":trace}

    def minimize_reflux(self, stage_cap):
        """Bracket and bisect the lower reflux boundary for a specified whole-stage cap."""
        if not isinstance(stage_cap,int) or stage_cap<2:
            raise ValueError("Stage cap must be an integer >= 2")
        lo=self.minimum_reflux*(1+1e-6)+1e-7
        hi=max(2*self.minimum_reflux,lo+.5)
        def feasible(r):
            try:
                result=self.solve(r)
                return result["whole_stages"]<=stage_cap
            except RuntimeError:
                return False
        if feasible(lo):
            return self.solve(lo)
        for _ in range(15):
            if feasible(hi):
                break
            hi *= 1.8
        else:
            raise ValueError("Stage cap cannot be attained within the search bound")
        for _ in range(42):
            mid=(lo+hi)/2
            if feasible(mid):
                hi=mid
            else:
                lo=mid
        return self.solve(hi)
