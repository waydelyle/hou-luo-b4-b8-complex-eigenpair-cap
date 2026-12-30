"""Common polynomial and grid helpers for the adaptive center only."""
from constants import *
from functools import lru_cache
from flint import arb_series as Series
import sys,os,math
lab=Path(__file__).resolve().parents[2]
unit=R(0,1)
def mag(p):return p(unit).abs_upper()
def up(x):return x.upper()
def ab(x):return x.abs_upper()
def big(x):return R(0,x)
def lower(x):return x.lower()
def mid(p):return Poly([x.mid() for x in p.coeffs()])
def zeros(n): return [zero]*n
def maxabs(x):return safe_max(map(ab,x))
def absM(T):return Mat(T.nrows(),T.ncols(),[ab(x) for x in T])
def normrow(row):return up(sum(map(ab,row)))
def rownorm(T):return [normrow(r) for r in T.tolist()]
S=3200
