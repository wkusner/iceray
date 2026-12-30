"""Numerical comparisons that the manuscript makes by hand, certified.

   python3 run.py                    certifies every comparison
   python3 run.py MANUSCRIPT.tex     also reads the manuscript: where each comparison is printed, and the decimals

These are checks of the text, not part of the computer-assisted proof.  A comparison is listed in the form the text
gives it and under the statement that makes it (numbers as in manuscript v010; the label in brackets does not
depend on the version).  Each is a margin that must be > 0, evaluated in Arb ball arithmetic (python-flint) at
300 bits; a sign is accepted only when the ball excludes zero, and nothing is decided in floating point.  The
decimal constants of the text enter as exact rationals.  Every comparison has a control: the same comparison with
one constant changed, which must be certified negative.
Trusted: Arb's ball arithmetic; Heron's formula (area); the area of a triangle from two sides and the circumradius
with the third side as long as possible (areta); the centre distance of two pentagons in contact in the pair chart
(ellx).  Not checked: the geometry that leads the text to each comparison.
Not listed: comparisons between two printed decimals (1.8 > 1.72, 0.007 < eps_M = 0.008).
Reading the manuscript: each comparison carries the TeX in which the text prints it (white space removed).  It is
looked for in the file given, and the statement around each occurrence (theorem-like environment, proof or
section, by label) is compared with the one recorded here.
"""
import re, sys
from fractions import Fraction as F
from flint import arb, ctx, fmpq
ctx.prec = 300

def q(s): f = F(s); return arb(fmpq(f.numerator, f.denominator))
PI = arb.pi(); K = (PI / 5).cos(); S = (PI / 5).sin(); AC = 3 * S * K * (1 + K) / 2; R8 = arb(8).sqrt(); R2 = arb(2).sqrt()
BASE = {k: k for k in ("1.72 1.8 2.1 1.7 1.5 0.112 0.069 3.24 0.051 1.73 1.08 0.968 2.41 2.2668 2.6 2.45 0.0605 2.577 "
                       "1.79 1.92 1.93 2.04 2.02 2.32").split()}
BASE.update(amin="1.237", epsM="0.008", two="2", rad="2", sixteen="16", zero="0")
# two: a coefficient 2; rad: circumradius 2; sixteen: the bound 16; zero: the bound 0

class C:
    def __init__(s, d): s.d = d
    def __getitem__(s, k): return q(s.d[k])
    @property
    def epsN(s): return AC - s["amin"]
def area(a, b, c):                                   # Heron
    return (2 * (a * a * b * b + b * b * c * c + c * c * a * a) - a ** 4 - b ** 4 - c ** 4).sqrt() / 4
def areta(a, b, r):                                  # two sides and circumradius, third side as long as possible
    return a * b * (a * (1 - b * b / (4 * r * r)).sqrt() + b * (1 - a * a / (4 * r * r)).sqrt()) / (4 * r)
def arc(a, b, c): return ((a * a + b * b - c * c) / (2 * a * b)).acos()
def ellx(x, al):                                     # centre distance of two pentagons in contact (pair chart)
    t = al + 3 * PI / 10; return (1 + (S - x) ** 2 + K * K - 2 * (S - x) * t.cos() + 2 * K * t.sin()).sqrt()
k2, k8 = 2 * K, K * R8

ROWS = [  # comparison; margin; (constant changed in the control, its value); places: (statement, TeX without white space)
    ('area(2.1, 2k, 2k) > a_crit',
     lambda c: area(c['2.1'], k2, k2) - AC, ('2.1', '2.0'),
     [('Lemma 4.1 [lemma:21], proof', r"\area(2.1,2\kappa,2\kappa)>\acrit"), ('Section B.4 [sec:calc-prep]', r"\area(2\kappa,2\kappa,2.1),\\area(1.79,1.79,2\kappa)&>\acrit")]),
    ('2.1 < k sqrt8',
     lambda c: k8 - c['2.1'], ('2.1', '2.3'),
     [('Lemma 4.2 [lemma:right], proof', r"2.1<\kappa\sqrt8"), ('Section B.4.6 [sec:large]', r"lessthan$2.1<\kappa\sqrt8$")]),
    ('sqrt((2k)^2 + sigma^2) > 1.72',
     lambda c: (k2 * k2 + S * S).sqrt() - c['1.72'], ('1.72', '1.73'),
     [('Lemma 4.8 [lemma:mid-172], proof', r"\sqrt{(2\kappa)^2+\sigma^2}\approx1.72149>1.72")]),
    ('2 k^2 > a_crit',
     lambda c: c['two'] * K * K - AC, ('two', '1.9'),
     [('Lemma 4.10 [lemma:2C], proof', r"2\kappa^2>\acrit"), ('Section 6.2 [sec:O2C], proof of the lemma titled slider-non-anomaly', r"\acrit/\kappa<2\kappa")]),
    ('2k > 1',
     lambda c: c['two'] * K - 1, ('two', '1.2'),
     [('Lemma 4.10 [lemma:2C], proof', r"2\kappa>1")]),
    ('area(1.72, 1.8, 1.8) > 2 a_crit - a_min',
     lambda c: area(c['1.72'], c['1.8'], c['1.8']) - 2 * AC + c['amin'], ('1.72', '1.68'),
     [('Lemma 5.3 [calc:pseudo3], proof', r"\ao+\area(1.72,1.8,1.8)>\ao+(2\acrit-\ao)=2\acrit"), ('Section B.4.1 [sec:pseudo1]', r"\ao+\area(1.8,1.8,1.72)>2\acrit")]),
    ('1.72 k > a_crit + eps_N',
     lambda c: c['1.72'] * K - AC - c.epsN, ('1.72', '1.6'),
     [('Section 6.1 [sub:long]', r"1.72\kappa>\acrit+\epsN"), ('Section B.4.3 [sec:pseudo-area]', r"1.72\kappa>\acrit+\epsN")]),
    ('(d^2 + 2.1^2 - 4k^2)/(2d) < 2k at d = 2.1',
     lambda c: k2 - (2 * c['2.1'] ** 2 - 4 * K * K) / (2 * c['2.1']), ('2.1', '2.6'),
     [('Section 6.2 [sec:O2C], proof of the lemma titled slider-non-anomaly', r"\frac{\dx{AC}^2+2.1^2-4\kappa^2}{2\dx{AC}}<2\kappa")]),
    ('(d^2 + 2.1^2 - 4k^2)/(2d) increases for d >= 2k:  8 k^2 > 2.1^2',
     lambda c: 8 * K * K - c['2.1'] ** 2, ('2.1', '2.3'),
     [('Section 6.2 [sec:O2C], proof of the lemma titled slider-non-anomaly', r"themiddleexpressionincreaseson$[2\kappa,2.1]$")]),
    ('area(1.79, 1.79, 2k) > a_crit',
     lambda c: area(c['1.79'], c['1.79'], k2) - AC, ('1.79', '1.72'),
     [('Section 6.2 [sec:O2C]', r"\area(1.79,1.79,2\kappa)>\acrit"), ('Section B.4 [sec:calc-prep]', r"\area(1.79,1.79,2\kappa)&>\acrit")]),
    ('pi/2 - arc(2, 2, 2k) < 2pi/5',
     lambda c: 2 * PI / 5 - PI / 2 + arc(c['rad'], c['rad'], k2), ('rad', '8'),
     [('Lemma 6.5 [lemma:squeeze-area], proof', r"[\arc(2,2,2\kappa),\pi/2]")]),
    ('1.5 > a_crit + eps_N',
     lambda c: c['1.5'] - AC - c.epsN, ('1.5', '1.34'),
     [('Section 6.4 [sec:nbd]', r"1.5>\acrit+\epsN")]),
    ('area(1.8, 1.8, 1.8) > a_crit + 0.112',
     lambda c: area(c['1.8'], c['1.8'], c['1.8']) - AC - c['0.112'], ('0.112', '0.113'),
     [('Section 7 [sec:pseudo]', r"\area(1.8,1.8,1.8)&>\acrit+0.112")]),
    ('area(1.8, 1.8, 1.72) > a_crit + 0.069',
     lambda c: area(c['1.8'], c['1.8'], c['1.72']) - AC - c['0.069'], ('0.069', '0.070'),
     [('Section 7 [sec:pseudo]', r"\area(1.8,1.8,1.72)&>\acrit+0.069")]),
    ('area(1.8, 1.72, 1.72) > a_crit + 3 eps_M',
     lambda c: area(c['1.8'], c['1.72'], c['1.72']) - AC - 3 * c['epsM'], ('epsM', '0.0097'),
     [('Section 7 [sec:pseudo]', r"\area(1.8,1.72,1.72)&>\acrit+3\epsM")]),
    ('area(1.8, 1.8, 2k) > a_crit + eps_M',
     lambda c: area(c['1.8'], c['1.8'], k2) - AC - c['epsM'], ('epsM', '0.011'),
     [('Section 7 [sec:pseudo]', r"\area(1.8,1.8,2\kappa)&>\acrit+\epsM")]),
    ('area(k sqrt8, 2k, 1.72) > a_crit + eps_N',
     lambda c: area(k8, k2, c['1.72']) - AC - c.epsN, ('1.72', '1.6'),
     [('Section 7 [sec:pseudo]', r"\area(\kappa\sqrt8,2\kappa,1.72)&>\acrit+\epsN"), ('Lemma 7.4 [lemma:pd-obtuse], proof', r"\ao+\area(\kappa\sqrt8,2\kappa,1.72)>\ao+(\acrit+\epsN)"), ('Lemma 8.6 [lemma:t2b-nonobtuse], proof', r"\area(\kappa\sqrt8,1.72,2\kappa)-\epsN>\acrit"), ('Lemma 8.13 [lemma:Nb], proof', r"\area(2\kappa,1.72,\kappa\sqrt8)-\epsN>\acrit")]),
    ('1.8 < k sqrt8',
     lambda c: k8 - c['1.8'], ('1.8', '2.3'),
     [('Lemma 7.4 [lemma:pd-obtuse], proof', r"1.8<\kappa\sqrt8"), ('Section B.4.2 [sec:pseudo2]', r"1.8<\kappa\sqrt8"), ('Section B.4.2 [sec:pseudo2]', r"1.8<\kappa\sqrt8"), ('Section B.4.4 [sec:pseudo-area3]', r"1.8<\kappa\sqrt8")]),
    ('eps_M < eps_N',
     lambda c: c.epsN - c['epsM'], ('epsM', '0.06'),
     [('Lemma 7.7 [lemma:pd-b], proof', r"\epsM<\epsN"), ('Lemma 10.7 [lemma:2], proof', r"\epsN>\epsM")]),
    ('area(1.72, 1.72, 1.8) > a_crit',
     lambda c: area(c['1.72'], c['1.72'], c['1.8']) - AC, ('1.8', '1.72'),
     [('Lemma 7.7 [lemma:pd-b], proof', r"\area(1.72,1.72,1.8)>\acrit")]),
    ('area(k sqrt8, 1.72, 1.72) - 2 eps_N > a_crit',
     lambda c: area(k8, c['1.72'], c['1.72']) - 2 * c.epsN - AC, ('1.72', '1.6'),
     [('Lemma 8.6 [lemma:t2b-nonobtuse], proof', r"\area(\kappa\sqrt8,1.72,1.72)-2\epsN>\acrit")]),
    ('area(k sqrt8, 1.8, 2k) - 2 eps_M > a_crit',
     lambda c: area(k8, c['1.8'], k2) - 2 * c['epsM'] - AC, ('1.8', '1.5'),
     [('Lemma 8.6 [lemma:t2b-nonobtuse], proof', r"\area(\kappa\sqrt8,1.8,2\kappa)-2\epsM>\acrit")]),
    ('area(1.8, 1.8, 1.72) - 3 eps_M > a_crit',
     lambda c: area(c['1.8'], c['1.8'], c['1.72']) - 3 * c['epsM'] - AC, ('epsM', '0.024'),
     [('Lemma 8.8 [lemma:m2b], proof', r"\area(1.8,1.8,1.72)-3\epsM>\acrit")]),
    ('area(1.8, 1.8, 1.8) - 3 eps_M > a_crit + eps_N',
     lambda c: area(c['1.8'], c['1.8'], c['1.8']) - 3 * c['epsM'] - AC - c.epsN, ('epsM', '0.02'),
     [('Lemma 8.12 [lemma:3m2], proof', r"\area(1.8,1.8,1.8)-3\epsM>\acrit+\epsN")]),
    ('eps_N >= 2 eps_M',
     lambda c: c.epsN - 2 * c['epsM'], ('epsM', '0.027'),
     [('Lemma 8.13 [lemma:Nb], proof', r"(\acrit+\epsM)+\epsN-3\epsM\ge\acrit"), ('Section B.4.4 [sec:pseudo-area3]', r"\acrit+2\epsM<\acrit+\epsN")]),
    ('areta(2k, k sqrt8, 2) - 2 eps_N > a_crit',
     lambda c: areta(k2, k8, c['rad']) - 2 * c.epsN - AC, ('rad', '3'),
     [('Lemma 9.4 [lemma:t2b], proof', r"\areta(2\kappa,\kappa\sqrt{8},2)-2\epsN>\acrit")]),
    ('k^2 sqrt8 + areta(2k, 2k, 2) > 2 a_crit + 4 eps_N',
     lambda c: K * K * R8 + areta(k2, k2, c['rad']) - 2 * AC - 4 * c.epsN, ('rad', '2.2'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\kappa^2\sqrt8+\areta(2\kappa,2\kappa,2)>2\acrit+4\epsN")]),
    ('4k sqrt(1 - k^2/4) > 1.72 sqrt2',
     lambda c: 4 * K * (1 - K * K / 4).sqrt() - c['1.72'] * R2, ('1.72', '2.1'),
     [('Theorem 9.9 [thm:obtuse], proof', r"4\kappa\sqrt{1-\kappa^2/4}>1.72\sqrt2")]),
    ('d^3 (1 - d^2/16)^(3/2) > 3.24,  d = 2k',
     lambda c: k2 ** 3 * (1 - k2 * k2 / 16).sqrt() ** 3 - c['3.24'], ('3.24', '3.25'),
     [('Theorem 9.9 [thm:obtuse], proof', r"d^3(1-d^2/16)^{3/2}>3.24")]),
    ('3.24 > 2 a_crit + 4 eps_N',
     lambda c: c['3.24'] - 2 * AC - 4 * c.epsN, ('3.24', '2.79'),
     [('Theorem 9.9 [thm:obtuse], proof', r"3.24>2\acrit+4\epsN"), ('Theorem 9.9 [thm:obtuse], proof', r"\area\{T_0,T_1\}>2\acrit+4\epsN\ge2\acrit+\epsN\tn")]),
    ('(2k - 1.72)/2 > -0.051',
     lambda c: (k2 - c['1.72']) / 2 + c['0.051'], ('0.051', '0.0509'),
     [('Theorem 9.9 [thm:obtuse], proof', r"(2\kappa-1.72)/2>-0.051")]),
    ('area(2k, k sqrt8, k sqrt8) > 1.73',
     lambda c: area(k2, k8, k8) - c['1.73'], ('1.73', '1.74'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\area(d_0,\kappa\sqrt{8},\kappa\sqrt{8})>\begin{cases}1.73,")]),
    ('area(1.72, k sqrt8, k sqrt8) > 1.73 + eps_N',
     lambda c: area(c['1.72'], k8, k8) - c['1.73'] - c.epsN, ('1.72', '1.6'),
     [('Theorem 9.9 [thm:obtuse], proof', r"1.73+\epsN,&\text{if}k_0=1")]),
    ('areta(2k, 2k, 1.7) > 1.08',
     lambda c: areta(k2, k2, c['1.7']) - c['1.08'], ('1.08', '1.10'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\areta(2\kappa,d_T,1.7)>\begin{cases}1.08,")]),
    ('areta(2k, 1.72, 1.7) > 1.08 + 2 eps_N',
     lambda c: areta(k2, c['1.72'], c['1.7']) - c['1.08'] - 2 * c.epsN, ('1.72', '1.70'),
     [('Theorem 9.9 [thm:obtuse], proof', r"1.08+2\epsN,&\text{if}k_T\ge1")]),
    ('1.73 + 2(1.08) > 3 a_crit',
     lambda c: c['1.73'] + 2 * c['1.08'] - 3 * AC, ('1.08', '1.07'),
     [('Theorem 9.9 [thm:obtuse], proof', r"1.73+2(1.08)+\epsN\tn>3\acrit+\epsN\tn")]),
    ('areta(2k, 2k, 2) > 0.968',
     lambda c: areta(k2, k2, c['rad']) - c['0.968'], ('0.968', '0.969'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\areta(2\kappa,2\kappa,2)>0.968")]),
    ('1.7 >= 2k / sqrt2',
     lambda c: c['1.7'] - k2 / R2, ('1.7', '1.1'),
     [('Theorem 9.9 [thm:obtuse], proof', r"$r_0=1.7$.Itshypothesis$r_0\gea/\sqrt2$holds")]),
    ('k sqrt(4 (1.7)^2 - 4 k^2) > 2.41',
     lambda c: K * (4 * c['1.7'] ** 2 - 4 * K * K).sqrt() - c['2.41'], ('2.41', '2.42'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\kappa\sqrt{4(1.7)^2-4\kappa^2}>2.41")]),
    ('2(0.968) + 2.41 > 3 a_crit + 5 eps_N',
     lambda c: 2 * c['0.968'] + c['2.41'] - 3 * AC - 5 * c.epsN, ('2.41', '2.2'),
     [('Theorem 9.9 [thm:obtuse], proof', r"2(0.968)+2.41>3\acrit+5\epsN")]),
    ('area(k sqrt8, k sqrt8, k sqrt8) > 2.2668',
     lambda c: area(k8, k8, k8) - c['2.2668'], ('2.2668', '2.2673'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\area(\kappa\sqrt{8},\kappa\sqrt{8},\kappa\sqrt{8})>2.2668")]),
    ('1.7 >= k sqrt8 / sqrt2',
     lambda c: c['1.7'] - k8 / R2, ('1.7', '1.6'),
     [('Theorem 9.9 [thm:obtuse], proof', r"1.7\ger/\sqrt2")]),
    ('(r/2) sqrt(4 (1.7)^2 - r^2) > 2.6,  r = k sqrt8',
     lambda c: k8 / 2 * (4 * c['1.7'] ** 2 - k8 * k8).sqrt() - c['2.6'], ('2.6', '2.9'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\fracr2\sqrt{4(1.7)^2-r^2}>2.6")]),
    ('2.2668 + 3(1.08) > 4 a_crit + 6 eps_N',
     lambda c: c['2.2668'] + 3 * c['1.08'] - 4 * AC - 6 * c.epsN, ('1.08', '1.07'),
     [('Theorem 9.9 [thm:obtuse], proof', r"2.2668+3(1.08)")]),
    ('2.6 + 3(0.968) > 4 a_crit + 6 eps_N',
     lambda c: c['2.6'] + 3 * c['0.968'] - 4 * AC - 6 * c.epsN, ('0.968', '0.96'),
     [('Theorem 9.9 [thm:obtuse], proof', r"2.6+3(0.968)\end{cases}>4\acrit+6\epsN")]),
    ('(2k)^2 + x_max^2 < 16,  x_max = 4k sqrt(1 - k^2/4)',
     lambda c: c['sixteen'] - k2 * k2 - 16 * K * K * (1 - K * K / 4), ('sixteen', '11'),
     [('Theorem 9.9 [thm:obtuse], proof', r"a^2+x_{\max}^2<16")]),
    ('areta(k sqrt8, k sqrt8, 2) > 2.45',
     lambda c: areta(k8, k8, c['rad']) - c['2.45'], ('2.45', '2.46'),
     [('Theorem 9.9 [thm:obtuse], proof', r"\areta(\kappa\sqrt{8},\kappa\sqrt{8},2)>2.45")]),
    ('2(0.968) + 2.45 > 3 a_crit + 5 eps_N',
     lambda c: 2 * c['0.968'] + c['2.45'] - 3 * AC - 5 * c.epsN, ('2.45', '2.2'),
     [('Theorem 9.9 [thm:obtuse], proof', r"2(0.968)+2.45>3\acrit+\epsN\tn")]),
    ('area(1.8, 1.8, 1.8) - 2 eps_M > a_crit',
     lambda c: area(c['1.8'], c['1.8'], c['1.8']) - 2 * c['epsM'] - AC, ('1.8', '1.72'),
     [('Lemma 10.2 [lemma:2small], proof', r"\area(1.8,1.8,1.8)-2\epsM>\acrit")]),
    ('a_min + area(1.8, 1.8, 1.72) - 2 eps_M > 2 a_crit',
     lambda c: c['amin'] + area(c['1.8'], c['1.8'], c['1.72']) - 2 * c['epsM'] - 2 * AC, ('epsM', '0.0081'),
     [('Lemma 10.7 [lemma:2], proof', r"\ao+(\area(1.8,1.8,1.72)-2\epsM)>2\acrit")]),
    ('k^2 - sigma^2 > 0',
     lambda c: K * K - S * S + c['zero'], ('zero', '-0.4'),
     [('Section A.3 [sec:banana], in a proof', r"\kappa^2-\sigma^2>0")]),
    ('2 sigma (1/sin(2pi/5) - 1) < 0.0605',
     lambda c: c['0.0605'] - 2 * S * (1 / (2 * PI / 5).sin() - 1), ('0.0605', '0.06049'),
     [('Lemma A.5 [lemma:0605], proof', r"2\sigma(1/\sin(2\pi/5)-1)<0.0605")]),
    ('a_crit + 2 eps_M < 2 k^2',
     lambda c: c['two'] * K * K - AC - 2 * c['epsM'], ('two', '1.9'),
     [('Lemma B.2 [lemma:peripheral-o2c], proof', r"\acrit+2\epsM<2\kappa^2")]),
    ('area(1.8, 1.92, 2k) > a_crit + eps_N',
     lambda c: area(c['1.8'], c['1.92'], k2) - AC - c.epsN, ('1.92', '1.90'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.8,1.92,2\kappa),")]),
    ('area(1.8, 1.8, 1.7) > a_crit + eps_N',
     lambda c: area(c['1.8'], c['1.8'], c['1.7']) - AC - c.epsN, ('1.7', '1.69'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.8,1.8,1.7),")]),
    ('area(1.72, 2k, 2.04) > a_crit + eps_N',
     lambda c: area(c['1.72'], k2, c['2.04']) - AC - c.epsN, ('2.04', '2.03'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.72,2\kappa,2.04)&>\acrit+\epsN")]),
    ('area(1.93, 1.8, 2k) > a_crit + eps_N + eps_M',
     lambda c: area(c['1.93'], c['1.8'], k2) - AC - c.epsN - c['epsM'], ('1.93', '1.92'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.93,1.8,2\kappa),")]),
    ('area(1.8, 1.72, 1.79) > a_crit + eps_N + eps_M',
     lambda c: area(c['1.8'], c['1.72'], c['1.79']) - AC - c.epsN - c['epsM'], ('1.79', '1.78'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.8,1.72,1.79),")]),
    ('area(1.72, 1.8, 1.8) > a_crit + eps_N + eps_M',
     lambda c: area(c['1.72'], c['1.8'], c['1.8']) - AC - c.epsN - c['epsM'], ('1.72', '1.70'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.72,1.8,1.8)&>\acrit+\epsN+\epsM")]),
    ('area(1.72, 1.72, 2.02) > a_crit + 2 eps_N + eps_M',
     lambda c: area(c['1.72'], c['1.72'], c['2.02']) - AC - 2 * c.epsN - c['epsM'], ('2.02', '2.01'),
     [('Section B.4 [sec:calc-prep]', r"\area(1.72,1.72,2.02)&>\acrit+2\epsN+\epsM")]),
    ('k sqrt(2.32^2 - 4 k^2) > a_crit + eps_N',
     lambda c: K * (c['2.32'] ** 2 - 4 * K * K).sqrt() - AC - c.epsN, ('2.32', '2.31'),
     [('Section B.4 [sec:calc-prep]', r"\kappa\sqrt{2.32^2-4\kappa^2}&>\acrit+\epsN")]),
    ('1.8 k > a_crit + eps_N',
     lambda c: c['1.8'] * K - AC - c.epsN, ('1.8', '1.6'),
     [('Section B.4.1 [sec:pseudo1]', r"1.8\kappa>\acrit+\epsN")]),
    ('2.577 > 2 a_crit - eps_M',
     lambda c: c['2.577'] - 2 * AC + c['epsM'], ('2.577', '2.572'),
     [('Section B.4.3 [sec:pseudo-area]', r"1.315+1.262=2.577>2\acrit-\epsM")]),
    ('a_min + (1/2)(2k)(1.72) > 2 a_crit + eps_M',
     lambda c: c['amin'] + K * c['1.72'] - 2 * AC - c['epsM'], ('1.72', '1.66'),
     [('Section B.4.6 [sec:large]', r"\ao+\frac12(2\kappa)(1.72)>2\acrit+\epsM")]),
]
TABLE_AT = ("Theorem 9.9 [thm:obtuse], proof", {0: ("2.6180", "2.6180", "2.5808"), 1: ("2.6991", "2.6979", "2.6341"), 2: ("2.7830", "2.7783", "2.6875"),
                                                3: ("2.8694", "2.8682", "2.7408"), 4: ("2.9583", "2.9583", "2.7942")})
FAMILY_AT = ("Theorem 9.9 [thm:obtuse], proof", r"\area(2\kappa,2\kappa,x)+\areta(2\kappa,x,2)>2\acrit+4\epsN")
XMAX = 4 * K * (1 - K * K / 4).sqrt()
XSTAR = (1 - K) / (2 * S)
def _slice_area():                                    # pinwheel with alpha = beta = 0, x_gamma = (1 - kappa)/(2 sigma)
    sd = [4 * K * K + XSTAR * XSTAR, 4 * K * K + XSTAR * XSTAR / (4 * K * K), (1 + K) ** 2 + (S - XSTAR) ** 2]
    return (2 * (sd[0] * sd[1] + sd[1] * sd[2] + sd[2] * sd[0]) - (sd[0] ** 2 + sd[1] ** 2 + sd[2] ** 2)).sqrt() / 4
DECIMALS = [  # printed decimal; what it rounds; value; statement
    ("0.921311", "(5 - sqrt5)/3", (5 - arb(5).sqrt()) / 3, "Section 1 [sec:intro]"),
    ("0.809", "kappa = cos(pi/5)", K, "Section 2 [sec:cluster]"),
    ("0.5878", "sigma = sin(pi/5)", S, "Section 2 [sec:cluster]"),
    ("1.29036", "a_crit", AC, "Section 1 [sec:intro]"),
    ("0.05336", "eps_N = a_crit - a_min", AC - q("1.237"), "Section 2 [sec:cluster]"),
    ("0.16246", "(1 - kappa)/(2 sigma)", XSTAR, "Section 2 [sec:cluster]"),
    ("1.23719", "area of the pinwheel with alpha = beta = 0, x_gamma = (1 - kappa)/(2 sigma)", _slice_area(), "Section 2 [sec:cluster]"),
    ("2.288", "kappa sqrt8", k8, "Lemma 4.2 [lemma:right], proof"),
    ("1.72149", "sqrt((2 kappa)^2 + sigma^2)", (k2 * k2 + S * S).sqrt(), "Lemma 4.8 [lemma:mid-172], proof"),
    ("1.72256", "edge of the pinwheel with alpha = beta = pi/15, x_gamma = 0.18", ellx(q("0.18"), PI / 15), "Lemma 4.9 [lemma:172], proof"),
    ("2.9595", "x_max = 4 kappa sqrt(1 - kappa^2/4)", XMAX, "Theorem 9.9 [thm:obtuse], proof"),
]

def sgn(x): return 1 if x > 0 else (-1 if x < 0 else 0)          # arb comparisons are true only when certain
def lo(x): return float(x.lower()) if x > 0 else float(x.upper())
def table():                                                      # Case 1 of Theorem 9.9: fifteen printed bounds
    c = C(BASE); d0, d1 = k2, c["1.72"]; ok = True; out = []; printed = TABLE_AT[1]
    for k in range(5):
        lab = [1] * k + [0] * (4 - k); sides = [d1 if t else d0 for t in lab]; p = sum(sides) / 2; cyc = arb(1)
        for s in sides: cyc *= (p - s)
        cyc = cyc.sqrt(); ts = []
        for i in range(4):
            for j in range(i + 1, 4):
                if lab[i] + lab[j] > k - lab[i] - lab[j]: continue           # a^2 + b^2 <= c^2 + d^2, decided by counting (1.72 > 2k)
                a, b = sides[i], sides[j]; cc, d = [sides[m] for m in range(4) if m not in (i, j)]
                e = arb(0) if lab[i] + lab[j] == k - lab[i] - lab[j] else cc * cc + d * d - a * a - b * b   # equal multisets: exactly 0
                ts.append(a * b / 2 + (4 * cc * cc * d * d - e * e).sqrt() / 4)
        tgt = 2 * AC + k * c.epsN; pc, pr, pt = [q(x) for x in printed[k]]; best = min(ts, key=lambda t: float(t.mid()))
        g = (sgn(cyc - pc), min(sgn(t - pr) for t in ts), sgn(pt - tgt), sgn(pc - pt), sgn(pr - pt)); ok = ok and g == (1, 1, 1, 1, 1)
        out.append("   k=%d  cyclic %.7f > %s: %s   right, least of %d admissible leg choices %.7f, all > %s: %s   target %.7f < %s: %s   printed bounds exceed printed target: %s"
                   % (k, float(cyc.mid()), printed[k][0], g[0] > 0, len(ts), float(best.mid()), printed[k][1], g[1] > 0, float(tgt.mid()), printed[k][2], g[2] > 0, g[3] > 0 and g[4] > 0))
    c2 = sgn(q("1.71") ** 2 - q("2.9583"))                     # four equal sides: the cyclic quadrilateral is a square
    out.append("   control: k=4 with 1.71 for 1.72: cyclic bound 2.9583 %s" % ("fails, as it must" if c2 < 0 else "STILL HOLDS"))
    return ok and c2 < 0, out
def family(coef):                                                 # Case 4: all x in [k sqrt8, x_max]; no monotonicity used
    c = C(BASE); tgt = 2 * AC + coef * c.epsN
    f = lambda x: area(k2, k2, x) + areta(k2, x, arb(2)) - tgt
    n = 0; worst = None
    a0 = arb(k8.mid()) - arb(k8.rad()); b0 = arb(XMAX.mid()) + arb(XMAX.rad())           # outward endpoints
    stack = [(a0, b0)]
    while stack:
        a, b = stack.pop(); n += 1
        if n > 20000: return None, n, None
        x = (a + b) / 2 + arb(0, float(((b - a) / 2).upper()))                           # ball covering [a, b]
        v = f(x) if x < 4 else None
        if v is not None and v > 0:
            worst = v.lower() if worst is None or v.lower() < worst else worst; continue
        if v is not None and v < 0: return False, n, (a, b)
        if (b - a) < q("1e-12"): return None, n, (a, b)
        m = (a + b) / 2; stack += [(a, m), (m, b)]
    return True, n, worst
def cells(n):
    """the text's own bound on n equal intervals of [k sqrt8, x_max]: first area at the right end, second at the left end"""
    c = C(BASE); tgt = 2 * AC + 4 * c.epsN; out = []
    for i in range(n):
        a = k8 + (XMAX - k8) * i / n; b = k8 + (XMAX - k8) * (i + 1) / n
        out.append(area(k2, k2, b) + areta(k2, a, arb(2)) - tgt)
    return out

# ---------------------------------------------------------------- reading a manuscript
ENV = r"\\begin\{(lemma|theorem|corollary|definition|remark|proposition)\}"
def label_at(T, i):
    for j in range(i, min(i + 6, len(T))):
        m = re.search(r"\\(?:label|libel)\{([^}]*)\}", T[j])
        if m: return m.group(1)
def statement(T, i):
    """label of the statement around line i (0-based): an open theorem-like environment, the statement a proof
    belongs to, or else the section"""
    inproof = False; j = i
    while j >= 0:
        l = T[j]
        if re.search(r"\\begin\{proof\}", l) and not any(re.search(r"\\end\{proof\}", T[k]) for k in range(j, i)):
            inproof = True; m = re.search(r"\\begin\{proof\}\[[^\]]*\\r[ei]f\{([^}]*)\}", l)
            if m: return m.group(1)
        m = re.search(ENV, l)
        if m:
            closed = any(re.search(r"\\end\{%s\}" % m.group(1), T[k]) for k in range(j, i + 1))
            if (not closed or inproof) and label_at(T, j): return label_at(T, j)
        if re.search(r"\\(section|subsection|subsubsection)\*?\{", l): return label_at(T, j)
        j -= 1
class Manuscript:
    def __init__(s, path):
        s.T = open(path).read().split("\n"); s.flat = ""; s.line = []
        for i, l in enumerate(s.T):
            t = re.sub(r"\s+", "", l); s.flat += t; s.line += [i] * len(t)
    def find(s, snippet):
        """labels of the statements around every occurrence of the snippet"""
        out = []; p = s.flat.find(snippet)
        while p >= 0:
            out.append(statement(s.T, s.line[p])); p = s.flat.find(snippet, p + 1)
        return out
def place(ms, where, snippet):
    """(found, text) for one place"""
    want = re.search(r"\[([^\]]*)\]", where).group(1); got = ms.find(snippet)
    if want in got: return True, "printed there"
    if got: return False, "NOT THERE; printed under [%s]" % "], [".join(sorted({str(g) for g in got}))
    return False, "NOT PRINTED in this form"

def main():
    ms = Manuscript(sys.argv[1]) if len(sys.argv) > 1 else None
    ok = True; mok = True
    print("Hand comparisons of the manuscript.  Arb, %d bits; a sign counts only if the ball excludes zero." % ctx.prec)
    print("constants: kappa = %s, a_crit = %s, eps_N = %s" % (K.str(12), AC.str(12), C(BASE).epsN.str(12)))
    if ms: print("manuscript read: %d lines" % len(ms.T))
    print("A. Inequalities (margin = certified lower bound of larger side minus smaller side)")
    for text, m, (ck, cv), places in ROWS:
        v = m(C(BASE)); d2 = dict(BASE); d2[ck] = cv; v2 = m(C(d2)); good = v > 0 and v2 < 0; ok = ok and bool(good)
        print("   %-58s %s  margin > %-10.3g control %s for %s: %s"
              % (text, "holds" if v > 0 else "NOT CERTIFIED", lo(v) if v > 0 else float("nan"), cv, BASE[ck] if ck in ("two", "rad", "sixteen", "zero") else ck,
                 "fails, as it must" if v2 < 0 else "NOT CERTIFIED TO FAIL"))
        for where, snippet in places:
            if ms: f, t = place(ms, where, snippet); mok = mok and f; print("        %-78s %s" % (where, t))
            else: print("        %s" % where)
    print("   %d inequalities at %d places" % (len(ROWS), sum(len(r[3]) for r in ROWS)))
    print("B. The table of Case 1 (%s): printed entries as strict bounds" % TABLE_AT[0])
    tok, out = table(); ok = ok and tok; print("\n".join(out))
    if ms:
        for k, row in TABLE_AT[1].items():
            f, t = place(ms, TABLE_AT[0], "%d&%s&%s&%s" % ((k,) + row)); mok = mok and f; print("        row k=%d: %s" % (k, t))
    print("C. Case 4, 'we check numerically' (%s): area(2k,2k,x) + areta(2k,x,2) > 2 a_crit + 4 eps_N on [k sqrt8, x_max]" % FAMILY_AT[0])
    r, n, w = family(4); ok = ok and r is True
    print("   certified on the whole interval by subdivision: %s (%d intervals; least certified margin > %.4g)" % (r, n, float(w) if r else float("nan")))
    c = C(BASE); v = area(k2, k2, k8) + areta(k2, k8, arb(2)) - 2 * AC - 7 * c.epsN; ok = ok and bool(v < 0)
    print("   control: 7 eps_N for 4 eps_N at x = k sqrt8: %s" % ("fails, as it must" if v < 0 else "STILL HOLDS"))
    c4 = cells(4); c1 = cells(1); g = all(x > 0 for x in c4) and bool(c1[0] < 0); ok = ok and g
    print("   the text's four equal intervals (first area at the right end, second at the left end): %s, margins > %s; control with one interval: %s"
          % ("all hold" if all(x > 0 for x in c4) else "NOT CERTIFIED", ", ".join("%.3g" % lo(x) for x in c4), "fails, as it must" if c1[0] < 0 else "STILL HOLDS"))
    if ms: f, t = place(ms, *FAMILY_AT); mok = mok and f; print("        %s" % t)
    print("D. Printed decimals: the value rounds to the decimal printed; one unit more or less in the last place does not")
    for dec, what, val, where in DECIMALS:
        p = len(dec.split(".")[1]); half = q(F(1, 2 * 10 ** p)); u = F(1, 10 ** p)
        r0 = bool(half - abs(val - q(dec)) > 0); r1 = bool(half - abs(val - q(F(dec) + u)) < 0) and bool(half - abs(val - q(F(dec) - u)) < 0); ok = ok and r0 and r1
        line = "   %-9s %-76s %s; neighbours: %s" % (dec, what + " = " + val.str(10), "rounds to it" if r0 else "DOES NOT ROUND TO IT", "fail, as they must" if r1 else "NOT EXCLUDED")
        if ms: f, t = place(ms, where, dec); mok = mok and f; line += "; %s: %s" % (where, t)
        print(line)
    e = ellx(q("0.18"), PI / 15); a = arb(3).sqrt() / 4 * e * e; r2 = bool(a < AC) and bool(e > q("1.72")); ok = ok and r2
    print("   the pinwheel with alpha = beta = pi/15, x_gamma = 0.18 (equilateral): area = %s < a_crit and edge > 1.72: %s" % (a.str(10), r2))
    s = F("1.315") + F("1.262") - F("2.577"); ok = ok and s == 0
    print("   1.315 + 1.262 = 2.577: exact rational sum, difference %s" % s)
    bad = q("1.237") + q("0.05336") - AC; ok = ok and bool(bad != 0)
    print("   eps_N is a_crit - a_min by definition, not the rounded 0.05336: with 0.05336 the two sides differ by %s (certified nonzero: %s)" % (bad.str(4), bool(bad != 0)))
    if ms: print("Manuscript: %s" % ("every comparison, table row and decimal is printed under the statement recorded here" if mok else "some places differ (see above)"))
    print("RESULT: %s" % ("PASS" if ok and mok else "FAIL")
          + "  (%d inequalities, 15 table entries, the Case 4 family, %d printed decimals%s)" % (len(ROWS), len(DECIMALS), "; manuscript read" if ms else ""))
    sys.exit(0 if ok and mok else 1)

if __name__ == "__main__": main()
