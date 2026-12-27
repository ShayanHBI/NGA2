"""cr4/cr3_tab.py with the Leveque mean in place of the exponential one (tab_cr_mod). Run: python layers_leveque.py"""
import os
from math import gamma
import numpy as np
from scipy.special import gammainc
H4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cr4"); os.chdir(H4)
pre, tab = open("cr3_tab.py").read().split("\n", 1)
__file__ = os.path.join(H4, "cr3_new.py")
exec(open("cr3_new.py").read().split('print("err mdot')[0])
c = gamma(4/3)**3
def G(x):
    x = np.asarray(x, float)
    return np.where(x < 1e-3, x/2, gammainc(1/3, c*x**3)-gamma(2/3)*gammainc(2/3, c*x**3)/(3*c**(2/3)*np.maximum(x, 1e-300)))
exec("print(\"err mdot"+open("cr3_new.py").read().split("print(\"err mdot")[1])
