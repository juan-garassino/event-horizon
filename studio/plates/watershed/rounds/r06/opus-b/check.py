"""Numbers of this plate (r0 = 2.035 and 1.985): light.check() plus the red life against quadrature and the red never rising."""
import numpy as np
from light import check
for k, v in check(2.035, 1.985).items(): print(f"{k:75s} {v}")
