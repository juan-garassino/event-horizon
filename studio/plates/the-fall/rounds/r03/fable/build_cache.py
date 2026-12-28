"""Cache of the faller's sky for piece.py: psi(Phi, r) from the tested Fall class. Run once (about 20 s)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Fall

r = np.geomspace(200, 0.2, 420)
F = Fall(r)
Phi = np.linspace(0, 2 * np.pi, 3601)
np.savez_compressed(Path(__file__).with_name("sky.npz"), r=r, Phi=Phi, psi=F.view(Phi), shadow=F.shadow)
