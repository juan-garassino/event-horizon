"""Ghost (n = 1) isoradials are drawn below the shadow, like the particle renderers.

``physics/geodesics.py::impact_parameter`` already turns alpha by pi for odd image orders,
so the curve is plotted at ``(b cos(alpha - pi/2), b sin(alpha - pi/2))`` exactly like the
ghost particles in ``physics/fast_geodesics.py::generate_particles_fast``. Negating Y at
plot time is a second flip and draws the ghost upside down (bulging above the shadow).
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest

import eventHorizon.handlers.isoradial as iso_mod
from eventHorizon.handlers.isoradial import IsoradialHandler as HandlerIso
from eventHorizon.physics.geodesics import impact_parameter
from eventHorizon.visualization.mode_router import IsoradialHandler as RouterIso

MASS = 1.0
RADIUS = 10.0
INCL_80 = np.radians(80.0)
B_CRIT = 3.0 * np.sqrt(3.0) * MASS


@pytest.fixture(scope="module", params=[HandlerIso, RouterIso], ids=["handlers", "mode_router"])
def curves(request):
    """(direct, ghost) polylines of one isoradial, as handed to the plotter export."""
    with pytest.MonkeyPatch.context() as patch:
        # Skip the lookup table (slow to build); the per-angle solver gives the same
        # b(alpha) and the plotting code under test is shared by both paths.
        patch.setattr(iso_mod, "_build_table_interpolator", lambda *a, **k: None)
        patch.setattr(RouterIso, "_build_table_interpolator", lambda *a, **k: None)
        handler = request.param({
            "mass": MASS, "inclination": 80.0, "radii": [RADIUS],
            "angular_resolution": 72, "show_ghost_image": True,
        })
        fig, _ = handler.render()
        plt.close(fig)
    direct, ghost = (np.asarray(p, dtype=float) for p in handler.export_data["polylines"])
    return direct, ghost


def test_ghost_isoradial_bulges_below_the_shadow(curves):
    _, ghost = curves
    y = ghost[:, 1]
    assert -y.min() > y.max()
    # the far reach is the underside of the far half of the disk, seen under the hole
    assert ghost[np.argmax(np.hypot(*ghost.T)), 1] < 0
    # on top the ghost hugs the photon ring (b -> 3 sqrt(3) M)
    assert y.max() == pytest.approx(B_CRIT, rel=0.05)


def test_ghost_isoradial_follows_the_particle_convention(curves):
    _, ghost = curves
    b = np.hypot(ghost[:, 0], ghost[:, 1])
    alpha = (np.arctan2(ghost[:, 1], ghost[:, 0]) + np.pi / 2) % (2 * np.pi)
    expected = impact_parameter(alpha, RADIUS, INCL_80, 1, MASS)
    np.testing.assert_allclose(b, expected, rtol=1e-4)


def test_direct_isoradial_keeps_its_orientation(curves):
    direct, _ = curves
    y = direct[:, 1]
    assert y.max() > -y.min()
    b = np.hypot(direct[:, 0], direct[:, 1])
    alpha = (np.arctan2(direct[:, 1], direct[:, 0]) + np.pi / 2) % (2 * np.pi)
    expected = impact_parameter(alpha, RADIUS, INCL_80, 0, MASS)
    np.testing.assert_allclose(b, expected, rtol=1e-4)
